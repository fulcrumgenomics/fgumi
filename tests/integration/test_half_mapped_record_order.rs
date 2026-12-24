//! A half-mapped template (one primary read mapped, its mate unmapped) whose unmapped read comes
//! before its mapped read. `fgumi sort` writes the mapped read first, but other writers need not:
//! `group` writes a template's reads in R1, R2 order, so a template with R2 mapped has its
//! unmapped R1 first. The half-mapped join must treat such a template as it treats one whose
//! mapped read comes first: both are keyed by their mapped end, a stamped one joined and an
//! unstamped one placed and counted as with its mapped read first. `dedup`'s join must do the
//! same.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use fgumi_metrics::UmiGroupingHalfMappedMetrics;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::cli::{run_and_capture_logs, utf8_path as p};
use crate::helpers::half_mapped::{grouping_metrics, late_logged, tc_of};
use crate::helpers::{assert_bam_sorted, decompressed_records_without_pg, read_bam_output};
use crate::test_half_mapped_keying::{
    assert_two_strands_of_one_molecule, mi_by_template, read_orders, sorted,
};

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @SQ\tSN:chr2\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n";

const UMI: &str = "AAAA-CCCC";

/// The UMI of the template `other`, which matches no molecule.
const OTHER_UMI: &str = "GGGG-TTTT";

/// Which primary read of a half-mapped template is mapped, and on which strand. In [`sam`], the
/// copy's R1 maps where the full pair's R1 does (chr1:501, forward), and its R2 where the full
/// pair's R2 does (chr1:701, reverse).
#[derive(Debug, Clone, Copy)]
enum Mapped {
    /// R1, forward.
    R1,
    /// R2, reverse.
    R2,
    /// R1, reverse: its mapped end is that of an R2-mapped template at the same position.
    R1Reverse,
}

/// The SAM text of a full pair `full` (R1 at chr1:501 forward, R2 at chr1:701 reverse), a
/// half-mapped copy `copy` of it with `mapped` mapped, and, if `other`, a half-mapped template
/// `other` of another UMI at chr1:801 that sorts after the copy. Half-mapped templates are
/// stamped with the "first" `tc`, as `fgumi zipper` stamps them.
fn sam(mapped: Mapped, other: bool) -> String {
    let copy_pos = if matches!(mapped, Mapped::R1) { 501 } else { 701 };
    let mut templates = vec![
        Template::Full("full", 501, 701, UMI),
        Template::Half("copy", "chr1", copy_pos, mapped, UMI, FIRST),
    ];
    if other {
        templates.push(Template::Half("other", "chr1", 801, Mapped::R1, OTHER_UMI, FIRST));
    }
    templates_sam(&templates)
}

/// Writes `input` to `output` with each half-mapped template's unmapped primary moved ahead of
/// its mapped primary, the header and every other record unchanged.
fn unmapped_first(input: &Path, output: &Path) {
    let mut reader =
        noodles::bam::io::Reader::new(std::io::BufReader::new(fs::File::open(input).unwrap()));
    let header = reader.read_header().unwrap();
    let mut records: Vec<RecordBuf> =
        reader.record_bufs(&header).collect::<std::io::Result<_>>().unwrap();
    let is_primary = |r: &RecordBuf| !r.flags().is_secondary() && !r.flags().is_supplementary();
    let mut swapped = 0;
    for i in 1..records.len() {
        let (mapped, unmapped) = (&records[i - 1], &records[i]);
        if is_primary(mapped)
            && is_primary(unmapped)
            && mapped.name() == unmapped.name()
            && !mapped.flags().is_unmapped()
            && mapped.flags().is_mate_unmapped()
            && unmapped.flags().is_unmapped()
        {
            records.swap(i - 1, i);
            swapped += 1;
        }
    }
    assert!(swapped > 0, "the input has no half-mapped template with its mapped read first");
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(output).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    writer.try_finish().unwrap();
}

/// Whether the first record of template `name` in `path` is its unmapped read.
fn unmapped_read_first(path: &Path, name: &str) -> bool {
    read_orders(path).into_iter().find(|(n, _)| n == name).expect("the template is in the file").1
}

/// Runs `group` on `input` into `output` with `args`, returning its grouping metrics when it
/// joins (`None` with `--no-half-mapped-join`, which writes the five-column fgbio metrics).
fn group(input: &Path, output: &Path, args: &[&str]) -> Option<UmiGroupingHalfMappedMetrics> {
    let metrics = output.with_extension("metrics.txt");
    run_and_capture_logs(
        "group",
        input,
        output,
        &[&["--strategy", "paired", "--grouping-metrics", p(&metrics)], args].concat(),
    );
    if args.contains(&"--no-half-mapped-join") {
        return None;
    }
    Some(grouping_metrics(&metrics))
}

/// The templates of `path` grouped by molecule.
fn molecules(path: &Path) -> BTreeSet<BTreeSet<String>> {
    let mut molecules: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for (name, mi) in mi_by_template(path) {
        molecules.entry(mi).or_default().insert(name);
    }
    molecules.into_values().collect()
}

/// Checks that `output` joined the copy to the full pair's molecule, `other` (if present) to
/// nothing, and that the metrics count each half-mapped template once and one join.
fn assert_copy_joined(output: &Path, metrics: &UmiGroupingHalfMappedMetrics, other: bool) {
    let mut expected = BTreeSet::from([BTreeSet::from(["copy".to_string(), "full".to_string()])]);
    if other {
        expected.insert(BTreeSet::from(["other".to_string()]));
    }
    assert_eq!(molecules(output), expected);
    assert_eq!(metrics.half_mapped_seen, 1 + u64::from(other), "{metrics:?}");
    assert_eq!(
        metrics.half_mapped_joined_lower + metrics.half_mapped_joined_upper,
        1,
        "{metrics:?}"
    );
}

/// `group` joins a stamped half-mapped copy whose unmapped read comes first, whichever read is
/// mapped, with or without another stamped template after it, exactly as it joins the copy with
/// its mapped read first: the two outputs are the same records. On stamped input such a copy was
/// keyed as a pair: alone it was neither counted nor joined, and before another stamped template
/// the run failed, taking that template for one after the contig's pairs.
#[rstest]
#[case::r1_mapped(Mapped::R1, false)]
#[case::r2_mapped(Mapped::R2, false)]
#[case::r1_mapped_before_another(Mapped::R1, true)]
#[case::r2_mapped_before_another(Mapped::R2, true)]
fn group_joins_a_copy_whose_unmapped_read_comes_first(#[case] mapped: Mapped, #[case] other: bool) {
    let dir = TempDir::new().unwrap();
    let mapped_first = sorted(&dir, &sam(mapped, other));
    let input = dir.path().join("unmapped_first.bam");
    unmapped_first(&mapped_first, &input);
    assert!(unmapped_read_first(&input, "copy"));

    let expected_output = dir.path().join("expected.bam");
    let expected_metrics = group(&mapped_first, &expected_output, &[]).unwrap();
    assert_copy_joined(&expected_output, &expected_metrics, other);

    let output = dir.path().join("out.bam");
    let metrics = group(&input, &output, &[]).unwrap();
    assert_copy_joined(&output, &metrics, other);
    assert_eq!(metrics, expected_metrics);
    assert_eq!(
        decompressed_records_without_pg(&output),
        decompressed_records_without_pg(&expected_output)
    );
}

/// `group` on the output of `group --no-half-mapped-join` (which keeps the stamps and writes a
/// template's R1 first, so a copy with R2 mapped has its unmapped read first) joins as `group`
/// on the original input does, writing the same records.
#[rstest]
fn group_of_opt_out_output_joins_as_group_of_its_input(
    #[values(Mapped::R1, Mapped::R2)] mapped: Mapped,
    #[values(false, true)] other: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted(&dir, &sam(mapped, other));
    let opt_out = dir.path().join("opt_out.bam");
    assert!(group(&input, &opt_out, &["--no-half-mapped-join"]).is_none());
    assert_eq!(unmapped_read_first(&opt_out, "copy"), matches!(mapped, Mapped::R2));

    let expected_output = dir.path().join("expected.bam");
    let expected_metrics = group(&input, &expected_output, &[]).unwrap();
    let output = dir.path().join("regrouped.bam");
    let metrics = group(&opt_out, &output, &[]).unwrap();
    assert_copy_joined(&output, &metrics, other);
    assert_eq!(metrics, expected_metrics);
    assert_eq!(read_bam_output(&output).1, read_bam_output(&expected_output).1);
}

/// One template of [`templates_sam`], with its reads on `contig` (and a pair across contigs its R2
/// on `chr2`).
#[derive(Debug, Clone, Copy)]
enum Template {
    /// A full pair on chr1: R1 forward at the first position, R2 reverse at the second.
    Full(&'static str, u32, u32, &'static str),
    /// A pair across contigs, stamped with the "cross-first" `tc`: R1 forward on chr1, R2 reverse
    /// on chr2.
    Cross(&'static str, u32, u32, &'static str),
    /// A half-mapped template: name, contig, position, which read is mapped, UMI, and its stamp.
    Half(&'static str, &'static str, u32, Mapped, &'static str, Stamp),
}

/// How a half-mapped template of [`templates_sam`] is stamped.
#[derive(Debug, Clone, Copy)]
enum Stamp {
    /// With the "first" `tc`, as `fgumi zipper` stamps it.
    First,
    /// Not stamped by `fgumi zipper`: with no `tc`, or with `tc` (the values given, on both
    /// primaries) in a form fgumi never writes on a half-mapped primary, as `fgumi clip` leaves
    /// after unmapping a read of a stamped pair; its unmapped read with `MC` (and `MQ`) or not.
    Unstamped { tc: Option<&'static str>, mc: bool },
}

/// A half-mapped template stamped with the "first" `tc`.
const FIRST: Stamp = Stamp::First;

/// An unstamped half-mapped template without `tc`, its unmapped read with `MC`.
const UNSTAMPED: Stamp = Stamp::Unstamped { tc: None, mc: true };

/// An unstamped half-mapped template without `tc`, its unmapped read without `MC`.
const WITHOUT_MC: Stamp = Stamp::Unstamped { tc: None, mc: false };

/// A two-primary `tc`, which fgumi never writes on a half-mapped primary.
const STALE_TC: &str = "0,101,0,0,310,1";

/// An unstamped half-mapped template with the two-primary [`STALE_TC`], its unmapped read with
/// `MC`.
const STALE: Stamp = Stamp::Unstamped { tc: Some(STALE_TC), mc: true };

/// Writes one 10-base SAM record of every field given.
#[allow(clippy::too_many_arguments)]
fn sam_record(
    sam: &mut String,
    name: &str,
    flag: u16,
    (contig, pos): (&str, u32),
    cigar: &str,
    (mate_contig, mate): (&str, u32),
    umi: &str,
    tags: &str,
) {
    let mapq = if cigar == "*" { 0 } else { 60 };
    let mate_contig = if mate_contig == contig { "=" } else { mate_contig };
    writeln!(
        sam,
        "{name}\t{flag}\t{contig}\t{pos}\t{mapq}\t{cigar}\t{mate_contig}\t{mate}\t0\t\
         ACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:{umi}{tags}",
    )
    .unwrap();
}

/// The SAM text of `templates`, each written with its mapped read first.
fn templates_sam(templates: &[Template]) -> String {
    let mut sam = HEADER.to_string();
    let mc = "\tMC:Z:10M\tMQ:i:60";
    for &template in templates {
        match template {
            Template::Full(name, r1, r2, umi) => {
                sam_record(&mut sam, name, 99, ("chr1", r1), "10M", ("chr1", r2), umi, mc);
                sam_record(&mut sam, name, 147, ("chr1", r2), "10M", ("chr1", r1), umi, mc);
            }
            Template::Cross(name, r1, r2, umi) => {
                let tc = format!("{mc}\ttc:B:i,0,{r1},0,1,{},5", r2 + 9);
                sam_record(&mut sam, name, 99, ("chr1", r1), "10M", ("chr2", r2), umi, &tc);
                sam_record(&mut sam, name, 147, ("chr2", r2), "10M", ("chr1", r1), umi, &tc);
            }
            Template::Half(name, contig, pos, mapped, umi, stamp) => {
                let (mapped_flag, unmapped_flag) = match mapped {
                    Mapped::R1 => (73, 133),
                    Mapped::R2 => (153, 101),
                    Mapped::R1Reverse => (89, 165),
                };
                let (five_prime, reverse) =
                    if matches!(mapped, Mapped::R1) { (pos, 0) } else { (pos + 9, 1) };
                let (tc, mc) = match stamp {
                    Stamp::First => (
                        format!("\ttc:B:i,{},{five_prime},{reverse},-1,0,0", contig_tid(contig)),
                        mc,
                    ),
                    Stamp::Unstamped { tc, mc: with_mc } => (
                        tc.map_or_else(String::new, |values| format!("\ttc:B:i,{values}")),
                        if with_mc { mc } else { "" },
                    ),
                };
                let place = (contig, pos);
                sam_record(&mut sam, name, mapped_flag, place, "10M", place, umi, &tc);
                let unmapped_tags = format!("{mc}{tc}");
                sam_record(&mut sam, name, unmapped_flag, place, "*", place, umi, &unmapped_tags);
            }
        }
    }
    sam
}

/// The reference index of `contig` in [`HEADER`].
fn contig_tid(contig: &str) -> u32 {
    match contig {
        "chr1" => 0,
        "chr2" => 1,
        _ => panic!("no contig {contig}"),
    }
}

/// The names of the half-mapped templates of `templates`, and of the unstamped ones.
fn half_mapped_names(templates: &[Template]) -> (BTreeSet<String>, BTreeSet<String>) {
    let (mut all, mut unstamped) = (BTreeSet::new(), BTreeSet::new());
    for template in templates {
        if let Template::Half(name, _, _, _, _, stamp) = template {
            all.insert((*name).to_string());
            if matches!(stamp, Stamp::Unstamped { .. }) {
                unstamped.insert((*name).to_string());
            }
        }
    }
    (all, unstamped)
}

/// The `tc` values of the records of each unstamped half-mapped template of `templates` in `path`.
fn unstamped_tcs(
    path: &Path,
    templates: &[Template],
) -> BTreeMap<String, BTreeSet<Option<[i32; 6]>>> {
    let (_, unstamped) = half_mapped_names(templates);
    let mut tcs: BTreeMap<String, BTreeSet<Option<[i32; 6]>>> = BTreeMap::new();
    for record in read_bam_output(path).1 {
        let name = record.name().expect("a name").to_string();
        if unstamped.contains(&name) {
            tcs.entry(name).or_default().insert(tc_of(&record));
        }
    }
    tcs
}

/// The `tc` values expected on the primary records (the only ones these templates have) of each
/// unstamped half-mapped template of `templates`, as [`unstamped_tcs`] reads them, once a join
/// (`group`'s or `dedup`'s) has counted it late: none, whichever of its reads comes first, also on
/// one whose input carried a `tc` fgumi does not read, which the join removes so that the template
/// is written as unstamped input is, and a second run takes it as unstamped too.
fn late_tcs(templates: &[Template]) -> BTreeMap<String, BTreeSet<Option<[i32; 6]>>> {
    let (_, unstamped) = half_mapped_names(templates);
    unstamped.into_iter().map(|name| (name, BTreeSet::from([None]))).collect()
}

/// The molecules of `path` that hold a template of `names`.
fn molecules_of(path: &Path, names: &BTreeSet<String>) -> BTreeSet<BTreeSet<String>> {
    molecules(path).into_iter().filter(|molecule| !molecule.is_disjoint(names)).collect()
}

/// An unstamped half-mapped template (`u`, R2 or R1 mapped) is written and counted the same whether
/// its mapped or its unmapped read comes first, beside stamped templates or not, with one or four
/// threads and in memory or spilled: the outputs are the same records, in template-coordinate
/// order, and the metrics count it late. Its molecules are those of `--no-half-mapped-join`. With
/// its unmapped read first it is keyed at its mapped end, given `MC` from that tag and without it
/// from its mate, which follows it; a `tc` it carries that fgumi does not read (`stale`) is
/// removed. `joined` names the stamped templates joined to `full`; every other stamped template
/// is a molecule of its own.
#[rstest]
#[case::alone(&[Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED)], &[])]
#[case::r1_mapped_alone(
    &[Template::Half("u", "chr1", 301, Mapped::R1, OTHER_UMI, UNSTAMPED)],
    &[],
)]
#[case::after_a_full_pair(&[
    Template::Full("full", 101, 201, UMI),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::after_unjoined_stamped_templates(&[
    Template::Half("h1", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("h2", "chr1", 250, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::after_a_full_pair_and_an_unjoined_stamped_template(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("h", "chr1", 250, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::beside_a_joined_copy(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("copy", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
    Template::Half("v", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &["copy"])]
#[case::stale(&[
    Template::Half("a", "chr1", 101, Mapped::R1, UMI, UNSTAMPED),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, STALE),
], &[])]
#[case::stale_after_a_joined_copy(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("copy", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, STALE),
], &["copy"])]
#[case::without_mc_after_an_unjoined_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, WITHOUT_MC),
], &[])]
#[case::r1_mapped_without_mc_after_an_unjoined_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R1, OTHER_UMI, WITHOUT_MC),
], &[])]
#[case::stale_without_mc_after_an_unjoined_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, Stamp::Unstamped {
        tc: Some(STALE_TC),
        mc: false,
    }),
], &[])]
fn an_unstamped_template_is_placed_and_counted_whichever_read_comes_first(
    #[case] templates: &[Template],
    #[case] joined: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let mapped_first = sorted(&dir, &templates_sam(templates));
    let unmapped_first_input = dir.path().join("unmapped_first.bam");
    unmapped_first(&mapped_first, &unmapped_first_input);
    assert!(unmapped_read_first(&unmapped_first_input, "u"));
    let (half_mapped, unstamped) = half_mapped_names(templates);
    let stamped: BTreeSet<String> = half_mapped.difference(&unstamped).cloned().collect();

    let opt_out = dir.path().join("opt_out.bam");
    group(&mapped_first, &opt_out, &["--no-half-mapped-join"]);
    let mut runs = Vec::new();
    for (input, label) in
        [(&mapped_first, "mapped_first"), (&unmapped_first_input, "unmapped_first")]
    {
        for (threads, memory) in [("1", "1GiB"), ("4", "1B")] {
            let output = dir.path().join(format!("{label}.{threads}.bam"));
            let args = ["--threads", threads, "--max-memory", memory];
            let metrics = group(input, &output, &args).unwrap();
            assert_bam_sorted(&output, "template-coordinate", Some("mi"));
            assert_eq!(metrics.half_mapped_seen, half_mapped.len() as u64, "{label}: {metrics:?}");
            assert_eq!(metrics.half_mapped_late, unstamped.len() as u64, "{label}: {metrics:?}");
            assert_eq!(
                metrics.half_mapped_joined_lower + metrics.half_mapped_joined_upper,
                joined.len() as u64,
                "{label}: {metrics:?}"
            );
            assert_eq!(
                molecules_of(&output, &unstamped),
                molecules_of(&opt_out, &unstamped),
                "{label}: the unstamped templates' molecules are those of the opt-out"
            );
            let expected_stamped: BTreeSet<BTreeSet<String>> = stamped
                .iter()
                .map(|name| {
                    if joined.contains(&name.as_str()) {
                        BTreeSet::from([name.clone(), "full".to_string()])
                    } else {
                        BTreeSet::from([name.clone()])
                    }
                })
                .collect();
            assert_eq!(molecules_of(&output, &stamped), expected_stamped, "{label}");
            assert_eq!(unstamped_tcs(&output, templates), late_tcs(templates), "{label}");
            runs.push((label, output, metrics));
        }
    }
    let (_, expected_output, expected_metrics) = &runs[0];
    for (label, output, metrics) in &runs[1..] {
        assert_eq!(metrics, expected_metrics, "{label}");
        assert_eq!(
            decompressed_records_without_pg(output),
            decompressed_records_without_pg(expected_output),
            "{label}"
        );
    }
}

/// An R1-mapped (`v`) and an R2-mapped (`u`) unstamped template with one mapped end and
/// complementary UMIs are one duplex molecule under `--strategy paired`, with the join and with
/// `--no-half-mapped-join`, both when their mapped reads come first (as `fgumi sort` writes them)
/// and when only `u`'s unmapped read comes first (as `group` writes them, R1 first): each is keyed
/// at its mapped end whichever of its reads comes first. `u` was keyed as a pair by its unmapped
/// read, so the two were split into two position groups and two molecules.
#[rstest]
fn unstamped_templates_at_one_end_are_one_molecule_whatever_their_read_order() {
    let dir = TempDir::new().unwrap();
    let templates = [
        Template::Half("h", "chr1", 101, Mapped::R1, "CCCC-GGGG", FIRST),
        Template::Half("u", "chr1", 301, Mapped::R2, "CCCC-AAAA", UNSTAMPED),
        Template::Half("v", "chr1", 301, Mapped::R1Reverse, "AAAA-CCCC", UNSTAMPED),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    let r1_first = dir.path().join("r1_first.bam");
    group(&input, &r1_first, &["--no-half-mapped-join"]);
    assert!(unmapped_read_first(&r1_first, "u"));
    assert!(!unmapped_read_first(&r1_first, "v"));
    let unstamped = BTreeSet::from(["u".to_string(), "v".to_string()]);
    let one = BTreeSet::from([unstamped.clone()]);
    for (input, label) in [(&input, "sorted"), (&r1_first, "r1_first")] {
        let joined = dir.path().join(format!("{label}.joined.bam"));
        let opt_out = dir.path().join(format!("{label}.opt_out.bam"));
        group(input, &joined, &[]);
        group(input, &opt_out, &["--no-half-mapped-join"]);
        assert_bam_sorted(&joined, "template-coordinate", Some("mi"));
        assert_eq!(molecules_of(&joined, &unstamped), one, "{label}");
        assert_eq!(molecules_of(&opt_out, &unstamped), one, "{label}");
        for output in [&joined, &opt_out] {
            assert_two_strands_of_one_molecule(output, "u", "v");
        }
    }
}

/// Two unstamped templates without `MC` (`u`, `w`) with one UMI, at two mapped ends, each with its
/// unmapped read first (the sort places that read at its reverse mate's leftmost position, ahead of
/// the mate's 5' end), are two molecules, with the join and with `--no-half-mapped-join`, and a
/// stamped template held between their ends (`h`, which joins nothing) is written between them:
/// the output is in template-coordinate order. Both were keyed at position 0 by their unmapped
/// reads, so they were one position group and one molecule, and `h` was written after them.
#[rstest]
fn unstamped_templates_without_mc_at_two_ends_are_two_molecules(
    #[values(false, true)] opt_out: bool,
) {
    let dir = TempDir::new().unwrap();
    let templates = [
        Template::Half("u", "chr1", 101, Mapped::R2, OTHER_UMI, WITHOUT_MC),
        Template::Half("h", "chr1", 200, Mapped::R1, UMI, FIRST),
        Template::Half("w", "chr1", 301, Mapped::R2, OTHER_UMI, WITHOUT_MC),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    assert!(unmapped_read_first(&input, "u"));
    assert!(unmapped_read_first(&input, "w"));
    let output = dir.path().join("output.bam");
    let args: &[&str] = if opt_out { &["--no-half-mapped-join"] } else { &[] };
    group(&input, &output, args);
    assert_bam_sorted(&output, "template-coordinate", Some("mi"));
    let names = |names: &[&str]| names.iter().map(ToString::to_string).collect::<BTreeSet<_>>();
    let expected = BTreeSet::from([names(&["u"]), names(&["h"]), names(&["w"])]);
    assert_eq!(molecules(&output), expected);
}

/// `group` on its own output re-groups a molecule it carried to its far contig, beside an
/// unstamped half-mapped template on that contig whose R2 is mapped (so `group` wrote its unmapped
/// R1 first), into the same molecules, in template-coordinate order, counting the unstamped
/// template late both times. Keyed as a pair, that template was taken for a full pair after the
/// carried molecule, and the run failed, naming the molecule as out of place.
#[rstest]
fn group_regroups_its_output_with_a_carried_molecule_and_an_unstamped_template(
    #[values(Mapped::R1, Mapped::R2)] copy: Mapped,
) {
    let dir = TempDir::new().unwrap();
    let copy = match copy {
        Mapped::R1 => Template::Half("copy", "chr1", 501, Mapped::R1, UMI, FIRST),
        Mapped::R2 => Template::Half("copy", "chr2", 701, Mapped::R2, UMI, FIRST),
        Mapped::R1Reverse => unreachable!("not a value of this test"),
    };
    let templates = [
        Template::Cross("cross", 501, 701, UMI),
        copy,
        Template::Half("u", "chr2", 901, Mapped::R2, OTHER_UMI, UNSTAMPED),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    let once = dir.path().join("once.bam");
    let once_metrics = group(&input, &once, &[]).unwrap();
    assert!(unmapped_read_first(&once, "u"));
    let expected = BTreeSet::from([
        BTreeSet::from(["copy".to_string(), "cross".to_string()]),
        BTreeSet::from(["u".to_string()]),
    ]);
    assert_eq!(molecules(&once), expected);
    assert_eq!(once_metrics.half_mapped_joined_cross, 1, "{once_metrics:?}");
    assert_eq!(once_metrics.half_mapped_late, 1, "{once_metrics:?}");

    let twice = dir.path().join("twice.bam");
    let twice_metrics = group(&once, &twice, &[]).unwrap();
    assert_bam_sorted(&twice, "template-coordinate", Some("mi"));
    assert_eq!(molecules(&twice), expected);
    assert_eq!(twice_metrics.half_mapped_seen, 1, "only the unstamped template: {twice_metrics:?}");
    assert_eq!(twice_metrics.half_mapped_late, 1, "{twice_metrics:?}");
}

/// `group` on its own output, given an unstamped half-mapped template whose primaries carried a
/// `tc` fgumi does not read (`u`, [`STALE`]) beside a copy it joins, gives the same molecules and
/// counts `u` late again: the first run wrote `u` without a `tc` on its primaries, as unstamped
/// input is, so the second takes it as unstamped again. Written with the one-primary form instead,
/// `u` would read as resolved by an earlier join and be passed through uncounted.
#[test]
fn group_counts_a_template_with_a_stale_tc_late_again_on_its_output() {
    let dir = TempDir::new().unwrap();
    let templates = [
        Template::Full("full", 101, 601, UMI),
        Template::Half("copy", "chr1", 101, Mapped::R1, UMI, FIRST),
        Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, STALE),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    let expected = BTreeSet::from([
        BTreeSet::from(["copy".to_string(), "full".to_string()]),
        BTreeSet::from(["u".to_string()]),
    ]);
    let once = dir.path().join("once.bam");
    let once_metrics = group(&input, &once, &[]).unwrap();
    let twice = dir.path().join("twice.bam");
    let twice_metrics = group(&once, &twice, &[]).unwrap();
    for (label, output, metrics) in
        [("once", &once, once_metrics), ("twice", &twice, twice_metrics)]
    {
        assert_bam_sorted(output, "template-coordinate", Some("mi"));
        assert_eq!(molecules(output), expected, "{label}");
        assert_eq!(metrics.half_mapped_late, 1, "{label}: {metrics:?}");
        assert_eq!(unstamped_tcs(output, &templates), late_tcs(&templates), "{label}");
    }
}

/// The name and segment (whether R1) of each primary record of `path`, sorted.
fn primaries(path: &Path) -> Vec<(String, bool)> {
    let mut primaries: Vec<(String, bool)> = read_bam_output(path)
        .1
        .iter()
        .filter(|r| !r.flags().is_secondary() && !r.flags().is_supplementary())
        .map(|r| (r.name().expect("a name").to_string(), r.flags().is_first_segment()))
        .collect();
    primaries.sort();
    primaries
}

/// Runs `dedup` on `input` into `output` with `args`, returning the templates it marked as
/// duplicates (all of a template's records must agree). Every primary of `input` must be written,
/// once.
fn dedup(input: &Path, output: &Path, args: &[&str]) -> BTreeSet<String> {
    dedup_logged(input, output, args).0
}

/// [`dedup`], also returning the count of half-mapped templates it logged as late.
fn dedup_logged(input: &Path, output: &Path, args: &[&str]) -> (BTreeSet<String>, u64) {
    let logs =
        run_and_capture_logs("dedup", input, output, &[&["--strategy", "paired"], args].concat());
    assert_eq!(primaries(output), primaries(input), "every primary is written, once");
    // A run with `--no-half-mapped-join` logs no count: nothing is late.
    let late = late_logged(&logs).unwrap_or(0);
    let mut marks: BTreeMap<String, BTreeSet<bool>> = BTreeMap::new();
    for record in read_bam_output(output).1 {
        let name = record.name().expect("a name").to_string();
        marks.entry(name).or_default().insert(record.flags().is_duplicate());
    }
    let marked = marks
        .into_iter()
        .filter_map(|(name, marks)| {
            assert_eq!(marks.len(), 1, "{name}: its records disagree on the duplicate flag");
            marks.contains(&true).then_some(name)
        })
        .collect();
    (marked, late)
}

/// `dedup` marks a half-mapped copy whose unmapped read comes first, whichever read is mapped,
/// with or without another stamped template after it, exactly as it marks the copy with its
/// mapped read first.
#[rstest]
#[case::r1_mapped(Mapped::R1, false)]
#[case::r2_mapped(Mapped::R2, false)]
#[case::r1_mapped_before_another(Mapped::R1, true)]
#[case::r2_mapped_before_another(Mapped::R2, true)]
fn dedup_marks_a_copy_whose_unmapped_read_comes_first(#[case] mapped: Mapped, #[case] other: bool) {
    let dir = TempDir::new().unwrap();
    let mapped_first = sorted(&dir, &sam(mapped, other));
    let input = dir.path().join("unmapped_first.bam");
    unmapped_first(&mapped_first, &input);
    assert!(unmapped_read_first(&input, "copy"));

    let copy = BTreeSet::from(["copy".to_string()]);
    assert_eq!(dedup(&mapped_first, &dir.path().join("expected.bam"), &[]), copy);
    assert_eq!(dedup(&input, &dir.path().join("out.bam"), &[]), copy);
}

/// `dedup` on the output of `group --no-half-mapped-join` marks what `dedup` on the original
/// input marks.
#[rstest]
fn dedup_of_opt_out_group_output_marks_as_dedup_of_its_input(
    #[values(Mapped::R1, Mapped::R2)] mapped: Mapped,
    #[values(false, true)] other: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted(&dir, &sam(mapped, other));
    let opt_out = dir.path().join("opt_out.bam");
    group(&input, &opt_out, &["--no-half-mapped-join"]);
    assert_eq!(unmapped_read_first(&opt_out, "copy"), matches!(mapped, Mapped::R2));

    let expected = dedup(&input, &dir.path().join("expected.bam"), &[]);
    assert_eq!(expected, BTreeSet::from(["copy".to_string()]));
    assert_eq!(dedup(&opt_out, &dir.path().join("deduped.bam"), &[]), expected);
}

/// `dedup`'s join places and counts an unstamped half-mapped template (`u`) as `group`'s does
/// ([`an_unstamped_template_is_placed_and_counted_whichever_read_comes_first`]): whether its
/// mapped or its unmapped read comes first, with one or four threads and in memory or spilled,
/// the outputs are the same records in template-coordinate order, it is logged late, the
/// unstamped templates are marked as with `--no-half-mapped-join`, and a `tc` it carries that
/// fgumi does not read is removed from its primaries. With its unmapped read first
/// it is keyed at its mapped end, given `MC` from that tag and without it from its mate, which
/// follows it. `marked` names the stamped templates marked as copies of `full`.
#[rstest]
#[case::alone(&[Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED)], &[])]
#[case::r1_mapped_alone(
    &[Template::Half("u", "chr1", 301, Mapped::R1, OTHER_UMI, UNSTAMPED)],
    &[],
)]
#[case::after_a_full_pair(&[
    Template::Full("full", 101, 201, UMI),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::after_unmatched_stamped_templates(&[
    Template::Half("h1", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("h2", "chr1", 250, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::after_a_full_pair_and_an_unmatched_stamped_template(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("h", "chr1", 250, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &[])]
#[case::beside_a_marked_copy(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("copy", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
    Template::Half("v", "chr1", 301, Mapped::R2, OTHER_UMI, UNSTAMPED),
], &["copy"])]
#[case::stale(&[
    Template::Half("a", "chr1", 101, Mapped::R1, UMI, UNSTAMPED),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, STALE),
], &[])]
#[case::stale_beside_a_marked_copy(&[
    Template::Full("full", 101, 601, UMI),
    Template::Half("copy", "chr1", 101, Mapped::R1, UMI, FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, STALE),
], &["copy"])]
#[case::without_mc_after_an_unmatched_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, WITHOUT_MC),
], &[])]
#[case::r1_mapped_without_mc_after_an_unmatched_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R1, OTHER_UMI, WITHOUT_MC),
], &[])]
#[case::stale_without_mc_after_an_unmatched_stamped_template(&[
    Template::Half("h", "chr1", 100, Mapped::R1, "CCCC-GGGG", FIRST),
    Template::Half("u", "chr1", 301, Mapped::R2, OTHER_UMI, Stamp::Unstamped {
        tc: Some(STALE_TC),
        mc: false,
    }),
], &[])]
fn dedup_places_and_counts_an_unstamped_template_whichever_read_comes_first(
    #[case] templates: &[Template],
    #[case] marked_copies: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let mapped_first = sorted(&dir, &templates_sam(templates));
    let unmapped_first_input = dir.path().join("unmapped_first.bam");
    unmapped_first(&mapped_first, &unmapped_first_input);
    assert!(unmapped_read_first(&unmapped_first_input, "u"));
    let (half_mapped, unstamped) = half_mapped_names(templates);
    let stamped: BTreeSet<String> = half_mapped.difference(&unstamped).cloned().collect();
    let expected_copies: BTreeSet<String> =
        marked_copies.iter().map(|name| (*name).to_string()).collect();

    let opt_out = dir.path().join("opt_out.bam");
    let (opt_out_marked, _) = dedup_logged(&mapped_first, &opt_out, &["--no-half-mapped-join"]);
    let mut runs = Vec::new();
    for (input, label) in
        [(&mapped_first, "mapped_first"), (&unmapped_first_input, "unmapped_first")]
    {
        for (threads, memory) in [("1", "1GiB"), ("4", "1B")] {
            let output = dir.path().join(format!("{label}.{threads}.bam"));
            let args = ["--threads", threads, "--max-memory", memory];
            let (marked, late) = dedup_logged(input, &output, &args);
            assert_bam_sorted(&output, "template-coordinate", None);
            assert_eq!(late, unstamped.len() as u64, "{label}");
            assert_eq!(
                marked.intersection(&unstamped).collect::<Vec<_>>(),
                opt_out_marked.intersection(&unstamped).collect::<Vec<_>>(),
                "{label}: the unstamped templates are marked as with the opt-out"
            );
            assert_eq!(
                marked.intersection(&stamped).cloned().collect::<BTreeSet<_>>(),
                expected_copies,
                "{label}"
            );
            assert_eq!(unstamped_tcs(&output, templates), late_tcs(templates), "{label}");
            runs.push((label, output, marked));
        }
    }
    let (_, expected_output, expected_marked) = &runs[0];
    for (label, output, marked) in &runs[1..] {
        assert_eq!(marked, expected_marked, "{label}");
        assert_eq!(
            decompressed_records_without_pg(output),
            decompressed_records_without_pg(expected_output),
            "{label}"
        );
    }
}

/// `dedup` on `group`'s output, with a molecule carried to its far contig beside an unstamped
/// half-mapped template there whose unmapped R1 `group` wrote first, keeps the order, logs the
/// unstamped template late and leaves it unmarked. Keyed as a pair, that
/// template was taken for a full pair after the carried molecule, and the run failed, naming the
/// molecule as out of place.
#[rstest]
fn dedup_of_group_output_with_a_carried_molecule_and_an_unstamped_template(
    #[values(Mapped::R1, Mapped::R2)] copy: Mapped,
) {
    let dir = TempDir::new().unwrap();
    let copy = match copy {
        Mapped::R1 => Template::Half("copy", "chr1", 501, Mapped::R1, UMI, FIRST),
        Mapped::R2 => Template::Half("copy", "chr2", 701, Mapped::R2, UMI, FIRST),
        Mapped::R1Reverse => unreachable!("not a value of this test"),
    };
    let templates = [
        Template::Cross("cross", 501, 701, UMI),
        copy,
        Template::Half("u", "chr2", 901, Mapped::R2, OTHER_UMI, UNSTAMPED),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    let grouped = dir.path().join("grouped.bam");
    group(&input, &grouped, &[]);
    assert!(unmapped_read_first(&grouped, "u"));
    let cross: Vec<_> = read_bam_output(&grouped)
        .1
        .iter()
        .filter(|r| r.name().is_some_and(|name| *name == "cross"))
        .map(tc_of)
        .collect();
    assert!(
        cross.len() == 2 && cross.iter().all(|tc| tc.is_some_and(|tc| tc[5] & 8 != 0)),
        "group carries `cross` to its far contig: {cross:?}"
    );
    let deduped = dir.path().join("deduped.bam");
    let (marked, late) = dedup_logged(&grouped, &deduped, &[]);
    assert_bam_sorted(&deduped, "template-coordinate", None);
    assert!(!marked.contains("u"), "{marked:?}");
    assert_eq!(late, 1);
}

/// `dedup` keeps two unstamped templates without `MC` (`u`, `w`) with one UMI at two mapped ends
/// apart, each with its unmapped read first, with the join and with `--no-half-mapped-join`:
/// neither is marked a duplicate of the other, and a stamped template held between their ends
/// (`h`) is written between them, in template-coordinate order. Both were keyed at position 0 by
/// their unmapped reads, so they were one position group and one was marked.
#[rstest]
fn dedup_keeps_unstamped_templates_without_mc_at_two_ends_apart(
    #[values(false, true)] opt_out: bool,
) {
    let dir = TempDir::new().unwrap();
    let templates = [
        Template::Half("u", "chr1", 101, Mapped::R2, OTHER_UMI, WITHOUT_MC),
        Template::Half("h", "chr1", 200, Mapped::R1, UMI, FIRST),
        Template::Half("w", "chr1", 301, Mapped::R2, OTHER_UMI, WITHOUT_MC),
    ];
    let input = sorted(&dir, &templates_sam(&templates));
    assert!(unmapped_read_first(&input, "u"));
    assert!(unmapped_read_first(&input, "w"));
    let output = dir.path().join("deduped.bam");
    let args: &[&str] = if opt_out { &["--no-half-mapped-join"] } else { &[] };
    let marked = dedup(&input, &output, args);
    assert_bam_sorted(&output, "template-coordinate", None);
    assert!(marked.is_empty(), "{marked:?}");
}

//! End-to-end tests for the dedup command.
//!
//! These tests invoke `MarkDuplicates::execute()` in-process and validate:
//! 1. Basic duplicate marking
//! 2. Metrics output
//! 3. Remove duplicates mode

use clap::Parser;
use rstest::rstest;

use fgoxide::io::DelimFile;
use fgumi_lib::commands::command::Command;
use fgumi_lib::commands::dedup::MarkDuplicates;
use fgumi_lib::metrics::DeduplicationMetrics;
use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{RawRecord, SamBuilder, flags};
use noodles::bam;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::{create_minimal_header, planted_umi_families, to_record_buf};
use crate::helpers::cli::{
    assert_failed_run_reports_nothing, logged_count, run_and_capture_logs, utf8_path,
};
use crate::helpers::merge_fixtures::read_raw;
use crate::helpers::umi_routing::pool_routing;

/// Create a template-coordinate sorted BAM with UMI-tagged reads.
///
/// Template-coordinate sort groups reads by position, then by name within each position.
/// The header must have SO:unsorted GO:query SS:template-coordinate tags.
fn create_sorted_bam(path: &Path, records: Vec<RawRecord>) {
    // Delegate to the header-aware variant with the default minimal header so the
    // two helpers share a single implementation and can never drift apart.
    let header = create_minimal_header("chr1", 10000);
    create_sorted_bam_with_header(path, &header, records);
}

/// Create a group of paired-end reads at the same position with the same UMI
/// (simulating PCR duplicates).
fn create_duplicate_group(base_name: &str, umi: &str, count: usize, start: i32) -> Vec<RawRecord> {
    create_duplicate_group_inner(base_name, umi, count, start, DuplicateGroupOptions::default())
}

/// A single paired-end template (R1 + R2) at `start` with UMI `umi`, every base
/// at quality `base_qual`. `dedup` scores a template by the sum of its primary
/// reads' base qualities, so building several same-coordinate/same-UMI templates
/// with *distinct* `base_qual`s makes which one wins the representative slot (and
/// which are marked duplicate) deterministic — the unique maximum wins, with no
/// score tie whose resolution would depend on stream order.
fn create_template_qual(name: &str, umi: &str, start: i32, base_qual: u8) -> Vec<RawRecord> {
    create_duplicate_group_inner(
        name,
        umi,
        1,
        start,
        DuplicateGroupOptions { base_qual, ..Default::default() },
    )
}

/// Like [`create_duplicate_group`] but with an explicit `mapq`, so a fixture can
/// carry sub-threshold reads that `--min-map-q` filters (exercising the filter
/// funnel on the chain path).
fn create_duplicate_group_mapq(
    base_name: &str,
    umi: &str,
    count: usize,
    start: i32,
    mapq: u8,
) -> Vec<RawRecord> {
    create_duplicate_group_inner(
        base_name,
        umi,
        count,
        start,
        DuplicateGroupOptions { mapq, ..Default::default() },
    )
}

/// Like [`create_duplicate_group`] but inserts `filler_tags` throwaway integer
/// tags (`Z0`, `Z1`, ...) before the `RX` tag on every record, shifting the RX
/// value's aux-data byte offset. `create_duplicate_group` always adds `RX`
/// first, so its records all carry RX at aux offset 0 — too uniform to
/// exercise the UMI-position cache (`ChainBuilder::bam_group_key_config`,
/// issue #334), which caches whatever offset `RX` happens to land at during
/// decode.
fn create_duplicate_group_rx_offset(
    base_name: &str,
    umi: &str,
    count: usize,
    start: i32,
    filler_tags: u8,
) -> Vec<RawRecord> {
    create_duplicate_group_inner(
        base_name,
        umi,
        count,
        start,
        DuplicateGroupOptions { filler_tags, ..Default::default() },
    )
}

/// Per-record knobs for [`create_duplicate_group_inner`], beyond the always-required
/// name/UMI/count/start. Grouped into a struct (rather than four trailing positional
/// `bool`/`u8` params) so call sites name only the field they vary and read as a
/// spec, not a run of unlabeled literals like `(None, 60, 30, 0)`.
#[derive(Debug, Clone, Copy)]
struct DuplicateGroupOptions<'a> {
    /// `RG:Z:<rg_id>` tag value; omitted from every record when `None`.
    rg_id: Option<&'a str>,
    /// Mapping quality for both mates.
    mapq: u8,
    /// Base quality for every base of both mates.
    base_qual: u8,
    /// Number of throwaway integer filler tags (`Z0`, `Z1`, ...) inserted
    /// before `RX`, shifting its aux-data byte offset.
    filler_tags: u8,
    /// Omit the `RX` tag from every record (the `umi` argument is then ignored).
    omit_umi: bool,
}

impl Default for DuplicateGroupOptions<'_> {
    /// Matches [`create_duplicate_group`]'s plain case: no `RG`, MAPQ 60, base
    /// quality 30, `RX` at aux offset 0 (no filler tags).
    fn default() -> Self {
        Self { rg_id: None, mapq: 60, base_qual: 30, filler_tags: 0, omit_umi: false }
    }
}

/// Shared implementation for [`create_duplicate_group`], [`create_duplicate_group_rx_offset`],
/// and [`create_duplicate_group_with_rg`]: builds `count` paired-end duplicate
/// templates, tagging each record with `RG:Z:{rg_id}` only when `opts.rg_id` is
/// `Some` and inserting `opts.filler_tags` throwaway integer tags (`Z0`, `Z1`, ...)
/// before `RX` to shift its aux-data offset. Keeping one implementation means
/// the exact record shape the per-library and ladder tests derive their
/// template counts from can never diverge between the RG, non-RG, and
/// offset-varied variants.
fn create_duplicate_group_inner(
    base_name: &str,
    umi: &str,
    count: usize,
    start: i32,
    opts: DuplicateGroupOptions<'_>,
) -> Vec<RawRecord> {
    let DuplicateGroupOptions { rg_id, mapq, base_qual, filler_tags, omit_umi } = opts;
    let mut records = Vec::new();
    for i in 0..count {
        let name = format!("{base_name}_{i}");

        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGTACGT")
                .qualities(&[base_qual; 8])
                // R1 is forward and its mate (R2) is reverse, so MATE_REVERSE must
                // be set for the pair to be self-consistent (R1.MATE_REVERSE must
                // match R2.REVERSE). Omitting it makes template-coordinate sort
                // assign the two reads different strand lanes and separate them.
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .ref_id(0)
                .pos(start - 1)
                .mapq(mapq)
                .cigar_ops(&[8 << 4]) // 8M
                .mate_ref_id(0)
                .mate_pos(start + 99)
                .template_length(108);
            for f in 0..filler_tags {
                b.add_int_tag([b'Z', b'0' + f], i32::from(f));
            }
            if !omit_umi {
                b.add_string_tag(SamTag::RX, umi.as_bytes());
            }
            b.add_string_tag(SamTag::MC, b"8M");
            if let Some(rg_id) = rg_id {
                b.add_string_tag(SamTag::RG, rg_id.as_bytes());
            }
            b.build()
        };

        let r2 = {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGTACGT")
                .qualities(&[base_qual; 8])
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
                .ref_id(0)
                .pos(start + 99)
                .mapq(mapq)
                .cigar_ops(&[8 << 4]) // 8M
                .mate_ref_id(0)
                .mate_pos(start - 1)
                .template_length(-108);
            for f in 0..filler_tags {
                b.add_int_tag([b'Z', b'0' + f], i32::from(f));
            }
            if !omit_umi {
                b.add_string_tag(SamTag::RX, umi.as_bytes());
            }
            b.add_string_tag(SamTag::MC, b"8M");
            if let Some(rg_id) = rg_id {
                b.add_string_tag(SamTag::RG, rg_id.as_bytes());
            }
            b.build()
        };

        records.push(r1);
        records.push(r2);
    }
    records
}

/// Test basic dedup command (mark duplicates).
#[test]
fn test_dedup_command_basic() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Create 3 duplicate pairs at position 100 with same UMI, and 2 at position 500
    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_duplicate_group("dup2", "TGCATGCA", 2, 500));
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");
    assert!(output_bam.exists(), "Output BAM not created");

    // dedup consumes and re-emits template-coordinate order; gate that its output
    // still verifies as template-coordinate sorted (SS:template-coordinate).
    assert_bam_sorted(&output_bam, "template-coordinate", Some("mi"));

    // All reads should be present (duplicates are marked, not removed)
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let count = reader.records().count();
    assert_eq!(count, 10, "All reads should be in output (marked, not removed)");
}

/// End-to-end guard for fgumi#739. With a mapping-quality threshold no read can
/// meet, every template is dropped -- and the metrics file must say so, rather
/// than reporting a row of zeros with no indication anything was discarded.
///
/// This is the regression test for the reported bug: before the fix, the counts
/// were collected and merged correctly, then dropped at the serialization
/// boundary because the output struct had no field to hold them.
///
/// The same input is run twice -- once unfiltered, once with the threshold -- and
/// the templates that reach the output in the first run must equal the templates
/// reported as filtered in the second. Asserting the two against each other,
/// rather than against a hard-coded count, keeps the test about the accounting
/// invariant instead of about how this fixture happens to group into templates.
#[test]
fn test_dedup_metrics_report_filtered_templates() {
    fn run_dedup(temp_dir: &TempDir, label: &str, min_map_q: &str) -> DeduplicationMetrics {
        let input_bam = temp_dir.path().join(format!("{label}.in.bam"));
        let output_bam = temp_dir.path().join(format!("{label}.out.bam"));
        let metrics_path = temp_dir.path().join(format!("{label}.metrics.txt"));

        create_sorted_bam(&input_bam, create_duplicate_group("dup1", "ACGTACGT", 3, 100));

        let cmd = MarkDuplicates::try_parse_from([
            "dedup",
            "--input",
            input_bam.to_str().unwrap(),
            "--output",
            output_bam.to_str().unwrap(),
            "--strategy",
            "identity",
            "--min-map-q",
            min_map_q,
            "--metrics",
            metrics_path.to_str().unwrap(),
            "--compression-level",
            "1",
        ])
        .expect("failed to parse dedup args");
        cmd.execute("fgumi dedup").expect("Dedup command failed");

        let rows: Vec<DeduplicationMetrics> =
            DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
        rows.into_iter().next().expect("one metrics row")
    }

    let temp_dir = TempDir::new().unwrap();

    // Baseline: nothing is filtered, so every template reaches the output.
    let kept = run_dedup(&temp_dir, "kept", "0");
    assert_eq!(kept.filtered_templates, 0, "baseline should filter nothing");
    assert!(kept.total_templates > 0, "baseline should emit templates");

    // Same input, mapping-quality threshold no read can meet.
    let dropped = run_dedup(&temp_dir, "dropped", "61");

    assert_eq!(
        dropped.filtered_templates, kept.total_templates,
        "every template the baseline emitted should be reported as filtered"
    );
    assert_eq!(
        dropped.filtered_low_mapping_quality, kept.total_templates,
        "and all of them attributed to low mapping quality"
    );
    assert_eq!(dropped.total_templates, 0, "nothing should reach the output");
    assert_eq!(dropped.filtered_ns_in_umi, 0, "no other reason should be credited");
    assert_eq!(dropped.filtered_missing_umi, 0);
    assert_eq!(dropped.filtered_unmapped, 0);
}

/// Test dedup command with metrics output.
#[test]
fn test_dedup_command_with_metrics() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with metrics failed");
    assert!(metrics_path.exists(), "Metrics file not created");
}

/// End-to-end guard for the #804 pair/orphan breakdown. The fixture is entirely
/// mapped paired-end duplicates. A read pair is one template but two reads, so
/// the 3 read pairs are 3 templates (2 marked duplicate) and 6 reads; classified
/// by flags they are 6 pair halves -> `mapped_pairs = 3`, `duplicate_pairs = 2`,
/// with nothing in the orphan or unmapped categories. Also asserts the
/// reconciliation invariants in both template units (against `total_templates`)
/// and read units (against `total_reads`).
#[test]
fn test_dedup_metrics_pair_orphan_breakdown_all_mapped_pairs() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    // 3 mapped paired-end duplicates: 1 kept + 2 marked duplicate.
    create_sorted_bam(&input_bam, create_duplicate_group("dup1", "ACGTACGT", 3, 100));

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");

    let rows: Vec<DeduplicationMetrics> =
        DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
    // One per-library row plus the aggregate "All Reads" row, so a regression in
    // `DedupCounts::merge` (which builds the aggregate) cannot hide behind the first row.
    assert_eq!(rows.len(), 2, "one library row plus the All Reads aggregate");

    // The pair/orphan breakdown and both read-unit reconciliation invariants must hold on
    // every row, including the aggregate. This fixture has a single library, so the aggregate
    // repeats the per-library counts — but asserting it exercises the merge path all the same.
    let assert_breakdown = |row: &DeduplicationMetrics, label: &str| {
        // 3 read pairs -> 3 templates (a read pair is one template), 2 of them
        // marked duplicate; every template here is a fully-mapped pair (2 reads).
        assert_eq!(row.total_templates, 3, "{label}: 3 read pairs -> 3 templates");
        assert_eq!(
            row.duplicate_templates, 2,
            "{label}: 2 duplicate pairs -> 2 duplicate templates"
        );
        assert_eq!(row.total_reads, 6, "{label}: 3 pairs -> 6 reads");
        assert_eq!(row.duplicate_reads, 4, "{label}: 2 duplicate pairs -> 4 duplicate reads");
        assert_eq!(row.mapped_pairs, 3, "{label}: 3 mapped pairs");
        assert_eq!(row.duplicate_pairs, 2, "{label}: 2 duplicate pairs");
        assert_eq!(row.mapped_orphans, 0, "{label}: mapped orphans");
        assert_eq!(row.duplicate_orphans, 0, "{label}: duplicate orphans");
        assert_eq!(row.unmapped_pairs, 0, "{label}: unmapped pairs");
        assert_eq!(row.unmapped_orphans, 0, "{label}: unmapped orphans");
        assert_eq!(row.unmated_templates, 0, "{label}: no single-end reads in this fixture");

        // Reconciliation in the correct units: a mapped pair is one *template* but
        // two *reads*. Every template in this fixture is a mapped pair, so the
        // template-unit buckets sum to total_templates and the read-unit buckets
        // (each pair counted twice) sum to total_reads.
        assert_eq!(
            row.mapped_pairs + row.mapped_orphans + row.unmapped_pairs + row.unmapped_orphans,
            row.total_templates,
            "{label}: mapping buckets must reconcile with total_templates in template units"
        );
        assert_eq!(
            2 * row.mapped_pairs + row.mapped_orphans + row.unmapped_pairs + row.unmapped_orphans,
            row.total_reads,
            "{label}: mapping buckets must reconcile with total_reads in read units"
        );
        assert_eq!(
            row.duplicate_pairs + row.duplicate_orphans,
            row.duplicate_templates,
            "{label}: duplicate buckets must reconcile with duplicate_templates in template units"
        );
        assert_eq!(
            2 * row.duplicate_pairs + row.duplicate_orphans,
            row.duplicate_reads,
            "{label}: duplicate buckets must reconcile with duplicate_reads in read units"
        );
    };

    let all_reads = rows
        .iter()
        .find(|r| r.library == "All Reads")
        .expect("metrics file must contain an All Reads aggregate row");
    let per_library = rows
        .iter()
        .find(|r| r.library != "All Reads")
        .expect("metrics file must contain a per-library row");

    assert_breakdown(per_library, "per-library row");
    assert_breakdown(all_reads, "All Reads row");
}

/// Build a template-coordinate-sorted SAM header with two `@RG` lines that have
/// distinct `LB` values ("libA"/"libB"), for the per-library metrics test below.
fn create_multi_library_header(ref_name: &str, ref_len: usize) -> noodles::sam::Header {
    // Both read groups share one sample, so the resolved `sample` column is a
    // single value; the distinct-sample ordering is exercised separately.
    create_multi_library_header_with_samples(ref_name, ref_len, "sampleX", "sampleX")
}

/// Like [`create_multi_library_header`], but lets each read group declare its
/// own `@RG SM:` value so a test can pin how distinct samples resolve.
fn create_multi_library_header_with_samples(
    ref_name: &str,
    ref_len: usize,
    sample_rg1: &str,
    sample_rg2: &str,
) -> noodles::sam::Header {
    use bstr::BString;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::Map as HeaderRecordMap;
    use noodles::sam::header::record::value::map::header::tag::Tag as HeaderTag;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::map::{
        Header as HeaderRecord, ReadGroup, ReferenceSequence,
    };
    use std::num::NonZeroUsize;

    let mut header_builder = HeaderRecordMap::<HeaderRecord>::builder();
    for &(tag_bytes, value) in
        &[(*b"SO", "unsorted"), (*b"GO", "query"), (*b"SS", "template-coordinate")]
    {
        let HeaderTag::Other(tag) = HeaderTag::from(tag_bytes) else { unreachable!() };
        header_builder = header_builder.insert(tag, value);
    }
    let header_map = header_builder.build().expect("valid header map");

    let reference_sequence = Map::<ReferenceSequence>::new(
        NonZeroUsize::new(ref_len).expect("reference length must be non-zero"),
    );

    let rg_a = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libA"))
        .insert(rg_tag::SAMPLE, String::from(sample_rg1))
        .build()
        .expect("building read group RG1 should succeed");
    let rg_b = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libB"))
        .insert(rg_tag::SAMPLE, String::from(sample_rg2))
        .build()
        .expect("building read group RG2 should succeed");

    noodles::sam::Header::builder()
        .set_header(header_map)
        .add_reference_sequence(BString::from(ref_name), reference_sequence)
        .add_read_group(BString::from("RG1"), rg_a)
        .add_read_group(BString::from("RG2"), rg_b)
        .build()
}

/// Like [`create_duplicate_group`], but tags every record with `RG:Z:{rg_id}`
/// so it is attributed to a specific library at dedup time.
fn create_duplicate_group_with_rg(
    base_name: &str,
    umi: &str,
    count: usize,
    start: i32,
    rg_id: &str,
) -> Vec<RawRecord> {
    create_duplicate_group_inner(
        base_name,
        umi,
        count,
        start,
        DuplicateGroupOptions { rg_id: Some(rg_id), ..Default::default() },
    )
}

/// Shared implementation for [`create_sorted_bam`]: writes `records` against the
/// caller-supplied `header`, then template-coordinate sorts the result into
/// `path` with fgumi's own sorter so the dedup input is *genuinely* in
/// template-coordinate order rather than merely labelled as such. (dedup trusts
/// the header's SS tag; feeding it mislabelled-but-unsorted input produces
/// mislabelled-but-unsorted output.) [`create_sorted_bam`] passes the default
/// [`create_minimal_header`]; the per-library tests pass a multi-`@RG` header so
/// each read is attributed to a specific library at dedup time.
fn create_sorted_bam_with_header(
    path: &Path,
    header: &noodles::sam::Header,
    records: Vec<RawRecord>,
) {
    let unsorted = path.with_file_name("dedup_input_unsorted.bam");
    let mut writer =
        bam::io::Writer::new(fs::File::create(&unsorted).expect("Failed to create BAM file"));
    writer.write_header(header).expect("Failed to write header");
    for record in records {
        writer
            .write_alignment_record(header, &to_record_buf(&record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");

    let status = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args([
            "sort",
            "-i",
            unsorted.to_str().unwrap(),
            "-o",
            path.to_str().unwrap(),
            "--order",
            "template-coordinate",
            "--key-types",
            "mi",
        ])
        .status()
        .expect("failed to spawn `fgumi sort` for dedup test input");
    assert!(status.success(), "failed to template-coordinate sort dedup test input");
}

/// Reads the dedup metrics TSV back as one `column name -> value` map per data
/// row, in file order.
fn read_dedup_metrics_rows(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
    let content = fs::read_to_string(path).expect("failed to read metrics file");
    let mut lines = content.lines();
    let header: Vec<String> =
        lines.next().expect("metrics header row").split('\t').map(String::from).collect();
    lines
        .map(|line| {
            let values: Vec<&str> = line.split('\t').collect();
            header.iter().cloned().zip(values.iter().map(ToString::to_string)).collect()
        })
        .collect()
}

/// Validate one library's `--duplication-ladder` rows and return their count.
///
/// Checks: `templates_seen` matches the derived interval-crossing sequence
/// exactly (which also pins the snapshot-row count) and is strictly increasing;
/// cumulative and per-window `duplicate_fraction` both in `[0, 1]`; each
/// `window_templates` equals the increment over the previous snapshot and the
/// windows sum to the true per-library total; the final snapshot lands at that
/// total with a cumulative fraction matching the metrics file's
/// `duplicate_rate`.
/// Assert `row[field]` parses to the exact fraction `num/den` (within a small
/// float tolerance), so a pinned expected table catches wrong saturation values,
/// not merely out-of-range ones.
fn assert_fraction_eq(
    row: &std::collections::HashMap<String, String>,
    field: &str,
    (num, den): (u64, u64),
    label: &str,
) {
    let actual: f64 = row[field].parse().unwrap_or_else(|_| panic!("{field} is f64"));
    #[expect(
        clippy::cast_precision_loss,
        reason = "numerator and denominator are small test constants (< 100)"
    )]
    let expected = num as f64 / den as f64;
    assert!(
        (actual - expected).abs() < 1e-9,
        "{label} {field} ({actual}) must equal {num}/{den} ({expected}): {row:?}"
    );
}

#[expect(clippy::type_complexity, reason = "an inline pinned table of expected rows")]
fn assert_ladder_library_ok(
    ladder_rows: &[std::collections::HashMap<String, String>],
    library: &str,
    expected_rows: &[(u64, (u64, u64), (u64, u64))],
    library_metrics: &std::collections::HashMap<String, String>,
) -> usize {
    let rows: Vec<_> = ladder_rows.iter().filter(|r| r["library"] == library).collect();

    // Pin every row's snapshot exactly, in file order (not merely by count), so a
    // regression that emits the right number of rows at the wrong interval
    // crossings — or with the wrong cumulative/marginal saturation values — is
    // caught.
    assert_eq!(
        rows.len(),
        expected_rows.len(),
        "{library}: expected {} ladder rows: {rows:?}",
        expected_rows.len()
    );

    let mut previous_seen = 0u64;
    let mut window_sum = 0u64;
    for (row, &(expected_seen, cumulative, window)) in rows.iter().zip(expected_rows) {
        let templates_seen: u64 = row["templates_seen"].parse().expect("templates_seen is u64");
        assert_eq!(
            templates_seen, expected_seen,
            "{library}: snapshot must land on the derived interval crossing: {row:?}"
        );
        assert!(
            templates_seen > previous_seen,
            "{library}: templates_seen must be strictly increasing: {rows:?}"
        );

        // Cumulative duplicate_fraction, pinned exactly (not merely in [0, 1]).
        assert_fraction_eq(
            row,
            "duplicate_fraction",
            cumulative,
            &format!("{library}: cumulative"),
        );

        // Marginal (window) columns: this window's depth is the increment over
        // the previous snapshot, and its fraction is pinned exactly.
        let window_templates: u64 =
            row["window_templates"].parse().expect("window_templates is u64");
        assert_eq!(
            window_templates,
            templates_seen - previous_seen,
            "{library}: window_templates must equal the increment since the last snapshot: {row:?}"
        );
        assert_fraction_eq(row, "window_duplicate_fraction", window, &format!("{library}: window"));
        window_sum += window_templates;
        previous_seen = templates_seen;
    }

    let last_row = rows.last().unwrap_or_else(|| panic!("{library}: no ladder rows emitted"));
    assert_eq!(
        last_row["templates_seen"], library_metrics["total_templates"],
        "{library}: final ladder snapshot must land at the true per-library total: {last_row:?}"
    );
    // The per-window depths partition the cumulative total exactly.
    assert_eq!(
        window_sum.to_string(),
        library_metrics["total_templates"],
        "{library}: window_templates must sum to the per-library total"
    );
    let expected_fraction: f64 =
        library_metrics["duplicate_rate"].parse().expect("duplicate_rate is f64");
    let actual_fraction: f64 =
        last_row["duplicate_fraction"].parse().expect("duplicate_fraction is f64");
    assert!(
        (actual_fraction - expected_fraction).abs() < 1e-9,
        "{library}: final duplicate_fraction ({actual_fraction}) must match the metrics \
         file's cumulative duplicate_rate ({expected_fraction})"
    );
    rows.len()
}

/// Dedup over a two-library input (library A: 3 duplicate pairs at one
/// position; library B: 2 duplicate pairs at a different position) and verify
/// the metrics file has one row per library, sorted by name, plus a final
/// "All Reads" total row summing across libraries — with correct per-library
/// `duplicate_templates`/`percent_duplication`, and `estimated_library_size`
/// populated for both (both libraries have duplicates).
///
/// A read pair is one template (its two mates are dedup'd in
/// template-coordinate-adjacent position groups but counted as a single
/// template), so a library's `count` duplicate pairs contribute `count`
/// templates and `2 * count` reads to its row: 1 unique template + `count - 1`
/// duplicate templates — e.g. library A's 3 pairs give `total_templates = 3`,
/// `unique_templates = 1`, `duplicate_templates = 2`, `total_reads = 6`.
#[test]
fn test_dedup_command_per_library_metrics() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let header = create_multi_library_header("chr1", 10000);
    let mut records = create_duplicate_group_with_rg("libA_dup", "ACGTACGT", 3, 100, "RG1");
    records.extend(create_duplicate_group_with_rg("libB_dup", "TGCATGCA", 2, 500, "RG2"));
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with per-library metrics failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    assert_eq!(rows.len(), 3, "expected libA row + libB row + All Reads total row: {rows:?}");

    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["libA", "libB", "All Reads"],
        "rows must be library-name-sorted, with the total row last: {libraries:?}"
    );

    // The `sample` column is resolved from the header's @RG SM tags (both read
    // groups declare SM:sampleX) and is the same on every row.
    for row in &rows {
        assert_eq!(row["sample"], "sampleX", "sample resolved from @RG SM: {row:?}");
    }

    // A read pair is one template but two reads, so a library's `count` duplicate
    // pairs give `count` templates (1 unique + `count - 1` duplicate) and
    // `2 * count` reads. Library A's 3 duplicate pairs: 3 templates, 6 reads.
    let lib_a = &rows[0];
    assert_eq!(lib_a["total_templates"], "3");
    assert_eq!(lib_a["unique_templates"], "1");
    assert_eq!(lib_a["duplicate_templates"], "2");
    assert_eq!(lib_a["total_reads"], "6");
    assert_eq!(lib_a["duplicate_reads"], "4");
    assert!(
        (lib_a["percent_duplication"].parse::<f64>().unwrap() - 4.0 / 6.0).abs() < 1e-6,
        "lib_a percent_duplication (read-level 4/6): {lib_a:?}"
    );
    assert!(
        !lib_a["estimated_library_size"].is_empty(),
        "lib_a has duplicates, so the library-size estimate must be populated: {lib_a:?}"
    );

    let lib_b = &rows[1];
    assert_eq!(lib_b["total_templates"], "2");
    assert_eq!(lib_b["unique_templates"], "1");
    assert_eq!(lib_b["duplicate_templates"], "1");
    assert_eq!(lib_b["total_reads"], "4");
    assert_eq!(lib_b["duplicate_reads"], "2");
    assert!(
        (lib_b["percent_duplication"].parse::<f64>().unwrap() - 2.0 / 4.0).abs() < 1e-6,
        "lib_b percent_duplication (read-level 2/4): {lib_b:?}"
    );
    assert!(
        !lib_b["estimated_library_size"].is_empty(),
        "lib_b has duplicates, so the library-size estimate must be populated: {lib_b:?}"
    );

    let total = &rows[2];
    assert_eq!(total["total_templates"], "5");
    assert_eq!(total["unique_templates"], "2");
    assert_eq!(total["duplicate_templates"], "3");
    assert_eq!(total["total_reads"], "10");
    assert_eq!(total["duplicate_reads"], "6");
    // The aggregate row spans two distinct libraries, so a pooled Lander-Waterman
    // estimate would be meaningless: it must be left empty (the per-library rows
    // above carry the meaningful estimates). Matches dupblaster.
    assert!(
        total["estimated_library_size"].is_empty(),
        "the aggregate row spans >1 library, so its estimate must be empty: {total:?}"
    );
}

/// Distinct `@RG SM:` values resolve deterministically: the `sample` column is
/// the sorted, comma-joined set of unique samples, identical on every row,
/// regardless of the order the read groups declare them in the header. The
/// header here lists `sampleB` before `sampleA` so a non-sorting resolver would
/// emit `sampleB,sampleA`.
#[test]
fn test_dedup_command_metrics_sample_column_sorts_distinct_samples() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    // RG1 declares the lexically-later sample, RG2 the earlier one, so the
    // header order is the reverse of the expected sorted output.
    let header = create_multi_library_header_with_samples("chr1", 10000, "sampleB", "sampleA");
    let mut records = create_duplicate_group_with_rg("libA_dup", "ACGTACGT", 3, 100, "RG1");
    records.extend(create_duplicate_group_with_rg("libB_dup", "TGCATGCA", 2, 500, "RG2"));
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with distinct samples failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    assert_eq!(rows.len(), 3, "expected libA row + libB row + All Reads total row: {rows:?}");

    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["libA", "libB", "All Reads"],
        "rows must be library-name-sorted, with the total row last: {libraries:?}"
    );

    for row in &rows {
        assert_eq!(
            row["sample"], "sampleA,sampleB",
            "the sample column must be the sorted, comma-joined unique @RG SM values, \
             independent of header order: {row:?}"
        );
    }
}

/// `--sample` overrides the header-derived `@RG SM:` value on every metrics row.
#[test]
fn test_dedup_command_sample_override_wins_over_header() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    // The header declares @RG SM:sampleX; --sample must win.
    let header = create_multi_library_header("chr1", 10000);
    let records = create_duplicate_group_with_rg("libA_dup", "ACGTACGT", 3, 100, "RG1");
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--sample",
        "OVERRIDE",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with --sample override failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    assert_eq!(rows.len(), 2, "expected libA row + All Reads total row: {rows:?}");

    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["libA", "All Reads"],
        "rows must be library-name-sorted, with the total row last: {libraries:?}"
    );

    for row in &rows {
        assert_eq!(row["sample"], "OVERRIDE", "--sample must override @RG SM: {row:?}");
    }
}

/// Builds a two-`@RG` header whose read groups declare `LB` but no `SM:`, for
/// the empty-`sample` resolution test below.
fn create_multi_library_header_without_samples(
    ref_name: &str,
    ref_len: usize,
) -> noodles::sam::Header {
    use bstr::BString;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::Map as HeaderRecordMap;
    use noodles::sam::header::record::value::map::header::tag::Tag as HeaderTag;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::map::{
        Header as HeaderRecord, ReadGroup, ReferenceSequence,
    };
    use std::num::NonZeroUsize;

    let mut header_builder = HeaderRecordMap::<HeaderRecord>::builder();
    for &(tag_bytes, value) in
        &[(*b"SO", "unsorted"), (*b"GO", "query"), (*b"SS", "template-coordinate")]
    {
        let HeaderTag::Other(tag) = HeaderTag::from(tag_bytes) else { unreachable!() };
        header_builder = header_builder.insert(tag, value);
    }
    let header_map = header_builder.build().expect("valid header map");

    let reference_sequence = Map::<ReferenceSequence>::new(
        NonZeroUsize::new(ref_len).expect("reference length must be non-zero"),
    );

    // Read groups carry LB but deliberately omit SM.
    let rg_a = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libA"))
        .build()
        .expect("building read group RG1 should succeed");
    let rg_b = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libB"))
        .build()
        .expect("building read group RG2 should succeed");

    noodles::sam::Header::builder()
        .set_header(header_map)
        .add_reference_sequence(BString::from(ref_name), reference_sequence)
        .add_read_group(BString::from("RG1"), rg_a)
        .add_read_group(BString::from("RG2"), rg_b)
        .build()
}

/// When neither `--sample` nor any `@RG SM:` value is present, the `sample`
/// column resolves to the empty string on every row.
#[test]
fn test_dedup_command_sample_empty_when_no_rg_sm() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    // Read groups declare LB but no @RG SM:, and --sample is not passed.
    let header = create_multi_library_header_without_samples("chr1", 10000);
    let mut records = create_duplicate_group_with_rg("libA_dup", "ACGTACGT", 3, 100, "RG1");
    records.extend(create_duplicate_group_with_rg("libB_dup", "TGCATGCA", 2, 500, "RG2"));
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with no @RG SM: failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    assert_eq!(rows.len(), 3, "expected libA row + libB row + All Reads total row: {rows:?}");

    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["libA", "libB", "All Reads"],
        "rows must be library-name-sorted, with the total row last: {libraries:?}"
    );

    for row in &rows {
        assert_eq!(
            row["sample"], "",
            "sample must be empty when neither --sample nor any @RG SM: is present: {row:?}"
        );
    }
}

/// Row order with named libraries AND reads lacking `@RG`/`LB`: named
/// libraries first (alphabetical), then the "Unknown Library" catch-all, then
/// the "All Reads" total last. The catch-all is a sentinel, not a real
/// library, so it is grouped after the named libraries rather than sorted in
/// among them by name.
#[test]
fn test_dedup_command_metrics_orders_unknown_after_named_before_total() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let header = create_multi_library_header("chr1", 10000);
    // Named libraries (RG1 -> libA, RG2 -> libB) plus reads with no @RG, which
    // fall into the idx-0 "Unknown Library" bucket. Distinct positions keep them
    // in separate position groups.
    let mut records = create_duplicate_group_with_rg("libA_dup", "ACGTACGT", 3, 100, "RG1");
    records.extend(create_duplicate_group_with_rg("libB_dup", "TGCATGCA", 2, 500, "RG2"));
    records.extend(create_duplicate_group("noRG_dup", "GGCCGGCC", 2, 900));
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with mixed-library metrics failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["libA", "libB", "Unknown Library", "All Reads"],
        "named libraries first (alphabetical), then Unknown Library, then the total: {libraries:?}"
    );
}

/// Single-library input (no `@RG`/`LB` at all) must still produce two rows:
/// the "Unknown Library" bucket, then the "All Reads" total — the metrics
/// writer never collapses to a single row, regardless of library count, so
/// the output shape is uniform across single- and multi-library inputs.
#[test]
fn test_dedup_command_single_library_metrics_has_unknown_and_total_rows() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with metrics failed");

    let rows = read_dedup_metrics_rows(&metrics_path);
    let libraries: Vec<&str> = rows.iter().map(|r| r["library"].as_str()).collect();
    assert_eq!(
        libraries,
        vec!["Unknown Library", "All Reads"],
        "no @RG/LB in the input: expect the Unknown Library bucket, then the total: {libraries:?}"
    );
    assert_eq!(rows[0]["total_templates"], rows[1]["total_templates"]);
}

/// Dedup over a two-library input with `--duplication-ladder` and a small
/// `--ladder-interval`, verifying per-library snapshot rows are correct.
///
/// libA gets three duplicate-group positions with `count` = 3, 2, 2 pairs
/// (spaced far enough apart to fall in distinct position groups). A read pair is
/// one template, so libA's cumulative per-group `templates_seen` sequence is 3,
/// 5, 7 (true total 7). With `--ladder-interval 4`, an interval multiple (4) is
/// first crossed when the second group brings the count to 5 — one interval row
/// — and the true total (7) does not land on a multiple of 4, so a final row is
/// appended at 7: two rows total.
///
/// libB gets two duplicate-group positions with `count` = 2 each, giving the
/// cumulative sequence 2, 4 (true total 4). The interval multiple 4 is crossed
/// when the second group brings the count to 4, which lands exactly on the true
/// total, so no extra final row is appended: one row total.
#[test]
fn test_dedup_duplication_ladder_multi_library() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");
    let ladder_path = temp_dir.path().join("ladder.txt");

    let header = create_multi_library_header("chr1", 10000);
    let mut records = create_duplicate_group_with_rg("libA_p1", "AAAAAAAA", 3, 100, "RG1");
    records.extend(create_duplicate_group_with_rg("libA_p2", "CCCCCCCC", 2, 500, "RG1"));
    records.extend(create_duplicate_group_with_rg("libA_p3", "GGGGGGGG", 2, 900, "RG1"));
    records.extend(create_duplicate_group_with_rg("libB_p1", "TTTTTTTT", 2, 1300, "RG2"));
    records.extend(create_duplicate_group_with_rg("libB_p2", "ACACACAC", 2, 1700, "RG2"));
    create_sorted_bam_with_header(&input_bam, &header, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--duplication-ladder",
        ladder_path.to_str().unwrap(),
        "--ladder-interval",
        "4",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with duplication ladder failed");

    assert!(ladder_path.exists(), "duplication ladder file must be created when requested");

    let metrics_rows = read_dedup_metrics_rows(&metrics_path);
    let metrics_by_library: std::collections::HashMap<
        &str,
        &std::collections::HashMap<String, String>,
    > = metrics_rows.iter().map(|r| (r["library"].as_str(), r)).collect();

    let ladder_rows = read_dedup_metrics_rows(&ladder_path);

    // Every snapshot row is pinned exactly — `templates_seen`, the cumulative
    // `duplicate_fraction` (as `(numerator, denominator)`), and the window
    // fraction — so a regression that emits the right row count at the wrong
    // interval crossings, reorders the library rows, or writes the wrong
    // intermediate saturation values is caught. A read pair is one template, so:
    // libA's per-group `templates_seen` runs 3, 5, 7 (interval 4 first crossed at
    // 5; final row at the true total 7) and its cumulative duplicates run 2, 3, 4
    // — so the two pinned rows are seen 5 (cum 3/5, window 3/5) and seen 7 (cum
    // 4/7, window 1/2 over the 5->7 window). libB runs 2, 4 (crossing 4 exactly at
    // the total, so a single row) with cumulative duplicates 1, 2 — one row at
    // seen 4 (cum 2/4, window 2/4).
    #[expect(clippy::type_complexity, reason = "an inline pinned table of expected rows")]
    let expected_sequences: [(&str, &[(u64, (u64, u64), (u64, u64))]); 2] =
        [("libA", &[(5, (3, 5), (3, 5)), (7, (4, 7), (1, 2))]), ("libB", &[(4, (2, 4), (2, 4))])];
    let mut matched_row_count = 0usize;

    // For each library: every row's templates_seen, cumulative duplicate_fraction,
    // window_templates and window_duplicate_fraction match the pinned sequence in
    // file order; the windows sum to the true per-library total; and the last
    // row's cumulative fraction matches the metrics file's template-level
    // duplicate_rate exactly.
    for (library, expected_rows) in expected_sequences {
        matched_row_count += assert_ladder_library_ok(
            &ladder_rows,
            library,
            expected_rows,
            metrics_by_library[library],
        );
    }

    assert_eq!(
        matched_row_count,
        ladder_rows.len(),
        "the ladder is inherently per-library: no unexpected library names: {ladder_rows:?}"
    );
}

/// Without `--duplication-ladder`, no ladder file is written and dedup's
/// ordinary behavior is unaffected (mirrors [`test_dedup_command_basic`]).
#[test]
fn test_dedup_duplication_ladder_off_by_default() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ladder_path = temp_dir.path().join("ladder_never_written.txt");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_duplicate_group("dup2", "TGCATGCA", 2, 500));
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command without duplication ladder failed");

    assert!(output_bam.exists(), "Output BAM not created");
    assert!(
        !ladder_path.exists(),
        "duplication ladder file must not be created when --duplication-ladder is not passed"
    );

    // Record-identity oracle: dedup marks duplicates in place, so the output must
    // hold exactly the input's 10 records (both segments of all five templates),
    // none dropped, added, or renamed — and carrying the duplicate marks the
    // identity strategy assigns. A bare count of 10 would still pass if a record
    // were dropped and another duplicated, or the wrong templates were marked.
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut names: Vec<String> = Vec::new();
    // Per template name, the duplicate flag of each of its segments.
    let mut duplicate_flags_by_template: std::collections::BTreeMap<String, Vec<bool>> =
        std::collections::BTreeMap::new();
    for record in reader.record_bufs(&header) {
        let record = record.expect("read output record");
        let name =
            String::from_utf8(record.name().expect("output record must have a name").to_vec())
                .expect("read name is UTF-8");
        duplicate_flags_by_template
            .entry(name.clone())
            .or_default()
            .push(record.flags().is_duplicate());
        names.push(name);
    }

    names.sort_unstable();
    assert_eq!(
        names,
        vec![
            "dup1_0", "dup1_0", "dup1_1", "dup1_1", "dup1_2", "dup1_2", "dup2_0", "dup2_0",
            "dup2_1", "dup2_1",
        ],
        "output must hold exactly the input records (both segments of every template): {names:?}"
    );

    // Both segments of a template must carry the same duplicate mark, and the
    // identity strategy keeps exactly one primary per position group: dup1's three
    // templates yield two duplicates, dup2's two yield one.
    for (name, flags) in &duplicate_flags_by_template {
        assert_eq!(flags.len(), 2, "template {name} must have both segments in output");
        assert_eq!(
            flags[0], flags[1],
            "template {name}: both segments must share the duplicate mark"
        );
    }
    let marked_duplicate_templates = |prefix: &str| {
        duplicate_flags_by_template
            .iter()
            .filter(|(name, _)| name.starts_with(prefix))
            .filter(|(_, flags)| flags[0])
            .count()
    };
    assert_eq!(
        marked_duplicate_templates("dup1"),
        2,
        "dup1: 3 templates at one position -> 1 primary kept, 2 marked duplicate"
    );
    assert_eq!(
        marked_duplicate_templates("dup2"),
        1,
        "dup2: 2 templates at one position -> 1 primary kept, 1 marked duplicate"
    );
}

/// Regression test: a single position group whose template increment is
/// large enough to leap past more than one `--ladder-interval` multiple in a
/// single `DuplicationLadderRecorder::record` call must still emit only one
/// row per call, not one row per crossed multiple.
///
/// A single 10-pair duplicate group (no `@RG`, so library = "Unknown
/// Library") with `--ladder-interval 3`: a read pair is one template, so the
/// group contributes 10 templates, registered in a single `record()` call that
/// alone leaps past three interval multiples (3, 6, 9). The recorder must emit
/// exactly one row for that call — one row per `record()` call, not one per
/// crossed multiple (the regression that motivated this test produced
/// `[10, 10, 10, ...]`). The true total (10) is where the single row lands, so
/// the ladder is exactly `[10]`.
#[test]
fn test_dedup_duplication_ladder_single_group_exceeds_interval() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");
    let ladder_path = temp_dir.path().join("ladder.txt");

    let records = create_duplicate_group("dup1", "ACGTACGT", 10, 100);
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        "--duplication-ladder",
        ladder_path.to_str().unwrap(),
        "--ladder-interval",
        "3",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with duplication ladder failed");

    let metrics_rows = read_dedup_metrics_rows(&metrics_path);
    let unknown_library = metrics_rows
        .iter()
        .find(|r| r["library"] == "Unknown Library")
        .expect("Unknown Library row present");

    let ladder_rows = read_dedup_metrics_rows(&ladder_path);
    let templates_seen: Vec<u64> = ladder_rows
        .iter()
        .map(|r| r["templates_seen"].parse().expect("templates_seen is u64"))
        .collect();

    assert_eq!(
        templates_seen,
        vec![10],
        "a single group whose increment leaps past more than one interval \
         multiple must still emit exactly one row per record() call, not one \
         row per crossed multiple (regression: previously produced \
         [10, 10, 10, ...]); 10 duplicate pairs are 10 templates: {ladder_rows:?}"
    );

    // Redundant with the exact-sequence check above, but states the general
    // invariant explicitly: no duplicate/non-increasing templates_seen.
    for window in templates_seen.windows(2) {
        assert!(
            window[1] > window[0],
            "templates_seen must be strictly increasing: {templates_seen:?}"
        );
    }

    // Pin the marginal (window) columns on the multi-threshold path too, not just
    // the cumulative fraction: a defect in `window_templates` or
    // `window_duplicate_fraction` — e.g. one that mis-attributes depth when a
    // single `record()` call crosses several interval multiples — can pass a
    // cumulative-only check. Each position group contributes exactly 10 templates
    // with 9 duplicates, so every window is 10 templates at 9/10.
    for row in &ladder_rows {
        assert_eq!(
            row["window_templates"], "10",
            "each window covers exactly one 10-template position group: {row:?}"
        );
        assert_fraction_eq(row, "window_duplicate_fraction", (9, 10), "multi-threshold window");
    }

    // Pin the intermediate row's fraction too, not just the final one: the
    // first snapshot lands at 10 templates_seen with 9 cumulative duplicates.
    let first_row = ladder_rows.first().expect("at least one ladder row");
    let first_fraction: f64 =
        first_row["duplicate_fraction"].parse().expect("duplicate_fraction is f64");
    assert!(
        (first_fraction - 9.0 / 10.0).abs() < 1e-9,
        "the first snapshot's duplicate_fraction must be 9/10: {first_row:?}"
    );

    let last_row = ladder_rows.last().expect("at least one ladder row");
    assert_eq!(
        last_row["templates_seen"], unknown_library["total_templates"],
        "final ladder snapshot must land at the true total: {last_row:?}"
    );
    let expected_fraction: f64 =
        unknown_library["duplicate_rate"].parse().expect("duplicate_rate is f64");
    let actual_fraction: f64 =
        last_row["duplicate_fraction"].parse().expect("duplicate_fraction is f64");
    assert!(
        (actual_fraction - expected_fraction).abs() < 1e-9,
        "final duplicate_fraction ({actual_fraction}) must match the metrics \
         file's cumulative duplicate_rate ({expected_fraction})"
    );
}

/// Test dedup command with remove-duplicates flag.
#[test]
fn test_dedup_command_remove_duplicates() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // 3 duplicate pairs → should keep 1 pair (2 records), remove 2 pairs (4 records)
    let records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--remove-duplicates",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command with --remove-duplicates failed");
    assert!(output_bam.exists(), "Output BAM not created");

    // With remove-duplicates, only the best pair should remain
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let count = reader.records().count();
    assert!(count < 6, "Remove-duplicates should produce fewer reads than input");
    assert!(count >= 2, "Should keep at least one pair");
}

/// Create a paired-end template whose *both* mates are unmapped (`ref_id=-1`, `pos=-1`),
/// simulating a read pair that failed to align.
fn create_unmapped_pair(name: &str, umi: &str) -> Vec<RawRecord> {
    let make = |segment_flag: u16| {
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED | segment_flag)
            .add_string_tag(SamTag::RX, umi.as_bytes());
        b.build()
    };
    vec![make(flags::FIRST_SEGMENT), make(flags::LAST_SEGMENT)]
}

/// `--include-unmapped` emits templates with no mapped read untouched, while the default
/// drops them. Input is 3 mapped duplicate pairs (6 reads) + 1 fully-unmapped pair (2 reads);
/// the default keeps only the 6 mapped reads, and `--include-unmapped` keeps all 8.
/// `expected_passthrough` / `expected_filtered_unmapped` pin where the no-mapped-read
/// template is *accounted*, not just whether its reads survive: the two modes must route
/// it to exactly one of the two columns, never both and never neither.
#[rstest]
#[case::default_drops_unmapped(false, 6, 0, 0, 1, 0)]
#[case::include_unmapped_keeps(true, 8, 2, 1, 0, 2)]
fn test_dedup_include_unmapped(
    #[case] include_unmapped: bool,
    #[case] expected_total: usize,
    #[case] expected_unmapped: usize,
    #[case] expected_passthrough: u64,
    #[case] expected_filtered_unmapped: u64,
    #[case] expected_unmapped_pairs: u64,
) {
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::RecordBuf;
    use noodles::sam::alignment::record_buf::data::field::value::Value as DataValue;

    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_unmapped_pair("unmapped1", "TGCATGCA"));
    create_sorted_bam(&input_bam, records);

    let mut args: Vec<String> = vec![
        "dedup".into(),
        "--input".into(),
        input_bam.to_str().unwrap().into(),
        "--output".into(),
        output_bam.to_str().unwrap().into(),
        "--strategy".into(),
        "identity".into(),
        "--compression-level".into(),
        "1".into(),
        "--metrics".into(),
        metrics_path.to_str().unwrap().into(),
    ];
    if include_unmapped {
        args.push("--include-unmapped".into());
    }
    let cmd = MarkDuplicates::try_parse_from(&args).expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let out_header = reader.read_header().unwrap();

    let mi_tag = Tag::from(SamTag::MI);
    let mut total = 0usize;
    let mut unmapped_seen = 0usize;
    for result in reader.record_bufs(&out_header) {
        let record: RecordBuf = result.expect("read record");
        total += 1;
        let record_flags = record.flags();
        if record_flags.is_unmapped() {
            unmapped_seen += 1;
            // Pass-through reads are emitted untouched: never duplicate-marked, never MI-tagged.
            assert!(
                !record_flags.is_duplicate(),
                "unmapped pass-through read must not be duplicate-marked"
            );
            assert!(
                !matches!(record.data().get(&mi_tag), Some(DataValue::String(_))),
                "unmapped pass-through read must not carry an MI tag"
            );
        }
    }

    assert_eq!(total, expected_total, "unexpected output record count");
    assert_eq!(unmapped_seen, expected_unmapped, "unexpected unmapped-read count");

    // The no-mapped-read template must be accounted for in exactly one column: it is
    // either passed through untouched or filtered as unmapped, never both, never neither.
    let rows: Vec<DeduplicationMetrics> =
        DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
    let metrics = rows.first().expect("one metrics row");
    // With only --include-unmapped, `passthrough_templates` is exactly the
    // --include-unmapped count it has always been, and all of it is `passthrough_unmapped`.
    assert_eq!(
        metrics.passthrough_templates, expected_passthrough,
        "unexpected passthrough_templates"
    );
    assert_eq!(
        metrics.passthrough_unmapped, expected_passthrough,
        "unexpected passthrough_unmapped"
    );
    assert_eq!(
        (
            metrics.passthrough_missing_umi,
            metrics.passthrough_ns_in_umi,
            metrics.passthrough_umi_too_short
        ),
        (0, 0, 0),
        "--include-unmapped must not count any invalid-UMI pass-through"
    );
    assert_eq!(
        metrics.filtered_unmapped, expected_filtered_unmapped,
        "unexpected filtered_unmapped"
    );

    // The fully-unmapped pass-through pair is emitted as ONE template holding both
    // mates, so it adds 1 to `total_templates` but 2 to `unmapped_pairs` (one per
    // primary read). Under `--include-unmapped` that is two unmapped pairs from a
    // single template; by default the pair is filtered out before pair/orphan
    // counting, so the counter stays zero.
    assert_eq!(metrics.unmapped_pairs, expected_unmapped_pairs, "unexpected unmapped_pairs");

    // Pair/orphan reconciliation in READ units: each pair-half bucket is counted in
    // reads (a mapped pair is two reads; each unmapped pass-through primary is one),
    // so the sum equals `total_reads` — 6 for the three mapped pairs alone (default),
    // 8 once the fully-unmapped pass-through pair's two reads are kept
    // (`--include-unmapped`). This reconciles against `total_reads`, not
    // `total_templates`: a mapped pair is one template but two reads.
    let reconciliation_reads = 2 * metrics.mapped_pairs
        + metrics.mapped_orphans
        + metrics.unmapped_pairs
        + metrics.unmapped_orphans;
    assert_eq!(
        reconciliation_reads, metrics.total_reads,
        "pair/orphan buckets must reconcile with total_reads: {metrics:?}"
    );
}

/// Pass-throughs stay MI-free and sort before an equal-coordinate mapped neighbor.
#[rstest]
#[case::neighbor(true, false, true, Some("AAAA"), &[("name-4", None, 133), ("fragment", Some("0"), 0)])]
#[case::neighbor_stale_mi(true, true, true, Some("AAAA"), &[("name-4", None, 133), ("fragment", Some("0"), 0)])]
#[case::alone(false, false, true, Some("AAAA"), &[("name-4", None, 133)])]
#[case::missing_umi(true, false, false, None, &[("name-4", None, 0), ("fragment", Some("0"), 0)])]
#[case::ns_in_umi(true, false, false, Some("NAAA"), &[("name-4", None, 0), ("fragment", Some("0"), 0)])]
fn test_dedup_passthrough_preserves_mi_order(
    #[case] with_neighbor: bool,
    #[case] stale_mi: bool,
    #[case] unmapped: bool,
    #[case] umi: Option<&str>,
    #[case] expected_records: &[(&str, Option<&str>, u16)],
    #[values(1, 4)] threads: usize,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("dedup.bam");
    let mut records = Vec::new();
    if with_neighbor {
        let mut builder = SamBuilder::new();
        builder
            .read_name(b"fragment")
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(0)
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[20 << 4])
            .add_string_tag(SamTag::RX, b"AAAA");
        records.push(builder.build());
    }
    let mut builder = SamBuilder::new();
    builder
        .read_name(b"name-4")
        .sequence(&[b'A'; 20])
        .qualities(&[40; 20])
        .flags(if unmapped { flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED } else { 0 })
        .ref_id(0)
        .pos(99)
        .mate_ref_id(0)
        .mate_pos(99)
        .mapq(if unmapped { 0 } else { 60 })
        .add_string_tag(SamTag::MC, b"20M");
    if !unmapped {
        builder.cigar_ops(&[20 << 4]);
    }
    if let Some(umi) = umi {
        builder.add_string_tag(SamTag::RX, umi.as_bytes());
    }
    if stale_mi {
        builder.add_string_tag(SamTag::MI, b"99");
    }
    records.push(builder.build());
    create_sorted_bam(&input, records);
    assert_bam_sorted(&input, "template-coordinate", Some("mi"));

    MarkDuplicates::try_parse_from([
        "dedup",
        "-i",
        input.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "--strategy",
        "identity",
        if unmapped { "--include-unmapped" } else { "--include-invalid-umis" },
        "--threads",
        &threads.to_string(),
    ])
    .unwrap()
    .execute("test")
    .unwrap();
    assert_bam_sorted(&output, "template-coordinate", Some("mi"));

    let mut reader = bam::io::Reader::new(fs::File::open(&output).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
    let observed: Vec<_> = records
        .iter()
        .map(|record| {
            let mi = match record.data().get(&Tag::from(SamTag::MI)) {
                Some(Value::String(value)) => Some(value.to_string()),
                None => None,
                other => panic!("unexpected MI tag: {other:?}"),
            };
            (record.name().unwrap().to_string(), mi, record.flags().bits())
        })
        .collect();
    let expected: Vec<_> = expected_records
        .iter()
        .map(|(name, mi, flags)| (name.to_string(), mi.map(str::to_string), *flags))
        .collect();
    assert_eq!(observed, expected);
}

/// Grouping-key equality must not move a pass-through across a true sort coordinate.
#[rstest]
#[case::empty_accepted_first((99, 199), &[], 0, ("RG1", "RG1", None, None), false)]
#[case::empty_passthrough_first((199, 99), &[], 0, ("RG1", "RG1", None, None), true)]
#[case::empty_equal_coordinate((99, 99), &[], 0, ("RG1", "RG1", None, None), true)]
#[case::ordinary_accepted_first((99, 199), &[20 << 4], 0, ("RG1", "RG1", None, None), false)]
#[case::ordinary_passthrough_first((199, 99), &[20 << 4], 0, ("RG1", "RG1", None, None), true)]
#[case::ordinary_equal_coordinate((99, 99), &[20 << 4], 0, ("RG1", "RG1", None, None), true)]
#[case::fully_unmapped((0, 0), &[(1 << 4) | 4, 19 << 4], flags::UNMAPPED, ("RG1", "RG1", Some("AAAAAAAA"), Some("AAAAAAAA")), false)]
#[case::fully_unmapped_reverse((0, 0), &[(1 << 4) | 4, 19 << 4], flags::UNMAPPED | flags::REVERSE, ("RG1", "RG1", None, None), false)]
#[case::fully_unmapped_paired((0, 0), &[(1 << 4) | 4, 19 << 4], flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED | flags::FIRST_SEGMENT, ("RG1", "RG1", None, None), false)]
#[case::empty_library_before_mi((99, 99), &[], 0, ("RG1", "RG2", None, None), false)]
#[case::empty_library_inverse((99, 99), &[], 0, ("RG2", "RG1", None, None), true)]
#[case::empty_cell_before_mi((99, 99), &[], 0, ("RG1", "RG1", Some("AAAAAAAA"), Some("TTTTTTTT")), false)]
#[case::empty_cell_inverse((99, 99), &[], 0, ("RG1", "RG1", Some("TTTTTTTT"), Some("AAAAAAAA")), true)]
fn test_dedup_passthrough_true_sort_coordinates(
    #[case] positions: (i32, i32),
    #[case] cigar: &[u32],
    #[case] passthrough_flags: u16,
    #[case] metadata: (&str, &str, Option<&str>, Option<&str>),
    #[case] passthrough_first: bool,
    #[values(1, 4)] threads: usize,
    #[values(false, true)] verify: bool,
) {
    let (accepted_pos, passthrough_pos) = positions;
    let (accepted_rg, passthrough_rg, accepted_cb, passthrough_cb) = metadata;
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("dedup.bam");
    let metrics_path = dir.path().join("metrics.tsv");
    let header = create_multi_library_header("chr1", 10000);
    let unmapped = passthrough_flags & flags::UNMAPPED != 0;
    let mut accepted = SamBuilder::new();
    accepted
        .read_name(b"fragment")
        .sequence(&[b'A'; 20])
        .qualities(&[40; 20])
        .flags(flags::DUPLICATE)
        .ref_id(0)
        .pos(accepted_pos)
        .mapq(60)
        .cigar_ops(cigar)
        .add_string_tag(SamTag::RX, b"AAAA")
        .add_string_tag(SamTag::RG, accepted_rg.as_bytes())
        .add_string_tag(SamTag::MI, b"88");
    if let Some(cb) = accepted_cb {
        accepted.add_string_tag(SamTag::CB, cb.as_bytes());
    }
    let mut passthrough = SamBuilder::new();
    passthrough
        .read_name(b"name-4")
        .sequence(&[b'A'; 20])
        .qualities(&[40; 20])
        .flags(passthrough_flags | flags::DUPLICATE)
        .ref_id(0)
        .pos(passthrough_pos)
        .mapq(if unmapped { 0 } else { 60 })
        .cigar_ops(if unmapped { &[] } else { cigar })
        .add_string_tag(SamTag::RG, passthrough_rg.as_bytes());
    if unmapped {
        passthrough.add_string_tag(SamTag::RX, b"AAAA");
    }
    if let Some(cb) = passthrough_cb {
        passthrough.add_string_tag(SamTag::CB, cb.as_bytes());
    }
    passthrough.add_string_tag(SamTag::MI, b"99");
    let records = vec![accepted.build(), passthrough.build()];
    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    *expected[0].flags_mut() = noodles::sam::alignment::record::Flags::empty();
    expected[0].data_mut().insert(Tag::from(SamTag::MI), Value::String("0".into()));
    *expected[1].flags_mut() = noodles::sam::alignment::record::Flags::from(passthrough_flags);
    expected[1].data_mut().remove(&Tag::from(SamTag::MI));
    if passthrough_first {
        expected.swap(0, 1);
    }
    let sorted = sort_default_keytypes(dir.path(), &header, &records);
    fs::rename(sorted, &input).unwrap();
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));

    let mut args = vec![
        "dedup",
        "-i",
        input.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "--strategy",
        "identity",
        "--metrics",
        metrics_path.to_str().unwrap(),
        if unmapped { "--include-unmapped" } else { "--include-invalid-umis" },
    ];
    let threads = threads.to_string();
    args.extend(["--threads", &threads]);
    if verify {
        args.push("--verify");
    }
    MarkDuplicates::try_parse_from(args).unwrap().execute("test").unwrap();
    assert_eq!(read_deduped_records(&output), expected);
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));

    let rows: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics_path).unwrap();
    let all = rows.iter().find(|row| row.library == "All Reads").unwrap();
    assert_eq!(
        (all.total_reads, all.total_templates, all.unique_reads, all.unique_templates),
        (2, 2, 2, 2)
    );
    assert_eq!(
        (all.duplicate_reads, all.duplicate_templates, all.passthrough_templates),
        (0, 0, 1)
    );
    assert_eq!(
        (all.passthrough_unmapped, all.passthrough_missing_umi),
        (u64::from(unmapped), u64::from(!unmapped))
    );
}

/// Records with and without a CIGAR can share a coordinate; the pass-through is
/// written before the molecule there, whichever of them has none.
#[rstest]
#[case::empty_accepted((&[][..], &[20 << 4][..]))]
#[case::empty_passthrough((&[20 << 4][..], &[][..]))]
fn test_dedup_mixed_cigar_group_boundary(
    #[case] cigars: (&[u32], &[u32]),
    #[values(false, true)] stale_mi: bool,
    #[values(1, 4)] threads: usize,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let records: Vec<_> =
        [("accepted", cigars.0, Some("AAAA"), "88"), ("pass", cigars.1, None, "99")]
            .into_iter()
            .map(|(name, cigar, umi, mi)| {
                let mut builder = SamBuilder::new();
                builder
                    .read_name(name.as_bytes())
                    .sequence(&[b'A'; 20])
                    .qualities(&[40; 20])
                    .flags(flags::DUPLICATE)
                    .ref_id(0)
                    .pos(99)
                    .mapq(60)
                    .cigar_ops(cigar);
                if let Some(umi) = umi {
                    builder.add_string_tag(SamTag::RX, umi.as_bytes());
                }
                if stale_mi {
                    builder.add_string_tag(SamTag::MI, mi.as_bytes());
                }
                builder.build()
            })
            .collect();
    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    for record in &mut expected {
        *record.flags_mut() = noodles::sam::alignment::record::Flags::empty();
    }
    expected[0].data_mut().insert(Tag::from(SamTag::MI), Value::String("0".into()));
    expected[1].data_mut().remove(&Tag::from(SamTag::MI));
    expected.swap(0, 1);
    // Name/segment ties are intentionally unconstrained by canonical verification.
    write_bam_tc_header_unsorted(&input, &records);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));
    dedup_verify_result(
        &input,
        &output,
        &["--strategy", "identity", "--include-invalid-umis", "--threads", &threads.to_string()],
    )
    .unwrap();
    assert_eq!(read_deduped_records(&output), expected);
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
}

/// A pair with a cell barcode on R1 only has two sort keys. It is written whole at
/// R2's barcode-free one, ahead of a later group's records at R1's key: for an
/// MI-free pair, which sorts before R1, that breaks strict order.
#[rstest]
#[case::later_passthrough(false, None, false)]
#[case::later_molecule(true, Some("1"), true)]
fn test_dedup_one_mate_cell_barcode_order(
    #[case] later_umi: bool,
    #[case] later_mi: Option<&str>,
    #[case] output_is_sorted: bool,
    #[values(1, 4)] threads: usize,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let mate = |name: &str, first: bool, cell: bool, umi: bool| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(
                flags::PAIRED
                    | if first {
                        flags::FIRST_SEGMENT | flags::MATE_REVERSE
                    } else {
                        flags::LAST_SEGMENT | flags::REVERSE
                    },
            )
            .ref_id(0)
            .pos(if first { 99 } else { 199 })
            .mapq(60)
            .cigar_ops(&[20 << 4])
            .mate_ref_id(0)
            .mate_pos(if first { 199 } else { 99 })
            .template_length(if first { 120 } else { -120 })
            .add_string_tag(SamTag::MC, b"20M");
        if cell {
            builder.add_string_tag(SamTag::CB, b"ACGTACGT");
        }
        if umi {
            builder.add_string_tag(SamTag::RX, b"AAAA");
        }
        builder.build()
    };
    // Canonical input: R2's barcode-free key sorts first; the rest tie.
    let records = vec![
        mate("one-mate-cell", false, false, true),
        mate("one-mate-cell", true, true, true),
        mate("later", true, true, later_umi),
        mate("later", false, true, later_umi),
    ];
    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    for (index, record) in expected.iter_mut().enumerate() {
        let mi = if index < 2 { Some("0") } else { later_mi };
        if let Some(mi) = mi {
            record.data_mut().insert(Tag::from(SamTag::MI), Value::String(mi.into()));
        }
    }
    write_bam_tc_header_unsorted(&input, &records);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));
    dedup_verify_result(
        &input,
        &output,
        &["--strategy", "identity", "--include-invalid-umis", "--threads", &threads.to_string()],
    )
    .unwrap();
    assert_eq!(read_deduped_records(&output), expected);
    if output_is_sorted {
        assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
    }
}

/// The later-pass-through case of `test_dedup_one_mate_cell_barcode_order` across
/// a batch boundary: 63 UMI-free pairs fill the first 64-group batch, so the
/// one-mate-barcode pair's group is its last and the pass-through is in the next.
#[rstest]
fn test_dedup_order_across_a_batch_boundary(#[values(1, 4)] threads: usize) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let mate = |name: &str, start: i32, first: bool, cell: bool, umi: bool| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(
                flags::PAIRED
                    | if first {
                        flags::FIRST_SEGMENT | flags::MATE_REVERSE
                    } else {
                        flags::LAST_SEGMENT | flags::REVERSE
                    },
            )
            .ref_id(0)
            .pos(if first { start } else { start + 100 })
            .mapq(60)
            .cigar_ops(&[20 << 4])
            .mate_ref_id(0)
            .mate_pos(if first { start + 100 } else { start })
            .template_length(if first { 120 } else { -120 })
            .add_string_tag(SamTag::MC, b"20M");
        if cell {
            builder.add_string_tag(SamTag::CB, b"ACGTACGT");
        }
        if umi {
            builder.add_string_tag(SamTag::RX, b"AAAA");
        }
        builder.build()
    };
    let mut records: Vec<_> = (0..63)
        .flat_map(|start| {
            let name = format!("filler-{start}");
            [true, false].map(|first| mate(&name, start, first, false, false))
        })
        .collect();
    records.extend([
        mate("one-mate-cell", 99, false, false, true),
        mate("one-mate-cell", 99, true, true, true),
        mate("later", 99, true, true, false),
        mate("later", 99, false, true, false),
    ]);
    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    for record in &mut expected[126..128] {
        record.data_mut().insert(Tag::from(SamTag::MI), Value::String("0".into()));
    }
    write_bam_tc_header_unsorted(&input, &records);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));
    dedup_verify_result(
        &input,
        &output,
        &["--strategy", "identity", "--include-invalid-umis", "--threads", &threads.to_string()],
    )
    .unwrap();
    assert_eq!(read_deduped_records(&output), expected);
}

/// A header with read group `named` in `LB:unknown` and `absent` with no `LB`:
/// one library to `dedup`, two to the sort, which puts `absent` first.
fn library_named_unknown_header() -> noodles::sam::Header {
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::{Map, map::ReadGroup};

    let mut header = create_minimal_header("chr1", 10000);
    let named = Map::<ReadGroup>::builder().insert(rg_tag::LIBRARY, "unknown").build().unwrap();
    header.read_groups_mut().insert("named".into(), named);
    header.read_groups_mut().insert("absent".into(), Map::<ReadGroup>::default());
    header
}

/// A pair at `chr1:100-219` for `test_dedup_keeps_molecules_whole`.
struct KeyedPair {
    name: &'static str,
    read_group: &'static str,
    umi: &'static str,
    /// Whether R1 is at the left end, else R2.
    left_first: bool,
    /// Whether the left read has a cell barcode; the right read never does.
    left_cell: bool,
    qual: u8,
}

impl KeyedPair {
    const fn new(name: &'static str, read_group: &'static str, umi: &'static str) -> Self {
        Self { name, read_group, umi, left_first: true, left_cell: false, qual: 40 }
    }

    fn records(&self) -> [RawRecord; 2] {
        [true, false].map(|left| {
            let segment =
                if left == self.left_first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
            let strands = if left { flags::MATE_REVERSE } else { flags::REVERSE };
            let mut builder = SamBuilder::new();
            builder
                .read_name(self.name.as_bytes())
                .sequence(&[b'A'; 20])
                .qualities(&[self.qual; 20])
                .flags(flags::PAIRED | segment | strands)
                .ref_id(0)
                .pos(if left { 99 } else { 199 })
                .mapq(60)
                .cigar_ops(&[20 << 4])
                .mate_ref_id(0)
                .mate_pos(if left { 199 } else { 99 })
                .template_length(if left { 120 } else { -120 })
                .add_string_tag(SamTag::MC, b"20M")
                .add_string_tag(SamTag::RX, self.umi.as_bytes())
                .add_string_tag(SamTag::RG, self.read_group.as_bytes());
            if left && self.left_cell {
                builder.add_string_tag(SamTag::CB, b"ACGTACGT");
            }
            builder.build()
        })
    }
}

/// Consensus callers read a molecule as consecutive records, so records with one
/// `MI`, and both strands of a duplex molecule, stay together even when their
/// sort keys differ and another molecule sorts between them. Removing duplicates
/// can leave such a molecule with one key, which then orders it.
#[rstest]
#[case::two_libraries(
    &[
        KeyedPair::new("t1", "absent", "AAAA"),
        KeyedPair::new("t2", "absent", "CCCC"),
        KeyedPair::new("t3", "named", "AAAA"),
        KeyedPair::new("t4", "named", "CCCC"),
    ],
    &["--strategy", "identity"],
    &[("t1", "0"), ("t3", "0"), ("t2", "1"), ("t4", "1")],
    false
)]
#[case::one_mate_cell_barcode(
    &[
        KeyedPair { left_cell: true, ..KeyedPair::new("split", "absent", "AAAA") },
        KeyedPair::new("other", "absent", "CCCC"),
    ],
    &["--strategy", "identity"],
    &[("split", "0"), ("other", "1")],
    false
)]
#[case::duplex_strands_in_two_libraries(
    &[
        KeyedPair::new("t1", "absent", "AAAA-CCCC"),
        KeyedPair::new("t2", "absent", "GGGG-TTTT"),
        KeyedPair { left_first: false, ..KeyedPair::new("t3", "named", "CCCC-AAAA") },
        KeyedPair { left_first: false, ..KeyedPair::new("t4", "named", "TTTT-GGGG") },
    ],
    &["--strategy", "paired"],
    &[("t1", "0/A"), ("t3", "0/B"), ("t2", "1/A"), ("t4", "1/B")],
    false
)]
#[case::duplicates_removed(
    &[
        KeyedPair { qual: 30, ..KeyedPair::new("t1", "absent", "AAAA") },
        KeyedPair::new("t2", "absent", "CCCC"),
        KeyedPair::new("t3", "named", "AAAA"),
        KeyedPair { qual: 30, ..KeyedPair::new("t4", "named", "CCCC") },
    ],
    &["--strategy", "identity", "--remove-duplicates"],
    &[("t2", "1"), ("t3", "0")],
    true
)]
fn test_dedup_keeps_molecules_whole(
    #[case] pairs: &[KeyedPair],
    #[case] args: &[&str],
    #[case] expected_pairs: &[(&str, &str)],
    #[case] output_is_sorted: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("output.bam");
    let records: Vec<_> = pairs.iter().flat_map(KeyedPair::records).collect();
    let input = sort_default_keytypes(dir.path(), &library_named_unknown_header(), &records);
    dedup_verify_result(&input, &output, &[args, &["--threads", threads]].concat()).unwrap();

    let written: Vec<_> = read_deduped_records(&output)
        .iter()
        .map(|record| {
            let Some(Value::String(mi)) = record.data().get(&Tag::from(SamTag::MI)) else {
                panic!("every record has a string MI: {record:?}");
            };
            (record.name().unwrap().to_string(), mi.to_string())
        })
        .collect();
    // Both reads of each pair, in the order the pairs are written.
    let expected: Vec<_> = expected_pairs
        .iter()
        .flat_map(|(name, mi)| {
            [(name.to_string(), mi.to_string()), (name.to_string(), mi.to_string())]
        })
        .collect();
    assert_eq!(written, expected);
    if output_is_sorted {
        assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
    }
}

/// Dedup groups an `LB:unknown` read group with one that has no `LB`, but the
/// sort orders them as two libraries, so molecule order alone would misorder them.
#[rstest]
fn test_dedup_library_named_unknown_order(#[values(1, 4)] threads: usize) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let header = library_named_unknown_header();

    // `left_first` picks which segment lies at the left end. The pair whose R1
    // is on the reverse strand gets the lower molecule ID.
    let pair = |name: &str, rg: &str, left_first: bool| {
        [true, false].map(|left| {
            let segment =
                if left == left_first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
            let mut builder = SamBuilder::new();
            builder
                .read_name(name.as_bytes())
                .sequence(&[b'A'; 20])
                .qualities(&[40; 20])
                .flags(
                    flags::PAIRED
                        | segment
                        | if left { flags::MATE_REVERSE } else { flags::REVERSE },
                )
                .ref_id(0)
                .pos(if left { 99 } else { 199 })
                .mapq(60)
                .cigar_ops(&[20 << 4])
                .mate_ref_id(0)
                .mate_pos(if left { 199 } else { 99 })
                .template_length(if left { 120 } else { -120 })
                .add_string_tag(SamTag::MC, b"20M")
                .add_string_tag(SamTag::RX, b"AAAA")
                .add_string_tag(SamTag::RG, rg.as_bytes());
            builder.build()
        })
    };
    let records = [pair("first", "absent", true), pair("second", "named", false)].concat();
    let mut writer = bam::io::Writer::new(fs::File::create(&input).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, &to_record_buf(record)).unwrap();
    }
    writer.try_finish().unwrap();
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));

    dedup_verify_result(
        &input,
        &output,
        &["--strategy", "identity", "--threads", &threads.to_string()],
    )
    .unwrap();

    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    for (record, mi) in expected.iter_mut().zip(["1", "1", "0", "0"]) {
        record.data_mut().insert(Tag::from(SamTag::MI), Value::String(mi.into()));
    }
    // Dedup writes R1 before R2; the two tie in template-coordinate order.
    expected.swap(2, 3);
    assert_eq!(read_deduped_records(&output), expected);
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
}

/// A mapped read without a CIGAR is deduplicated at its alignment start, exactly
/// as an unclipped read is: a duplicate shares both its position and its UMI.
#[rstest]
#[case::same_umi_elsewhere("AAAA", &["0", "1", "1"], &[0, 0, flags::DUPLICATE], 1)]
#[case::other_umi_elsewhere("CCCC", &["0", "1", "1"], &[0, 0, flags::DUPLICATE], 1)]
fn test_dedup_without_a_cigar_uses_the_alignment_start(
    #[case] early_umi: &str,
    #[case] expected_mis: &[&str],
    #[case] expected_flags: &[u16],
    #[case] expected_duplicates: u64,
    #[values(&[], &[20 << 4])] cigar: &[u32],
    #[values(1, 4)] threads: usize,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let metrics = dir.path().join("metrics.tsv");
    let records: Vec<_> = [
        ("early", 49, Some(early_umi), 30),
        ("representative", 99, Some("AAAA"), 40),
        ("representative-duplicate", 99, Some("AAAA"), 30),
        ("pass", 299, None, 30),
    ]
    .into_iter()
    .map(|(name, pos, umi, qual)| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[qual; 20])
            .flags(0)
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .cigar_ops(cigar);
        if let Some(umi) = umi {
            builder.add_string_tag(SamTag::RX, umi.as_bytes());
        }
        builder.build()
    })
    .collect();
    let mut expected: Vec<_> = records.iter().map(to_record_buf).collect();
    for ((record, mi), flag) in expected.iter_mut().zip(expected_mis).zip(expected_flags) {
        record.data_mut().insert(Tag::from(SamTag::MI), Value::String((*mi).into()));
        *record.flags_mut() = noodles::sam::alignment::record::Flags::from(*flag);
    }
    create_sorted_bam(&input, records);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));
    dedup_verify_result(
        &input,
        &output,
        &[
            "--strategy",
            "identity",
            "--include-invalid-umis",
            "--threads",
            &threads.to_string(),
            "--metrics",
            metrics.to_str().unwrap(),
        ],
    )
    .unwrap();
    assert_eq!(read_deduped_records(&output), expected);
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
    let rows: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    let all = rows.iter().find(|row| row.library == "All Reads").unwrap();
    assert_eq!((all.total_reads, all.total_templates, all.passthrough_missing_umi), (4, 4, 1));
    assert_eq!(
        (all.duplicate_reads, all.duplicate_templates),
        (expected_duplicates, expected_duplicates)
    );
    assert_eq!(
        (all.unique_reads, all.unique_templates),
        (4 - expected_duplicates, 4 - expected_duplicates)
    );
}

/// Verification permits name/segment interleaving at an equal true coordinate.
#[rstest]
#[case::interleaved(&[0, 2, 1, 3], 2)]
#[case::qname_grouped(&[0, 1, 2, 3], 2)]
fn test_dedup_unresolved_interleaved_templates(
    #[case] input_order: &[usize],
    #[case] expected_templates: u64,
    #[values(1, 4)] threads: usize,
    #[values(false, true)] placed: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let metrics = dir.path().join("metrics.tsv");
    let records: Vec<_> = [b"first".as_slice(), b"second".as_slice()]
        .into_iter()
        .flat_map(|name| {
            [flags::FIRST_SEGMENT, flags::LAST_SEGMENT].into_iter().map(move |segment| {
                let mut builder = SamBuilder::new();
                builder
                    .read_name(name)
                    .sequence(&[b'A'; 20])
                    .qualities(&[30; 20])
                    .ref_id(if placed { 0 } else { -1 })
                    .pos(if placed { 0 } else { -1 })
                    .flags(flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED | segment);
                builder.build()
            })
        })
        .collect();
    let interleaved: Vec<_> = input_order.iter().map(|&index| records[index].clone()).collect();
    write_bam_tc_header_unsorted(&input, &interleaved);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));
    dedup_verify_result(
        &input,
        &output,
        &[
            "--include-unmapped",
            "--threads",
            &threads.to_string(),
            "--metrics",
            metrics.to_str().unwrap(),
        ],
    )
    .unwrap();
    assert_eq!(
        read_deduped_records(&output),
        records.iter().map(to_record_buf).collect::<Vec<_>>()
    );
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
    let rows: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    let all = rows.iter().find(|row| row.library == "All Reads").unwrap();
    assert_eq!(
        (all.total_reads, all.total_templates, all.passthrough_templates),
        (4, expected_templates, expected_templates)
    );
}

/// Fully unmapped pairs are counted once each, however many there are and whether or not a
/// pair's reads are adjacent, and reach the output only under `--include-unmapped`.
#[rstest]
#[case::rejected(&[], (5000, 0))]
#[case::included(&["--include-unmapped"], (0, 5000))]
fn test_dedup_counts_many_fully_unmapped_pairs_once(
    #[case] args: &[&str],
    #[case] expected_filtered_and_passthrough: (u64, u64),
    #[values(false, true)] interleaved: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let metrics = dir.path().join("metrics.tsv");
    let read = |name: String, segment: u16| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[30; 20])
            .flags(flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED | segment)
            .add_string_tag(SamTag::RX, b"ACGTACGT");
        builder.build()
    };
    // Interleaved, the pairs come two at a time: R1, R1, R2, R2.
    let order: [(usize, u16); 4] = if interleaved {
        [
            (0, flags::FIRST_SEGMENT),
            (1, flags::FIRST_SEGMENT),
            (0, flags::LAST_SEGMENT),
            (1, flags::LAST_SEGMENT),
        ]
    } else {
        [
            (0, flags::FIRST_SEGMENT),
            (0, flags::LAST_SEGMENT),
            (1, flags::FIRST_SEGMENT),
            (1, flags::LAST_SEGMENT),
        ]
    };
    let records: Vec<_> = (0..5000)
        .step_by(2)
        .flat_map(|i| order.map(|(offset, segment)| read(format!("u{:04}", i + offset), segment)))
        .collect();
    write_bam_tc_header_unsorted(&input, &records);

    let mut all_args = vec!["--threads", threads, "--metrics", metrics.to_str().unwrap()];
    all_args.extend(args);
    dedup_verify_result(&input, &output, &all_args).unwrap();

    let rows: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    let all = rows.iter().find(|row| row.library == "All Reads").unwrap();
    assert_eq!(
        (all.filtered_unmapped, all.passthrough_templates),
        expected_filtered_and_passthrough
    );
    let names: Vec<String> = match expected_filtered_and_passthrough.1 {
        0 => Vec::new(),
        _ => (0..5000).map(|i| format!("u{i:04}")).collect(),
    };
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    assert_records_written(&input, &output, pair_identities(&names), |_| true);
}

/// An unmapped read whose mate is flagged mapped, but has no position, sorts before the fully
/// unmapped reads although it is grouped with them. Sorted input holding one is accepted.
#[rstest]
fn test_dedup_accepts_a_sorted_unmapped_read_with_an_unplaced_mapped_mate(
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let metrics = dir.path().join("metrics.tsv");
    let read = |name: &str, flags: u16| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[30; 20])
            .flags(flags::PAIRED | flags::UNMAPPED | flags)
            .add_string_tag(SamTag::RX, b"ACGTACGT");
        builder.build()
    };
    let mut records = vec![read("odd", flags::FIRST_SEGMENT)];
    for i in 0..5000 {
        for segment in [flags::FIRST_SEGMENT, flags::LAST_SEGMENT] {
            records.push(read(&format!("u{i:04}"), flags::MATE_UNMAPPED | segment));
        }
    }
    write_bam_tc_header_unsorted(&input, &records);
    assert_bam_sorted(&input, "template-coordinate", None);

    let args = ["--threads", threads, "--metrics", metrics.to_str().unwrap()];
    dedup_verify_result(&input, &output, &args).unwrap();
    let rows: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    let all = rows.iter().find(|row| row.library == "All Reads").unwrap();
    assert_eq!(all.filtered_unmapped, 5001);
}

/// `(queryname, segment)` naming one record of a template: segment 2 for R2, else 1.
type RecordIdentity = (String, u8);

/// The [`RecordIdentity`] of a raw BAM record.
fn record_identity(raw: &[u8]) -> RecordIdentity {
    let name = String::from_utf8(fgumi_raw_bam::RawRecordView::new(raw).read_name().to_vec())
        .expect("UTF-8 name");
    let segment = if fgumi_raw_bam::RawRecordView::new(raw).flags() & flags::LAST_SEGMENT != 0 {
        2
    } else {
        1
    };
    (name, segment)
}

/// The R1 and R2 identities of each named template.
fn pair_identities(names: &[&str]) -> Vec<RecordIdentity> {
    names.iter().flat_map(|n| [(n.to_string(), 1), (n.to_string(), 2)]).collect()
}

/// Asserts the exact record set `dedup` wrote to `output_bam`, read from `input_bam`.
///
/// The multiset of `(queryname, segment)` pairs written must equal `expected` (so output
/// that repeats R1 and drops R2 fails), and every written record whose name satisfies
/// `is_passthrough` must be byte-identical to its input record except for the two changes
/// a pass-through may make: the duplicate flag cleared and any `MI` tag removed.
fn assert_records_written(
    input_bam: &Path,
    output_bam: &Path,
    mut expected: Vec<RecordIdentity>,
    is_passthrough: impl Fn(&str) -> bool,
) {
    let (_, input) = read_raw(input_bam);
    let (_, output) = read_raw(output_bam);

    let mut written: Vec<RecordIdentity> = output.iter().map(|r| record_identity(r)).collect();
    written.sort();
    expected.sort();
    assert_eq!(written, expected, "(queryname, segment) records written");

    let input_by_identity: BTreeMap<RecordIdentity, &Vec<u8>> =
        input.iter().map(|r| (record_identity(r), r)).collect();
    for record in &output {
        let identity = record_identity(record);
        if !is_passthrough(&identity.0) {
            continue;
        }
        let mut expected_bytes = RawRecord::from(input_by_identity[&identity].clone());
        let cleared = expected_bytes.flags() & !flags::DUPLICATE;
        expected_bytes.set_flags(cleared);
        fgumi_raw_bam::remove_tag(expected_bytes.as_mut_vec(), SamTag::MI);
        assert_eq!(
            record.as_slice(),
            expected_bytes.as_ref(),
            "pass-through record {identity:?} must match its input but for the duplicate flag and MI"
        );
    }
}

/// `--include-invalid-umis` emits templates the filter would drop only for their UMI
/// untouched, while the default drops them. Input is 3 mapped duplicate pairs (6 reads),
/// one pair at the *same* position whose UMI contains an N, and one pair elsewhere with
/// no `RX` tag at all (2 reads each). The default keeps the 6 duplicate-group reads; the
/// flag keeps all 10, without marking or MI-tagging the 4 invalid-UMI reads and without
/// changing how the duplicate group is marked — also under `--remove-duplicates`, which
/// drops the 4 duplicate reads but keeps the pass-throughs.
#[rstest]
#[case::default_drops_invalid_umis(false, false, 6, 0, (0, 0), (1, 1), 4)]
#[case::include_invalid_umis_keeps(true, false, 10, 4, (1, 1), (0, 0), 4)]
#[case::include_invalid_umis_remove_duplicates(true, true, 6, 4, (1, 1), (0, 0), 0)]
fn test_dedup_include_invalid_umis(
    #[case] include_invalid_umis: bool,
    #[case] remove_duplicates: bool,
    #[case] expected_total: usize,
    #[case] expected_invalid_umi_reads: usize,
    #[case] expected_passthrough_ns_and_missing_umi: (u64, u64),
    #[case] expected_filtered_ns_and_missing_umi: (u64, u64),
    #[case] expected_duplicate_reads_written: usize,
) {
    use noodles::sam::alignment::record_buf::RecordBuf;

    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_duplicate_group("nUmi", "ACGTNCGT", 1, 100));
    records.extend(create_duplicate_group_inner(
        "noUmi",
        "",
        1,
        500,
        DuplicateGroupOptions { omit_umi: true, ..Default::default() },
    ));
    create_sorted_bam(&input_bam, records);

    // The duplicate group's representative under the default options, the reference every
    // case's retained representative is compared with.
    let reference_bam = temp_dir.path().join("reference.bam");
    MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        reference_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args")
    .execute("fgumi dedup")
    .expect("reference dedup failed");
    let (_, reference_records) = read_raw(&reference_bam);
    let reference_representative: BTreeSet<String> = reference_records
        .iter()
        .filter(|r| fgumi_raw_bam::RawRecordView::new(r).flags() & flags::DUPLICATE == 0)
        .map(|r| record_identity(r).0)
        .filter(|name| name.starts_with("dup1_"))
        .collect();
    assert_eq!(reference_representative.len(), 1, "{reference_representative:?}");

    let mut args: Vec<String> = vec![
        "dedup".into(),
        "--input".into(),
        input_bam.to_str().unwrap().into(),
        "--output".into(),
        output_bam.to_str().unwrap().into(),
        "--strategy".into(),
        "identity".into(),
        "--compression-level".into(),
        "1".into(),
        "--metrics".into(),
        metrics_path.to_str().unwrap().into(),
    ];
    if include_invalid_umis {
        args.push("--include-invalid-umis".into());
    }
    if remove_duplicates {
        args.push("--remove-duplicates".into());
    }
    let cmd = MarkDuplicates::try_parse_from(&args).expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let out_header = reader.read_header().unwrap();

    let mi_tag = Tag::from(SamTag::MI);
    let mut total = 0usize;
    let mut invalid_umi_reads = 0usize;
    let mut duplicate_reads = 0usize;
    let mut dup1_names_with_mi = BTreeSet::new();
    let mut dup1_representative = BTreeSet::new();
    for result in reader.record_bufs(&out_header) {
        let record: RecordBuf = result.expect("read record");
        total += 1;
        let name = record.name().map(ToString::to_string).unwrap_or_default();
        let is_duplicate = record.flags().is_duplicate();
        duplicate_reads += usize::from(is_duplicate);
        let has_mi = matches!(record.data().get(&mi_tag), Some(Value::String(_)));
        if name.starts_with("dup1_") {
            assert!(has_mi, "deduplicated read {name} must carry an MI tag");
            if !is_duplicate {
                dup1_representative.insert(name.clone());
            }
            dup1_names_with_mi.insert(name);
        } else {
            invalid_umi_reads += 1;
            // Pass-through reads are emitted untouched: never duplicate-marked, never MI-tagged.
            assert!(!is_duplicate, "invalid-UMI pass-through read {name} must not be marked");
            assert!(!has_mi, "invalid-UMI pass-through read {name} must not carry an MI tag");
        }
    }

    assert_eq!(total, expected_total, "unexpected output record count");
    assert_eq!(invalid_umi_reads, expected_invalid_umi_reads, "unexpected invalid-UMI reads");
    assert_eq!(duplicate_reads, expected_duplicate_reads_written, "unexpected duplicate reads");
    // The duplicate group is one molecule either way: the N-UMI pair at the same position
    // neither joins it nor changes which template represents it.
    let expected_dup1_templates = if remove_duplicates { 1 } else { 3 };
    assert_eq!(dup1_names_with_mi.len(), expected_dup1_templates, "{dup1_names_with_mi:?}");
    assert_eq!(dup1_representative, reference_representative, "duplicate-group representative");

    // Exactly R1 and R2 of each expected template are written, and each pass-through record
    // is its input record but for the duplicate flag and MI.
    let mut expected_templates: Vec<&str> = if remove_duplicates {
        reference_representative.iter().map(String::as_str).collect()
    } else {
        vec!["dup1_0", "dup1_1", "dup1_2"]
    };
    if include_invalid_umis {
        expected_templates.extend(["nUmi_0", "noUmi_0"]);
    }
    assert_records_written(&input_bam, &output_bam, pair_identities(&expected_templates), |n| {
        !n.starts_with("dup1_")
    });

    // Each invalid-UMI template is accounted in exactly one column: passed through under
    // its UMI reason with the flag, or filtered under that reason without it.
    let rows: Vec<DeduplicationMetrics> =
        DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
    let metrics = rows.first().expect("one metrics row");
    let (expected_passthrough_ns, expected_passthrough_missing) =
        expected_passthrough_ns_and_missing_umi;
    let expected_passthrough = expected_passthrough_ns + expected_passthrough_missing;
    assert_eq!(
        (metrics.passthrough_ns_in_umi, metrics.passthrough_missing_umi),
        expected_passthrough_ns_and_missing_umi,
        "(passthrough_ns_in_umi, passthrough_missing_umi)"
    );
    assert_eq!(metrics.passthrough_umi_too_short, 0, "passthrough_umi_too_short");
    assert_eq!(metrics.passthrough_unmapped, 0, "--include-unmapped column must be untouched");
    assert_eq!(metrics.passthrough_templates, expected_passthrough, "passthrough_templates");
    assert_eq!(
        (metrics.filtered_ns_in_umi, metrics.filtered_missing_umi),
        expected_filtered_ns_and_missing_umi,
        "(filtered_ns_in_umi, filtered_missing_umi)"
    );
    // Duplicate marking of the mapped group is identical in every mode: 1 of 3 kept.
    assert_eq!(metrics.duplicate_templates, 2, "duplicate_templates");
    assert_eq!(metrics.duplicate_reads, 4, "duplicate_reads");
    // Pass-throughs count as unique, so input templates still reconcile.
    assert_eq!(metrics.filtered_templates + metrics.total_templates, 5, "{metrics:?}");
    assert_eq!(metrics.unique_templates, 1 + expected_passthrough, "unique_templates");

    // The two invalid-UMI pairs are mapped, so as pass-throughs they enter the Picard
    // pair units as examined, non-duplicate pairs: `mapped_pairs` goes from 3 to 5 while
    // `duplicate_pairs` stays 2, so `percent_duplication` drops from 4/6 to 4/10 and the
    // library-size estimate is taken over 5 pairs (3 unique) instead of 3 (1 unique).
    let (expected_mapped_pairs, expected_percent_duplication) =
        if include_invalid_umis { (5, 4.0 / 10.0) } else { (3, 4.0 / 6.0) };
    assert_eq!(metrics.mapped_pairs, expected_mapped_pairs, "mapped_pairs");
    assert_eq!(metrics.duplicate_pairs, 2, "duplicate_pairs");
    assert!(
        (metrics.percent_duplication - expected_percent_duplication).abs() < 1e-4,
        "percent_duplication: {metrics:?}"
    );
    assert_eq!(
        metrics.estimated_library_size,
        fgumi_metrics::library_size::estimate_library_size(
            expected_mapped_pairs,
            expected_mapped_pairs - 2
        ),
        "estimated_library_size"
    );
}

/// Every pass-through reason is counted in its own `passthrough_*` column, the columns sum
/// to `passthrough_templates`, and each problem template lands in exactly one of its
/// `passthrough_*` or `filtered_*` column. Input is 3 mapped duplicate pairs plus one pair
/// each with an N in the UMI, no `RX` tag, a UMI shorter than `--min-umi-length 8`, and no
/// mapped read. Expected tuples are `(unmapped, missing_umi, ns_in_umi, umi_too_short)`.
#[rstest]
#[case::neither_flag(false, false, 6, (0, 0, 0, 0), (1, 1, 1, 1))]
#[case::include_unmapped(true, false, 8, (1, 0, 0, 0), (0, 1, 1, 1))]
#[case::include_invalid_umis(false, true, 12, (0, 1, 1, 1), (1, 0, 0, 0))]
#[case::both_flags(true, true, 14, (1, 1, 1, 1), (0, 0, 0, 0))]
fn test_dedup_passthrough_reason_columns(
    #[case] include_unmapped: bool,
    #[case] include_invalid_umis: bool,
    #[case] expected_reads_written: usize,
    #[case] expected_passthrough: (u64, u64, u64, u64),
    #[case] expected_filtered: (u64, u64, u64, u64),
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_duplicate_group("nUmi", "ACGTNCGT", 1, 100));
    records.extend(create_duplicate_group_inner(
        "noUmi",
        "",
        1,
        500,
        DuplicateGroupOptions { omit_umi: true, ..Default::default() },
    ));
    records.extend(create_duplicate_group("shortUmi", "ACGT", 1, 700));
    records.extend(create_unmapped_pair("unmapped1", "TGCATGCA"));
    create_sorted_bam(&input_bam, records);

    let mut args: Vec<String> = vec![
        "dedup".into(),
        "--input".into(),
        input_bam.to_str().unwrap().into(),
        "--output".into(),
        output_bam.to_str().unwrap().into(),
        "--strategy".into(),
        "identity".into(),
        "--compression-level".into(),
        "1".into(),
        "--min-umi-length".into(),
        "8".into(),
        "--metrics".into(),
        metrics_path.to_str().unwrap().into(),
    ];
    if include_unmapped {
        args.push("--include-unmapped".into());
    }
    if include_invalid_umis {
        args.push("--include-invalid-umis".into());
    }
    let cmd = MarkDuplicates::try_parse_from(&args).expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let out_header = reader.read_header().unwrap();
    let mi_tag = Tag::from(SamTag::MI);
    let mut reads_written = 0usize;
    let mut names_written = BTreeSet::new();
    for result in reader.record_bufs(&out_header) {
        let record = result.expect("read record");
        reads_written += 1;
        let name = record.name().map(ToString::to_string).unwrap_or_default();
        if !name.starts_with("dup1_") {
            // Every template outside the duplicate group is a pass-through.
            assert!(!record.flags().is_duplicate(), "pass-through read {name} must not be marked");
            assert!(
                record.data().get(&mi_tag).is_none(),
                "pass-through read {name} must not carry an MI tag"
            );
        }
        names_written.insert(name);
    }
    assert_eq!(reads_written, expected_reads_written, "unexpected output record count");

    // Each flag adds exactly the templates it routes, and no other.
    let mut expected_names: BTreeSet<String> =
        ["dup1_0", "dup1_1", "dup1_2"].into_iter().map(String::from).collect();
    if include_unmapped {
        expected_names.insert("unmapped1".to_string());
    }
    if include_invalid_umis {
        expected_names.extend(["nUmi_0", "noUmi_0", "shortUmi_0"].map(String::from));
    }
    assert_eq!(names_written, expected_names, "templates written");
    let expected_names: Vec<&str> = expected_names.iter().map(String::as_str).collect();
    assert_records_written(&input_bam, &output_bam, pair_identities(&expected_names), |n| {
        !n.starts_with("dup1_")
    });

    let rows: Vec<DeduplicationMetrics> =
        DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
    let metrics = rows.first().expect("one metrics row");
    let passthrough = (
        metrics.passthrough_unmapped,
        metrics.passthrough_missing_umi,
        metrics.passthrough_ns_in_umi,
        metrics.passthrough_umi_too_short,
    );
    let filtered = (
        metrics.filtered_unmapped,
        metrics.filtered_missing_umi,
        metrics.filtered_ns_in_umi,
        metrics.filtered_umi_too_short,
    );
    assert_eq!(passthrough, expected_passthrough, "per-reason passthrough_* columns");
    assert_eq!(filtered, expected_filtered, "per-reason filtered_* columns");

    // `passthrough_templates` totals the per-reason columns, as `filtered_templates` does.
    let (unmapped, missing_umi, ns_in_umi, umi_too_short) = passthrough;
    let passthrough_total = unmapped + missing_umi + ns_in_umi + umi_too_short;
    assert_eq!(metrics.passthrough_templates, passthrough_total, "{metrics:?}");
    let (f_unmapped, f_missing_umi, f_ns_in_umi, f_umi_too_short) = filtered;
    assert_eq!(
        metrics.filtered_templates,
        f_unmapped + f_missing_umi + f_ns_in_umi + f_umi_too_short,
        "{metrics:?}"
    );

    // Pass-throughs count as surviving, unique templates, so the 7 input templates
    // reconcile as filtered + total.
    assert_eq!(metrics.filtered_templates + metrics.total_templates, 7, "{metrics:?}");
    assert_eq!(metrics.total_templates, 3 + passthrough_total, "total_templates");
    assert_eq!(metrics.unique_templates, 1 + passthrough_total, "unique_templates");
    assert_eq!(metrics.duplicate_templates, 2, "duplicate_templates");
}

/// Create a secondary alignment for `name` with no `tc` tag.
///
/// `ref_id`/`pos` of `None` leave it unplaced, so it travels in the same
/// template-coordinate group as an unmapped primary pair of the same name.
fn create_secondary_without_tc(name: &str, umi: &str, placed: bool) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::PAIRED | flags::SECONDARY | flags::FIRST_SEGMENT)
        .add_string_tag(SamTag::RX, umi.as_bytes());
    if placed {
        // Same coordinate as `create_duplicate_group`'s R1, so it travels in that
        // template's position group.
        b.ref_id(0).pos(99).mapq(60).cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 8)]);
    } else {
        b.flags(flags::PAIRED | flags::SECONDARY | flags::FIRST_SEGMENT | flags::UNMAPPED);
    }
    b.build()
}

/// A secondary/supplementary read with no `tc` tag is a hard failure, and
/// `--include-unmapped` must not be a way around it.
///
/// `template_is_unmapped_passthrough` decides on the primary `r1`/`r2` alone, so a
/// template whose primaries are both unmapped is routed to the pass-through partition
/// carrying whatever non-primary records came with it. Those records are still counted
/// as `secondary_reads`/`supplementary_reads`, so if the pass-through loop skipped the
/// `tc` check, `--include-unmapped` would report the read and waive the failure that
/// the same read triggers on any other template.
///
/// The failed command writes no metrics files and leaves an earlier run's files alone.
#[rstest]
#[case::passthrough_template("unmapped1", false)]
#[case::filtered_template("dup1_0", true)]
fn test_dedup_missing_tc_fails_on_every_template(
    #[case] name: &str,
    #[case] placed: bool,
    #[values(false, true)] existing: bool,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_unmapped_pair("unmapped1", "TGCATGCA"));
    records.push(create_secondary_without_tc(name, "TGCATGCA", placed));
    create_sorted_bam(&input_bam, records);
    let files = ["metrics.txt", "sizes.txt", "ladder.txt"].map(|name| temp_dir.path().join(name));
    if existing {
        for file in &files {
            fs::write(file, "from an earlier run").unwrap();
        }
    }

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--include-unmapped",
        "--metrics",
        utf8_path(&files[0]),
        "--family-size-histogram",
        utf8_path(&files[1]),
        "--duplication-ladder",
        utf8_path(&files[2]),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");

    let err = cmd.execute("fgumi dedup").expect_err("a tc-less secondary read must fail dedup");
    assert!(
        err.to_string().contains("missing the `tc` tag"),
        "expected the tc-tag failure, got: {err}"
    );
    for file in &files {
        let content = file.exists().then(|| fs::read_to_string(file).unwrap());
        let expected = existing.then(|| "from an earlier run".to_string());
        assert_eq!(content, expected, "{}", file.display());
    }
}

/// Mark a record as a duplicate and give it a stale `MI` tag, as an input that has already
/// been through a duplicate marker would carry.
fn with_stale_dedup_state(mut record: RawRecord) -> RawRecord {
    let stale_flags = record.flags() | flags::DUPLICATE;
    record.set_flags(stale_flags);
    fgumi_raw_bam::update_string_tag(record.as_mut_vec(), SamTag::MI, b"stale");
    record
}

/// Pass-through templates (`--include-unmapped` and `--include-invalid-umis`) whose input
/// records are already duplicate-flagged and carry an `MI` tag are written with the flag
/// cleared and the `MI` removed, so a stale flag can neither drop them under
/// `--remove-duplicates` nor count them as duplicates in the metrics.
///
/// Input is 3 mapped duplicate pairs, plus a mapped pair with no `RX` tag and a fully
/// unmapped pair, both with every record flagged 0x400 and tagged `MI:Z:stale`.
#[rstest]
#[case::mark(false)]
#[case::remove_duplicates(true)]
fn test_dedup_passthrough_clears_stale_duplicate_state(#[case] remove_duplicates: bool) {
    use noodles::sam::alignment::record_buf::RecordBuf;

    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_path = temp_dir.path().join("metrics.txt");

    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    let no_umi = create_duplicate_group_inner(
        "noUmi",
        "",
        1,
        500,
        DuplicateGroupOptions { omit_umi: true, ..Default::default() },
    );
    records.extend(no_umi.into_iter().map(with_stale_dedup_state));
    records.extend(
        create_unmapped_pair("unmapped1", "TGCATGCA").into_iter().map(with_stale_dedup_state),
    );
    create_sorted_bam(&input_bam, records);

    let mut args: Vec<String> = vec![
        "dedup".into(),
        "--input".into(),
        input_bam.to_str().unwrap().into(),
        "--output".into(),
        output_bam.to_str().unwrap().into(),
        "--strategy".into(),
        "identity".into(),
        "--compression-level".into(),
        "1".into(),
        "--metrics".into(),
        metrics_path.to_str().unwrap().into(),
        "--include-unmapped".into(),
        "--include-invalid-umis".into(),
    ];
    if remove_duplicates {
        args.push("--remove-duplicates".into());
    }
    let cmd = MarkDuplicates::try_parse_from(&args).expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("Dedup command failed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let out_header = reader.read_header().unwrap();
    let mi_tag = Tag::from(SamTag::MI);
    let mut passthrough_reads = 0usize;
    let mut unique_reads_written = 0u64;
    for result in reader.record_bufs(&out_header) {
        let record: RecordBuf = result.expect("read record");
        let name = record.name().map(ToString::to_string).unwrap_or_default();
        let is_duplicate = record.flags().is_duplicate();
        unique_reads_written += u64::from(!is_duplicate);
        if !name.starts_with("dup1_") {
            passthrough_reads += 1;
            assert!(!is_duplicate, "pass-through read {name} kept its stale duplicate flag");
            assert!(
                record.data().get(&mi_tag).is_none(),
                "pass-through read {name} kept its stale MI tag"
            );
        }
    }
    // Both pass-through pairs are written in full, also under --remove-duplicates.
    assert_eq!(passthrough_reads, 4, "pass-through reads written");
    // Exactly R1 and R2 of each template; under --remove-duplicates one duplicate-group
    // template remains, whichever is the representative.
    let (_, output_records) = read_raw(&output_bam);
    let dup1_written: BTreeSet<String> = output_records
        .iter()
        .map(|r| record_identity(r).0)
        .filter(|name| name.starts_with("dup1_"))
        .collect();
    assert_eq!(dup1_written.len(), if remove_duplicates { 1 } else { 3 }, "{dup1_written:?}");
    let mut expected_templates: Vec<&str> = dup1_written.iter().map(String::as_str).collect();
    expected_templates.extend(["noUmi_0", "unmapped1"]);
    assert_records_written(&input_bam, &output_bam, pair_identities(&expected_templates), |n| {
        !n.starts_with("dup1_")
    });

    let rows: Vec<DeduplicationMetrics> =
        DelimFile::default().read_tsv(&metrics_path).expect("failed to read dedup metrics");
    let metrics = rows.first().expect("one metrics row");
    assert_eq!((metrics.passthrough_unmapped, metrics.passthrough_missing_umi), (1, 1));
    // Only the duplicate group's 2 extra pairs are duplicates; the pass-throughs are unique,
    // and every unique read counted is one written.
    assert_eq!(metrics.duplicate_reads, 4, "{metrics:?}");
    assert_eq!(metrics.unique_reads, 2 + 4, "{metrics:?}");
    assert_eq!(metrics.unique_reads, unique_reads_written, "unique reads counted vs written");
    assert_eq!(
        2 * metrics.duplicate_pairs + metrics.duplicate_orphans,
        metrics.duplicate_reads,
        "duplicate pair/orphan units must reconcile with duplicate_reads: {metrics:?}"
    );
}

/// `--include-invalid-umis` must not be a way around the hard failure on a `tc`-less
/// secondary read either (see [`test_dedup_missing_tc_fails_on_every_template`]): the
/// pass-through decision looks only at the primary reads, so a template with no `RX` tag
/// is passed through carrying whatever non-primary records came with it, and those must
/// still be checked.
#[test]
fn test_dedup_missing_tc_fails_on_invalid_umi_passthrough() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // The duplicate group sits elsewhere; the no-`RX` pair alone takes the coordinates of
    // the placed secondary below, so the secondary is stream-adjacent to it after sorting
    // and travels in its template.
    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 1000);
    records.extend(create_duplicate_group_inner(
        "noUmi",
        "",
        1,
        100,
        DuplicateGroupOptions { omit_umi: true, ..Default::default() },
    ));
    records.push(create_secondary_without_tc("noUmi_0", "TGCATGCA", true));
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--include-invalid-umis",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");

    let err = cmd.execute("fgumi dedup").expect_err("a tc-less secondary read must fail dedup");
    assert!(
        err.to_string().contains("missing the `tc` tag"),
        "expected the tc-tag failure, got: {err}"
    );
}

/// End-to-end counterpart of the `assign_umi_groups_rejects_mixed_umi_lengths` unit test:
/// UMIs of different lengths at one position (fgbio `GroupReadsByUmiTest.scala:513`) must make
/// `dedup` exit with the same "Failed to assign UMI groups" error `group` reports, not a panic.
#[rstest]
#[case::edit(
    "edit",
    "AAAA",
    "AAA",
    "3, 4 (use --min-umi-length to truncate UMIs to a common length)"
)]
#[case::adjacency(
    "adjacency",
    "AAAA",
    "AAA",
    "3, 4 (use --min-umi-length to truncate UMIs to a common length)"
)]
// The length is the number of bases, dashes excluded: 5 and 6.
#[case::edit_dash_vs_base(
    "edit",
    "ACGT-A",
    "ACGTAA",
    "5, 6 (use --min-umi-length to truncate UMIs to a common length)"
)]
#[case::adjacency_dash_vs_base(
    "adjacency",
    "ACGT-A",
    "ACGTAA",
    "5, 6 (use --min-umi-length to truncate UMIs to a common length)"
)]
#[case::paired("paired", "ACT-ACT", "ACT-AC", "5, 6")]
fn test_dedup_mixed_umi_lengths_fails(
    #[case] strategy: &str,
    #[case] umi_a: &str,
    #[case] umi_b: &str,
    #[case] lengths: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    let mut records = create_duplicate_group("a", umi_a, 1, 100);
    records.extend(create_duplicate_group("b", umi_b, 1, 100));
    create_sorted_bam(&input_bam, records);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        strategy,
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");

    let err = cmd.execute("fgumi dedup").expect_err("mixed UMI lengths must fail dedup");
    assert_eq!(
        format!("{err:#}"),
        format!(
            "Pipeline::run: step \"DedupProcess\" failed: Failed to assign UMI groups: \
             Multiple UMI lengths: {lengths}"
        )
    );
}

/// Runs `dedup` on one template per `(name, umi)` at one position, with `extra_args` appended
/// to the command line, and returns every output record's template name with its molecule id
/// (MI), or `None` for a record written without one.
fn dedup_output(umis: &[(&str, &str)], extra_args: &[&str]) -> Vec<(String, Option<String>)> {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    let records = umis.iter().flat_map(|(name, umi)| create_duplicate_group(name, umi, 1, 100));
    create_sorted_bam(&input_bam, records.collect());

    let mut command_line = vec![
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--compression-level",
        "1",
    ];
    command_line.extend_from_slice(extra_args);
    let cmd = MarkDuplicates::try_parse_from(&command_line).expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("dedup should succeed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let mi_tag = Tag::from(SamTag::MI);
    reader
        .record_bufs(&header)
        .map(|result| {
            let record = result.expect("read record");
            // `create_duplicate_group` names its single template `{name}_0`.
            let name = String::from_utf8_lossy(record.name().expect("record has a name"));
            let name = name.strip_suffix("_0").expect("template name ends with _0").to_string();
            let mi = match record.data().get(&mi_tag) {
                Some(Value::String(mi)) => Some(mi.to_string()),
                _ => None,
            };
            (name, mi)
        })
        .collect()
}

/// Groups `dedup_output`'s read names by molecule id (MI). Records without an MI are in no
/// family; check [`output_names`] when a test must show that none were written.
fn mi_families(output: &[(String, Option<String>)]) -> BTreeSet<BTreeSet<String>> {
    let mut families: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
    for (name, mi) in output {
        if let Some(mi) = mi {
            families.entry(mi).or_default().insert(name.clone());
        }
    }
    families.into_values().collect()
}

/// The template names of every record in `dedup_output`'s result, with or without an MI.
fn output_names(output: &[(String, Option<String>)]) -> BTreeSet<String> {
    output.iter().map(|(name, _)| name.clone()).collect()
}

/// Runs `dedup` (see [`dedup_output`]) and returns the read names grouped by molecule id.
fn dedup_families(umis: &[(&str, &str)], extra_args: &[&str]) -> BTreeSet<BTreeSet<String>> {
    mi_families(&dedup_output(umis, extra_args))
}

/// Builds expected families from a spec such as `"a01 a04 | a02"`: families are separated by
/// `|` and read names within a family by spaces.
fn families(spec: &str) -> BTreeSet<BTreeSet<String>> {
    spec.split('|').map(|g| g.split_whitespace().map(str::to_string).collect()).collect()
}

/// End-to-end ports of fgbio#1185's "compare only the bases of UMIs containing dashes when
/// truncating with the $strategy strategy" (`GroupReadsByUmiTest.scala`): with
/// `--min-umi-length`, dashes are removed before truncating, so bases are compared with bases.
#[rstest]
// ACGTT vs ACGTA: one mismatch. Comparing characters ("AC-GTT" vs "ACGTA-") would give four.
#[case::one_mismatch("AC-GTT", "ACGTA-T", "5", "a01 a02")]
#[case::one_mismatch_trailing_dash("ACGTAC-", "TCGTACG-TT", "6", "a01 a02")]
// The shortest UMI has six bases, more than `--min-umi-length`: ACGTTA vs ACGTAC is two
// mismatches, so they stay apart. Truncating to five bases (ACGTT vs ACGTA) would merge them.
#[case::shortest_longer_than_option("AC-GTTA", "ACGTA-C", "5", "a01 | a02")]
fn test_dedup_min_umi_length_compares_bases_of_dashed_umis(
    #[values("edit", "adjacency")] strategy: &str,
    #[case] umi_a: &str,
    #[case] umi_b: &str,
    #[case] min_umi_length: &str,
    #[case] expected: &str,
) {
    let got = dedup_families(
        &[("a01", umi_a), ("a02", umi_b)],
        &["--strategy", strategy, "--edits", "1", "--min-umi-length", min_umi_length],
    );
    assert_eq!(got, families(expected));
}

/// End-to-end ports of fgbio#1185's identity / `--edits 0` tests: UMIs are split by their first
/// `--min-umi-length` bases and each split is truncated to its own shortest UMI.
#[rstest]
#[case::shortest_sharing_prefix(
    &[("a01", "ACGTA"), ("a02", "ACGTC"), ("a03", "TTTT")],
    "4",
    "a01 | a02 | a03"
)]
#[case::dashed(
    &[("a01", "ACG-TACGTA"), ("a02", "ACG-TACGTC"), ("a03", "ACG-TACGA"), ("a04", "ACGT-ACGTA")],
    "8",
    "a01 a04 | a02 | a03"
)]
#[case::to_minimum(
    &[("a01", "ACGTACGTA"), ("a02", "ACGTACGTC"), ("a03", "ACGTACGA"), ("a04", "ACGTACGT")],
    "8",
    "a01 a02 a04 | a03"
)]
fn test_dedup_min_umi_length_splits_identical_grouping_by_prefix(
    #[values(("identity", "0"), ("edit", "0"), ("adjacency", "0"))] strategy_and_edits: (
        &str,
        &str,
    ),
    #[case] umis: &[(&str, &str)],
    #[case] min_umi_length: &str,
    #[case] expected: &str,
) {
    let (strategy, edits) = strategy_and_edits;
    let got = dedup_families(
        umis,
        &["--strategy", strategy, "--edits", edits, "--min-umi-length", min_umi_length],
    );
    assert_eq!(got, families(expected));
}

/// Port of fgbio#1185's "group UMIs that differ only by case with the adjacency strategy".
#[rstest]
#[case::no_min_length(&[])]
#[case::min_length_8(&["--min-umi-length", "8"])]
fn test_dedup_adjacency_groups_umis_differing_only_by_case(#[case] extra: &[&str]) {
    let mut args = vec!["--strategy", "adjacency", "--edits", "1"];
    args.extend_from_slice(extra);
    let got = dedup_families(&[("a01", "aaaaaaaa"), ("a02", "AAAAAAAA")], &args);
    assert_eq!(got, families("a01 a02"));
}

/// Port of fgbio#1185's "discard reads whose UMIs contain a lower-case n".
#[test]
fn test_dedup_discards_umis_with_lowercase_n() {
    let umis = [("a01", "ACGTn"), ("a02", "ACGTA")];
    let args = ["--strategy", "identity"];
    // The rejected template is discarded, not written without an MI.
    let output = dedup_output(&umis, &args);
    assert_eq!(output_names(&output), BTreeSet::from(["a02".to_string()]));
    assert_eq!(mi_families(&output), families("a02"));
}

/// Port of fgbio#1185's "count only bases when rejecting UMIs containing dashes that are too
/// short": `ACG-TA` has six characters but five bases.
#[rstest]
fn test_dedup_min_umi_length_counts_only_bases(
    #[values("identity", "edit", "adjacency")] strategy: &str,
) {
    let umis = [("a01", "ACG-TA"), ("a02", "ACG-TAC")];
    let args = ["--strategy", strategy, "--edits", "0", "--min-umi-length", "6"];
    // The rejected template is discarded, not written without an MI.
    let output = dedup_output(&umis, &args);
    assert_eq!(output_names(&output), BTreeSet::from(["a02".to_string()]));
    assert_eq!(mi_families(&output), families("a02"));
}

/// Port of fgbio#1185's "reject a --min-umi-length less than one".
#[test]
fn test_dedup_rejects_min_umi_length_zero() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    create_sorted_bam(&input_bam, create_duplicate_group("a", "ACGT", 1, 100));

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--min-umi-length",
        "0",
    ])
    .expect("failed to parse dedup args");
    let err = cmd.execute("fgumi dedup").expect_err("--min-umi-length 0 must be rejected");
    assert_eq!(err.to_string(), "--min-umi-length must be at least 1");
}

/// Regression test for OOM with large position groups in `--no-umi` mode.
///
/// WES data can have extreme depth pileups at capture targets, creating positions
/// with thousands of reads. With `--no-umi` (identity strategy), ALL reads at the
/// same position form ONE group. This test exercises a 5,000-template position
/// group to verify the pipeline completes without unbounded memory growth.
#[test]
#[allow(clippy::too_many_lines)]
fn test_dedup_no_umi_large_position_group() {
    use bstr::BString;
    use fgumi_raw_bam::raw_record_to_record_buf;
    use fgumi_raw_bam::{SamBuilder as RawSamBuilder, flags, testutil::encode_op};
    use noodles::sam::Header;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::RecordBuf;
    use noodles::sam::alignment::record_buf::data::field::value::Value as DataValue;
    use noodles::sam::header::record::value::map::Map as HeaderRecordMap;
    use noodles::sam::header::record::value::map::header::tag::Tag as HeaderTag;
    use noodles::sam::header::record::value::{
        Map, map::Header as HeaderRecord, map::ReferenceSequence,
    };
    use std::collections::HashSet;
    use std::num::NonZeroUsize;

    const NUM_TEMPLATES: usize = 5_000;
    // PROPERLY_PAIRED flag = 0x2 (not exposed as a named constant in flags module).
    const PROPERLY_PAIRED: u16 = 0x2;
    // MATE_REVERSE flag = 0x20 (not exposed as a named constant in flags module).
    // R1 is forward / R2 is reverse; we set MATE_REVERSE on R1 so the pair is FR
    // self-consistent (mate reverse flag matches mate's REVERSE).
    const MATE_REVERSE: u16 = 0x20;

    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Build a template-coordinate sorted header with one reference.
    let header = {
        let mut builder = HeaderRecordMap::<HeaderRecord>::builder();
        for (tag_bytes, value) in
            [(*b"SO", "unsorted"), (*b"GO", "query"), (*b"SS", "template-coordinate")]
        {
            let HeaderTag::Other(tag) = HeaderTag::from(tag_bytes) else { unreachable!() };
            builder = builder.insert(tag, value);
        }
        Header::builder()
            .set_header(builder.build().expect("valid header map"))
            .add_reference_sequence(
                BString::from("chr1"),
                Map::<ReferenceSequence>::new(NonZeroUsize::new(10_000).expect("non-zero length")),
            )
            .build()
    };

    // Write 5,000 paired-end templates all at position 100 with no UMI tag.
    // Template-coordinate sort groups by position then name, so we write
    // R1 and R2 together for each template in name-sorted order.
    {
        let mut writer = bam::io::Writer::new(fs::File::create(&input_bam).expect("create BAM"));
        writer.write_header(&header).expect("write header");

        for i in 0..NUM_TEMPLATES {
            let name = format!("read_{i:05}");

            let r1 = {
                let mut b = RawSamBuilder::new();
                b.read_name(name.as_bytes())
                    .sequence(b"ACGTACGT")
                    .qualities(&[30; 8])
                    .flags(flags::PAIRED | PROPERLY_PAIRED | flags::FIRST_SEGMENT | MATE_REVERSE)
                    .ref_id(0)
                    .pos(99)
                    .mapq(60)
                    .cigar_ops(&[encode_op(0, 8)])
                    .mate_ref_id(0)
                    .mate_pos(199)
                    .template_length(108);
                b.add_string_tag(SamTag::MC, b"8M");
                b.build()
            };

            let r2 = {
                let mut b = RawSamBuilder::new();
                b.read_name(name.as_bytes())
                    .sequence(b"ACGTACGT")
                    .qualities(&[30; 8])
                    .flags(flags::PAIRED | PROPERLY_PAIRED | flags::REVERSE | flags::LAST_SEGMENT)
                    .ref_id(0)
                    .pos(199)
                    .mapq(60)
                    .cigar_ops(&[encode_op(0, 8)])
                    .mate_ref_id(0)
                    .mate_pos(99)
                    .template_length(-108);
                b.add_string_tag(SamTag::MC, b"8M");
                b.build()
            };

            let r1_buf = raw_record_to_record_buf(&r1, &header).expect("convert R1");
            let r2_buf = raw_record_to_record_buf(&r2, &header).expect("convert R2");
            writer.write_alignment_record(&header, &r1_buf).expect("write R1");
            writer.write_alignment_record(&header, &r2_buf).expect("write R2");
        }
        writer.try_finish().expect("finish BAM");
    }

    // Run dedup with --no-umi via MarkDuplicates::execute().
    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--no-umi",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("dedup --no-umi should succeed with large position group");

    assert!(output_bam.exists(), "output BAM should be created");

    // Read back the output and verify duplicate marking and MI tags.
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).expect("open output BAM"));
    let out_header = reader.read_header().expect("read output header");

    let mut total_records = 0usize;
    let mut duplicate_records = 0usize;
    let mut non_duplicate_records = 0usize;
    let mut mi_values = HashSet::new();
    let mut mi_count = 0usize;
    let mut non_dup_names = HashSet::new();

    let mi_tag = Tag::from(SamTag::MI);

    for result in reader.record_bufs(&out_header) {
        let record: RecordBuf = result.expect("read record");
        total_records += 1;

        let is_dup = record.flags().is_duplicate();
        if is_dup {
            duplicate_records += 1;
        } else {
            non_duplicate_records += 1;
            if let Some(name) = record.name() {
                non_dup_names.insert(name.to_owned());
            }
        }

        if let Some(DataValue::String(mi)) = record.data().get(&mi_tag) {
            mi_values.insert(mi.to_owned());
            mi_count += 1;
        }
    }

    // All 10,000 records (5,000 pairs) should be present.
    assert_eq!(total_records, NUM_TEMPLATES * 2, "all records should be present in output");

    // Exactly one template (2 records) should NOT be marked as duplicate.
    assert_eq!(
        non_duplicate_records, 2,
        "exactly one pair should be non-duplicate (the best-scoring template)"
    );
    assert_eq!(
        duplicate_records,
        (NUM_TEMPLATES - 1) * 2,
        "all other pairs should be marked as duplicates"
    );

    // The two non-duplicate records should share the same read name.
    assert_eq!(non_dup_names.len(), 1, "non-duplicate records should be from one template");

    // Every record should have an MI tag.
    assert_eq!(mi_count, NUM_TEMPLATES * 2, "all records should have an MI tag");

    // All templates should share the same MI value (one group in identity strategy).
    assert_eq!(mi_values.len(), 1, "all records should share a single MI tag value");
}

/// `dedup` carries its own copy of `--index-threshold`, so it needs the same
/// unsatisfiable-request check `group` has: `always` under a strategy with no index
/// code path must be rejected, not silently ignored.
#[test]
fn test_dedup_rejects_index_threshold_always_when_index_unreachable() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    create_sorted_bam(&input_bam, create_duplicate_group("dup1", "ACGTACGT", 3, 100));

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--index-threshold",
        "always",
    ])
    .expect("failed to parse dedup args");

    let err = cmd.execute("fgumi dedup").expect_err("must reject an unsatisfiable request");
    let message = err.to_string();
    assert!(
        message.contains("--index-threshold always")
            && message.contains("never uses the UMI index"),
        "error should say why the request cannot be honoured, got: {message}"
    );
}

/// Read back (name, flags, MI) per record, in file order.
///
/// `never` only ever changes *how* neighbours are discovered, so this is the granularity
/// the contract is stated at: which molecule each read landed in, and whether it was
/// marked a duplicate.
fn dedup_output_summary(path: &Path) -> Vec<(String, u16, Option<String>)> {
    let mi_tag = Tag::from(SamTag::MI);
    let mut reader = bam::io::Reader::new(fs::File::open(path).expect("failed to open output BAM"));
    let header = reader.read_header().expect("failed to read output header");
    reader
        .record_bufs(&header)
        .map(|record| {
            let record = record.expect("failed to read output record");
            let mi = record.data().get(&mi_tag).map(|value| match value {
                Value::String(mi) => mi.to_string(),
                other => panic!("MI must be a string tag, got {other:?}"),
            });
            let name = record.name().expect("output record must be named").to_string();
            (name, record.flags().bits(), mi)
        })
        .collect()
}

/// Run dedup on `input_bam`, appending `extra_args`, and summarise the output.
fn run_dedup(
    input_bam: &Path,
    output_bam: &Path,
    extra_args: &[&str],
) -> Vec<(String, u16, Option<String>)> {
    let mut args = vec![
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--compression-level",
        "1",
    ];
    args.extend_from_slice(extra_args);

    MarkDuplicates::try_parse_from(args)
        .expect("failed to parse dedup args")
        .execute("fgumi dedup")
        .expect("dedup must succeed");
    dedup_output_summary(output_bam)
}

/// `never` is always satisfiable, so it must be accepted everywhere -- including under
/// a strategy that would not have indexed anyway.
///
/// The index is a pure optimisation: it changes which UMI pairs are *compared*, never
/// which reads group together. So the contract is output identity with the default
/// threshold, not merely "a file appeared" -- and the absolute grouping is pinned too,
/// since comparing the two runs alone would pass if both regressed the same way.
#[test]
fn test_dedup_accepts_index_threshold_never() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let never_bam = temp_dir.path().join("never.bam");
    let default_bam = temp_dir.path().join("default.bam");
    // Three pairs sharing one UMI at one position: one molecule, six records.
    create_sorted_bam(&input_bam, create_duplicate_group("dup1", "ACGTACGT", 3, 100));

    let never = run_dedup(&input_bam, &never_bam, &["--index-threshold", "never"]);
    let default = run_dedup(&input_bam, &default_bam, &[]);

    assert_eq!(
        never, default,
        "--index-threshold never must not change the output; it only suppresses the index"
    );

    // Absolute expectations, so this still fails if both runs regress together.
    assert_eq!(never.len(), 6, "all six records must be emitted (marked, not removed)");

    // All six records, pinned by name, flags and molecule. The three duplicate
    // pairs form one molecule (MI 0): both ends of each pair share the molecule id,
    // `dup1_0` is kept and `dup1_1`/`dup1_2` are marked duplicate. Output is in
    // template-coordinate order, so each pair's two ends are contiguous. R1 carries
    // `MATE_REVERSE` (its mate R2 is reverse); this is the grouping the index would
    // have had to get wrong to matter here.
    let r1 = flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE;
    let r2 = flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE;
    let expected = vec![
        ("dup1_0".to_string(), r1, Some("0".to_string())),
        ("dup1_0".to_string(), r2, Some("0".to_string())),
        ("dup1_1".to_string(), r1 | flags::DUPLICATE, Some("0".to_string())),
        ("dup1_1".to_string(), r2 | flags::DUPLICATE, Some("0".to_string())),
        ("dup1_2".to_string(), r1 | flags::DUPLICATE, Some("0".to_string())),
        ("dup1_2".to_string(), r2 | flags::DUPLICATE, Some("0".to_string())),
    ];
    assert_eq!(never, expected, "--index-threshold never changed the grouping");

    // One template is the primary; the other two pairs are marked duplicates.
    let duplicates = never.iter().filter(|(_, flags, _)| flags & flags::DUPLICATE != 0).count();
    assert_eq!(duplicates, 4, "two of the three pairs must be marked duplicate: {never:?}");
}

/// `dedup`'s `Index threshold:` startup banner must be strategy/edits-aware,
/// using the shared `common::log_index_threshold` wording exactly (see
/// `test_index_threshold_log_message` in `commands::common` for the full case
/// table) -- not the flat `Index threshold: {dedup.index_threshold}` (the raw
/// `--index-threshold` value, unfloored) the chain path used to emit whenever
/// `matches!(effective_strategy, Strategy::Adjacency | Strategy::Paired)`.
///
/// `old_flat_regression_line` is `Some(line)` only when the OLD `matches!`-gated
/// flat `info!` would actually have printed something distinguishable from the
/// NEW correct output for that case's exact config -- i.e. a string that WOULD
/// reappear if `add_dedup` regressed back to the flat banner. It is `None` for
/// the `edit`-strategy cases: the old `matches!` guard excluded `Edit`
/// unconditionally (regardless of `--edits`/`--index-threshold`), so old code
/// printed no `Index threshold:` line at all there -- the positive assertion
/// alone (expecting a line that old code never emitted) already catches a
/// regression, and asserting the absence of some placeholder string would be
/// vacuous (never true or false, since the string was never on the table).
#[rstest]
#[case::edit_off_its_indexing_edits_reports_not_used(
    &["--threads", "1", "--strategy", "edit", "--edits", "2"],
    "Index threshold: not used (edit indexes only at --edits 1)",
    None
)]
#[case::adjacency_off_its_indexing_edits_reports_not_used(
    &["--threads", "1", "--strategy", "adjacency", "--edits", "2"],
    "Index threshold: not used (adjacency indexes only at --edits 1)",
    // Old code: `matches!(Adjacency, Adjacency | Paired)` is true, so it printed
    // the raw `--index-threshold` (default 100) verbatim -- misleadingly implying
    // the index is consulted at 2 mismatches, when adjacency only ever indexes at
    // exactly 1.
    Some("Index threshold: 100")
)]
#[case::edit_at_one_mismatch_reports_the_edit_floored_value(
    &["--threads", "1", "--strategy", "edit", "--edits", "1", "--index-threshold", "50"],
    "Index threshold: 200 (edit)",
    None
)]
#[case::adjacency_default_edits_one_reports_the_flag_verbatim(
    // CLI defaults: --strategy adjacency --edits 1 --index-threshold 100.
    &["--threads", "1"],
    "Index threshold: 100",
    // Old code prints the SAME text here: Adjacency/Paired at edits == 1 report
    // the raw flag verbatim in both old and new code (this is the one branch FIX
    // A left byte-identical to the old flat banner), so there is no distinct
    // flat-regression string to guard against -- this case instead pins that the
    // ordinary default path still reports the plain numeric threshold, unfloored
    // and un-annotated.
    None
)]
fn test_dedup_chain_index_threshold_banner_is_strategy_aware(
    #[case] extra_args: &[&str],
    #[case] expected_line: &str,
    #[case] old_flat_regression_line: Option<&str>,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    create_sorted_bam(&input_bam, create_duplicate_group("banner", "ACGTACGT", 2, 100));

    let stderr = run_and_capture_logs("dedup", &input_bam, &output_bam, extra_args);
    assert!(
        stderr.lines().any(|line| line.contains(expected_line)),
        "expected a line containing {expected_line:?}; got:\n{stderr}"
    );
    if let Some(old_line) = old_flat_regression_line {
        assert!(
            !stderr.lines().any(|line| line.trim_end() == old_line),
            "must not emit {old_line:?}, the pre-fix flat, strategy-unaware banner \
             for this exact config; got:\n{stderr}"
        );
    }
}

/// Corrupt the CRC32 footer of the LAST non-EOF BGZF block in `path`, in place.
///
/// BAM writers flush the compressor after the header, so with enough alignment
/// records the file spans multiple BGZF blocks and the last one holds only
/// record data. Corrupting the *first* block instead would risk landing inside
/// the header's block: the single-threaded raw reader (`FgumiBgzfReader`) applies
/// `verify_crc` uniformly to every block, so a corrupted block 0 fails while the
/// reader is being constructed -- before the intended read/count assertion can
/// run, which would defeat the point of this test.
fn corrupt_last_block_crc(path: &Path) {
    let mut bytes = fs::read(path).expect("read bam for corruption");
    let mut cursor: &[u8] = &bytes;
    let blocks = fgumi_lib::bgzf_reader::read_raw_blocks(&mut cursor, 10_000)
        .expect("read bgzf blocks from test bam");
    assert!(
        blocks.len() >= 2,
        "test input must span at least 2 BGZF blocks so the corrupted block isn't also the \
         header's block; got {} -- generate more records",
        blocks.len()
    );
    let offset: usize =
        blocks[..blocks.len() - 1].iter().map(fgumi_lib::bgzf_reader::RawBgzfBlock::len).sum();
    let last = blocks.last().expect("checked len >= 2 above");
    // `read_raw_blocks` drops every BGZF EOF marker, so summing the returned
    // (real) block lengths yields the last block's on-disk offset only when no
    // marker sits *between* real blocks. Guard that: everything past the last
    // framed block must be whole trailing EOF markers (a writer may emit more
    // than one). An intermediate marker would leave real data here instead and
    // shift `crc_off` onto an unrelated byte, which the `>= 2` guard above cannot
    // detect.
    let eof = &fgumi_lib::bgzf_reader::BGZF_EOF;
    let tail = &bytes[offset + last.len()..];
    assert!(
        tail.len().is_multiple_of(eof.len())
            && tail.chunks_exact(eof.len()).all(|chunk| chunk == &eof[..]),
        "bytes after the last framed block must be only trailing BGZF EOF markers; \
         an intermediate marker would invalidate the CRC offset"
    );
    let crc_off = offset + last.len() - fgumi_lib::bgzf_reader::BGZF_FOOTER_SIZE;
    bytes[crc_off] ^= 0x01;
    fs::write(path, bytes).expect("write corrupted bam");
}

/// A file input with a corrupted BGZF CRC32 must fail dedup by default:
/// `--check-crc`/`--no-check-crc` are unset, and the dupblaster policy
/// verifies for file input. Also confirms the failure is the CRC32 check
/// (not, say, a coincidental header-parse failure from the corruption).
#[test]
fn test_dedup_rejects_corrupted_crc_on_file_input_by_default() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Enough duplicate pairs to span multiple BGZF blocks (see
    // `corrupt_last_block_crc`).
    create_sorted_bam(&input_bam, create_duplicate_group("dup", "ACGTACGT", 400, 100));
    corrupt_last_block_crc(&input_bam);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
    ])
    .expect("failed to parse dedup args");

    let err = cmd
        .execute("fgumi dedup")
        .expect_err("default (verify-on for file input) must reject a corrupted BGZF CRC32");
    let message = format!("{err:#}");
    assert!(message.to_uppercase().contains("CRC32"), "error should mention CRC32: {message}");
}

/// `--no-check-crc` on a file input must accept the same corrupted BGZF CRC32
/// that the default (verify-on) run above rejects.
#[test]
fn test_dedup_no_check_crc_accepts_corrupted_crc_on_file_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let clean_bam = temp_dir.path().join("clean.bam");
    let clean_output = temp_dir.path().join("clean_output.bam");

    create_sorted_bam(&input_bam, create_duplicate_group("dup", "ACGTACGT", 400, 100));
    // Keep a pristine copy before corrupting the CRC32, so we can dedup both and
    // compare the decoded output record-for-record.
    fs::copy(&input_bam, &clean_bam).expect("copy pristine input");
    corrupt_last_block_crc(&input_bam);

    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--no-check-crc",
    ])
    .expect("failed to parse dedup args");

    cmd.execute("fgumi dedup")
        .expect("--no-check-crc must accept a corrupted BGZF CRC32 and still complete");
    assert!(output_bam.exists(), "output BAM not created");

    // The CRC32 footer is metadata: skipping its check must not alter a single
    // decoded byte, so the corrupted run must reproduce the clean run exactly.
    // A record-identity oracle catches dropped, duplicated, or reordered records
    // that a bare count of 800 would miss.
    MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        clean_bam.to_str().unwrap(),
        "--output",
        clean_output.to_str().unwrap(),
        "--strategy",
        "identity",
    ])
    .expect("failed to parse dedup args")
    .execute("fgumi dedup")
    .expect("clean input must dedup");

    let read_records = |path: &Path| {
        let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
        let header = reader.read_header().unwrap();
        reader
            .record_bufs(&header)
            .collect::<std::io::Result<Vec<_>>>()
            .expect("read deduped records")
    };
    let actual = read_records(&output_bam);
    let expected = read_records(&clean_output);
    assert_eq!(actual.len(), 800, "all records should be in output (marked, not removed)");
    assert_eq!(actual, expected, "--no-check-crc changed the decoded records");
}

//////////////////////////////////////////////////////////////////////////////
// Chain-backed `dedup` path (the only execution path since the C4 cutover):
// worker-count determinism across `--threads` values.
//////////////////////////////////////////////////////////////////////////////

/// Read a BAM's records back as decoded `RecordBuf`s, for record-for-record
/// comparison (order-sensitive, catches drops/dupes/reorders that a bare count
/// would miss).
fn read_deduped_records(path: &Path) -> Vec<noodles::sam::alignment::RecordBuf> {
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    reader.record_bufs(&header).collect::<std::io::Result<Vec<_>>>().expect("read deduped records")
}

/// Run `dedup` on `input` writing `output`, with `extra` args appended
/// (e.g. `--threads`, `--strategy`, output flags). Asserts the run succeeds.
fn dedup_run(input: &Path, output: &Path, extra: &[&str]) {
    let mut args =
        vec!["dedup", "--input", input.to_str().unwrap(), "--output", output.to_str().unwrap()];
    args.extend_from_slice(extra);
    MarkDuplicates::try_parse_from(args)
        .expect("failed to parse dedup args")
        .execute("fgumi dedup")
        .expect("dedup run failed");
}

/// The `--threads 4` (genuinely parallel) chain path produces output records
/// record-for-record identical to the `--threads 1` (single-worker) oracle.
/// Both worker counts run through the declarative chain — the legacy
/// single-threaded path is retired — so this pins dedup's cross-worker-count
/// determinism.
///
/// The fixture uses [`create_duplicate_group_rx_offset`] with a cycling filler
/// count (0-3) so RX lands at a different aux-data offset from one group to the
/// next, rather than always at offset 0. This is still a useful structural
/// check (any divergence between the two worker counts shows up here), but it
/// does NOT isolate the UMI-position cache: both worker counts enable the same
/// cache unconditionally outside `--no-umi` mode (see `MarkDuplicates::execute`),
/// so a wrong-offset mis-slice would corrupt both sides identically and this
/// parity check would still pass; the fixture also gives every record in a group
/// the SAME UMI under `--strategy identity`, so the UMI *value* never affects the
/// result either. See
/// [`test_dedup_umi_grouping_correct_with_varied_rx_aux_offsets`] for the
/// hand-computed, cache-independent check this gap motivates -- and its doc
/// comment for why no *end-to-end* dedup test can currently isolate the
/// cache specifically.
#[test]
fn test_dedup_threads4_matches_threads1() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");

    // Several distinct position groups so the chain sees multiple batches,
    // with RX at a varied aux-data offset (0-3 filler tags) per group.
    let mut records = Vec::new();
    for i in 0..16 {
        let filler_tags = u8::try_from(i % 4).expect("i % 4 is in 0..4, always fits in u8");
        records.extend(create_duplicate_group_rx_offset(
            &format!("g{i}"),
            "ACGTACGT",
            3,
            100 + i * 200,
            filler_tags,
        ));
    }
    create_sorted_bam(&input_bam, records);

    let oracle_out = temp_dir.path().join("oracle.bam");
    dedup_run(&input_bam, &oracle_out, &["--strategy", "identity", "--threads", "1"]);

    let chain_out = temp_dir.path().join("chain.bam");
    dedup_run(&input_bam, &chain_out, &["--strategy", "identity", "--threads", "4"]);

    let expected = read_deduped_records(&oracle_out);
    let actual = read_deduped_records(&chain_out);
    assert!(!expected.is_empty(), "oracle output must be non-empty (guard against a vacuous pass)");
    assert_eq!(
        actual, expected,
        "chain --threads 4 output must match the --threads 1 oracle record-for-record"
    );
}

/// Cache-discriminating regression test for the UMI-position cache (#334).
///
/// [`test_dedup_threads4_matches_threads1`] above compares `--threads 4` vs
/// `--threads 1` output, but that comparison structurally cannot detect a cache
/// mis-slice: both worker counts already enable the UMI-position cache
/// (unconditionally, outside `--no-umi` mode), so a
/// wrong-offset mis-slice corrupts both sides identically and the two would
/// still agree; its fixture also gives every record in a group the same UMI
/// under `--strategy identity`, so the UMI *value* never affects the result.
/// This test fixes both gaps: it asserts against a CACHE-INDEPENDENT,
/// hand-computed expectation (not "`--threads 4` == `--threads 1`"), and it varies the
/// UMI *value* across records that share a position, with a varied number of
/// filler tags before RX per record.
///
/// Five templates share one position: three carry UMI `AAAAAAAA` with 0, 1,
/// and 2 filler tags before RX; two carry UMI `CCCCCCCC` with 0 and 3 filler
/// tags before RX. `dedup` dedups each mate in its own
/// position group rather than pairing R1 with R2 into one template first
/// (see the doc comment on `count_template_pair_orphan` in
/// `src/lib/commands/dedup.rs`), so this fixture yields TWO independent
/// `assign_umi_groups` calls — one over the five R1 records, one over the
/// five R2 records — confirmed empirically by dumping `(name, MI, duplicate)`
/// for this exact fixture at `--threads 4`, `--threads 1`, and no `--threads`
/// (all three agree). `IdentityUmiAssigner` (see
/// `crates/fgumi-umi/src/assigner.rs`) mints exactly one molecule ID per
/// distinct canonical UMI string among the UMIs given to one call, so EACH
/// of the two independent calls collapses its three `AAAAAAAA` values and two
/// `CCCCCCCC` values into 2 molecules — 4 molecules total, under
/// `--strategy identity`, regardless of where RX sits in each record. This
/// expectation is computed purely from the fixture's two distinct UMI
/// strings and dedup's documented per-mate grouping; it holds independent of
/// whatever engine or cache state produced it.
///
/// IMPORTANT — what this test does and does NOT prove: it pins dedup's
/// output as correct on an RX-at-varied-aux-offsets fixture end-to-end,
/// which is valuable regression coverage for exactly the input shape the
/// `Stage::Dedup` cache-gate change touches. It does **not**,
/// by itself, prove the UMI-position cache is what produced this result: the
/// aux-tag rescan fallback in `assign_umi_groups_for_indices`
/// (`src/lib/commands/dedup.rs`) is equally correct on this fixture, so an
/// end-to-end output check like this one cannot distinguish "cache
/// consulted" from "cache bypassed, rescanned aux data instead" — both paths
/// agree on the right answer.
///
/// `process_position_group` now runs `assign_umi_groups` *before* the
/// duplicate-flag-clearing preamble (previously it ran after), specifically
/// so the still-valid `cached_umi_position` written during decode survives to
/// this read instead of being cleared first by `Template::records_mut()`'s
/// blanket cache invalidation. That reorder is pinned directly — not via an
/// output-correctness fixture like this one, which cannot discriminate the
/// two orderings — by
/// `commands::dedup::tests::test_assign_umi_groups_reads_the_cache_not_a_rescan_after_reorder`
/// in `src/lib/commands/dedup.rs`: it poisons the cached position on two
/// templates to a shared decoy value distinct from their real (and mutually
/// distinct) `RX` tags, so "cache consulted" and "cache bypassed" produce
/// different molecule counts (1 vs. 2) rather than agreeing as they do here.
#[test]
fn test_dedup_umi_grouping_correct_with_varied_rx_aux_offsets() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");

    let mut records = Vec::new();
    // Three "AAAAAAAA" templates, with 0, 1, 2 filler tags before RX.
    for (i, filler_tags) in [0u8, 1, 2].into_iter().enumerate() {
        records.extend(create_duplicate_group_rx_offset(
            &format!("a{i}"),
            "AAAAAAAA",
            1,
            500,
            filler_tags,
        ));
    }
    // Two "CCCCCCCC" templates, with 0, 3 filler tags before RX.
    for (i, filler_tags) in [0u8, 3].into_iter().enumerate() {
        records.extend(create_duplicate_group_rx_offset(
            &format!("c{i}"),
            "CCCCCCCC",
            1,
            500,
            filler_tags,
        ));
    }
    create_sorted_bam(&input_bam, records);

    let output = temp_dir.path().join("output.bam");
    dedup_run(&input_bam, &output, &["--strategy", "identity", "--threads", "4"]);

    let deduped = read_deduped_records(&output);
    assert_eq!(deduped.len(), 10, "5 templates x 2 records must all be present in output");

    let mi_tag = Tag::from(SamTag::MI);
    let mi_of = |r: &noodles::sam::alignment::RecordBuf| -> String {
        r.data()
            .get(&mi_tag)
            .map(|value| match value {
                Value::String(mi) => mi.to_string(),
                other => panic!("MI must be a string tag, got {other:?}"),
            })
            .expect("every identity-strategy record must carry an MI tag")
    };

    // Partition the deduped records by (UMI class, mate side) and collect the MI
    // value(s) each partition carries. A bare "distinct MI count" is too weak:
    // incorrect grouping (e.g. an AAAAAAAA record mis-binned with a CCCCCCCC one)
    // can still yield the expected number of labels. Assert the partitions directly
    // -- every record in a partition must share ONE MI, and the two UMIs' MI sets
    // must be disjoint (see the two assertions below).
    let mut partition_mis: std::collections::BTreeMap<
        (&str, bool),
        std::collections::BTreeSet<String>,
    > = std::collections::BTreeMap::new();
    let mut partition_sizes: std::collections::BTreeMap<(&str, bool), usize> =
        std::collections::BTreeMap::new();
    for r in &deduped {
        let name = r.name().expect("output record must be named").to_string();
        let umi_class = if name.starts_with('a') {
            "AAAAAAAA"
        } else if name.starts_with('c') {
            "CCCCCCCC"
        } else {
            panic!("unexpected read name {name:?}");
        };
        let key = (umi_class, r.flags().is_first_segment());
        partition_mis.entry(key).or_default().insert(mi_of(r));
        *partition_sizes.entry(key).or_default() += 1;
    }

    // Each (UMI class, mate side) partition must carry exactly one MI: the three
    // AAAAAAAA records share one MI per mate, and the two CCCCCCCC records share
    // another MI per mate.
    for (key, mis) in &partition_mis {
        assert_eq!(
            mis.len(),
            1,
            "the {} {} records must all share one MI, got {mis:?}",
            key.0,
            if key.1 { "R1" } else { "R2" },
        );
    }

    // Partition sizes: AAAAAAAA has 3 templates (3 records per mate side),
    // CCCCCCCC has 2 (2 records per mate side).
    assert_eq!(partition_sizes.get(&("AAAAAAAA", true)).copied(), Some(3));
    assert_eq!(partition_sizes.get(&("AAAAAAAA", false)).copied(), Some(3));
    assert_eq!(partition_sizes.get(&("CCCCCCCC", true)).copied(), Some(2));
    assert_eq!(partition_sizes.get(&("CCCCCCCC", false)).copied(), Some(2));

    // Distinct UMIs are distinct molecules: the MI(s) the AAAAAAAA records carry
    // must be disjoint from the MI(s) the CCCCCCCC records carry, so no record of
    // one UMI is grouped with the other. MI is per template, so both mate sides of a
    // UMI carry the same id and there are 2 distinct MIs. Assert disjointness rather
    // than pinning the two ids: the molecule-id integers are not part of the grouping
    // contract this test exists to check.
    let aaaa_mis: std::collections::BTreeSet<&String> = partition_mis
        .iter()
        .filter(|((umi_class, _), _)| *umi_class == "AAAAAAAA")
        .flat_map(|(_, mis)| mis)
        .collect();
    let cccc_mis: std::collections::BTreeSet<&String> = partition_mis
        .iter()
        .filter(|((umi_class, _), _)| *umi_class == "CCCCCCCC")
        .flat_map(|(_, mis)| mis)
        .collect();
    assert!(
        aaaa_mis.is_disjoint(&cccc_mis),
        "AAAAAAAA and CCCCCCCC records must not share any MI (distinct UMIs are distinct \
         molecules); AAAAAAAA MIs = {aaaa_mis:?}, CCCCCCCC MIs = {cccc_mis:?}",
    );
}

/// Build one position group at `start` mixing near-duplicate and distant UMIs.
/// The `ACGTACGT`/`ACGTACGA` pair is edit-distance 1, so under `--strategy
/// adjacency` (the CLI default) they cluster into one molecule while `TTTTTTTT`
/// stays separate — non-trivial clustering that `--strategy identity` (which
/// keeps all three distinct) cannot exercise. This is what makes the default-
/// strategy parity case below meaningful rather than a vacuous pass.
fn create_chain_parity_group(base: &str, start: i32) -> Vec<RawRecord> {
    let mut records = create_duplicate_group(&format!("{base}a"), "ACGTACGT", 3, start);
    records.extend(create_duplicate_group(&format!("{base}b"), "ACGTACGA", 2, start));
    records.extend(create_duplicate_group(&format!("{base}c"), "TTTTTTTT", 2, start));
    // A mapq-10 subfamily: passes at the default `--min-map-q 0` but is filtered
    // by the `--min-map-q 30` case, so the chain path's filter funnel (the ported
    // "Filtered out N templates" diagnostic + the filter-count metric columns) is
    // exercised with a non-zero count instead of only the all-zero case.
    records.extend(create_duplicate_group_mapq(&format!("{base}d"), "GGGGGGGG", 2, start, 10));
    records
}

/// Read a BAM's `@HD` record (declared sort order). The `@PG` command-line field
/// legitimately differs between two invocations with different `--threads`
/// args, so parity checks compare `@HD` rather than the whole header.
fn read_bam_hd(path: &Path) -> Option<String> {
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    header.header().map(|hd| format!("{hd:?}"))
}

/// `--threads 4` must match the `--threads 1` oracle across the
/// output-changing knobs the identity-only determinism test above leaves
/// uncovered:
/// - the CLI-default `adjacency` strategy (the common `dedup --threads N`
///   invocation) and `--strategy edit`, on mixed UMIs so both do real
///   clustering work rather than collapsing to identity (vacuous);
/// - `--remove-duplicates` (the serialize-step drop path);
/// - `--no-umi` (forces identity/edits=0 and flips `filter_config.no_umi`);
/// - `--min-map-q 30`, which filters the fixture's mapq-10 subfamily, exercising
///   the filter funnel with a non-zero filtered count.
/// The `@HD` sort-order header is compared too (the `@PG` command-line field
/// legitimately differs between the two invocations, so it is excluded).
#[rstest]
#[case::identity(&["--strategy", "identity"])]
#[case::adjacency_default(&[])]
#[case::edit(&["--strategy", "edit"])]
#[case::adjacency_remove(&["--strategy", "adjacency", "--remove-duplicates"])]
#[case::identity_remove(&["--strategy", "identity", "--remove-duplicates"])]
#[case::no_umi(&["--no-umi"])]
#[case::min_map_q_filters(&["--strategy", "identity", "--min-map-q", "30"])]
fn test_dedup_threads4_matches_threads1_across_knobs(#[case] extra: &[&str]) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");

    let mut records = Vec::new();
    for i in 0..12 {
        records.extend(create_chain_parity_group(&format!("g{i}"), 100 + i * 200));
    }
    create_sorted_bam(&input_bam, records);

    let oracle_out = temp_dir.path().join("oracle.bam");
    let mut oracle_args = extra.to_vec();
    oracle_args.extend_from_slice(&["--threads", "1"]);
    dedup_run(&input_bam, &oracle_out, &oracle_args);

    let chain_out = temp_dir.path().join("chain.bam");
    let mut chain_args = extra.to_vec();
    chain_args.extend_from_slice(&["--threads", "4"]);
    dedup_run(&input_bam, &chain_out, &chain_args);

    let expected = read_deduped_records(&oracle_out);
    let actual = read_deduped_records(&chain_out);
    assert!(!expected.is_empty(), "oracle output must be non-empty (guard against a vacuous pass)");
    assert_eq!(
        actual, expected,
        "chain --threads 4 output must match the --threads 1 oracle for knobs {extra:?}"
    );
    assert_eq!(
        read_bam_hd(&chain_out),
        read_bam_hd(&oracle_out),
        "--threads 4 and --threads 1 must declare the same @HD sort order for knobs {extra:?}"
    );
}

/// Non-vacuity guard for the adjacency parity cases above: on the mixed-UMI
/// fixture, `--strategy adjacency` (which merges the edit-distance-1 UMI pair)
/// must produce *different* output than `--strategy identity` (which keeps all
/// three UMIs distinct). If this ever fails, the fixture stopped exercising
/// adjacency's distinguishing logic and `case_2_adjacency_default` /
/// `case_3_adjacency_remove` would be passing vacuously.
#[test]
fn test_dedup_mixed_umi_fixture_distinguishes_adjacency_from_identity() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");

    let mut records = Vec::new();
    for i in 0..12 {
        records.extend(create_chain_parity_group(&format!("g{i}"), 100 + i * 200));
    }
    create_sorted_bam(&input_bam, records);

    let identity_out = temp_dir.path().join("identity.bam");
    dedup_run(&input_bam, &identity_out, &["--strategy", "identity"]);
    let adjacency_out = temp_dir.path().join("adjacency.bam");
    dedup_run(&input_bam, &adjacency_out, &["--strategy", "adjacency"]);

    assert_ne!(
        read_deduped_records(&identity_out),
        read_deduped_records(&adjacency_out),
        "the mixed-UMI fixture must make adjacency cluster differently than identity, \
         else the adjacency parity cases pass vacuously"
    );
}

/// The `--check-crc` / `--no-check-crc` / default CRC policy is honored on the
/// chain (`--threads`) path. The accept case asserts record identity against an
/// intact-file baseline run *also on the chain path* — not merely a non-empty
/// output (the vacuous-pass trap).
#[rstest]
#[case::no_check_crc_accepts(&["--no-check-crc"], true)]
#[case::check_crc_rejects(&["--check-crc"], false)]
#[case::default_rejects(&[], false)]
fn test_dedup_threaded_crc_policy(#[case] crc_args: &[&str], #[case] expect_ok: bool) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let clean_bam = temp_dir.path().join("clean.bam");

    // Enough duplicate pairs to span multiple BGZF blocks (see
    // `corrupt_last_block_crc`).
    create_sorted_bam(&input_bam, create_duplicate_group("dup", "ACGTACGT", 400, 100));
    fs::copy(&input_bam, &clean_bam).expect("copy pristine input");

    // For the accept case, capture the intact-file chain output as the baseline
    // BEFORE corrupting, so the accept assertion is record-identity, not merely
    // "non-empty".
    let baseline = expect_ok.then(|| {
        let baseline_out = temp_dir.path().join("baseline.bam");
        dedup_run(&clean_bam, &baseline_out, &["--strategy", "identity", "--threads", "4"]);
        read_deduped_records(&baseline_out)
    });

    corrupt_last_block_crc(&input_bam);

    let output_bam = temp_dir.path().join("output.bam");
    let mut args = vec![
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--threads",
        "4",
    ];
    args.extend_from_slice(crc_args);
    let result = MarkDuplicates::try_parse_from(args)
        .expect("failed to parse dedup args")
        .execute("fgumi dedup");

    if expect_ok {
        result.expect("--no-check-crc on the chain path must accept a corrupted BGZF CRC32");
        let records = read_deduped_records(&output_bam);
        assert_eq!(
            baseline.expect("baseline is captured for the accept case"),
            records,
            "chain --no-check-crc output must be identical to the intact-file run"
        );
    } else {
        let err = result.expect_err("chain path must reject a corrupted BGZF CRC32");
        let message = format!("{err:#}");
        assert!(message.to_uppercase().contains("CRC32"), "error should mention CRC32: {message}");
    }
}

/// The `--duplication-ladder` (and `--metrics` / `--family-size-histogram`)
/// text outputs at `--threads 4` are byte-identical to the no-flag (single-worker)
/// oracle. The BAM output is compared at the decoded-record level (via
/// `read_deduped_records` below), not byte-for-byte on the serialized stream, so a
/// pure BAM header or BGZF-encoding regression is out of this test's scope; the
/// order-sensitive byte-parity claim applies to the three metric text files.
///
/// This MUST run multi-threaded: the ladder is order-sensitive (it samples a
/// saturation curve at cumulative-template intervals), and its recording seam
/// is the chain's serial `MiAssign` step, which only actually reorders at
/// `--threads > 1`. At a single worker a reorder regression would slip through.
/// The input carries several hundred position groups (so batches span many
/// in-flight batches at `--threads 4`) across two libraries (so per-library
/// ladder rows are exercised), with a small `--ladder-interval` so rows are
/// sampled mid-stream rather than only at `finish()`.
#[test]
fn test_dedup_threaded_duplication_ladder_parity() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");

    let header = create_multi_library_header("chr1", 10000);
    let mut records = Vec::new();
    for i in 0..400i32 {
        let start = 100 + i * 20;
        let (rg, umi) = if i % 2 == 0 { ("RG1", "AAAAAAAA") } else { ("RG2", "CCCCCCCC") };
        // Non-uniform group sizes (2..6 templates) are essential: a ladder built
        // from uniform increments is insensitive to group order, so it could not
        // detect a reordering regression. Varying the per-group (templates,
        // duplicates) makes the sampled saturation curve depend on the exact
        // coordinate order the recorder observes.
        let count = 2 + usize::try_from(i % 5).expect("0..5 fits usize");
        records.extend(create_duplicate_group_with_rg(&format!("p{i}"), umi, count, start, rg));
    }
    create_sorted_bam_with_header(&input_bam, &header, records);

    // Run dedup writing the BAM plus all three metric outputs; `extra` carries
    // the thread flags (empty = the no-flag single-worker oracle).
    let run = |tag: &str, extra: &[&str]| {
        let out = temp_dir.path().join(format!("{tag}.bam"));
        let ladder = temp_dir.path().join(format!("{tag}.ladder.txt"));
        let metrics = temp_dir.path().join(format!("{tag}.metrics.txt"));
        let hist = temp_dir.path().join(format!("{tag}.hist.txt"));
        let mut args = vec![
            "--strategy",
            "identity",
            "--duplication-ladder",
            ladder.to_str().unwrap(),
            "--ladder-interval",
            "7",
            "--metrics",
            metrics.to_str().unwrap(),
            "--family-size-histogram",
            hist.to_str().unwrap(),
            "--compression-level",
            "1",
        ];
        args.extend_from_slice(extra);
        dedup_run(&input_bam, &out, &args);
        (out, ladder, metrics, hist)
    };

    let (oracle_out, oracle_ladder, oracle_metrics, oracle_hist) = run("oracle", &[]);
    let (chain_out, chain_ladder, chain_metrics, chain_hist) = run("chain", &["--threads", "4"]);

    // Sanity: the ladder is non-vacuous (mid-stream rows actually landed).
    assert!(
        !read_dedup_metrics_rows(&oracle_ladder).is_empty(),
        "ladder must have rows, else parity is vacuous"
    );

    // The ladder is the order-sensitive file — its byte-identity is the point of
    // this test. Metrics and family-size histogram are order-insensitive
    // aggregates but checked too for completeness.
    assert_eq!(
        fs::read(&oracle_ladder).unwrap(),
        fs::read(&chain_ladder).unwrap(),
        "duplication ladder diverged between the no-flag oracle and --threads 4"
    );
    assert_eq!(
        fs::read(&oracle_metrics).unwrap(),
        fs::read(&chain_metrics).unwrap(),
        "metrics diverged between the no-flag oracle and --threads 4"
    );
    assert_eq!(
        fs::read(&oracle_hist).unwrap(),
        fs::read(&chain_hist).unwrap(),
        "family-size histogram diverged between the no-flag oracle and --threads 4"
    );
    assert_eq!(
        read_deduped_records(&oracle_out),
        read_deduped_records(&chain_out),
        "output records diverged between the no-flag oracle and --threads 4"
    );
}

/// Complement to the `group` #901 regression, on a fixture that exercises the
/// full PCR-duplicate marking contract rather than mere retention. `dedup` must:
///
/// 1. Mark the correct read in each duplicate family: the representative (highest
///    base-quality template) is kept unflagged and every other template in the
///    family gets the `PCR/optical duplicate` flag (`0x400`).
/// 2. *Retain* a `tc`-keyed secondary/supplementary read (the opposite of `group`,
///    which filters it) and propagate its primary's duplicate status onto it —
///    guarding against a regression that hoists the secondary/supplementary filter
///    above the `include_secondary_supplementary` guard, or that marks primaries
///    but skips the coalesced non-primary record.
///
/// The fixture is 10 paired templates across four independent duplicate families
/// (distinct coordinate + UMI, so they never cross-contaminate) of sizes 1, 4, 3,
/// and 2. Within each family every template gets a *distinct* base quality, so the
/// representative is the unique maximum — deterministic, with no score tie whose
/// resolution would depend on stream order. Every one of the 20 primary reads is
/// asserted to carry exactly the flag its family membership dictates. The flagged
/// alignment is attached to a marked duplicate (`famD_dup`), so its output flag
/// pins the propagation this test's ancestor could not: the single-template
/// fixture it replaced never marked any record duplicate.
#[rstest]
#[case::secondary(flags::SECONDARY)]
#[case::supplementary(flags::SUPPLEMENTARY)]
fn test_dedup_marks_families_and_flags_tc_keyed_secondary_supplementary(#[case] extra_flag: u16) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Four duplicate families at distinct coordinates and UMIs, of sizes 1/4/3/2.
    // Each entry is (UMI, start position, templates), where a template is a
    // (QNAME base, base quality) pair — `create_template_qual` builds one template
    // per pair, named `{base}_0`. Within a family the unique top quality (40) is the
    // representative and the rest (35/30/25) are marked duplicate.
    #[expect(clippy::type_complexity, reason = "an inline fixture table of duplicate families")]
    let families: [(&str, i32, &[(&str, u8)]); 4] = [
        // Family A: a lone template — a singleton is never a duplicate.
        ("AAAAAAAA", 100, &[("famA_rep", 40)]),
        // Family B: 4 templates -> 1 kept + 3 marked.
        (
            "CCCCCCCC",
            500,
            &[("famB_rep", 40), ("famB_dup0", 35), ("famB_dup1", 30), ("famB_dup2", 25)],
        ),
        // Family C: 3 templates -> 1 kept + 2 marked.
        ("GGGGGGGG", 900, &[("famC_rep", 40), ("famC_dup0", 35), ("famC_dup1", 30)]),
        // Family D: 2 templates -> 1 kept + 1 marked. This is the highest
        // coordinate, so family D's reads sort last; the flagged alignment below
        // (own position 5000, past every primary) sorts to the very end and
        // coalesces — by QNAME adjacency — onto whichever family-D primary sorts
        // last. `famD_dup` is named so it sorts after `famD_rep` (the
        // template-coordinate tie-break below the shared coordinate is `name_hash`,
        // not lexicographic), making the marked duplicate the trailing record. If
        // that ordering ever changes, the flagged read coalesces onto the wrong
        // primary (or is dropped) and the assertions below fail loudly.
        ("TTTTTTTT", 1300, &[("famD_rep", 40), ("famD_dup", 35)]),
    ];

    // Names that must be kept (representatives) vs. marked duplicate, derived from
    // the family table so the expectation and the fixture cannot drift.
    let mut expected_kept: Vec<String> = Vec::new();
    let mut expected_duplicate: Vec<String> = Vec::new();
    let mut records = Vec::new();
    for (umi, start, templates) in families {
        // Representative = the unique maximum base quality in the family.
        let rep_qual = templates.iter().map(|&(_, q)| q).max().expect("family is non-empty");
        for &(name, qual) in templates {
            records.extend(create_template_qual(name, umi, start, qual));
            let read_name = format!("{name}_0");
            if qual == rep_qual {
                expected_kept.push(read_name);
            } else {
                expected_duplicate.push(read_name);
            }
        }
    }

    // A `tc`-keyed secondary/supplementary alignment of `famD_dup` (a marked
    // duplicate). Its `tc` tag carries family D's template coordinate — R1 fwd
    // unclipped-5' = 1300, R2 rev unclipped-5' = 1407 -> [0,1300,0,0,1407,1] — the
    // resolved key dedup uses to place it in family D's molecule. dedup coalesces
    // it into `famD_dup`'s template, where it must inherit that template's
    // duplicate flag.
    let supp_primary = "famD_dup_0";
    let mut supp = SamBuilder::new();
    supp.read_name(supp_primary.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        // R1 of `famD_dup_0`, whose primary R2 is reverse-strand, so `MATE_REVERSE`
        // must be set to match the paired primary records' mate-strand semantics.
        .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE | extra_flag)
        .ref_id(0)
        .pos(5000)
        .mapq(60)
        .cigar_ops(&[8u32 << 4])
        .mate_ref_id(0)
        .mate_pos(1399)
        .add_string_tag(SamTag::RX, b"TTTTTTTT")
        .add_string_tag(SamTag::MC, b"8M")
        .add_array_i32(SamTag::TC, &[0, 1300, 0, 0, 1407, 1]);
    records.push(supp.build());

    create_sorted_bam(&input_bam, records);
    let cmd = MarkDuplicates::try_parse_from([
        "dedup",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse dedup args");
    cmd.execute("fgumi dedup").expect("dedup should succeed");

    // Collect the full output: primary reads keyed by QNAME -> the duplicate flag on
    // each of that template's records (R1 and R2 must agree), plus the retained
    // secondary/supplementary alignment.
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut primary_flags: std::collections::HashMap<String, Vec<bool>> =
        std::collections::HashMap::new();
    let mut secondary_supplementary: Vec<(String, bool)> = Vec::new();
    let mut total = 0usize;
    for record in reader.record_bufs(&header) {
        let record = record.expect("read dedup output record");
        let flag = record.flags();
        let name = record.name().map(ToString::to_string).expect("output record has a name");
        total += 1;
        if flag.is_secondary() || flag.is_supplementary() {
            secondary_supplementary.push((name, flag.is_duplicate()));
        } else {
            primary_flags.entry(name).or_default().push(flag.is_duplicate());
        }
    }

    // 10 templates * 2 mates + 1 flagged alignment, nothing removed (mark mode).
    assert_eq!(total, 21, "mark mode retains all 20 primary reads plus the flagged alignment");
    assert_eq!(primary_flags.len(), 10, "every one of the 10 templates must be present by QNAME");

    // Every primary template carries exactly the flag its family membership dictates,
    // on BOTH mates — checked read-by-read, not merely by count.
    for name in &expected_kept {
        assert_eq!(
            primary_flags.get(name).map(Vec::as_slice),
            Some([false, false].as_slice()),
            "representative {name} must keep both mates unflagged"
        );
    }
    for name in &expected_duplicate {
        assert_eq!(
            primary_flags.get(name).map(Vec::as_slice),
            Some([true, true].as_slice()),
            "duplicate {name} must have the PCR-duplicate flag on both mates"
        );
    }

    // The flagged alignment is retained, belongs to its `famD_dup` primary, and
    // inherits that primary's duplicate flag — the propagation this test pins.
    assert_eq!(
        secondary_supplementary,
        vec![(supp_primary.to_string(), true)],
        "the tc-keyed sec/supp read must be retained as {supp_primary}'s and marked duplicate"
    );
}

// ============================================================================
// --verify (strict template-coordinate sort-order gate)
// ============================================================================

/// Write `records` verbatim (NO sorting) under a header that advertises
/// `SS:template-coordinate`. Unlike [`create_sorted_bam`], which shells out to
/// `fgumi sort`, this preserves the caller's record order, so the header-level
/// ordering check passes while the records can be genuinely out of order — the
/// exact shape `--verify` exists to catch.
fn write_bam_tc_header_unsorted(path: &Path, records: &[RawRecord]) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for record in records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Run `dedup --verify` (plus `threads`), returning the raw execute result so a
/// test can assert on either success or the ordering error.
fn dedup_verify_result(input: &Path, output: &Path, threads: &[&str]) -> anyhow::Result<()> {
    let mut args = vec![
        "dedup",
        "--input",
        input.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--verify",
    ];
    args.extend_from_slice(threads);
    MarkDuplicates::try_parse_from(args).expect("failed to parse dedup args").execute("fgumi dedup")
}

/// `--verify` on a correctly template-coordinate-sorted input must succeed and
/// produce output record-for-record identical to the same run without `--verify`
/// — the flag is a precondition gate, not a mode, so it must not perturb the
/// result (and `--output` is still written). Covers the non-chain path and the
/// `--threads N` chain path.
#[rstest]
#[case::single_threaded(&[])]
#[case::chain_threads2(&["--threads", "2"])]
fn test_dedup_verify_accepts_sorted_input(#[case] threads: &[&str]) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    // Ascending start positions → correctly template-coordinate sorted.
    let mut records = create_duplicate_group("dup1", "ACGTACGT", 3, 100);
    records.extend(create_duplicate_group("dup2", "TGCATGCA", 2, 500));
    create_sorted_bam(&input_bam, records);

    let baseline_out = temp_dir.path().join("baseline.bam");
    dedup_run(&input_bam, &baseline_out, threads);
    let verified_out = temp_dir.path().join("verified.bam");
    let mut extra = threads.to_vec();
    extra.push("--verify");
    dedup_run(&input_bam, &verified_out, &extra);

    let baseline = read_deduped_records(&baseline_out);
    assert_eq!(baseline.len(), 10, "sanity: all 10 reads present (duplicates marked, not removed)");
    assert_eq!(
        baseline,
        read_deduped_records(&verified_out),
        "--verify must not change dedup output on a correctly-sorted input",
    );
}

/// Input whose positions go backwards, despite a header that claims
/// template-coordinate order, is rejected with an error that names the read and
/// says how to sort, with or without `--verify`. With 70 filler groups the step
/// back falls in the second 64-group batch, and with 63 at its boundary.
#[rstest]
fn test_dedup_rejects_out_of_order_input(
    #[values(0, 62, 63, 70)] fillers: i32,
    #[values("1", "4")] threads: &str,
    #[values(false, true)] verify: bool,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    // Written verbatim: `fgumi sort` would put `early` first.
    let mut records: Vec<_> = (0..fillers)
        .flat_map(|i| create_duplicate_group(&format!("filler{i}"), "ACGTACGT", 1, 200 + i))
        .collect();
    records.extend(create_duplicate_group("late", "ACGTACGT", 2, 500));
    records.extend(create_duplicate_group("early", "TGCATGCA", 2, 100));
    write_bam_tc_header_unsorted(&input_bam, &records);

    let verify = if verify { "true" } else { "false" };
    let output = temp_dir.path().join("out.bam");
    let args = ["--threads", threads, "--verify", verify];
    let args =
        [&["dedup", "-i", input_bam.to_str().unwrap(), "-o", output.to_str().unwrap()], &args[..]];
    let error = MarkDuplicates::try_parse_from(args.concat())
        .unwrap()
        .execute("test")
        .expect_err("out-of-order input must be rejected");
    let message = format!("{error:#}");
    for expected in [
        "template-coordinate sort order",
        "record 'early_",
        "record 'late_",
        "fgumi sort --order template-coordinate",
    ] {
        assert!(message.contains(expected), "no {expected:?} in: {message}");
    }
}

/// Without `--verify`, cell barcodes at one position may come in any order:
/// samtools compares them as strings and `fgumi sort` by hash.
#[rstest]
fn test_dedup_accepts_any_cell_barcode_order(
    #[values(["AAAAAAAA", "TTTTTTTT"], ["TTTTTTTT", "AAAAAAAA"])] cells: [&str; 2],
    #[values("1", "4")] threads: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let records = [("readA", cells[0]), ("readB", cells[1])]
        .map(|(name, cell)| single_end_rg_cb_mi(name, 501, "RG1", cell, "1"));
    write_bam_tc_header_unsorted(&input_bam, &records);

    let output = temp_dir.path().join("out.bam");
    dedup_run(&input_bam, &output, &["--no-umi", "--threads", threads]);
    let mut written: Vec<_> = read_deduped_records(&output)
        .iter()
        .map(|record| (record.name().unwrap().to_string(), record.flags().is_duplicate()))
        .collect();
    written.sort();
    assert_eq!(written, [("readA".to_string(), false), ("readB".to_string(), false)]);
}

/// dedup's chain verify path must accept a correctly-sorted input that spans many
/// pipeline batches under multi-worker reordering — the sibling of group's
/// `test_group_verify_accepts_sorted_multi_batch_chain`. Both commands wire the
/// same serial `GroupByPosition` step, so the reorder-across-batches risk is
/// identical; dedup additionally uses `with_secondary_supplementary`, so this also
/// exercises verify on that grouper variant across batch boundaries.
#[test]
fn test_dedup_verify_accepts_sorted_multi_batch_chain() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    // 600 single-pair templates at distinct ascending positions → many position
    // groups spanning multiple pipeline batches (both the position-group
    // accumulator and the upstream decode batch).
    let mut records = Vec::new();
    for i in 0..600i32 {
        records.extend(create_duplicate_group(&format!("t{i}"), "ACGTACGT", 1, 100 + i * 10));
    }
    create_sorted_bam(&input_bam, records);

    let baseline_out = temp_dir.path().join("baseline.bam");
    dedup_run(&input_bam, &baseline_out, &["--threads", "4"]);
    let verified_out = temp_dir.path().join("verified.bam");
    dedup_run(&input_bam, &verified_out, &["--threads", "4", "--verify"]);

    let baseline = read_deduped_records(&baseline_out);
    assert_eq!(
        baseline.len(),
        1200,
        "600 pairs → 1200 reads present (duplicates marked, not removed)"
    );
    assert_eq!(
        baseline,
        read_deduped_records(&verified_out),
        "--verify must accept a correctly-sorted input spanning many pipeline batches under \
         multi-worker reordering, and must not change the output",
    );
}

/// Build a single-end mapped read carrying `RG` and `CB` tags at `start`
/// (1-based). Used to exercise the cell-barcode lane of the template-coordinate
/// sort key, which `--verify` must key on to match `fgumi sort`'s default.
fn single_end_rg_cb(name: &str, start: i32, rg_id: &str, cb: &str) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(0) // unpaired, mapped, forward
        .ref_id(0)
        .pos(start - 1)
        .mapq(60)
        .cigar_ops(&[8 << 4]) // 8M
        .add_string_tag(SamTag::RX, b"ACGTACGT")
        .add_string_tag(SamTag::RG, rg_id.as_bytes())
        .add_string_tag(SamTag::CB, cb.as_bytes());
    b.build()
}

/// Write `records` under `header`, then sort with `fgumi sort --order
/// template-coordinate` using the DEFAULT `--key-types` (auto-detect, which
/// INCLUDES the CB lane for CB-tagged input). Unlike [`create_sorted_bam`], which
/// passes `--key-types mi` and drops the CB lane, this reproduces the exact order
/// the command `--verify`'s help/error tells users to run.
fn sort_default_keytypes(
    temp_dir: &Path,
    header: &noodles::sam::Header,
    records: &[RawRecord],
) -> std::path::PathBuf {
    let unsorted = temp_dir.join("cb_unsorted.bam");
    let mut writer =
        bam::io::Writer::new(fs::File::create(&unsorted).expect("Failed to create BAM file"));
    writer.write_header(header).expect("Failed to write header");
    for r in records {
        writer.write_alignment_record(header, &to_record_buf(r)).expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");

    let sorted = temp_dir.join("cb_sorted.bam");
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args([
            "sort",
            "-i",
            unsorted.to_str().unwrap(),
            "-o",
            sorted.to_str().unwrap(),
            "--order",
            "template-coordinate",
        ])
        .status()
        .expect("failed to spawn `fgumi sort` for CB test input");
    assert!(status.success(), "failed to template-coordinate sort CB test input");
    sorted
}

/// `fgumi sort --order template-coordinate` keys on the `CB` tag by default
/// (`parse_cell_tag`) and compares library before `cb_hash` (samtools' order).
/// Two same-position reads whose `CB` order is the OPPOSITE of their library
/// order are emitted in library order, and `--verify`, which keys on `CB` too,
/// must accept that. `cb_hash(AAAAAAAA) < cb_hash(TTTTTTTT)` under fgumi's
/// fixed-seed hasher, so pairing `CB=AAAAAAAA` with the higher library ordinal
/// (`libB` = `RG2`) makes the library-sorted order run CB-descending. (Sorted via
/// `fgumi sort` itself, so the input is genuinely what the recommended command
/// produces, whatever the hash.)
#[test]
fn test_dedup_verify_accepts_library_sorted_multi_library_cb_input() {
    let temp_dir = TempDir::new().unwrap();
    let header = create_multi_library_header("chr1", 10000);
    let records = [
        single_end_rg_cb("readA", 501, "RG1", "TTTTTTTT"), // libA (ordinal 1), high cb_hash
        single_end_rg_cb("readB", 501, "RG2", "AAAAAAAA"), // libB (ordinal 2), low cb_hash
    ];
    let sorted = sort_default_keytypes(temp_dir.path(), &header, &records);

    let out = temp_dir.path().join("out.bam");
    dedup_verify_result(&sorted, &out, &[])
        .expect("--verify must accept the CB-sorted multi-library input `fgumi sort` produced");
}

/// [`single_end_rg_cb`] with an `MI` tag.
fn single_end_rg_cb_mi(name: &str, start: i32, rg_id: &str, cb: &str, mi: &str) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(0) // unpaired, mapped, forward
        .ref_id(0)
        .pos(start - 1)
        .mapq(60)
        .cigar_ops(&[8 << 4]) // 8M
        .add_string_tag(SamTag::RX, b"ACGTACGT")
        .add_string_tag(SamTag::RG, rg_id.as_bytes())
        .add_string_tag(SamTag::CB, cb.as_bytes())
        .add_string_tag(SamTag::MI, mi.as_bytes());
    b.build()
}

/// Regression for the CB-keying bug: `--verify` must key on `CB`, as `fgumi sort
/// --order template-coordinate` does by default. Two same-position reads in one
/// library whose `CB` order is the OPPOSITE of their MI order are emitted by that
/// sort in `CB` order (`cb_hash(AAAAAAAA) < cb_hash(TTTTTTTT)` under fgumi's
/// fixed-seed hasher), so the MI runs descending. A CB-blind verifier
/// (`cell_tag = None`) would see the MI lane out of order and spuriously reject.
#[test]
fn test_dedup_verify_accepts_cb_sorted_input_whose_mi_order_disagrees() {
    let temp_dir = TempDir::new().unwrap();
    let header = create_multi_library_header("chr1", 10000);
    let records = [
        single_end_rg_cb_mi("readA", 501, "RG1", "TTTTTTTT", "1"), // high cb_hash, low MI
        single_end_rg_cb_mi("readB", 501, "RG1", "AAAAAAAA", "2"), // low cb_hash, high MI
    ];
    let sorted = sort_default_keytypes(temp_dir.path(), &header, &records);

    let out = temp_dir.path().join("out.bam");
    dedup_verify_result(&sorted, &out, &[])
        .expect("--verify must accept the CB-sorted input `fgumi sort` produced");
}

/// A coordinate-ordered (mate-interleaved) paired file is a realistic mislabel:
/// records physically in `SO:coordinate` order but under a header advertising
/// `SS:template-coordinate`. That is NOT template-coordinate order — coordinate
/// sort interleaves mates by each read's own leftmost position instead of
/// grouping a template's two reads at their shared canonical coordinate — so
/// `--verify` must reject it. (An *honestly*-labeled non-TC file, i.e. an
/// `SO:coordinate`/`SO:queryname` header, is already rejected upstream by the
/// header-ordering check before `--verify` runs; this exercises the record-order
/// discontinuity that check cannot see.)
#[test]
fn test_dedup_verify_rejects_coordinate_ordered_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    // Two templates. Template-coordinate order keeps each mate pair adjacent
    // (T1.R1,T1.R2,T2.R1,T2.R2); coordinate order interleaves them by leftmost
    // position: R1@100, R1@150, R2@200, R2@250.
    let t1 = create_duplicate_group("T1", "ACGTACGT", 1, 100); // [R1@100, R2@200]
    let t2 = create_duplicate_group("T2", "TGCATGCA", 1, 150); // [R1@150, R2@250]
    let coordinate_order = vec![t1[0].clone(), t2[0].clone(), t1[1].clone(), t2[1].clone()];
    write_bam_tc_header_unsorted(&input_bam, &coordinate_order);

    let out = temp_dir.path().join("out.bam");
    let err = dedup_verify_result(&input_bam, &out, &[])
        .expect_err("coordinate-ordered (mate-interleaved) input must be rejected under --verify");
    assert!(
        format!("{err:#}").contains("template-coordinate sort order"),
        "error should name the ordering requirement, got: {err:#}",
    );
}

/// A UMI over 32 bases cannot be error-corrected, so `dedup` groups it only with identical
/// UMIs and ends the run with a warning counting the templates that had one: here two
/// templates with the 33-base UMI and one with a neighbour one mismatch away, plus two more
/// with the 33-base UMI at a second position.
#[rstest]
fn test_dedup_warns_about_umis_too_long_to_correct(#[values("1", "4")] threads: &str) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let long = "A".repeat(33);
    let near = format!("{}C", "A".repeat(32));
    let mut records = create_duplicate_group("long", &long, 2, 100);
    records.extend(create_duplicate_group("near", &near, 1, 100));
    // A second position group, so the warning's count is summed across groups.
    records.extend(create_duplicate_group("far", &long, 2, 5000));
    create_sorted_bam(&input_bam, records);

    let stderr = run_and_capture_logs(
        "dedup",
        &input_bam,
        &output_bam,
        &["--threads", threads, "--strategy", "adjacency", "--edits", "1"],
    );
    let expected = "5 templates had a UMI longer than 32 bases (each half, for the paired \
                    strategy) or, for edit and adjacency without --min-umi-length, over 64 \
                    characters. UMIs that long cannot be error-corrected, so each was grouped \
                    only with identical UMIs.";
    let warnings: Vec<&str> =
        stderr.lines().filter(|line| line.contains("cannot be error-corrected")).collect();
    assert!(
        warnings.len() == 1 && warnings[0].ends_with(expected),
        "expected one line ending {expected:?}; got:\n{stderr}"
    );

    // Grouped only with identical UMIs: at each position one of the two templates with the
    // 33-base UMI is the other's duplicate, and `near`, one mismatch away, is in a molecule of
    // its own. Had it joined the `long` molecule, two of those three templates would be
    // duplicates.
    let (_, output) = read_raw(&output_bam);
    let mut reads: BTreeMap<String, usize> = BTreeMap::new();
    let mut duplicates: BTreeMap<String, usize> = BTreeMap::new();
    for record in &output {
        let name = String::from_utf8_lossy(fgumi_raw_bam::read_name(record)).into_owned();
        if fgumi_raw_bam::RawRecordView::new(record).flags() & flags::DUPLICATE != 0 {
            *duplicates.entry(name.clone()).or_default() += 1;
        }
        *reads.entry(name).or_default() += 1;
    }
    let expected_reads: BTreeMap<String, usize> = ["far_0", "far_1", "long_0", "long_1", "near_0"]
        .into_iter()
        .map(|name| (name.to_string(), 2))
        .collect();
    assert_eq!(reads, expected_reads, "every template's two reads are written");
    assert!(!duplicates.contains_key("near_0"), "near_0 is not a duplicate: {duplicates:?}");
    let prefixes: Vec<&str> =
        duplicates.keys().map(|name| name.split('_').next().unwrap_or_default()).collect();
    assert_eq!(prefixes, ["far", "long"], "one duplicate template per position: {duplicates:?}");
    assert!(duplicates.values().all(|&reads| reads == 2), "both reads of each: {duplicates:?}");
}

/// `dedup` output is identical at `--threads 1` and `--threads 4`, including when a position
/// group's UMI neighbour discovery runs on the shared assigner pool (at `--threads 1` no pool
/// is built).
///
/// One position holds the planted families `test_group_pooled_discovery_matches_across_threads`
/// uses (1,000 12-base centres with four templates each and about 4,000 one- and two-mismatch
/// variants with one each), so the run makes many multi-template molecules; `pool_routing`
/// checks on the real gates that at `--edits 2` the position reaches the pool, and at
/// `--edits 1` it does so only with 2,000 centres (about 10,000 distinct UMIs, past the k=1
/// gate's 9,216), not with 1,000.
#[rstest]
#[case::edit_edits_2("edit", "2", 1_000, true)]
#[case::adjacency_edits_2("adjacency", "2", 1_000, true)]
#[case::edit_edits_1("edit", "1", 1_000, false)]
#[case::adjacency_edits_1("adjacency", "1", 1_000, false)]
#[case::edit_edits_1_routed("edit", "1", 2_000, true)]
#[case::adjacency_edits_1_routed("adjacency", "1", 2_000, true)]
fn test_dedup_pooled_discovery_matches_across_threads(
    #[case] strategy: &str,
    #[case] edits: &str,
    #[case] centres: usize,
    #[case] routed: bool,
) {
    let families = planted_umi_families(centres, 4);
    let templates: usize = families.iter().map(|(_, templates)| templates).sum();
    let parsed_strategy = match strategy {
        "edit" => fgumi_umi::assigner::Strategy::Edit,
        "adjacency" => fgumi_umi::assigner::Strategy::Adjacency,
        other => panic!("no case uses --strategy {other}"),
    };
    let (pooled, molecules) = pool_routing(parsed_strategy, edits.parse().unwrap(), &families);
    assert_eq!(pooled, routed, "the input must reach the pool exactly when expected");
    assert!(molecules > 100, "the input must make many molecules, got {molecules}");

    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let records = families.iter().enumerate().flat_map(|(i, (umi, count))| {
        create_duplicate_group(&format!("t{i:05}"), umi, *count, 100)
    });
    create_sorted_bam(&input_bam, records.collect());

    let run = |threads: &str| {
        let output_bam = temp_dir.path().join(format!("threads{threads}.bam"));
        MarkDuplicates::try_parse_from([
            "dedup",
            "--input",
            input_bam.to_str().unwrap(),
            "--output",
            output_bam.to_str().unwrap(),
            "--strategy",
            strategy,
            "--edits",
            edits,
            "--threads",
            threads,
            "--compression-level",
            "1",
        ])
        .expect("failed to parse dedup args")
        .execute("fgumi dedup")
        .expect("dedup must succeed");
        (dedup_output_summary(&output_bam), read_deduped_records(&output_bam))
    };
    let (threads1, records1) = run("1");
    let (_, records4) = run("4");
    assert_eq!(threads1.len(), 2 * templates, "both reads of every template are written");
    let distinct_mi: std::collections::HashSet<_> =
        threads1.iter().filter_map(|(_, _, mi)| mi.as_ref()).collect();
    assert!(distinct_mi.len() > 100, "many molecules, got {}", distinct_mi.len());
    assert!(
        distinct_mi.len() < templates / 2,
        "molecules span several templates, got {}",
        distinct_mi.len()
    );
    assert_eq!(records1, records4, "--threads 4 output must match --threads 1 record for record");
}

/// A run that fails part-way writes none of its metrics files, leaves an earlier run's files
/// alone, and logs its partial counts but no completion line.
#[rstest]
fn a_failed_dedup_writes_no_metrics(
    #[values(false, true)] existing: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let path = |name: &str| dir.path().join(name);
    let input = path("input.bam");
    let records = (0..3_000)
        .flat_map(|i| create_duplicate_group(&format!("dup{i:05}"), "ACGTACGT", 3, 100 + i));
    create_sorted_bam(&input, records.collect());
    let files = ["metrics.txt", "sizes.txt", "ladder.txt"].map(path);
    let stderr = assert_failed_run_reports_nothing(
        &[
            "dedup",
            "-i",
            utf8_path(&input),
            "-o",
            "/dev/stdout",
            "--strategy",
            "identity",
            "--edits",
            "0",
            "--metrics",
            utf8_path(&files[0]),
            "--family-size-histogram",
            utf8_path(&files[1]),
            "--duplication-ladder",
            utf8_path(&files[2]),
            "--compression-level",
            "0",
            "--threads",
            threads,
        ],
        &files,
        existing,
    );
    assert!(logged_count(&stderr, "Deduplication: ") > 0, "{stderr}");
}

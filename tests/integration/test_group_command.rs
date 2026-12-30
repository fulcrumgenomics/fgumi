//! Integration tests for the group command with new metrics infrastructure.
//!
//! These tests invoke `GroupReadsByUmi::execute()` in-process.

use clap::Parser;
use fgoxide::io::DelimFile;
use fgumi_lib::commands::command::Command;
use fgumi_lib::commands::group::GroupReadsByUmi;
use fgumi_lib::metrics::UmiGroupingMetrics;
use noodles::bam;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use rstest::rstest;
use std::fs;
use std::path::PathBuf;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::{
    create_minimal_header, create_umi_family, create_umi_family_at_pos, planted_umi_families,
    to_record_buf, write_bam,
};
use crate::helpers::cli::run_and_capture_logs;
use crate::helpers::umi_routing::pool_routing;
use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{RawRecord, SamBuilder, flags};

/// Test that the group command properly writes metrics in the new format.
#[test]
fn test_group_command_writes_new_metrics() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_file = temp_dir.path().join("metrics.txt");

    // Create test BAM file with multiple UMI families
    create_test_input_bam(&input_bam);

    // Run the group command
    let cmd = GroupReadsByUmi::try_parse_from([
        "group",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--edits",
        "0",
        "--grouping-metrics",
        metrics_file.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse group args");
    cmd.execute("fgumi group").expect("Failed to run group command");
    assert!(output_bam.exists(), "Output BAM not created");
    assert!(metrics_file.exists(), "Metrics file not created");

    // group's `@HD` advertises SS:template-coordinate ("Output is always written in
    // template-coordinate order"); gate that claim against the bytes it wrote.
    assert_bam_sorted(&output_bam, "template-coordinate", Some("mi"));

    // Read and validate metrics
    let metrics: Vec<UmiGroupingMetrics> =
        DelimFile::default().read_tsv(&metrics_file).expect("Failed to read metrics file");

    assert_eq!(metrics.len(), 1, "Expected exactly one metrics record");

    let metric = &metrics[0];

    // Assert the exact serialized fgbio columns against `create_test_input_bam`'s known
    // structure: three families of 10 + 5 + 15 single-end reads, all PF, all mapq 60, all
    // carrying a valid 8bp UMI with no Ns — so every record is accepted and nothing is
    // discarded. The `.grouping_metrics.txt` matches fgbio's 5-column `UmiGroupingMetric`;
    // `total_records`/`unique_molecule_ids` are fgumi-internal (`#[serde(skip)]`) and read
    // back as zero, so they are not asserted here.
    assert_eq!(metric.accepted_records, 30, "all 30 input records should be accepted");
    assert_eq!(metric.discarded_non_pf, 0);
    assert_eq!(metric.discarded_poor_alignment, 0);
    assert_eq!(metric.discarded_ns_in_umi, 0);
    assert_eq!(metric.discarded_umi_too_short, 0);
}

/// Test that the group command handles UMIs with N bases correctly.
#[test]
fn test_group_command_rejects_n_bases_in_umi() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_file = temp_dir.path().join("metrics.txt");

    // Create BAM with UMIs containing N bases
    create_test_bam_with_n_umis(&input_bam);

    let cmd = GroupReadsByUmi::try_parse_from([
        "group",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--edits",
        "0",
        "--grouping-metrics",
        metrics_file.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse group args");
    cmd.execute("fgumi group").expect("Failed to run group command");

    // Read metrics and verify N rejection tracking
    let metrics: Vec<UmiGroupingMetrics> =
        DelimFile::default().read_tsv(&metrics_file).expect("Failed to read metrics");

    let metric = &metrics[0];
    assert!(metric.discarded_ns_in_umi > 0, "Should have discarded reads with N in UMI");
}

/// `group`'s metrics file is fgbio's `UmiGroupingMetric` and must stay exactly
/// five columns with fgbio's spellings, whatever fgumi tracks internally. The
/// struct-level test in `fgumi-metrics` pins the serialization; this pins what the
/// command actually writes to disk, so an internal refactor of the filter
/// accounting cannot change the file fgbio has to be able to read. Only with
/// `--no-half-mapped-join`: by default the file adds the half-mapped columns.
#[test]
fn test_grouping_metrics_header_is_fgbio_five_columns() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let metrics_file = temp_dir.path().join("metrics.txt");

    create_test_input_bam(&input_bam);

    let cmd = GroupReadsByUmi::try_parse_from([
        "group",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--strategy",
        "identity",
        "--edits",
        "0",
        "--grouping-metrics",
        metrics_file.to_str().unwrap(),
        "--compression-level",
        "1",
        "--no-half-mapped-join",
    ])
    .expect("failed to parse group args");
    cmd.execute("fgumi group").expect("Failed to run group command");

    let content = fs::read_to_string(&metrics_file).expect("Failed to read metrics file");
    assert_eq!(
        content.lines().next(),
        Some(
            "accepted_sam_records\tdiscarded_non_pf\tdiscarded_poor_alignment\t\
             discarded_ns_in_umi\tdiscarded_umis_to_short"
        )
    );
}

/// Helper function to create a test BAM file with multiple UMI families.
fn create_test_input_bam(path: &PathBuf) {
    let header = create_minimal_header("chr1", 10000);

    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));

    writer.write_header(&header).expect("Failed to write header");

    // Create 3 UMI families
    let family1 = create_umi_family("AAAAAAAA", 10, "family1", "ACGTACGT", 30);
    let family2 = create_umi_family("CCCCCCCC", 5, "family2", "TGCATGCA", 30);
    let family3 = create_umi_family("GGGGGGGG", 15, "family3", "ATCGATCG", 30);

    for record in family1.iter().chain(family2.iter()).chain(family3.iter()) {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }

    writer.try_finish().expect("Failed to finish BAM");
}

/// Helper function to create a BAM file with UMIs containing N bases.
fn create_test_bam_with_n_umis(path: &PathBuf) {
    let header = create_minimal_header("chr1", 10000);

    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));

    writer.write_header(&header).expect("Failed to write header");

    // Create families with good and bad UMIs
    let good_family = create_umi_family("AAAAAAAA", 5, "good", "ACGTACGT", 30);
    let bad_family = create_umi_family("NNNNNNNN", 3, "bad", "TGCATGCA", 30);

    for record in good_family.iter().chain(bad_family.iter()) {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }

    writer.try_finish().expect("Failed to finish BAM");
}

// ============================================================================
// --check-crc / --no-check-crc on the default (no `--threads`) chain path (#800)
// ============================================================================

/// Flip a byte in the last BGZF block's CRC32 footer, so decoding that block
/// fails only when CRC verification is on. Requires the file to span at least
/// two blocks so the corrupted block is not the header's block (the header
/// parse always verifies).
fn corrupt_last_block_crc(path: &std::path::Path) {
    let mut bytes = fs::read(path).expect("read bam for corruption");
    let mut cursor: &[u8] = &bytes;
    let blocks = fgumi_lib::bgzf_reader::read_raw_blocks(&mut cursor, 100_000)
        .expect("read bgzf blocks from test bam");
    assert!(
        blocks.len() >= 2,
        "test input must span >= 2 BGZF blocks so the corrupted block isn't the header's; \
         got {} -- generate more records",
        blocks.len()
    );
    let offset: usize =
        blocks[..blocks.len() - 1].iter().map(fgumi_lib::bgzf_reader::RawBgzfBlock::len).sum();
    let last = blocks.last().expect("checked len >= 2 above");
    let crc_off = offset + last.len() - fgumi_lib::bgzf_reader::BGZF_FOOTER_SIZE;
    bytes[crc_off] ^= 0x01;
    fs::write(path, bytes).expect("write corrupted bam");
}

/// Write a single UMI family large enough to span more than one BGZF block (all
/// reads sit at one position on reference 0, so the input is template-coordinate
/// sorted), so the corrupted last block is a record block, not the header's.
fn create_multiblock_group_bam(path: &PathBuf) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for record in &create_umi_family("AAAAAAAA", 3000, "read", "ACGTACGT", 30) {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Build group's argv for the default (no `--threads`) invocation, appending
/// any extra flags (e.g. `--no-check-crc`).
fn group_args<'a>(input: &'a str, output: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec![
        "group",
        "--input",
        input,
        "--output",
        output,
        "--strategy",
        "identity",
        "--edits",
        "0",
        "--compression-level",
        "1",
    ];
    args.extend_from_slice(extra);
    args
}

/// `--no-check-crc` must let `group`'s default (no `--threads`) reader accept a
/// corrupted BGZF CRC32: it decodes through fgumi-bgzf, honoring the flag
/// (#800). Against the noodles reader this path used before, this could not
/// pass.
#[test]
fn test_group_no_check_crc_accepts_corrupted_crc() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    create_multiblock_group_bam(&input_bam);
    // Baseline: group the intact file to pin the expected records.
    let baseline = run_group_records(temp_dir.path(), "baseline", &input_bam, &[]);
    assert!(!baseline.is_empty(), "baseline run must produce grouped records");

    // Corrupt only the last block's CRC32 footer, then re-group with
    // --no-check-crc: it must accept the file AND produce records identical to
    // the intact run (a bit-flipped CRC footer leaves the payload intact, so a
    // correct skip-CRC decode is byte-for-byte identical — not merely non-empty).
    corrupt_last_block_crc(&input_bam);
    let accepted = run_group_records(temp_dir.path(), "nocrc", &input_bam, &["--no-check-crc"]);
    assert_eq!(
        baseline, accepted,
        "--no-check-crc must accept the corrupted CRC and yield records identical to the intact run",
    );
}

/// Default (verify-on for file input) must reject the same corrupted CRC32.
#[test]
fn test_group_rejects_corrupted_crc_by_default() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    create_multiblock_group_bam(&input_bam);
    corrupt_last_block_crc(&input_bam);

    let cmd = GroupReadsByUmi::try_parse_from(group_args(
        input_bam.to_str().unwrap(),
        output_bam.to_str().unwrap(),
        &[],
    ))
    .expect("failed to parse group args");
    let err = cmd
        .execute("fgumi group")
        .expect_err("default (verify-on for file input) must reject a corrupted BGZF CRC32");
    let message = format!("{err:#}");
    assert!(message.to_uppercase().contains("CRC32"), "error should mention CRC32: {message}");
}

/// `--check-crc` must also reject the corrupted CRC32 (forces verification on).
#[test]
fn test_group_check_crc_rejects_corrupted_crc() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    create_multiblock_group_bam(&input_bam);
    corrupt_last_block_crc(&input_bam);

    let cmd = GroupReadsByUmi::try_parse_from(group_args(
        input_bam.to_str().unwrap(),
        output_bam.to_str().unwrap(),
        &["--check-crc"],
    ))
    .expect("failed to parse group args");
    let err =
        cmd.execute("fgumi group").expect_err("--check-crc must reject a corrupted BGZF CRC32");
    let message = format!("{err:#}");
    assert!(message.to_uppercase().contains("CRC32"), "error should mention CRC32: {message}");
}

// ============================================================================
// Chain-backed `group` path (the only execution path since the C4 cutover):
// CRC policy, record-ordering acceptance, and worker-count determinism.
// ============================================================================

/// Read the complete `RecordBuf` for every output record, in output order,
/// asserting an `MI:Z` tag is present on each.
///
/// Positional `Vec` equality across two runs catches both re-ordering and any
/// per-record difference (MI re-numbering, dropped/added records).
fn read_group_records(path: &std::path::Path) -> Vec<noodles::sam::alignment::RecordBuf> {
    use noodles::sam::alignment::record_buf::data::field::Value;
    let mut reader = bam::io::Reader::new(fs::File::open(path).expect("open output bam"));
    let header = reader.read_header().expect("read output header");
    let mi = fgumi_lib::sam::SamTag::MI.to_noodles_tag();
    reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.expect("read output record");
            // Group must assign an MI:Z to every accepted output record; assert
            // that invariant here, then return the COMPLETE record so the parity
            // checks compare every BAM field, not only QNAME/flags/MI (a field
            // that changed outside those three would otherwise slip through).
            let qname = r.name().expect("output record has a name").to_string();
            match r.data().get(&mi) {
                Some(Value::String(_)) => {}
                other => panic!("expected MI:Z string on output record {qname}, got {other:?}"),
            }
            r
        })
        .collect()
}

/// Run `group` on `input`, returning the output records. `extra` is appended to
/// the base argv (e.g. `["--threads", "1"]`, `["--allow-unmapped"]`).
fn run_group_records(
    dir: &std::path::Path,
    tag: &str,
    input: &std::path::Path,
    extra: &[&str],
) -> Vec<noodles::sam::alignment::RecordBuf> {
    let output = dir.join(format!("{tag}.bam"));
    let cmd = GroupReadsByUmi::try_parse_from(group_args(
        input.to_str().unwrap(),
        output.to_str().unwrap(),
        extra,
    ))
    .expect("failed to parse group args");
    cmd.execute("fgumi group").unwrap_or_else(|e| panic!("group ({tag}) failed: {e:#}"));
    read_group_records(&output)
}

/// `group --threads N` must honor `--no-check-crc`/`--check-crc` — the
/// plumbing that threads `effective_check_crc()` into the chain's BGZF
/// decode. Before that plumbing the chain hardcoded verify-on, so
/// `--no-check-crc --threads N` would have wrongly rejected a corrupted-CRC
/// file. The default-mode CRC tests above run through the same chain but
/// don't exercise `--threads`, so they cannot see this path.
#[rstest]
#[case::no_check_crc_accepts(&["--no-check-crc"], true)]
#[case::default_rejects(&[], false)]
#[case::check_crc_rejects(&["--check-crc"], false)]
fn test_group_threaded_crc_policy(#[case] extra: &[&str], #[case] expect_ok: bool) {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    create_multiblock_group_bam(&input_bam);
    // Baseline: group the intact file through the same chain (--threads 1) so the
    // accept case can assert record identity, not merely non-emptiness — a chain-path
    // regression could silently drop the corrupted last block's records yet still
    // write a non-empty file.
    let baseline = expect_ok
        .then(|| run_group_records(temp_dir.path(), "baseline", &input_bam, &["--threads", "1"]));
    corrupt_last_block_crc(&input_bam);

    let mut args = extra.to_vec();
    args.extend_from_slice(&["--threads", "1"]);
    let cmd = GroupReadsByUmi::try_parse_from(group_args(
        input_bam.to_str().unwrap(),
        output_bam.to_str().unwrap(),
        &args,
    ))
    .expect("failed to parse group args");
    let result = cmd.execute("fgumi group");

    if expect_ok {
        result.expect("--no-check-crc --threads must accept a corrupted BGZF CRC32 and complete");
        let records = read_group_records(&output_bam);
        assert_eq!(
            baseline.expect("baseline is captured for the accept case"),
            records,
            "--no-check-crc --threads must accept the corrupted CRC and yield records \
             identical to the intact run, not merely a non-empty file",
        );
    } else {
        let err = result.expect_err("chain path must reject a corrupted BGZF CRC32");
        let message = format!("{err:#}");
        assert!(message.to_uppercase().contains("CRC32"), "error should mention CRC32: {message}");
    }
}

/// Sibling of `dedup`'s `test_dedup_chain_index_threshold_banner_is_strategy_aware`:
/// `group`'s `Index threshold:` startup banner must be strategy/edits-aware,
/// using the shared `common::log_index_threshold` wording exactly -- not the
/// flat `Index threshold: {group.index_threshold}` (the raw `--index-threshold`
/// value, unfloored) the chain path used to emit whenever
/// `matches!(group.effective_strategy, Strategy::Adjacency | Strategy::Paired)`.
///
/// `old_flat_regression_line` is `Some(line)` only when the OLD `matches!`-gated
/// flat `info!` would actually have printed something distinguishable from the
/// NEW correct output for that case's exact config -- i.e. a string that WOULD
/// reappear if `add_group` regressed back to the flat banner. It is `None` for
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
    // `--strategy` is mandatory for `group` (no CLI default), so this pins
    // adjacency at its own edits/index-threshold defaults (1 / 100) -- the most
    // ordinary config, not covered by any `edit`-strategy case above.
    &["--threads", "1", "--strategy", "adjacency"],
    "Index threshold: 100",
    // Old code prints the SAME text here: Adjacency/Paired at edits == 1 report
    // the raw flag verbatim in both old and new code (this is the one branch FIX
    // A left byte-identical to the old flat banner), so there is no distinct
    // flat-regression string to guard against -- this case instead pins that the
    // ordinary default path still reports the plain numeric threshold, unfloored
    // and un-annotated.
    None
)]
fn test_group_chain_index_threshold_banner_is_strategy_aware(
    #[case] extra_args: &[&str],
    #[case] expected_line: &str,
    #[case] old_flat_regression_line: Option<&str>,
) {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    create_test_input_bam(&input_bam);
    let output_bam = temp_dir.path().join("output.bam");

    let stderr = run_and_capture_logs("group", &input_bam, &output_bam, extra_args);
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

/// `Strategy::Paired` companion to
/// `test_group_chain_index_threshold_banner_is_strategy_aware`. Paired grouping
/// requires valid two-segment UMIs and proper paired-end templates, so it
/// cannot share that test's single-end `create_test_input_bam` fixture and runs
/// on its own paired-UMI input instead. Paired at the default `--edits 1`
/// reports the raw `--index-threshold` verbatim in both old and new code (the
/// one branch FIX A left byte-identical to the old flat banner), so — like the
/// `adjacency_default_edits_one` case — there is no distinct flat-regression
/// string to guard against; this case pins that the chain path still emits the
/// `Index threshold:` startup banner for the paired strategy at all.
#[test]
fn test_group_chain_index_threshold_banner_paired_strategy() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Paired-end templates with a valid two-segment (`-`-delimited) UMI so
    // `--strategy paired` accepts them, and `MC` tags (mate CIGAR) so the
    // position grouper accepts the paired reads (it requires `MC` on paired-end
    // input). All pairs share one UMI at the same 5' positions, so they form one
    // molecule group and the fixture is already template-coordinate ordered.
    let header = create_minimal_header("chr1", 10000);
    let paired = |name: &[u8]| -> Vec<RawRecord> {
        let mut r1 = SamBuilder::new();
        r1.read_name(name)
            .ref_id(0)
            .pos(199)
            .mapq(60)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .mate_ref_id(0)
            .mate_pos(399)
            .cigar_ops(&[8u32 << 4])
            .sequence(b"ACGTACGT")
            .qualities(&[30u8; 8])
            .add_string_tag(SamTag::RX, b"AAAA-TTTT")
            .add_string_tag(SamTag::MC, b"8M");
        let mut r2 = SamBuilder::new();
        r2.read_name(name)
            .ref_id(0)
            .pos(399)
            .mapq(60)
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .mate_ref_id(0)
            .mate_pos(199)
            .cigar_ops(&[8u32 << 4])
            .sequence(b"ACGTACGT")
            .qualities(&[30u8; 8])
            .add_string_tag(SamTag::RX, b"AAAA-TTTT")
            .add_string_tag(SamTag::MC, b"8M");
        vec![r1.build(), r2.build()]
    };

    let mut records = paired(b"paired_fam_0");
    records.extend(paired(b"paired_fam_1"));
    records.extend(paired(b"paired_fam_2"));

    let mut writer =
        bam::io::Writer::new(fs::File::create(&input_bam).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for record in &records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");

    let stderr = run_and_capture_logs(
        "group",
        &input_bam,
        &output_bam,
        &["--threads", "1", "--strategy", "paired"],
    );
    assert!(
        stderr.lines().any(|line| line.contains("Index threshold:")),
        "expected the paired strategy to emit an `Index threshold:` startup banner; got:\n{stderr}"
    );
}

/// `FGUMI_SHORT_CIRCUIT` was honored by the retired single-threaded path; the
/// chain builder — now the only execution path — cannot honor it, so `execute_chain`
/// warns and ignores it rather than silently no-op'ing. A dedicated process is
/// required because the trigger is an environment variable (not a CLI flag), and
/// the run must still succeed — the flag is ignored, not an error.
#[test]
fn test_group_chain_warns_and_ignores_short_circuit_env() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    create_test_input_bam(&input_bam);

    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .env("RUST_LOG", "info")
        .env("FGUMI_SHORT_CIRCUIT", "1")
        .args(["group", "-i"])
        .arg(&input_bam)
        .arg("-o")
        .arg(&output_bam)
        .args(["--strategy", "adjacency", "--threads", "1"])
        .output()
        .expect("failed to spawn `fgumi group`");

    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        result.status.success(),
        "FGUMI_SHORT_CIRCUIT must be ignored, not fatal; group failed:\n{stderr}"
    );
    assert!(
        stderr
            .lines()
            .any(|line| line.contains("FGUMI_SHORT_CIRCUIT is not supported by the chain builder")),
        "expected a warning that FGUMI_SHORT_CIRCUIT is ignored on the chain path; got:\n{stderr}"
    );
}

/// Build a template-coordinate-sorted BAM with `n` single-read families at `n`
/// distinct ascending positions, so the input spans `n` position groups and —
/// for `n` past the pipeline's 500-template batch size — multiple batches.
fn create_multi_batch_input_bam(path: &std::path::Path, n: usize) {
    let header = create_minimal_header("chr1", 10_000_000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for i in 0..n {
        for record in
            &create_umi_family_at_pos("AAAAAAAA", 1, &format!("fam{i}"), "ACGTACGT", 30, i + 1)
        {
            writer
                .write_alignment_record(&header, &to_record_buf(record))
                .expect("Failed to write record");
        }
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// The chain's multi-worker path (`--threads N>1`) reorders across batches and
/// accumulates per-batch `MoleculeId` offsets — machinery the `--threads 1`
/// parity tests do not exercise. Compare `--threads 4` output record-for-record
/// against the `--threads 1` oracle on an input spanning many position groups
/// and multiple pipeline batches (> the 500-template batch size).
#[test]
fn test_group_threads4_matches_threads1_multi_batch() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    create_multi_batch_input_bam(&input_bam, 600);

    let threads1 = run_group_records(temp_dir.path(), "threads1", &input_bam, &["--threads", "1"]);
    let threads4 = run_group_records(temp_dir.path(), "threads4", &input_bam, &["--threads", "4"]);

    // 600 positions × 1 read → 600 output records spanning multiple batches.
    assert_eq!(threads1.len(), 600, "expected 600 grouped records (one per position group)");
    assert_eq!(
        threads1, threads4,
        "chain (--threads 4) output must match the --threads 1 oracle record-for-record across batches",
    );
}

/// End-to-end regression for issue #901: a secondary/supplementary read carrying
/// a `tc` tag (stamped by `fgumi zipper` for template-coordinate ordering) is
/// documented as filtered from grouping, so it must not change the molecule
/// count. Before the fix, such a read received a resolved position key and, being
/// interleaved between two same-UMI reads of one molecule, split that molecule
/// across position groups — inflating the reported molecule count and diverging
/// from fgbio. This pins the reported symptom (distinct MI count), not just the
/// internal position-group shape the unit tests cover.
///
/// Records are written in a deliberately split-inducing order (the tc-keyed
/// supplementary sits between the two primaries); `group` trusts the declared
/// template-coordinate order and does not re-sort, so this reproduces the
/// interleaving that real template-coordinate sort can produce.
fn create_supplementary_split_bam(path: &PathBuf) {
    let header = create_minimal_header("chr1", 20000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");

    // Two single-read "molecules" sharing one UMI at the same position — one
    // molecule that must group together.
    let mut records = Vec::new();
    records.extend(create_umi_family_at_pos("AAAAAAAA", 1, "b1", "ACGTACGT", 30, 200));

    // A supplementary read carrying the same UMI and a `tc` tag whose resolved
    // template coordinate (pos 1) differs from the primaries' (pos 200).
    let mut supp = SamBuilder::new();
    supp.read_name(b"supp")
        .ref_id(0)
        .pos(4999)
        .mapq(60)
        .flags(flags::SUPPLEMENTARY)
        .cigar_ops(&[8u32 << 4]) // 8M
        .sequence(b"ACGTACGT")
        .qualities(&[30u8; 8]);
    supp.add_string_tag(SamTag::RX, b"AAAAAAAA");
    supp.add_array_i32(SamTag::TC, &[0, 1, 0, 0, 1, 0]);
    records.push(supp.build());

    records.extend(create_umi_family_at_pos("AAAAAAAA", 1, "b2", "ACGTACGT", 30, 200));

    for record in &records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

// ============================================================================
// --verify (strict template-coordinate sort-order gate)
// ============================================================================

/// Build a BAM whose header advertises template-coordinate order but whose
/// records are written in the given position order. `create_minimal_header`
/// stamps `SS:template-coordinate`, so a descending `positions` list passes the
/// header-level ordering check while the records are genuinely out of order —
/// exactly what `--verify` exists to catch.
fn create_tc_bam_at_positions(path: &std::path::Path, positions: &[usize]) {
    let header = create_minimal_header("chr1", 10_000_000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for (i, &pos) in positions.iter().enumerate() {
        for record in
            &create_umi_family_at_pos("AAAAAAAA", 1, &format!("fam{i}"), "ACGTACGT", 30, pos)
        {
            writer
                .write_alignment_record(&header, &to_record_buf(record))
                .expect("Failed to write record");
        }
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Build the paired-end analogue of [`create_supplementary_split_bam`]: two
/// paired templates sharing one UMI at the same 5' positions (one molecule), with
/// a `tc`-keyed supplementary interleaved between them. This mirrors real client
/// data, where the reads are paired and carry `MC` tags.
fn create_paired_supplementary_split_bam(path: &PathBuf) {
    let header = create_minimal_header("chr1", 20000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");

    // One paired template (R1 fwd @200, R2 rev @400) with MC tags, sharing a UMI.
    let paired = |name: &[u8]| -> Vec<RawRecord> {
        let mut r1 = SamBuilder::new();
        r1.read_name(name)
            .ref_id(0)
            .pos(199)
            .mapq(60)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .mate_ref_id(0)
            .mate_pos(399)
            .cigar_ops(&[8u32 << 4])
            .sequence(b"ACGTACGT")
            .qualities(&[30u8; 8])
            .add_string_tag(SamTag::RX, b"AAAAAAAA")
            .add_string_tag(SamTag::MC, b"8M");
        let mut r2 = SamBuilder::new();
        r2.read_name(name)
            .ref_id(0)
            .pos(399)
            .mapq(60)
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .mate_ref_id(0)
            .mate_pos(199)
            .cigar_ops(&[8u32 << 4])
            .sequence(b"ACGTACGT")
            .qualities(&[30u8; 8])
            .add_string_tag(SamTag::RX, b"AAAAAAAA")
            .add_string_tag(SamTag::MC, b"8M");
        vec![r1.build(), r2.build()]
    };

    // A supplementary carrying the same UMI and a `tc` tag whose resolved
    // template coordinate differs from the primaries', written between the two
    // templates so it would break contiguity if not filtered.
    let mut supp = SamBuilder::new();
    supp.read_name(b"supp")
        .ref_id(0)
        .pos(4999)
        .mapq(60)
        .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::SUPPLEMENTARY)
        .mate_ref_id(0)
        .mate_pos(399)
        .cigar_ops(&[8u32 << 4])
        .sequence(b"ACGTACGT")
        .qualities(&[30u8; 8])
        .add_string_tag(SamTag::RX, b"AAAAAAAA")
        .add_array_i32(SamTag::TC, &[0, 1, 0, 0, 1, 0]);

    let mut records = paired(b"pair1");
    records.push(supp.build());
    records.extend(paired(b"pair2"));

    for record in &records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Shared oracle for the #901 regression: grouped output must contain exactly one
/// molecule (one distinct MI) and no secondary/supplementary records.
fn assert_single_molecule_no_secondary(
    records: &[noodles::sam::alignment::RecordBuf],
    expected_qnames: &[&str],
) {
    use noodles::sam::alignment::record_buf::data::field::Value;
    let mi = SamTag::MI.to_noodles_tag();
    let distinct_mi: std::collections::BTreeSet<String> = records
        .iter()
        .filter_map(|r| match r.data().get(&mi) {
            Some(Value::String(s)) => Some(s.to_string()),
            _ => None,
        })
        .collect();
    assert_eq!(
        distinct_mi.len(),
        1,
        "the tc-keyed supplementary must not split the single molecule (got MIs {distinct_mi:?})"
    );
    // Assert record identity, not just the count: a regression that dropped one
    // of the two primaries would still leave a single MI and no flagged record,
    // so pin the exact set of output QNAMEs.
    let output_qnames: std::collections::BTreeSet<String> =
        records.iter().filter_map(|r| r.name().map(ToString::to_string)).collect();
    let expected: std::collections::BTreeSet<String> =
        expected_qnames.iter().map(|s| (*s).to_string()).collect();
    assert_eq!(
        output_qnames, expected,
        "both primaries must survive: expected QNAMEs {expected:?}, got {output_qnames:?}"
    );
    for r in records {
        let flag = r.flags();
        assert!(
            !flag.is_secondary() && !flag.is_supplementary(),
            "no secondary/supplementary record should appear in grouped output"
        );
    }
}

/// Regression for issue #901 across both the default (no `--threads`) and
/// `--threads N` chain invocations, for single-end and paired input. A
/// `tc`-keyed supplementary interleaved between two same-UMI reads of one
/// molecule must not split it or appear in the output, at any worker count.
#[rstest]
#[case::single_end(false)]
#[case::paired(true)]
fn test_group_supplementary_does_not_inflate_molecule_count(
    #[case] paired: bool,
    #[values(&[] as &[&str], &["--threads", "2"])] extra: &[&str],
) {
    let temp_dir = TempDir::new().expect("create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    if paired {
        create_paired_supplementary_split_bam(&input_bam);
    } else {
        create_supplementary_split_bam(&input_bam);
    }

    let records = run_group_records(temp_dir.path(), "supp_split", &input_bam, extra);
    // Single-end input names its two primaries `b1_0`/`b2_0`; the paired input
    // names its two templates `pair1`/`pair2` (R1 and R2 share the QNAME).
    let expected_qnames: &[&str] = if paired { &["pair1", "pair2"] } else { &["b1_0", "b2_0"] };
    assert_single_molecule_no_secondary(&records, expected_qnames);
}

/// Run `group --verify` (plus `threads`), returning the raw execute result so a
/// test can assert on either success or the ordering error.
fn group_verify_result(
    dir: &std::path::Path,
    input: &std::path::Path,
    threads: &[&str],
) -> anyhow::Result<()> {
    let output = dir.join("verify_out.bam");
    let mut extra = threads.to_vec();
    extra.push("--verify");
    let cmd = GroupReadsByUmi::try_parse_from(group_args(
        input.to_str().unwrap(),
        output.to_str().unwrap(),
        &extra,
    ))
    .expect("failed to parse group args");
    cmd.execute("fgumi group")
}

/// `--verify` on a correctly template-coordinate-sorted input must succeed and
/// produce output byte-for-byte identical (record-for-record) to the same run
/// without `--verify` — the flag is a precondition gate, not a mode, so it must
/// not perturb the result. Covers both the single-threaded fast path and the
/// `--threads N` chain path.
#[rstest]
#[case::single_threaded(&[])]
#[case::chain_threads2(&["--threads", "2"])]
fn test_group_verify_accepts_sorted_input(#[case] threads: &[&str]) {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    // Ascending positions → correctly template-coordinate sorted.
    create_tc_bam_at_positions(&input_bam, &[100, 200, 300, 400, 500]);

    let baseline = run_group_records(temp_dir.path(), "baseline", &input_bam, threads);
    let mut extra = threads.to_vec();
    extra.push("--verify");
    let verified = run_group_records(temp_dir.path(), "verified", &input_bam, &extra);

    assert_eq!(verified.len(), 5, "expected one grouped record per position group");
    assert_eq!(
        baseline, verified,
        "--verify must not change the output on a correctly-sorted input (--output still written)",
    );
}

/// `--verify` on an input that is out of template-coordinate order (despite a
/// header that advertises it), with `--no-half-mapped-join`, must abort with a
/// non-zero exit and an error that names the ordering requirement. The same input
/// WITHOUT `--verify` is accepted — proving the gate is what rejects it, not some
/// other validation. The same holds by default (joining), which reads its input
/// as it is. Covers both the single-threaded and `--threads N` chain paths.
#[rstest]
#[case::opt_out_single_threaded(&["--no-half-mapped-join"])]
#[case::opt_out_chain_threads2(&["--no-half-mapped-join", "--threads", "2"])]
#[case::join_single_threaded(&[])]
#[case::join_chain_threads2(&["--threads", "2"])]
fn test_group_verify_on_out_of_order_input(#[case] extra: &[&str]) {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    // Descending positions → genuinely out of order under a TC-advertising header.
    create_tc_bam_at_positions(&input_bam, &[500, 400, 300, 200, 100]);

    // Without --verify the out-of-order input is accepted (no ordering guard).
    let without = run_group_records(temp_dir.path(), "without_verify", &input_bam, extra);
    assert!(!without.is_empty(), "sanity: without --verify the input is grouped without error");

    let err = group_verify_result(temp_dir.path(), &input_bam, extra)
        .expect_err("out-of-order input must be rejected under --verify");
    let message = format!("{err:#}");
    assert!(
        message.contains("template-coordinate sort order"),
        "error should name the ordering requirement, got: {message}",
    );
}

/// The verify-accepts cases above use a single-batch input. The real risk of
/// `--verify` on the chain path is that records reach the *serial* grouper in
/// genuine input order after multi-worker decode/reorder — a reorder regression
/// that only bites past the pipeline's batch boundaries (both the position-group
/// accumulator and the upstream decode batch) would make `--verify` spuriously
/// reject correctly-sorted real inputs, and no other test would catch it. Run
/// `--threads 4 --verify` over a 600-position input and require both that it
/// succeeds and that its output equals the non-verify run.
#[test]
fn test_group_verify_accepts_sorted_multi_batch_chain() {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    create_multi_batch_input_bam(&input_bam, 600);

    let baseline = run_group_records(temp_dir.path(), "baseline", &input_bam, &["--threads", "4"]);
    let verified =
        run_group_records(temp_dir.path(), "verified", &input_bam, &["--threads", "4", "--verify"]);

    assert_eq!(baseline.len(), 600, "expected 600 grouped records (one per position group)");
    assert_eq!(
        baseline, verified,
        "--verify must accept a correctly-sorted input spanning many pipeline batches \
         under multi-worker reordering, and must not change the output",
    );
}

// ============================================================================
// `--realign-window`
// ============================================================================

fn rw_tag() -> noodles::sam::alignment::record::data::field::Tag {
    fgumi_lib::sam::SamTag::RW.to_noodles_tag()
}

/// Without the flag no record carries `rw`, and `--realign-window=false` gives the
/// same decoded records as omitting it; with the flag, the decoded records differ
/// from the flag-off ones only by the added `rw` tag. (Byte identity of the
/// flag-off output against the pre-`--realign-window` release was checked against
/// a build of that commit, not here.)
#[test]
fn group_without_flag_has_identical_records() {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    create_test_input_bam(&input);

    let default = run_group_records(dir.path(), "default", &input, &[]);
    let explicit_off = run_group_records(dir.path(), "off", &input, &["--realign-window=false"]);
    assert_eq!(default, explicit_off);
    assert!(default.iter().all(|r| r.data().get(&rw_tag()).is_none()), "no rw without the flag");

    let mut on = run_group_records(dir.path(), "on", &input, &["--realign-window"]);
    for r in &mut on {
        r.data_mut().remove(&rw_tag());
    }
    assert_eq!(default, on, "--realign-window must change nothing but the rw tag");
}

#[test]
fn group_with_flag_stamps_rw() {
    use noodles::sam::alignment::record_buf::data::field::Value;
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    create_test_input_bam(&input);

    for extra in [&["--realign-window"][..], &["--realign-window", "--threads", "4"][..]] {
        let records = run_group_records(dir.path(), "on", &input, extra);
        assert_eq!(records.len(), 30);
        for r in &records {
            let Some(Value::String(v)) = r.data().get(&rw_tag()) else {
                panic!("mapped primary record is missing rw")
            };
            let w = fgumi_sam::realign_window::RealignWindow::parse(v.as_ref()).expect("rw parses");
            // Every fixture read is an unclipped forward fragment at one position, so
            // its molecule's window is exactly its own alignment span.
            let start = r.alignment_start().expect("mapped").get();
            let end = r.alignment_end().expect("mapped").get();
            let want = format!("chr1:{start}-{end}:+");
            assert_eq!(String::from_utf8_lossy(v.as_ref()), want);
            assert_eq!(w.contig, "chr1");
            assert!(!w.reverse);
        }
    }
}

// ============================================================================
// Hidden `--assign-census PREFIX`
// ============================================================================

/// Writes `create_test_input_bam`'s three families (30 single-end reads, three distinct
/// UMIs, one position) followed by a 4-read family at a second position, then `unmapped`
/// unmapped reads carrying two distinct UMIs.
fn create_census_input_bam(path: &std::path::Path, unmapped: usize) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    let mut records = create_umi_family("AAAAAAAA", 10, "family1", "ACGTACGT", 30);
    records.extend(create_umi_family("CCCCCCCC", 5, "family2", "TGCATGCA", 30));
    records.extend(create_umi_family("GGGGGGGG", 15, "family3", "ATCGATCG", 30));
    records.extend(create_umi_family_at_pos("TTTTTTTT", 4, "family4", "ACGTACGT", 30, 500));
    for i in 0..unmapped {
        let umi: &[u8] = if i % 2 == 0 { b"ACACACAC" } else { b"GTGTGTGT" };
        let mut b = SamBuilder::new();
        b.read_name(format!("unmapped_{i}").as_bytes())
            .ref_id(-1)
            .pos(-1)
            .flags(flags::UNMAPPED)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8]);
        b.add_string_tag(SamTag::RX, umi);
        records.push(b.build());
    }
    for record in &records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// [`create_census_input_bam`] with six unmapped reads.
fn census_input_with_unmapped(path: &std::path::Path) {
    create_census_input_bam(path, 6);
}

/// One proper pair (`8M` each, `MC` tags as `group` requires) with UMI `umi`, its reads
/// at 200 (forward) and 400 (reverse). With `r1_first` R1 is the forward read at 200
/// (an FR pair); otherwise R1 is the reverse read at 400 (an RF pair). Both shapes have
/// the same template-coordinate key, so they share one position group, but differ in
/// `(r1_positive, r2_positive)`, so `group` assigns them in separate orientation
/// subgroups.
fn census_pair(name: &str, umi: &str, r1_first: bool) -> Vec<RawRecord> {
    let read = |first_segment: bool, at_200: bool| -> RawRecord {
        let (pos, mate_pos) = if at_200 { (199, 399) } else { (399, 199) };
        let segment = if first_segment { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
        let strand = if at_200 { flags::MATE_REVERSE } else { flags::REVERSE };
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .flags(flags::PAIRED | segment | strand)
            .mate_ref_id(0)
            .mate_pos(mate_pos)
            .cigar_ops(&[8u32 << 4])
            .sequence(b"ACGTACGT")
            .qualities(&[30u8; 8])
            .add_string_tag(SamTag::RX, umi.as_bytes())
            .add_string_tag(SamTag::MC, b"8M");
        b.build()
    };
    // The read at 200 is written first, so each template is in coordinate order.
    vec![read(r1_first, true), read(!r1_first, false)]
}

/// Writes one position group of FR pairs with UMIs `fr_umis` followed by RF pairs with
/// UMIs `rf_umis` (see [`census_pair`]).
fn create_fr_rf_pairs_bam(path: &std::path::Path, fr_umis: &[&str], rf_umis: &[&str]) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    let fr = fr_umis.iter().enumerate().map(|(i, umi)| census_pair(&format!("fr{i}"), umi, true));
    let rf = rf_umis.iter().enumerate().map(|(i, umi)| census_pair(&format!("rf{i}"), umi, false));
    for record in fr.chain(rf).flatten() {
        writer
            .write_alignment_record(&header, &to_record_buf(&record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// FR pairs with four templates and three distinct UMIs, RF pairs with two templates and
/// one distinct UMI, all in one position group.
fn fr_rf_pairs(path: &std::path::Path) {
    create_fr_rf_pairs_bam(
        path,
        &["AAAAAAAA", "AAAAAAAA", "CCCCCCCC", "GGGGGGGG"],
        &["TTTTTTTT", "TTTTTTTT"],
    );
}

/// As [`fr_rf_pairs`], with the two-segment UMIs `--strategy paired` requires. The RF
/// pairs' UMI is the swapped form of an FR pair's: the paired strategy's keys for the two
/// differ (halves in swapped order), so the census counts four distinct UMIs, which the
/// assigner then joins.
fn fr_rf_dashed_pairs(path: &std::path::Path) {
    create_fr_rf_pairs_bam(
        path,
        &["AAAA-CCCC", "AAAA-CCCC", "GGGG-TTTT", "ACGT-ACGT"],
        &["CCCC-AAAA", "CCCC-AAAA"],
    );
}

/// Reads a census TSV as its header line plus the rows, each cell parsed as an integer.
fn read_census(path: &std::path::Path) -> (String, Vec<Vec<u64>>) {
    let text = fs::read_to_string(path).expect("read census file");
    let mut lines = text.lines();
    let header = lines.next().expect("census header").to_string();
    let rows = lines
        .map(|line| line.split('\t').map(|v| v.parse().expect("integer cell")).collect())
        .collect();
    (header, rows)
}

/// Both census tables of one run, each row's cells in file column order.
struct Census {
    /// `templates, distinct_umis, calls, assign_ns` rows.
    calls: Vec<Vec<u64>>,
    /// `templates, max_distinct_umis, groups, calls, assign_ns, process_ns` rows.
    groups: Vec<Vec<u64>>,
}

impl Census {
    /// The `(templates, distinct_umis, calls)` of each call row.
    fn call_counts(&self) -> Vec<[u64; 3]> {
        self.calls.iter().map(|r| [r[0], r[1], r[2]]).collect()
    }

    /// The `(templates, max_distinct_umis, groups, calls)` of each group row.
    fn group_counts(&self) -> Vec<[u64; 4]> {
        self.groups.iter().map(|r| [r[0], r[1], r[2], r[3]]).collect()
    }

    /// Checks the machine-dependent time columns for consistency. Totals, not single
    /// rows, are required to be nonzero, so a coarse clock cannot fail the check.
    fn assert_times_consistent(&self) {
        let call_assign: u64 = self.calls.iter().map(|r| r[3]).sum();
        let group_assign: u64 = self.groups.iter().map(|r| r[4]).sum();
        let group_process: u64 = self.groups.iter().map(|r| r[5]).sum();
        assert_eq!(call_assign, group_assign, "call and group assign times disagree");
        assert!(call_assign > 0, "no assign time recorded: {:?}", self.calls);
        assert!(group_process > 0, "no processing time recorded: {:?}", self.groups);
        for row in &self.groups {
            assert!(row[4] <= row[5], "assign time exceeds the group's processing time: {row:?}");
        }
    }
}

/// Runs `group` on `input` with `args`, writing `DIR/<tag>.bam`, and with `census` also
/// `--assign-census DIR/<tag>`. Returns both census tables (`None` without `census`) and
/// the output records.
fn run_census(
    dir: &std::path::Path,
    tag: &str,
    input: &std::path::Path,
    args: &[&str],
    census: bool,
) -> (Option<Census>, Vec<noodles::sam::alignment::RecordBuf>) {
    let output = dir.join(format!("{tag}.bam"));
    let prefix = dir.join(tag);
    let mut command_line = vec![
        "group",
        "--input",
        input.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--compression-level",
        "1",
    ];
    if census {
        command_line.extend_from_slice(&["--assign-census", prefix.to_str().unwrap()]);
    }
    command_line.extend_from_slice(args);
    GroupReadsByUmi::try_parse_from(command_line)
        .expect("failed to parse group args")
        .execute("fgumi group")
        .unwrap_or_else(|e| panic!("group ({tag}) failed: {e:#}"));
    let census = census.then(|| {
        let (calls_header, calls) = read_census(&dir.join(format!("{tag}.assign_calls.txt")));
        assert_eq!(calls_header, "templates\tdistinct_umis\tcalls\tassign_ns");
        let (groups_header, groups) = read_census(&dir.join(format!("{tag}.position_groups.txt")));
        assert_eq!(
            groups_header,
            "templates\tmax_distinct_umis\tgroups\tcalls\tassign_ns\tprocess_ns"
        );
        Census { calls, groups }
    });
    (census, read_group_records(&output))
}

/// `--assign-census` records each `assign` call `group` makes, and each position group,
/// after filtering: fully unmapped templates count only under `--allow-unmapped`, where
/// they form one position group. One position group of FR and RF pairs makes one call per
/// orientation subgroup, and its group row takes the larger subgroup's distinct count.
/// Times are machine-dependent, so the table pins the counts and the time columns are
/// only checked for consistency.
#[rstest]
#[case::adjacency(
    census_input_with_unmapped,
    &["--strategy", "adjacency"],
    &[[4, 1, 1], [30, 3, 1]],
    &[[4, 1, 1, 1], [30, 3, 1, 1]]
)]
#[case::edit(
    census_input_with_unmapped,
    &["--strategy", "edit"],
    &[[4, 1, 1], [30, 3, 1]],
    &[[4, 1, 1, 1], [30, 3, 1, 1]]
)]
#[case::identity(
    census_input_with_unmapped,
    &["--strategy", "identity", "--edits", "0"],
    &[[4, 1, 1], [30, 3, 1]],
    &[[4, 1, 1, 1], [30, 3, 1, 1]]
)]
#[case::allow_unmapped(
    census_input_with_unmapped,
    &["--strategy", "adjacency", "--allow-unmapped"],
    &[[4, 1, 1], [6, 2, 1], [30, 3, 1]],
    &[[4, 1, 1, 1], [6, 2, 1, 1], [30, 3, 1, 1]]
)]
#[case::allow_unmapped_threaded(
    census_input_with_unmapped,
    &["--strategy", "adjacency", "--allow-unmapped", "--threads", "2"],
    &[[4, 1, 1], [6, 2, 1], [30, 3, 1]],
    &[[4, 1, 1, 1], [6, 2, 1, 1], [30, 3, 1, 1]]
)]
#[case::orientation_split(
    fr_rf_pairs,
    &["--strategy", "adjacency"],
    &[[2, 1, 1], [4, 3, 1]],
    &[[6, 3, 1, 2]]
)]
#[case::orientation_split_threaded(
    fr_rf_pairs,
    &["--strategy", "adjacency", "--threads", "2"],
    &[[2, 1, 1], [4, 3, 1]],
    &[[6, 3, 1, 2]]
)]
#[case::paired_one_call(
    fr_rf_dashed_pairs,
    &["--strategy", "paired"],
    &[[6, 4, 1]],
    &[[6, 4, 1, 1]]
)]
fn test_group_assign_census(
    #[case] fixture: fn(&std::path::Path),
    #[case] args: &[&str],
    #[case] expected_calls: &[[u64; 3]],
    #[case] expected_groups: &[[u64; 4]],
) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    fixture(&input);
    let (census, _) = run_census(dir.path(), "census", &input, args, true);
    let census = census.expect("census requested");
    assert_eq!(census.call_counts(), expected_calls);
    assert_eq!(census.group_counts(), expected_groups);
    census.assert_times_consistent();
}

/// An unmatched stamped half-mapped template is assigned once at the contig head and
/// again by the serial join when it writes the leftover. Both passes belong in the census,
/// and enabling the census must leave the ordered output records unchanged.
#[rstest]
#[case::adjacency(&["--strategy", "adjacency"], "0", &[[1, 1, 2]], &[[1, 1, 2, 2]])]
#[case::paired(&["--strategy", "paired"], "0/B", &[[1, 1, 2]], &[[1, 1, 2, 2]])]
fn test_group_assign_census_records_serial_leftover_reassignment(
    #[case] strategy: &[&str],
    #[case] expected_mi: &str,
    #[case] expected_calls: &[[u64; 3]],
    #[case] expected_groups: &[[u64; 4]],
    #[values("1", "4")] threads: &str,
) {
    use crate::helpers::assertions::assert_bam_sorted;
    use crate::helpers::cli::run_and_capture_logs;
    use crate::helpers::half_mapped::tc_of;
    use noodles::sam::alignment::record_buf::data::field::Value;

    let dir = TempDir::new().expect("temp dir");
    let sam = dir.path().join("half.sam");
    let input = dir.path().join("half.sorted.bam");
    fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n\
         half\t73\tchr1\t200\t60\t8M\t=\t200\t0\tACGTACGT\tIIIIIIII\tRX:Z:AAAA-CCCC\ttc:B:i,0,200,0,-1,0,0\n\
         half\t133\tchr1\t200\t0\t*\t=\t200\t0\tACGTACGT\tIIIIIIII\tRX:Z:AAAA-CCCC\tMC:Z:8M\ttc:B:i,0,200,0,-1,0,0\n",
    )
    .expect("write stamped half-mapped pair");
    run_and_capture_logs("sort", &sam, &input, &["--order", "template-coordinate"]);
    let mut args = strategy.to_vec();
    args.extend_from_slice(&["--threads", threads]);
    let (census, observed) = run_census(dir.path(), "on", &input, &args, true);
    let census = census.expect("census requested");
    assert_eq!(census.call_counts(), expected_calls);
    assert_eq!(census.group_counts(), expected_groups);
    census.assert_times_consistent();
    let (_, plain) = run_census(dir.path(), "off", &input, &args, false);
    assert_eq!(observed, plain, "census must not change records or their order");
    assert_eq!(observed.len(), 2, "both primary records survive");
    assert_eq!(
        observed.iter().map(|record| record.flags().bits()).collect::<Vec<_>>(),
        [73, 133],
        "mapped R1 and unmapped R2 retain their input identities"
    );
    for record in &observed {
        assert_eq!(record.name().expect("read name").to_string(), "half");
        assert_eq!(
            record.data().get(&SamTag::MI.to_noodles_tag()),
            Some(&Value::String(expected_mi.into())),
        );
        assert_eq!(tc_of(record), Some([0, 200, 0, i32::MAX, i32::MAX, 0]));
    }
    assert_bam_sorted(&dir.path().join("on.bam"), "template-coordinate", Some("mi"));
}

/// Writes one position group whose UMIs differ in length: `ACGTACGTAA` x2, `ACGTACGT` x3
/// and `TTTTTTTT` x1, so `--min-umi-length 8` truncates them (edit/adjacency) or splits
/// them by prefix (identity).
fn create_mixed_length_umi_bam(path: &std::path::Path) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    let mut records = create_umi_family("ACGTACGTAA", 2, "long", "ACGTACGT", 30);
    records.extend(create_umi_family("ACGTACGT", 3, "short", "ACGTACGT", 30));
    records.extend(create_umi_family("TTTTTTTT", 1, "other", "ACGTACGT", 30));
    for record in &records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// The census counts what each `assign` call receives: after `--min-umi-length`
/// truncation (edit/adjacency: one call, `ACGTACGTAA` now equals `ACGTACGT`), and one
/// call per prefix split for an identity-only assigner, both splits counted against the
/// one position group.
#[rstest]
#[case::adjacency_truncates(&["--strategy", "adjacency"], &[[6, 2, 1]], &[[6, 2, 1, 1]])]
#[case::edit_truncates(&["--strategy", "edit"], &[[6, 2, 1]], &[[6, 2, 1, 1]])]
#[case::identity_splits_by_prefix(
    &["--strategy", "identity", "--edits", "0"],
    &[[1, 1, 1], [5, 1, 1]],
    &[[6, 1, 1, 2]]
)]
fn test_group_assign_census_counts_after_min_umi_length(
    #[case] strategy: &[&str],
    #[case] expected_calls: &[[u64; 3]],
    #[case] expected_groups: &[[u64; 4]],
) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    create_mixed_length_umi_bam(&input);
    let mut args = strategy.to_vec();
    args.extend_from_slice(&["--min-umi-length", "8"]);
    let (census, _) = run_census(dir.path(), "census", &input, &args, true);
    let census = census.expect("census requested");
    assert_eq!(census.call_counts(), expected_calls);
    assert_eq!(census.group_counts(), expected_groups);
}

/// `--assign-census` only observes: the output records (MI values and order included)
/// are identical with and without it, for every strategy, single-threaded and threaded,
/// including with `--allow-unmapped` (which once selected a separate threaded assigner).
#[rstest]
#[case::adjacency(census_input_with_unmapped, &["--strategy", "adjacency"])]
#[case::identity(census_input_with_unmapped, &["--strategy", "identity", "--edits", "0"])]
#[case::edit_threaded(census_input_with_unmapped, &["--strategy", "edit", "--threads", "2"])]
#[case::allow_unmapped_threaded(
    census_input_with_unmapped,
    &["--strategy", "adjacency", "--allow-unmapped", "--threads", "2"]
)]
#[case::adjacency_threaded(
    census_input_with_unmapped,
    &["--strategy", "adjacency", "--threads", "2"]
)]
#[case::min_umi_length(
    census_input_with_unmapped,
    &["--strategy", "identity", "--edits", "0", "--min-umi-length", "6"]
)]
#[case::orientation_split(fr_rf_pairs, &["--strategy", "adjacency"])]
#[case::paired(fr_rf_dashed_pairs, &["--strategy", "paired"])]
#[case::paired_threaded(fr_rf_dashed_pairs, &["--strategy", "paired", "--threads", "2"])]
#[case::paired_allow_unmapped_threaded(
    fr_rf_dashed_pairs,
    &["--strategy", "paired", "--allow-unmapped", "--threads", "2"]
)]
fn test_group_assign_census_does_not_change_output(
    #[case] fixture: fn(&std::path::Path),
    #[case] args: &[&str],
) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    fixture(&input);
    let (census, with_census) = run_census(dir.path(), "on", &input, args, true);
    assert!(census.is_some());
    let (census, without_census) = run_census(dir.path(), "off", &input, args, false);
    assert!(census.is_none());
    assert!(!without_census.is_empty());
    assert_eq!(with_census, without_census);
}

/// Without `--assign-census`, `group` writes no census files.
#[test]
fn test_group_without_assign_census_writes_no_census() {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    create_census_input_bam(&input, 0);
    GroupReadsByUmi::try_parse_from(group_args(
        input.to_str().unwrap(),
        output.to_str().unwrap(),
        &[],
    ))
    .expect("failed to parse group args")
    .execute("fgumi group")
    .expect("group failed");
    let mut names: Vec<String> = fs::read_dir(dir.path())
        .expect("list temp dir")
        .map(|e| e.expect("dir entry").file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(names, ["input.bam", "output.bam"], "unexpected output files");
}

/// A census file landing on the input BAM is rejected before anything is read or written,
/// so the census cannot overwrite the input.
#[rstest]
#[case::assign_calls("assign_calls.txt")]
#[case::position_groups("position_groups.txt")]
fn test_group_assign_census_rejects_collision_with_input(#[case] suffix: &str) {
    let dir = TempDir::new().expect("temp dir");
    let prefix = dir.path().join("run");
    let input = dir.path().join(format!("run.{suffix}"));
    let output = dir.path().join("output.bam");
    create_census_input_bam(&input, 0);
    let before = fs::read(&input).expect("read input");
    let err = GroupReadsByUmi::try_parse_from(group_args(
        input.to_str().unwrap(),
        output.to_str().unwrap(),
        &["--assign-census", prefix.to_str().unwrap()],
    ))
    .expect("failed to parse group args")
    .execute("fgumi group")
    .expect_err("a census file on --input must be rejected");
    let message = format!("{err:#}");
    assert!(message.contains("--assign-census"), "{message}");
    assert!(message.contains("--input"), "{message}");
    assert!(!output.exists(), "nothing may be written on a rejected collision");
    assert_eq!(fs::read(&input).expect("re-read input"), before, "the input must be untouched");
}

/// A census file landing on `--output` is rejected before anything is written, like the
/// `--metrics` files.
#[rstest]
#[case::assign_calls("assign_calls.txt")]
#[case::position_groups("position_groups.txt")]
fn test_group_assign_census_rejects_collision_with_output(#[case] suffix: &str) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    create_census_input_bam(&input, 0);
    let prefix = dir.path().join("run");
    let output = dir.path().join(format!("run.{suffix}"));
    let err = GroupReadsByUmi::try_parse_from(group_args(
        input.to_str().unwrap(),
        output.to_str().unwrap(),
        &["--assign-census", prefix.to_str().unwrap()],
    ))
    .expect("failed to parse group args")
    .execute("fgumi group")
    .expect_err("a census file on --output must be rejected");
    let message = format!("{err:#}");
    assert!(message.contains("--assign-census"), "{message}");
    assert!(!output.exists(), "nothing may be written on a rejected collision");
}

// ============================================================================
// Thread-count identity when UMI neighbour discovery runs on the shared pool
// ============================================================================

/// `templates` unmapped reads per `(umi, templates)` in `families`, all in the single unmapped
/// position group that `--allow-unmapped` forms.
fn create_unmapped_umi_bam(path: &std::path::Path, families: &[(String, usize)]) {
    let header = create_minimal_header("chr1", 10000);
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    let reads = families.iter().flat_map(|(umi, templates)| std::iter::repeat_n(umi, *templates));
    for (i, umi) in reads.enumerate() {
        let mut b = SamBuilder::new();
        b.read_name(format!("unmapped_{i:05}").as_bytes())
            .ref_id(-1)
            .pos(-1)
            .flags(flags::UNMAPPED)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8]);
        b.add_string_tag(SamTag::RX, umi.as_bytes());
        writer
            .write_alignment_record(&header, &to_record_buf(&b.build()))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// `group` output is identical at `--threads 1` and `--threads 4`, including when a position
/// group's UMI neighbour discovery runs on the shared assigner pool, the one route that
/// differs between the two (at `--threads 1` no pool is built).
///
/// The input is one position group of 1,000 12-base centre UMIs with four templates each,
/// plus about 4,000 planted one- and two-mismatch variants with one template each
/// ([`planted_umi_families`]), so the run makes many multi-UMI molecules. At `--edits 2` both
/// strategies' sequential gates choose neighbour-hash (edit needs `U > 2 * 630`; adjacency's
/// scan visits about `U_variants * U` pairs, above `5 * 630 * U` once there are more than
/// 3,150 variants) and the probes (`U * 630`) pass the pool's 2^18 threshold; `pool_routing`
/// checks both on the real gates rather than trusting that arithmetic. At `--edits 1` the
/// gate needs `uses_index && 36 * 4^6 < 16 * U`, i.e. more than 9,216 distinct UMIs: 1,000
/// centres (about 5,000 distinct) stay off the pool, and 2,000 centres (about 10,000 distinct,
/// 360,000 probes) reach it. The unrouted `--edits 1` cases pin that MI numbering does not
/// depend on `--threads` where the pool is never used.
///
/// The paired case splits each UMI into `6-6` halves, which `group` prefixes by orientation
/// (`aa:...-bb:...`). Under `--allow-unmapped` it used to select a separate threaded assigner;
/// it now builds the sequential one on the shared pool. With 2,000 centres (about 10,000
/// distinct keys of 12 stripped bases, above the 7,282 that `36 * U >= 2^18` needs), the
/// count-gated scan visits about `U * U_variants`, roughly 8 * 10^7 pairs, above the
/// `1 * 36 * U` neighbour-hash cost (`PAIRED_NH_PAIR_COST`), so the gate picks neighbour-hash
/// and the probes reach the pool; `pool_routing` checks that on the real gates. A third paired
/// run at `--threads 4` with `--index-threshold never` takes the reverse-aware scan instead (on
/// the pool) and must match.
#[rstest]
#[case::edit_edits_2("edit", "2", 1_000, true)]
#[case::adjacency_edits_2("adjacency", "2", 1_000, true)]
#[case::edit_edits_1("edit", "1", 1_000, false)]
#[case::adjacency_edits_1("adjacency", "1", 1_000, false)]
#[case::edit_edits_1_routed("edit", "1", 2_000, true)]
#[case::adjacency_edits_1_routed("adjacency", "1", 2_000, true)]
#[case::paired_edits_1_routed("paired", "1", 2_000, true)]
fn test_group_pooled_discovery_matches_across_threads(
    #[case] strategy: &str,
    #[case] edits: &str,
    #[case] centres: usize,
    #[case] routed: bool,
) {
    let mut families = planted_umi_families(centres, 4);
    if strategy == "paired" {
        for (umi, _) in &mut families {
            umi.insert(umi.len() / 2, '-');
        }
    }
    let reads: usize = families.iter().map(|(_, templates)| templates).sum();
    let parsed_strategy = match strategy {
        "edit" => fgumi_umi::assigner::Strategy::Edit,
        "adjacency" => fgumi_umi::assigner::Strategy::Adjacency,
        "paired" => fgumi_umi::assigner::Strategy::Paired,
        other => panic!("no case uses --strategy {other}"),
    };
    let (pooled, molecules) = pool_routing(parsed_strategy, edits.parse().unwrap(), &families);
    assert_eq!(pooled, routed, "the input must reach the pool exactly when expected");
    assert!(molecules > 100, "the input must make many molecules, got {molecules}");

    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.bam");
    create_unmapped_umi_bam(&input, &families);
    let run = |threads: &str, more: &[&str]| {
        let output = dir.path().join(format!("threads{threads}{}.bam", more.len()));
        let mut args = vec![
            "group",
            "--input",
            input.to_str().unwrap(),
            "--output",
            output.to_str().unwrap(),
            "--strategy",
            strategy,
            "--edits",
            edits,
            "--allow-unmapped",
            "--threads",
            threads,
            "--compression-level",
            "1",
        ];
        args.extend_from_slice(more);
        GroupReadsByUmi::try_parse_from(args)
            .expect("failed to parse group args")
            .execute("fgumi group")
            .unwrap_or_else(|e| panic!("group (--threads {threads}) failed: {e:#}"));
        read_group_records(&output)
    };
    let threads1 = run("1", &[]);
    let threads4 = run("4", &[]);
    assert_eq!(threads1.len(), reads, "every read is grouped");
    let mi = SamTag::MI.to_noodles_tag();
    let distinct_mi: std::collections::HashSet<String> = threads1
        .iter()
        .map(|record| format!("{:?}", record.data().get(&mi).expect("MI tag")))
        .collect();
    assert!(distinct_mi.len() > 100, "many molecules, got {}", distinct_mi.len());
    assert!(
        distinct_mi.len() < reads / 2,
        "molecules span several reads, got {}",
        distinct_mi.len()
    );
    assert_eq!(threads1, threads4, "--threads 4 output must match --threads 1 record for record");
    if strategy == "paired" {
        // Both runs above take neighbour-hash; `--index-threshold never` turns it off, so the
        // reverse-aware scan (on the pool at `--threads 4`) must give the same records.
        let scan = run("4", &["--index-threshold", "never"]);
        assert_eq!(threads1, scan, "the paired scan must match neighbour-hash record for record");
    }
}

/// Write `(name, flags, placed)` records, all with one UMI. Mapped reads lie at
/// one position and an unmapped read is placed at its mate; with `placed` unset
/// a record has no coordinate of its own or its mate's.
fn write_same_umi_records(path: &std::path::Path, records: &[(&str, u16, bool)]) {
    let header = create_minimal_header("chr1", 10_000);
    let mut writer = bam::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for &(name, flag, placed) in records {
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[30; 20])
            .flags(flag)
            .add_string_tag(SamTag::RX, b"ACGTACGT");
        if placed {
            builder.ref_id(0).pos(99).mate_ref_id(0).mate_pos(99);
            if flag & flags::UNMAPPED == 0 {
                builder.mapq(60).cigar_ops(&[20 << 4]);
            } else {
                builder.add_string_tag(SamTag::MC, b"20M").add_int_tag(SamTag::MQ, 60);
            }
        }
        writer.write_alignment_record(&header, &to_record_buf(&builder.build())).unwrap();
    }
    writer.try_finish().unwrap();
}

/// Every record must be written, all in one molecule. An unmapped pair whose
/// flags omit `MATE_UNMAPPED` (69/133) groups with ordinary unmapped pairs
/// (77/141), and a pair with only R2 mapped groups with one with only R1 mapped.
#[rstest]
#[case::mate_claimed_mapped_but_unplaced(
    &[("a", 69, false), ("a", 133, false), ("b", 77, false), ("b", 141, false)],
    &["--allow-unmapped"]
)]
#[case::unmapped_first_of_pair(
    &[("a", 73, true), ("a", 133, true), ("b", 69, true), ("b", 137, true)],
    &[]
)]
fn test_group_unmapped_reads_join_one_molecule(
    #[case] records: &[(&str, u16, bool)],
    #[case] extra: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    write_same_umi_records(&input, records);
    let args = [extra, &["--threads", threads]].concat();
    let output = run_group_records(dir.path(), "out", &input, &args);

    let mut written: Vec<_> =
        output.iter().map(|r| (r.name().unwrap().to_string(), r.flags().bits())).collect();
    written.sort();
    let mut expected: Vec<_> =
        records.iter().map(|&(name, flag, _)| (name.to_string(), flag)).collect();
    expected.sort();
    assert_eq!(written, expected);
    let mi = SamTag::MI.to_noodles_tag();
    assert!(output.iter().all(|r| r.data().get(&mi) == output[0].data().get(&mi)));
}

/// Write `(name, 0-based position, flags)` records without a CIGAR,
/// all with one UMI, sorted by `fgumi sort`. A mate lies at its read's position.
fn sorted_bam_without_cigars(dir: &std::path::Path, records: &[(&str, i32, u16)]) -> PathBuf {
    let records: Vec<RawRecord> = records
        .iter()
        .map(|&(name, pos, flag)| {
            let mut builder = SamBuilder::new();
            builder
                .read_name(name.as_bytes())
                .sequence(&[b'A'; 20])
                .qualities(&[30; 20])
                .flags(flag)
                .ref_id(0)
                .pos(pos)
                .mapq(60)
                .add_string_tag(SamTag::RX, b"ACGTACGT");
            if flag & flags::PAIRED != 0 {
                builder.mate_ref_id(0).mate_pos(pos).add_int_tag(SamTag::MQ, 60);
            }
            builder.build()
        })
        .collect();
    let (input, sorted) = (dir.join("input.bam"), dir.join("sorted.bam"));
    write_bam(&input, &create_minimal_header("chr1", 10_000), &records);
    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);
    sorted
}

/// Mapped reads without a CIGAR are grouped at their alignment start and strand,
/// not left out of the output. In `h1` and `h2` only R1 is mapped.
#[rstest]
#[case::unpaired(
    &[("a", 49, 0), ("b", 99, 0), ("c", 99, 0), ("d", 99, flags::REVERSE), ("e", 199, 0)],
    &["a", "b,c", "d", "e"]
)]
#[case::mate_unmapped(
    &[("h1", 99, 73), ("h1", 99, 133), ("h2", 99, 73), ("h2", 99, 133), ("h3", 199, 73), ("h3", 199, 133)],
    &["h1,h1,h2,h2", "h3,h3"]
)]
#[case::reverse_mate_unmapped(
    &[("h1", 99, 89), ("h1", 99, 165), ("h2", 199, 89), ("h2", 199, 165)],
    &["h1,h1", "h2,h2"]
)]
fn test_group_keeps_mapped_reads_without_a_cigar(
    #[case] records: &[(&str, i32, u16)],
    #[case] expected: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted_bam_without_cigars(dir.path(), records);

    let output = run_group_records(dir.path(), "out", &input, &["--verify", "--threads", threads]);

    let mut molecules = std::collections::BTreeMap::<String, Vec<String>>::new();
    let mi = SamTag::MI.to_noodles_tag();
    for record in &output {
        molecules
            .entry(format!("{:?}", record.data().get(&mi).unwrap()))
            .or_default()
            .push(record.name().unwrap().to_string());
    }
    let mut families: Vec<_> = molecules.into_values().map(|names| names.join(",")).collect();
    families.sort();
    assert_eq!(families, expected);
}

/// A mapped pair cannot be placed when either end lacks a CIGAR; `group` and
/// `dedup` must say which read is at fault, not lose or misplace the pair.
#[rstest]
#[case::both_ends(&[], &[])]
#[case::lower_end(&[], &[20 << 4])]
#[case::upper_end(&[20 << 4], &[])]
fn test_mapped_pair_without_a_cigar_is_rejected(
    #[case] lower: &[u32],
    #[case] upper: &[u32],
    #[values("group", "dedup")] command: &str,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let (input, sorted) = (dir.path().join("input.bam"), dir.path().join("sorted.bam"));
    let records = [(99, 65, lower, 199, upper), (199, 129, upper, 99, lower)].map(
        |(pos, flag, cigar, mate_pos, mate_cigar)| {
            let mut builder = SamBuilder::new();
            builder
                .read_name(b"lost")
                .sequence(&[b'A'; 20])
                .qualities(&[30; 20])
                .flags(flag)
                .ref_id(0)
                .pos(pos)
                .mapq(60)
                .cigar_ops(cigar)
                .mate_ref_id(0)
                .mate_pos(mate_pos)
                .add_int_tag(SamTag::MQ, 60)
                .add_string_tag(SamTag::RX, b"ACGTACGT");
            if !mate_cigar.is_empty() {
                builder.add_string_tag(SamTag::MC, b"20M");
            }
            builder.build()
        },
    );
    write_bam(&input, &create_minimal_header("chr1", 10_000), &records);
    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);
    let output = dir.path().join("out.bam");
    let args = [
        command,
        "-i",
        sorted.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "--strategy",
        "identity",
        "--threads",
        threads,
    ];

    let result = if command == "group" {
        GroupReadsByUmi::try_parse_from(args).unwrap().execute("test")
    } else {
        fgumi_lib::commands::dedup::MarkDuplicates::try_parse_from(args).unwrap().execute("test")
    };

    let error = format!("{:#}", result.unwrap_err());
    assert!(error.contains("'lost'") && error.contains("CIGAR"), "{error}");
}

/// A pair at `chr1:100-219`. `left_first` puts R1 at the left end, else R2;
/// `cells` holds the left and right reads' cell barcodes.
fn sort_key_pair(
    name: &str,
    left_first: bool,
    cells: [Option<&str>; 2],
    read_group: Option<&str>,
    umi: &str,
) -> [RawRecord; 2] {
    [(true, cells[0]), (false, cells[1])].map(|(left, cell)| {
        let segment = if left == left_first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
        let strands = if left { flags::MATE_REVERSE } else { flags::REVERSE };
        let mut builder = SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(flags::PAIRED | segment | strands)
            .ref_id(0)
            .pos(if left { 99 } else { 199 })
            .mapq(60)
            .cigar_ops(&[20 << 4])
            .mate_ref_id(0)
            .mate_pos(if left { 199 } else { 99 })
            .template_length(if left { 120 } else { -120 })
            .add_string_tag(SamTag::MC, b"20M")
            .add_string_tag(SamTag::RX, umi.as_bytes());
        if let Some(cell) = cell {
            builder.add_string_tag(SamTag::CB, cell.as_bytes());
        }
        if let Some(read_group) = read_group {
            builder.add_string_tag(SamTag::RG, read_group.as_bytes());
        }
        builder.build()
    })
}

/// Two pairs in template-coordinate order whose position group holds more than
/// one sort key: `one-mate-cell` has a cell barcode on R1 only, so its R2 sorts
/// first.
pub(crate) fn write_one_mate_cell_bam(path: &std::path::Path) -> Vec<RawRecord> {
    let cell = Some("ACGTACGT");
    let [left, right] = sort_key_pair("one-mate-cell", true, [cell, None], None, "AAAA");
    let later = sort_key_pair("later", true, [cell, cell], None, "AAAA");
    let records = [vec![right, left], later.to_vec()].concat();
    write_bam(path, &create_minimal_header("chr1", 10_000), &records);
    records
}

/// A header with read group `named` in `LB:unknown` and `absent` with no `LB`:
/// one library to `group`, two to the sort, which puts `absent` first.
fn library_named_unknown_header() -> noodles::sam::Header {
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::{Map, map::ReadGroup};
    let mut header = create_minimal_header("chr1", 10_000);
    let named = Map::<ReadGroup>::builder().insert(rg_tag::LIBRARY, "unknown").build().unwrap();
    header.read_groups_mut().insert("named".into(), named);
    header.read_groups_mut().insert("absent".into(), Map::<ReadGroup>::default());
    header
}

/// Two pairs in template-coordinate order that share a position group but not a
/// sort library. The later pair gets the lower molecule ID.
pub(crate) fn write_library_named_unknown_bam(path: &std::path::Path) -> Vec<RawRecord> {
    let first = sort_key_pair("first", true, [None; 2], Some("absent"), "AAAA");
    let second = sort_key_pair("second", false, [None; 2], Some("named"), "AAAA");
    let records = [first, second].concat();
    write_bam(path, &library_named_unknown_header(), &records);
    records
}

/// A reverse-strand R1 and its unmapped R2, written R2 first. `MC` keys both at R1's
/// unclipped 5' end, so `group` writes R1 first.
fn write_unmapped_mate_bam(path: &std::path::Path) -> Vec<RawRecord> {
    let mapped = flags::FIRST_SEGMENT | flags::REVERSE | flags::MATE_UNMAPPED;
    let unmapped = flags::LAST_SEGMENT | flags::MATE_REVERSE | flags::UNMAPPED;
    let records = [(unmapped, &[][..]), (mapped, &[20 << 4][..])].map(|(flag, cigar)| {
        let mut builder = SamBuilder::new();
        builder
            .read_name(b"half-mapped")
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(flags::PAIRED | flag)
            .ref_id(0)
            .pos(99)
            .mapq(if flag == mapped { 60 } else { 0 })
            .cigar_ops(cigar)
            .mate_ref_id(0)
            .mate_pos(99)
            .add_string_tag(SamTag::RX, b"AAAA");
        if flag == unmapped {
            builder.add_string_tag(SamTag::MC, b"20M");
        }
        builder.build()
    });
    write_bam(path, &create_minimal_header("chr1", 10_000), &records);
    records.to_vec()
}

/// Four pairs in template-coordinate order whose two molecules each span both
/// of the sort's libraries.
fn write_molecules_across_libraries_bam(path: &std::path::Path) -> Vec<RawRecord> {
    let records = [
        ("t1", "absent", "AAAA"),
        ("t2", "absent", "CCCC"),
        ("t3", "named", "AAAA"),
        ("t4", "named", "CCCC"),
    ]
    .map(|(name, read_group, umi)| sort_key_pair(name, true, [None; 2], Some(read_group), umi))
    .concat();
    write_bam(path, &library_named_unknown_header(), &records);
    records
}

/// Two molecules in one position group, one of them a pair with a cell barcode
/// on R1 only. The sort puts the other molecule between that pair's reads.
fn write_one_mate_cell_around_molecule_bam(path: &std::path::Path) -> Vec<RawRecord> {
    let [left, right] = sort_key_pair("split", true, [Some("ACGTACGT"), None], None, "AAAA");
    let other = sort_key_pair("other", true, [None; 2], None, "CCCC");
    let unsorted = path.with_extension("unsorted.bam");
    let records = [vec![left, right], other.to_vec()].concat();
    write_bam(&unsorted, &create_minimal_header("chr1", 10_000), &records);
    run_and_capture_logs("sort", &unsorted, path, &["--order", "template-coordinate"]);
    records
}

/// `records` with the `MI` tags of `expected`, a list of (index, `MI`).
fn with_molecule_ids(
    records: &[RawRecord],
    expected: &[(usize, &str)],
) -> Vec<noodles::sam::alignment::RecordBuf> {
    use noodles::sam::alignment::record_buf::data::field::Value;
    expected
        .iter()
        .map(|&(index, mi)| {
            let mut record = to_record_buf(&records[index]);
            record.data_mut().insert(SamTag::MI.to_noodles_tag(), Value::String(mi.into()));
            record
        })
        .collect()
}

/// Records with different sort keys can share a position group; the output must
/// still be in template-coordinate order, with every record's `MI` unchanged.
#[rstest]
#[case::one_mate_cell_barcode(write_one_mate_cell_bam, &[(0, "0"), (1, "0"), (2, "1"), (3, "1")])]
#[case::library_named_unknown(
    write_library_named_unknown_bam,
    &[(0, "1"), (1, "1"), (3, "0"), (2, "0")]
)]
#[case::unmapped_mate(write_unmapped_mate_bam, &[(1, "0"), (0, "0")])]
fn test_group_output_is_template_coordinate_sorted(
    #[case] write_input: fn(&std::path::Path) -> Vec<RawRecord>,
    #[case] expected: &[(usize, &str)],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let records = write_input(&input);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));

    let output = run_group_records(dir.path(), "out", &input, &["--threads", threads]);

    assert_eq!(output, with_molecule_ids(&records, expected));
    assert_bam_sorted(&dir.path().join("out.bam"), "template-coordinate", Some("mi,cb"));
}

/// Consensus callers read a molecule as consecutive records, so a position
/// group whose sorted order would split one keeps its molecules whole instead.
#[rstest]
#[case::two_libraries(
    write_molecules_across_libraries_bam,
    &[(0, "0"), (1, "0"), (4, "0"), (5, "0"), (2, "1"), (3, "1"), (6, "1"), (7, "1")]
)]
#[case::one_mate_cell_barcode(
    write_one_mate_cell_around_molecule_bam,
    &[(1, "0"), (0, "0"), (2, "1"), (3, "1")]
)]
fn test_group_output_keeps_molecules_whole(
    #[case] write_input: fn(&std::path::Path) -> Vec<RawRecord>,
    #[case] expected: &[(usize, &str)],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let records = write_input(&input);
    assert_bam_sorted(&input, "template-coordinate", Some("mi,cb"));

    let output = run_group_records(dir.path(), "out", &input, &["--threads", threads]);

    assert_eq!(output, with_molecule_ids(&records, expected));
}

/// Query-grouped input has no template-coordinate order to keep, so a pair with
/// a cell barcode on one read stays in its input order.
#[rstest]
fn test_group_keeps_query_grouped_order(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let records = sort_key_pair("pair", true, [Some("ACGTACGT"), None], None, "AAAA");
    let header: noodles::sam::Header =
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:10000\n".parse().unwrap();
    write_bam(&input, &header, &records);

    let args = ["--allow-unmapped", "--threads", threads];
    let output = run_group_records(dir.path(), "out", &input, &args);

    assert_eq!(output, with_molecule_ids(&records, &[(0, "0"), (1, "0")]));
}

/// However many fully unmapped pairs follow the mapped ones, each unmapped read is counted as
/// discarded and the mapped reads are written as if it were absent. With `--allow-unmapped`
/// every read is written and each UMI makes one molecule of the unmapped pairs.
#[rstest]
#[case::discarded(&[], 10_000)]
#[case::allowed(&["--allow-unmapped"], 0)]
fn test_group_many_fully_unmapped_pairs(
    #[case] args: &[&str],
    #[case] expected_discarded: u64,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let mapped: Vec<RawRecord> = [("m1", 100), ("m2", 100), ("m3", 300)]
        .iter()
        .flat_map(|&(name, pos)| {
            create_umi_family_at_pos("ACGTACGT", 1, name, "ACGTACGTACGTACGTACGT", 30, pos)
        })
        .collect();
    let umis = ["ACGTACGT", "TTTTCCCC"];
    let unmapped = (0..5000)
        .flat_map(|i| [(i, flags::FIRST_SEGMENT), (i, flags::LAST_SEGMENT)])
        .map(|(i, segment)| {
            let mut builder = SamBuilder::new();
            builder
                .read_name(format!("u{i:04}").as_bytes())
                .sequence(&[b'A'; 20])
                .qualities(&[30; 20])
                .flags(flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED | segment)
                .add_string_tag(SamTag::RX, umis[i % 2].as_bytes());
            builder.build()
        });
    let all: Vec<RawRecord> = mapped.iter().cloned().chain(unmapped).collect();
    let metrics = dir.path().join("metrics.txt");
    let run = |tag: &str, records: &[RawRecord]| {
        let input = dir.path().join(format!("{tag}.input.bam"));
        let sorted = dir.path().join(format!("{tag}.sorted.bam"));
        write_bam(&input, &create_minimal_header("chr1", 10_000), records);
        run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);
        let mut run_args =
            vec!["--threads", threads, "--grouping-metrics", metrics.to_str().unwrap()];
        run_args.extend(args);
        run_group_records(dir.path(), tag, &sorted, &run_args)
    };
    let mapped_output = run("mapped", &mapped);
    let output = run("all", &all);

    let rows: Vec<UmiGroupingMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    assert_eq!(rows[0].discarded_poor_alignment, expected_discarded);
    assert_eq!(mapped_output.len(), mapped.len());
    let (written_mapped, written_unmapped) = output.split_at(mapped.len());
    assert_eq!(written_mapped, mapped_output);

    let tag = |record: &noodles::sam::alignment::RecordBuf, tag: SamTag| {
        format!("{:?}", record.data().get(&tag.to_noodles_tag()).unwrap())
    };
    let mut reads: Vec<_> = (written_unmapped.iter())
        .map(|record| (record.name().unwrap().to_string(), record.flags().is_first_segment()))
        .collect();
    reads.sort();
    let kept_pairs = if expected_discarded == 0 { 5000 } else { 0 };
    let expected_reads: Vec<_> = (0..kept_pairs)
        .flat_map(|i| [false, true].map(|is_first| (format!("u{i:04}"), is_first)))
        .collect();
    assert_eq!(reads, expected_reads);

    // One molecule for each UMI, shared with neither the other UMI nor a mapped read.
    let molecules: std::collections::BTreeSet<_> = (written_unmapped.iter())
        .map(|record| (tag(record, SamTag::RX), tag(record, SamTag::MI)))
        .collect();
    let mapped_ids = written_mapped.iter().map(|record| tag(record, SamTag::MI));
    let mapped_ids: std::collections::BTreeSet<_> = mapped_ids.collect();
    let umis_seen: std::collections::BTreeSet<_> = molecules.iter().map(|(rx, _)| rx).collect();
    let ids: std::collections::BTreeSet<_> = molecules.iter().map(|(_, mi)| mi.clone()).collect();
    let expected_molecules = if kept_pairs == 0 { 0 } else { umis.len() };
    assert_eq!(
        (molecules.len(), umis_seen.len(), ids.len()),
        (expected_molecules, expected_molecules, expected_molecules)
    );
    assert!(ids.is_disjoint(&mapped_ids), "{ids:?} reuses one of {mapped_ids:?}");
}

/// Fully unmapped reads that will be rejected go down the pipeline in several batches as they
/// are read, so they are never all in memory. Those that are kept form one position group.
#[rstest]
#[case::group_rejects("group", "GroupAssign", &[], true)]
#[case::group_keeps("group", "GroupAssign", &["--allow-unmapped"], false)]
#[case::group_rejects_unjoined("group", "GroupProcess", &["--no-half-mapped-join"], true)]
#[case::group_keeps_unjoined(
    "group",
    "GroupProcess",
    &["--no-half-mapped-join", "--allow-unmapped"],
    false
)]
#[case::dedup_rejects("dedup", "DedupProcess", &[], true)]
#[case::dedup_keeps("dedup", "DedupProcess", &["--include-unmapped"], false)]
fn test_rejected_unmapped_reads_are_not_gathered(
    #[case] command: &str,
    #[case] step: &str,
    #[case] args: &[&str],
    #[case] expected_several_batches: bool,
) {
    let dir = TempDir::new().unwrap();
    let (input, sorted) = (dir.path().join("input.bam"), dir.path().join("sorted.bam"));
    let records: Vec<RawRecord> = (0..20_000)
        .map(|i| {
            let mut builder = SamBuilder::new();
            builder
                .read_name(format!("u{i:05}").as_bytes())
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"ACGTACGT");
            builder.build()
        })
        .collect();
    write_bam(&input, &create_minimal_header("chr1", 10_000), &records);
    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);

    let mut run_args = vec!["--strategy", "identity", "--pipeline-stats"];
    run_args.extend(args);
    let logs = run_and_capture_logs(command, &sorted, &dir.path().join("out.bam"), &run_args);

    // The step makes progress once per batch; its row reads: step, tries, progress, ...
    let batches: u64 = logs
        .lines()
        .find_map(|line| line.split_once(step))
        .and_then(|(_, counts)| counts.split_whitespace().nth(1)?.parse().ok())
        .unwrap_or_else(|| panic!("no {step} row in:\n{logs}"));
    assert!(batches >= 1);
    assert_eq!(batches > 1, expected_several_batches, "{batches} batches");
}

/// Sort `(read group, cell, UMI)` reads at one position, then run `group` or `dedup`.
/// Returns the output's path.
fn assign_across_unknown_library(
    dir: &std::path::Path,
    command: &str,
    threads: &str,
    reads: &[(&str, &str, &str)],
) -> PathBuf {
    let records: Vec<RawRecord> = reads
        .iter()
        .enumerate()
        .map(|(i, &(read_group, cell, umi))| {
            let mut b = SamBuilder::new();
            b.read_name(format!("read{i}").as_bytes())
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[8 << 4])
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .add_string_tag(SamTag::RG, read_group.as_bytes())
                .add_string_tag(SamTag::CB, cell.as_bytes())
                .add_string_tag(SamTag::RX, umi.as_bytes());
            b.build()
        })
        .collect();
    let (input, sorted, output) = (dir.join("in.bam"), dir.join("sorted.bam"), dir.join("out.bam"));
    write_bam(&input, &library_named_unknown_header(), &records);
    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);
    let args = ["--strategy", "identity", "--threads", threads];
    run_and_capture_logs(command, &sorted, &output, &args);
    output
}

const CELLS: [&str; 3] = ["ACGTACGT", "TTGGCCAA", "GATTACAG"];

/// Reads of one cell and UMI in `LB:unknown` and in a read group with no `LB` are one
/// molecule to `group` and `dedup`, although `sort` writes the two libraries, each with every
/// cell, one after the other.
#[rstest]
fn unknown_and_missing_library_share_molecules(
    #[values("group", "dedup")] command: &str,
    #[values("1", "4")] threads: &str,
) {
    let reads: Vec<_> =
        (0..24).map(|i| (["named", "absent"][i % 2], CELLS[i / 2 % 3], "ACGTACGT")).collect();
    let dir = TempDir::new().unwrap();
    let output = assign_across_unknown_library(dir.path(), command, threads, &reads);

    let mut molecules = std::collections::BTreeMap::<String, Vec<String>>::new();
    for record in read_group_records(&output) {
        let value =
            |tag: SamTag| format!("{:?}", record.data().get(&tag.to_noodles_tag()).unwrap());
        molecules.entry(value(SamTag::MI)).or_default().push(value(SamTag::CB));
    }
    assert_eq!(molecules.len(), CELLS.len(), "one molecule per cell: {molecules:?}");
    for cells in molecules.values() {
        assert_eq!(cells.len(), 8, "every read of the cell: {molecules:?}");
        assert!(cells.iter().all(|cell| *cell == cells[0]), "one cell only: {molecules:?}");
    }
}

/// A cell's reads in `LB:unknown` sort after every cell with no `LB`, so writing one cell's
/// molecules after another's would break the output's template-coordinate order.
#[rstest]
fn unknown_and_missing_library_output_stays_sorted(
    #[values("group", "dedup")] command: &str,
    #[values("1", "4")] threads: &str,
) {
    // No molecule has reads of both libraries, so the order need not split one.
    let reads: Vec<_> = (0..24)
        .map(|i| {
            let (read_group, umi) = [("named", "ACGTACGT"), ("absent", "TTTTCCCC")][i % 2];
            (read_group, CELLS[i / 2 % 3], umi)
        })
        .collect();
    let dir = TempDir::new().unwrap();
    let output = assign_across_unknown_library(dir.path(), command, threads, &reads);

    assert_eq!(read_group_records(&output).len(), reads.len());
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
}

/// The groups of a gathered position are ordered together even when every read of one of them,
/// whichever it is, is filtered out.
#[rstest]
fn unknown_and_missing_library_output_stays_sorted_without_a_cell(
    #[values(0, 1, 2)] filtered: usize,
    #[values("1", "4")] threads: &str,
) {
    let reads: Vec<_> = (0..24)
        .map(|i| {
            let (read_group, umi) = [("named", "ACGTACGT"), ("absent", "TTTTCCCC")][i % 2];
            let cell = i / 2 % 3;
            (read_group, CELLS[cell], if cell == filtered { "NNNNNNNN" } else { umi })
        })
        .collect();
    let dir = TempDir::new().unwrap();
    let output = assign_across_unknown_library(dir.path(), "group", threads, &reads);

    assert_eq!(read_group_records(&output).len(), 16);
    assert_bam_sorted(&output, "template-coordinate", Some("mi,cb"));
}

/// Unmapped reads of alternating cells are refused when only query-grouped, since each change of
/// cell would split its molecule, and grouped by cell once sorted.
#[rstest]
fn alternating_unmapped_cells_must_be_sorted(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().unwrap();
    let records: Vec<RawRecord> = (0..6)
        .map(|i| {
            let mut b = SamBuilder::new();
            b.read_name(format!("read{i}").as_bytes())
                .flags(4)
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .add_string_tag(SamTag::CB, CELLS[i % 2].as_bytes())
                .add_string_tag(SamTag::RX, b"ACGTACGT");
            b.build()
        })
        .collect();
    let header: noodles::sam::Header =
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:10000\n".parse().unwrap();
    let (input, sorted) = (dir.path().join("in.bam"), dir.path().join("sorted.bam"));
    write_bam(&input, &header, &records);

    let output = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "--strategy", "identity", "--allow-unmapped", "--threads", threads])
        .arg("--input")
        .arg(&input)
        .arg("--output")
        .arg(dir.path().join("refused.bam"))
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("unmapped read 'read2'"), "{stderr}");
    assert!(stderr.contains("fgumi sort --order template-coordinate"), "{stderr}");

    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);
    let args = ["--strategy", "identity", "--allow-unmapped", "--threads", threads];
    let grouped = dir.path().join("grouped.bam");
    run_and_capture_logs("group", &sorted, &grouped, &args);
    let mut molecules = std::collections::BTreeMap::<String, Vec<String>>::new();
    for record in read_group_records(&grouped) {
        let mi = format!("{:?}", record.data().get(&SamTag::MI.to_noodles_tag()).unwrap());
        molecules.entry(mi).or_default().push(record.name().unwrap().to_string());
    }
    // The cells sort by the hash of their barcodes, so either may come first.
    let mut molecules: Vec<Vec<String>> = molecules.into_values().collect();
    for reads in &mut molecules {
        reads.sort();
    }
    molecules.sort();
    assert_eq!(molecules, [["read0", "read2", "read4"], ["read1", "read3", "read5"]]);
}

/// A pair flagged as mapped, but with no position, sorts before the mapped reads and other
/// unmapped pairs after them. Sorting again would not help, so the error names the pair.
#[rstest]
fn misflagged_unmapped_pair_is_named(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().unwrap();
    let read = |name: &str, flag: u16| {
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes()).sequence(b"ACGTACGT").qualities(&[30; 8]).flags(flag);
        if flag == 0 {
            b.ref_id(0).pos(99).mapq(60).cigar_ops(&[8 << 4]);
        }
        b.add_string_tag(SamTag::RX, b"ACGTACGT");
        b.build()
    };
    let unmapped = flags::PAIRED | flags::UNMAPPED;
    let records = [
        read("misflagged", unmapped | flags::FIRST_SEGMENT),
        read("misflagged", unmapped | flags::LAST_SEGMENT),
        read("mapped", 0),
        read("unmapped", unmapped | flags::MATE_UNMAPPED | flags::FIRST_SEGMENT),
        read("unmapped", unmapped | flags::MATE_UNMAPPED | flags::LAST_SEGMENT),
    ];
    let (input, sorted) = (dir.path().join("in.bam"), dir.path().join("sorted.bam"));
    write_bam(&input, &create_minimal_header("chr1", 10_000), &records);
    run_and_capture_logs("sort", &input, &sorted, &["--order", "template-coordinate"]);

    let output = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "--strategy", "identity", "--allow-unmapped", "--threads", threads])
        .arg("--input")
        .arg(&sorted)
        .arg("--output")
        .arg(dir.path().join("refused.bam"))
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("unmapped read 'unmapped'"), "{stderr}");
    assert!(stderr.contains("Read 'misflagged' is one of the earlier reads"), "{stderr}");
    assert!(stderr.contains("samtools fixmate"), "{stderr}");
}

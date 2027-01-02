//! End-to-end tests for the merge command's input sort-order guard (MERGE3-01).
//!
//! Two mechanisms are exercised through `Merge::execute`:
//! 1. the fast header-declared check (rejects a declared-order conflict before
//!    reading records, e.g. a coordinate BAM into the template-coordinate default), and
//! 2. the streaming monotonicity verify (catches actual disorder in a
//!    bare/undeclared-header input, and leaves no partial output).

use fgumi_lib::commands::command::Command;
use fgumi_lib::commands::merge::Merge;
use fgumi_lib::commands::sort::SortOrderArg;
use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{RawRecord, SamBuilder, flags};
use noodles::bam;
use noodles::sam::Header;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::{
    create_coordinate_sorted_header, create_minimal_header, to_record_buf,
};
use crate::helpers::cli::run_args_and_capture_logs;

/// Path to the built `fgumi` binary, for the end-to-end merge-output test.
const FGUMI: &str = env!("CARGO_BIN_EXE_fgumi");

/// A mapped 20M record on chr1 (ref 0) at the given 1-based position.
fn mapped_record(name: &[u8], pos: i32) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name)
        .ref_id(0)
        .pos(pos - 1) // 1-based → 0-based
        .mapq(60)
        .cigar_ops(&[20 << 4]) // 20M
        .sequence(b"ACGTACGTACGTACGTACGT")
        .qualities(&[30; 20]);
    b.build()
}

/// Write `records` to `path` under `header`.
fn write_bam(path: &Path, header: &Header, records: &[RawRecord]) {
    let mut writer = bam::io::Writer::new(fs::File::create(path).expect("create bam"));
    writer.write_header(header).expect("write header");
    for r in records {
        writer.write_alignment_record(header, &to_record_buf(r)).expect("write record");
    }
    writer.try_finish().expect("finish bam");
}

/// Assert no `.fgumi-merge-*.tmp` staging sibling remains in `dir` (the atomic
/// temp+persist must clean up its temp on both the success and rejection paths).
fn assert_no_leftover_temp(dir: &Path) {
    let leftover_temps: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().contains("fgumi-merge-"))
        .map(|e| e.file_name())
        .collect();
    assert!(leftover_temps.is_empty(), "merge temp files must be cleaned up: {leftover_temps:?}");
}

/// Read a merged BAM into `(read name, 1-based alignment start)` pairs in file
/// order — an identity-aware oracle for asserting merge interleaving.
fn read_name_pos(path: &Path) -> Vec<(String, usize)> {
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let _ = reader.read_header().unwrap();
    reader
        .records()
        .map(|r| {
            let rec = r.unwrap();
            let name = String::from_utf8(rec.name().unwrap().to_vec()).unwrap();
            let pos = rec.alignment_start().unwrap().unwrap().get();
            (name, pos)
        })
        .collect()
}

/// A header with a `chr1` reference and **no** `@HD` sort-order tag — its declared
/// order classifies as "none", so it passes the header check and is verified by
/// the streaming monotonicity check during the merge.
fn bare_header() -> Header {
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::ReferenceSequence;
    use std::num::NonZeroUsize;
    Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZeroUsize::new(10000).expect("nonzero")),
        )
        .build()
}

fn merge(
    output: &Path,
    inputs: Vec<std::path::PathBuf>,
    order: SortOrderArg,
) -> anyhow::Result<()> {
    merge_with_command_line(output, inputs, order, "fgumi merge")
}

/// The template [`merge_of_mixed_stamping`] puts in both inputs.
#[derive(Debug, Clone, Copy)]
enum Copied {
    /// A half-mapped template mapped at chr1:500, stamped with the "first" `tc`.
    HalfMapped,
    /// A pair at chr1:500 and chr2:700, stamped with the "cross-first" `tc`.
    CrossContig,
}

/// A pair named `name` whose R1 maps forward at chr1:500 and whose R2 maps forward at 700 on
/// reference `r2_tid` (`None`: R2 unmapped, placed at its mate), both carrying `tc` if given.
fn pair(name: &[u8], r2_tid: Option<i32>, tc: Option<[i32; 6]>) -> [RawRecord; 2] {
    let (r2_tid, r2_pos, r2_flag, r1_flag) = match r2_tid {
        Some(tid) => (tid, 699, 0, 0),
        None => (0, 499, flags::UNMAPPED, flags::MATE_UNMAPPED),
    };
    [
        (flags::FIRST_SEGMENT | r1_flag, (0, 499), (r2_tid, r2_pos), true),
        (flags::LAST_SEGMENT | r2_flag, (r2_tid, r2_pos), (0, 499), r2_flag == 0),
    ]
    .map(|(flag, (tid, pos), (mate_tid, mate_pos), mapped)| {
        let mut b = SamBuilder::new();
        b.read_name(name)
            .flags(flags::PAIRED | flag)
            .ref_id(tid)
            .pos(pos)
            .mate_ref_id(mate_tid)
            .mate_pos(mate_pos)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .add_string_tag(SamTag::MC, b"8M");
        if mapped {
            b.mapq(60).cigar_ops(&[8 << 4]);
        }
        if let Some(tc) = tc {
            b.add_array_i32(SamTag::TC, &tc);
        }
        b.build()
    })
}

/// The records of `name`: the template `copied`, stamped as zipper stamps it by default when
/// `stamp`, else with no `tc`.
fn copied_template(name: &[u8], copied: Copied, stamp: bool) -> [RawRecord; 2] {
    use fgumi_raw_bam::TemplateCoordinateTag as Tc;
    let (r2_tid, tc) = match copied {
        Copied::HalfMapped => (None, Tc::one_primary_first((0, 500, false))),
        Copied::CrossContig => (Some(1), Tc::cross_first((0, 500, false), (1, 700, false))),
    };
    pair(name, r2_tid, stamp.then(|| tc.to_values()))
}

/// Each record of the BAM at `path` in order: its name and whether it is R1.
fn read_name_r1(path: &Path) -> Vec<(String, bool)> {
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let _ = reader.read_header().unwrap();
    reader
        .records()
        .map(|r| {
            let rec = r.unwrap();
            let name = String::from_utf8(rec.name().unwrap().to_vec()).unwrap();
            (name, rec.flags().is_first_segment())
        })
        .collect()
}

/// A merge of inputs `a` (a copy of `copied` stamped when `a_stamped`, and a same-contig `spacer`
/// pair) and `b` (the copy, stamped when `b_stamped`), each sorted in `order` first, writes
/// exactly the records of both copies and the spacer, each once, and passes `fgumi sort --verify --order <order>`. In
/// template-coordinate order the records come in `expected` order ("copy" stands for either copy,
/// where the two are uniform and tie): stamped copies at the head of chr1, unstamped ones after
/// the `spacer` pair. Mixed stamping (stamped `a-copy`, unstamped `b-copy`) logs one warning
/// naming the stamped and the unstamped read, and the kind; uniform inputs, and coordinate and
/// queryname merges of mixed inputs (whose order ignores `tc`), log none. `fgumi dedup --no-umi`
/// then marks every record of the templates `marked` among the 6 records of a template-coordinate
/// merge: one copy of the template, or, for stamped half-mapped copies, both, as each is a
/// half-mapped copy of the `spacer` pair, whose R1 shares its mapped end. Of mixed copies only the
/// stamped half-mapped one is marked: an unstamped copy is deduplicated as with
/// `--no-half-mapped-join`, apart from the stamped one.
#[rstest::rstest]
#[case::mixed_half_mapped(
    Copied::HalfMapped, true, false, "template-coordinate",
    Some(&["a-copy", "a-copy", "spacer", "spacer", "b-copy", "b-copy"][..]),
    Some("half-mapped templates"), &["a-copy"],
)]
#[case::mixed_cross_contig(
    Copied::CrossContig, true, false, "template-coordinate",
    Some(&["a-copy", "a-copy", "spacer", "spacer", "b-copy", "b-copy"][..]),
    Some("pairs across contigs"), &[],
)]
#[case::uniform_stamped_half_mapped(
    Copied::HalfMapped, true, true, "template-coordinate",
    Some(&["copy", "copy", "copy", "copy", "spacer", "spacer"][..]), None, &["a-copy", "b-copy"],
)]
#[case::uniform_stamped_cross_contig(
    Copied::CrossContig, true, true, "template-coordinate",
    Some(&["copy", "copy", "copy", "copy", "spacer", "spacer"][..]), None, &["b-copy"],
)]
#[case::uniform_standard_half_mapped(
    Copied::HalfMapped, false, false, "template-coordinate",
    Some(&["spacer", "spacer", "copy", "copy", "copy", "copy"][..]), None, &["b-copy"],
)]
#[case::uniform_standard_cross_contig(
    Copied::CrossContig, false, false, "template-coordinate",
    Some(&["spacer", "spacer", "copy", "copy", "copy", "copy"][..]), None, &["b-copy"],
)]
#[case::coordinate_half_mapped(Copied::HalfMapped, true, false, "coordinate", None, None, &[])]
#[case::coordinate_cross_contig(Copied::CrossContig, true, false, "coordinate", None, None, &[])]
#[case::queryname_half_mapped(Copied::HalfMapped, true, false, "queryname", None, None, &[])]
#[case::queryname_cross_contig(Copied::CrossContig, true, false, "queryname", None, None, &[])]
fn merge_of_mixed_stamping(
    #[case] copied: Copied,
    #[case] a_stamped: bool,
    #[case] b_stamped: bool,
    #[case] order: &str,
    #[case] expected: Option<&[&str]>,
    #[case] warned_noun: Option<&str>,
    #[case] marked: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let header: Header = "@SQ\tSN:chr1\tLN:10000\n@SQ\tSN:chr2\tLN:10000\n".parse().unwrap();
    let mut inputs = Vec::new();
    for (name, stamp) in [("a", a_stamped), ("b", b_stamped)] {
        let mut records =
            copied_template(format!("{name}-copy").as_bytes(), copied, stamp).to_vec();
        if name == "a" {
            records.extend(pair(b"spacer", Some(0), None));
        }
        let unsorted = dir.path().join(format!("{name}-unsorted.bam"));
        let sorted = dir.path().join(format!("{name}.bam"));
        write_bam(&unsorted, &header, &records);
        run_args_and_capture_logs(&[
            "sort".as_ref(),
            "--order".as_ref(),
            order.as_ref(),
            "-i".as_ref(),
            unsorted.as_os_str(),
            "-o".as_ref(),
            sorted.as_os_str(),
        ]);
        inputs.push(sorted);
    }
    let out = dir.path().join("merged.bam");
    let stderr = run_args_and_capture_logs(&[
        "merge".as_ref(),
        "--order".as_ref(),
        order.as_ref(),
        "-o".as_ref(),
        out.as_os_str(),
        inputs[0].as_os_str(),
        inputs[1].as_os_str(),
    ]);
    let records = read_name_r1(&out);
    let mut sorted_records = records.clone();
    sorted_records.sort();
    let both = |name: &str| [(name.to_string(), false), (name.to_string(), true)];
    let all: Vec<_> = ["a-copy", "b-copy", "spacer"].into_iter().flat_map(both).collect();
    assert_eq!(sorted_records, all);
    if let Some(expected) = expected {
        assert_eq!(records.len(), expected.len(), "{records:?}");
        let names: Vec<&str> = records
            .iter()
            .zip(expected)
            .map(
                |((name, _), &want)| {
                    if want == "copy" && name.ends_with("-copy") { want } else { name }
                },
            )
            .collect();
        assert_eq!(names, expected);
        let dedup = dir.path().join("dedup.bam");
        let dedup_args = ["dedup", "--no-umi", "--verify", "-i"];
        let mut args: Vec<&std::ffi::OsStr> = dedup_args.iter().map(AsRef::as_ref).collect();
        args.extend([out.as_os_str(), "-o".as_ref(), dedup.as_os_str()]);
        run_args_and_capture_logs(&args);
        let (_, records) = crate::helpers::merge_fixtures::read_raw(&dedup);
        // The name, segment (whether R1) and duplicate mark of each record.
        let mut written: Vec<((String, bool), bool)> = records
            .iter()
            .map(|r| {
                let bits = fgumi_raw_bam::RawRecordView::new(r).flags();
                let name = String::from_utf8_lossy(fgumi_raw_bam::read_name(r)).into_owned();
                ((name, bits & flags::FIRST_SEGMENT != 0), bits & flags::DUPLICATE != 0)
            })
            .collect();
        written.sort();
        let identities: Vec<_> = written.iter().map(|(identity, _)| identity.clone()).collect();
        assert_eq!(identities, all, "dedup writes every record, once");
        let got: Vec<(String, bool)> = written
            .into_iter()
            .filter_map(|(identity, marked)| marked.then_some(identity))
            .collect();
        let want: Vec<(String, bool)> = marked.iter().copied().flat_map(both).collect();
        assert_eq!(got, want, "the records marked");
    }
    assert_bam_sorted(&out, order, None);
    let warnings = stderr.matches("mixes stamped and unstamped").count();
    match warned_noun {
        Some(noun) => {
            assert_eq!(warnings, 1, "{stderr}");
            let text = format!(
                "the input mixes stamped and unstamped {noun}: 'a-copy' has a tc form that \
                 fgumi writes on such templates, 'b-copy' has none"
            );
            assert!(stderr.contains(&text), "missing {text}: {stderr}");
            assert!(
                stderr.contains(
                    "run 'fgumi zipper' without those options before sorting to stamp them"
                ),
                "{stderr}"
            );
            // merge joins nothing itself, so it names the command that does not join them.
            assert!(
                stderr.contains(
                    "so 'fgumi group' and 'fgumi dedup' do not join them to those copies"
                ),
                "{stderr}"
            );
        }
        None => assert_eq!(warnings, 0, "{stderr}"),
    }
    assert_no_leftover_temp(dir.path());
}

/// [`merge`], recording `command_line` as the merge's command line.
fn merge_with_command_line(
    output: &Path,
    inputs: Vec<std::path::PathBuf>,
    order: SortOrderArg,
    command_line: &str,
) -> anyhow::Result<()> {
    Merge {
        deadlock: fgumi_lib::commands::common::DeadlockTimeoutOptions {
            deadlock_timeout: fgumi_lib::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
        },
        output: output.to_path_buf(),
        inputs,
        input_list: None,
        order,
        threads: 1,
        compression_level: 1,
    }
    .execute(command_line)
}

/// MERGE3-01 header check: a coordinate-sorted input fed to the default
/// `--order template-coordinate` merge is rejected before any records are read.
#[test]
fn test_merge_rejects_coordinate_input_into_template_coordinate_default() {
    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100), mapped_record(b"reada1", 200)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 150), mapped_record(b"readb1", 250)]);
    let out = dir.path().join("merged.bam");

    // Default order is template-coordinate; the coordinate inputs conflict.
    let err = merge(&out, vec![a, b], SortOrderArg::TemplateCoordinate)
        .expect_err("must reject coordinate input into template-coordinate merge");
    let msg = err.to_string();
    assert!(msg.contains("sorted by coordinate"), "unexpected error: {msg}");
    assert!(msg.contains("a.bam"), "error should name the offending input: {msg}");
    assert!(!out.exists(), "no output should be written on a declared-order conflict");
}

/// The CLI default for `--order` is template-coordinate — the fgumi-specific
/// footgun this guard defends (`fgumi merge a.bam b.bam` on plain
/// coordinate-sorted BAMs would otherwise silently corrupt). The reject test
/// above passes `TemplateCoordinate` through the `merge()` helper, bypassing
/// clap; parse without `--order` here so the default the guard relies on is
/// itself pinned.
#[test]
fn test_merge_order_defaults_to_template_coordinate() {
    use clap::Parser;
    let parsed = Merge::try_parse_from(["fgumi-merge", "-o", "out.bam", "in.bam"])
        .expect("merge parses without --order");
    assert_eq!(parsed.order, SortOrderArg::TemplateCoordinate);
}

/// A valid merge (coordinate inputs, `--order coordinate`) succeeds and produces
/// globally coordinate-sorted output.
#[test]
fn test_merge_valid_coordinate_succeeds() {
    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100), mapped_record(b"reada1", 300)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 200), mapped_record(b"readb1", 400)]);
    let out = dir.path().join("merged.bam");

    merge(&out, vec![a, b], SortOrderArg::Coordinate).expect("valid coordinate merge");
    assert!(out.exists());

    // The atomic temp+rename must leave no `.fgumi-merge-*.tmp` sibling on the
    // success path either — same cleanup contract the failure test checks.
    assert_no_leftover_temp(dir.path());

    // Assert record *identity* at each position, not just that positions are
    // sorted — a name-aware check fails on interleaving bugs that leave the
    // coordinate column sorted but swap records between inputs.
    let got = read_name_pos(&out);
    assert_eq!(
        got,
        vec![
            ("reada0".to_string(), 100),
            ("readb0".to_string(), 200),
            ("reada1".to_string(), 300),
            ("readb1".to_string(), 400),
        ],
        "merged output must interleave the two inputs in coordinate order"
    );
}

/// MERGE3-01 streaming verify: a bare-header input whose records are actually
/// out of coordinate order passes the header check but is caught record-by-record
/// during the merge — and no partial/temp output is left behind (temp + rename).
#[test]
fn test_merge_streaming_verify_rejects_missorted_bare_header_no_partial_output() {
    let dir = TempDir::new().unwrap();
    let coord = create_coordinate_sorted_header("chr1", 10000);
    let good = dir.path().join("good.bam");
    write_bam(&good, &coord, &[mapped_record(b"readg0", 100)]);

    // Bare header (declared order "none"), records descending in position.
    let bad = dir.path().join("bad.bam");
    write_bam(&bad, &bare_header(), &[mapped_record(b"readx", 300), mapped_record(b"ready", 100)]);

    let out = dir.path().join("merged.bam");
    let err = merge(&out, vec![good, bad.clone()], SortOrderArg::Coordinate)
        .expect_err("must reject an actually-mis-sorted input");
    let msg = err.to_string();
    assert!(msg.contains("not sorted in coordinate order"), "unexpected error: {msg}");
    assert!(msg.contains("bad.bam"), "error should name the offending input: {msg}");

    // No partial output and no leftover temp file. The merge temp is a uniquely
    // named `.fgumi-merge-*.tmp` sibling, so scan the directory for that prefix
    // rather than a fixed name (a RAII NamedTempFile removes it on any error).
    assert!(!out.exists(), "a rejected merge must leave no output file");
    assert_no_leftover_temp(dir.path());
}

/// MERGE3-01 streaming verify, destination preservation: a streaming-order
/// failure must not touch a *pre-existing* destination. The atomic temp+persist
/// writes to a sibling temp and only renames on success, so a rejected merge must
/// leave an already-present output byte-for-byte unchanged (the sibling
/// absent-output test above only proves an absent output stays absent).
#[test]
fn test_merge_streaming_verify_preserves_existing_destination() {
    let dir = TempDir::new().unwrap();
    let coord = create_coordinate_sorted_header("chr1", 10000);
    let good = dir.path().join("good.bam");
    write_bam(&good, &coord, &[mapped_record(b"readg0", 100)]);

    // Bare header (declared order "none"), records descending in position — caught
    // by the streaming monotonicity check, not the fast header-declared check.
    let bad = dir.path().join("bad.bam");
    write_bam(&bad, &bare_header(), &[mapped_record(b"readx", 300), mapped_record(b"ready", 100)]);

    // Pre-create the destination with sentinel bytes that are *not* a valid BAM,
    // so any accidental write (partial output, clobber) is detectable.
    let out = dir.path().join("merged.bam");
    let sentinel: &[u8] = b"pre-existing sentinel output that must survive a rejected merge";
    fs::write(&out, sentinel).unwrap();

    let err = merge(&out, vec![good, bad.clone()], SortOrderArg::Coordinate)
        .expect_err("must reject an actually-mis-sorted input");
    assert!(err.to_string().contains("not sorted in coordinate order"), "unexpected error: {err}");

    // The destination must still exist with exactly its original bytes...
    assert!(out.exists(), "a rejected merge must not remove a pre-existing destination");
    assert_eq!(
        fs::read(&out).unwrap(),
        sentinel,
        "a rejected merge must leave a pre-existing destination byte-for-byte unchanged"
    );
    // ...and no leftover temp sibling from the discarded staged output.
    assert_no_leftover_temp(dir.path());
}

/// MERGE3-01 streaming verify boundary: two consecutive records at the *same*
/// coordinate are a tie, not a decrease, so the monotonicity check (`<`, not
/// `<=`) must accept them. Guards the `>` vs `>=` off-by-one in the comparator
/// that the strictly-decreasing rejection test above cannot surface.
#[test]
fn test_merge_streaming_verify_accepts_equal_adjacent_positions() {
    let dir = TempDir::new().unwrap();
    // Bare header (declared order "none") routes records through the streaming
    // monotonicity check rather than the fast header-declared check.
    let input = dir.path().join("ties.bam");
    write_bam(
        &input,
        &bare_header(),
        &[mapped_record(b"read0", 100), mapped_record(b"read1", 100)],
    );

    let out = dir.path().join("merged.bam");
    merge(&out, vec![input], SortOrderArg::Coordinate)
        .expect("equal adjacent positions must be accepted, not rejected as mis-sorted");
    assert!(out.exists());

    // The tied records must pass through in their original order, unaltered.
    let got = read_name_pos(&out);
    assert_eq!(
        got,
        vec![("read0".to_string(), 100), ("read1".to_string(), 100)],
        "tied-position records must be accepted and preserved in order"
    );
}

/// The atomic temp+persist output must carry normal file permissions, not the
/// `0600` a `NamedTempFile` is created with. Overwriting an existing destination
/// keeps that destination's mode (matching the pre-atomic-temp `File::create`
/// path), which is deterministic regardless of the test process's umask.
#[cfg(unix)]
#[test]
fn test_merge_output_preserves_existing_destination_mode() {
    use std::os::unix::fs::PermissionsExt;

    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 200)]);

    // Pre-create the destination with a group/other-readable mode (0644); the
    // temp NamedTempFile is 0600, so without the mode fix the merge would leave
    // the output owner-only.
    let out = dir.path().join("merged.bam");
    fs::write(&out, b"placeholder").unwrap();
    fs::set_permissions(&out, fs::Permissions::from_mode(0o644)).unwrap();

    merge(&out, vec![a, b], SortOrderArg::Coordinate).expect("valid coordinate merge");

    let mode = fs::metadata(&out).unwrap().permissions().mode() & 0o777;
    assert_eq!(mode, 0o644, "merge must preserve the destination's existing mode, got {mode:#o}");
}

/// A newly created merge output (destination absent) must carry the mode a plain
/// `File::create` produces (`0o666 & !umask`), not the staging `NamedTempFile`'s
/// private `0600`. Compare against a control created via `File::create` in the
/// same process so the expectation tracks the test's umask deterministically —
/// an independent oracle for the new-file branch of `target_file_mode`.
#[cfg(unix)]
#[test]
fn test_merge_new_output_matches_file_create_mode() {
    use std::os::unix::fs::PermissionsExt;

    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 200)]);

    // Oracle: the mode File::create yields under this process's umask.
    let control = dir.path().join("control");
    fs::File::create(&control).unwrap();
    let expected = fs::metadata(&control).unwrap().permissions().mode() & 0o777;

    // Merge into a previously absent destination.
    let out = dir.path().join("merged.bam");
    assert!(!out.exists(), "destination must not exist before the merge");
    merge(&out, vec![a, b], SortOrderArg::Coordinate).expect("valid coordinate merge");

    let mode = fs::metadata(&out).unwrap().permissions().mode() & 0o777;
    assert_eq!(
        mode, expected,
        "new merge output must match File::create's mode ({expected:#o}), got {mode:#o}"
    );
}

/// The atomic temp+persist replaces its destination with a regular file, so a
/// non-regular output (FIFO, device, socket, directory) must be rejected up front
/// rather than clobbered. A directory is the portable stand-in for the whole
/// non-regular class — it exercises the same `is_file()` guard without needing a
/// platform-specific `mkfifo`.
#[test]
fn test_merge_rejects_non_regular_output_destination() {
    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 200)]);

    // A directory sitting where the output path points is a non-regular file.
    let out = dir.path().join("out_is_a_dir");
    fs::create_dir(&out).unwrap();

    let err = merge(&out, vec![a, b], SortOrderArg::Coordinate)
        .expect_err("must reject a non-regular output destination");
    assert!(
        err.to_string().contains("must be a regular file or stdout"),
        "unexpected error: {err}"
    );
    // The destination directory must be left untouched, and no temp staged.
    assert!(out.is_dir(), "the non-regular destination must be left in place");
    assert_no_leftover_temp(dir.path());
}

/// The atomic temp+persist must follow a symlinked output to its real target
/// (matching the pre-atomic-temp `File::create`, which follows symlinks) rather
/// than replacing the link with a regular file. A `latest.bam -> run.bam`
/// symlink must survive the merge, with the merged output landing in `run.bam`.
#[cfg(unix)]
#[test]
fn test_merge_output_follows_symlink_destination() {
    let dir = TempDir::new().unwrap();
    let header = create_coordinate_sorted_header("chr1", 10000);
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header, &[mapped_record(b"reada0", 100)]);
    write_bam(&b, &header, &[mapped_record(b"readb0", 200)]);

    // A pre-existing real target with a relative symlink pointing at it.
    let real = dir.path().join("run.bam");
    write_bam(&real, &header, &[mapped_record(b"stale", 1)]);
    let link = dir.path().join("latest.bam");
    std::os::unix::fs::symlink("run.bam", &link).unwrap();

    merge(&link, vec![a, b], SortOrderArg::Coordinate).expect("valid coordinate merge");

    // The symlink itself must be preserved, not clobbered by a regular file...
    assert!(
        fs::symlink_metadata(&link).unwrap().file_type().is_symlink(),
        "symlink output must be preserved, not replaced by a regular file"
    );
    // ...and the merged records must land in the real target it points to.
    let mut reader = bam::io::Reader::new(fs::File::open(&real).unwrap());
    let _ = reader.read_header().unwrap();
    let names: Vec<String> = reader
        .records()
        .map(|r| String::from_utf8(r.unwrap().name().unwrap().to_vec()).unwrap())
        .collect();
    assert_eq!(
        names,
        vec!["reada0".to_string(), "readb0".to_string()],
        "merged records must land in the symlink's target file"
    );
}

/// MERGE3-01 streaming verify across every `--order`, not just coordinate: a
/// bare-header input whose records are out of order *for the requested order* is
/// caught record-by-record during the merge, the offending input is named, and no
/// partial output or temp is left behind. The mis-ordered pair is order-specific
/// (descending position for coordinate/template-coordinate, a descending read
/// name for the two queryname orders) so each case actually exercises that order's
/// key comparator rather than re-testing the coordinate path.
#[rstest::rstest]
#[case::coordinate(SortOrderArg::Coordinate, "coordinate", "first", 300, "second", 100)]
#[case::queryname(SortOrderArg::Queryname, "queryname", "nameB", 100, "nameA", 100)]
#[case::queryname_natural(
    SortOrderArg::QuerynameNatural,
    "queryname::natural",
    "read2",
    100,
    "read1",
    100
)]
#[case::template_coordinate(
    SortOrderArg::TemplateCoordinate,
    "template-coordinate",
    "first",
    300,
    "second",
    100
)]
fn test_merge_streaming_verify_rejects_missorted_for_each_order(
    #[case] order: SortOrderArg,
    #[case] order_label: &str,
    #[case] name0: &str,
    #[case] pos0: i32,
    #[case] name1: &str,
    #[case] pos1: i32,
) {
    let dir = TempDir::new().unwrap();
    // Bare header (declared order "none") routes records through the streaming
    // monotonicity check rather than the fast header-declared check.
    let bad = dir.path().join("bad.bam");
    write_bam(
        &bad,
        &bare_header(),
        &[mapped_record(name0.as_bytes(), pos0), mapped_record(name1.as_bytes(), pos1)],
    );
    let out = dir.path().join("merged.bam");

    let err = merge(&out, vec![bad], order)
        .expect_err("must reject an input mis-sorted for the requested order");
    let msg = err.to_string();
    assert!(
        msg.contains(&format!("not sorted in {order_label} order")),
        "error must name the {order_label} order: {msg}"
    );
    assert!(msg.contains("bad.bam"), "error should name the offending input: {msg}");
    assert!(!out.exists(), "a rejected merge must leave no output file");
    assert_no_leftover_temp(dir.path());
}

/// The valid-order counterpart to the per-order rejection table: a correctly
/// sorted bare-header input merges for every `--order`, and the records pass
/// through with their identities intact. Asserting the `(name, position)` oracle
/// — not just a record count — catches an order-specific key bug that reorders or
/// drops records while leaving the count unchanged.
#[rstest::rstest]
#[case::coordinate(SortOrderArg::Coordinate, "low", 100, "high", 300)]
#[case::queryname(SortOrderArg::Queryname, "nameA", 100, "nameB", 100)]
#[case::queryname_natural(SortOrderArg::QuerynameNatural, "read1", 100, "read2", 100)]
#[case::template_coordinate(SortOrderArg::TemplateCoordinate, "low", 100, "high", 300)]
fn test_merge_streaming_verify_accepts_sorted_for_each_order(
    #[case] order: SortOrderArg,
    #[case] name0: &str,
    #[case] pos0: i32,
    #[case] name1: &str,
    #[case] pos1: i32,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("sorted.bam");
    write_bam(
        &input,
        &bare_header(),
        &[mapped_record(name0.as_bytes(), pos0), mapped_record(name1.as_bytes(), pos1)],
    );
    let out = dir.path().join("merged.bam");

    merge(&out, vec![input], order).expect("a correctly-ordered input must merge");
    assert!(out.exists());

    let got = read_name_pos(&out);
    assert_eq!(
        got,
        vec![
            (name0.to_string(), usize::try_from(pos0).unwrap()),
            (name1.to_string(), usize::try_from(pos1).unwrap()),
        ],
        "merged records must retain their identity and input order"
    );
}

// -----------------------------------------------------------------------------
// End-to-end output-order gate (drives the built `fgumi` binary): `fgumi merge`
// advertises `SS:template-coordinate` on its output, so build two genuinely
// template-coordinate sorted inputs, merge them, and assert the merged bytes
// verify as template-coordinate sorted via `fgumi sort --verify`.
// -----------------------------------------------------------------------------

/// A mapped F1R2 pair at `start` (0-based) on ref 0 with the given name/UMI.
fn mapped_pair(name: &str, umi: &str, start: i32) -> Vec<RawRecord> {
    let mut r1 = SamBuilder::new();
    r1.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::PAIRED | flags::FIRST_SEGMENT)
        .ref_id(0)
        .pos(start)
        .mapq(60)
        .cigar_ops(&[8 << 4])
        .mate_ref_id(0)
        .mate_pos(start + 100)
        .template_length(108)
        .add_string_tag(SamTag::RX, umi.as_bytes())
        .add_string_tag(SamTag::MC, b"8M");
    let mut r2 = SamBuilder::new();
    r2.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
        .ref_id(0)
        .pos(start + 100)
        .mapq(60)
        .cigar_ops(&[8 << 4])
        .mate_ref_id(0)
        .mate_pos(start)
        .template_length(-108)
        .add_string_tag(SamTag::RX, umi.as_bytes())
        .add_string_tag(SamTag::MC, b"8M");
    vec![r1.build(), r2.build()]
}

/// Write `records` to a temp BAM, then sort it into `path` in genuine
/// template-coordinate order with fgumi's own sorter.
fn write_template_coordinate_bam(dir: &Path, name: &str, records: Vec<RawRecord>) -> PathBuf {
    let unsorted = dir.join(format!("{name}.unsorted.bam"));
    let sorted = dir.join(format!("{name}.bam"));
    let header = create_minimal_header("chr1", 100_000);
    let mut writer = bam::io::Writer::new(fs::File::create(&unsorted).unwrap());
    writer.write_header(&header).unwrap();
    for record in records {
        writer.write_alignment_record(&header, &to_record_buf(&record)).unwrap();
    }
    writer.try_finish().unwrap();

    let status = std::process::Command::new(FGUMI)
        .args([
            "sort",
            "-i",
            unsorted.to_str().unwrap(),
            "-o",
            sorted.to_str().unwrap(),
            "--order",
            "template-coordinate",
            "--key-types",
            "mi",
        ])
        .status()
        .expect("spawn fgumi sort");
    assert!(status.success(), "failed to sort merge input {name}");
    sorted
}

#[test]
fn test_merge_output_is_template_coordinate_sorted() {
    let dir = TempDir::new().unwrap();
    // Two inputs whose positions interleave, so a correct merge must reorder across
    // files (not just concatenate).
    let in1 = write_template_coordinate_bam(
        dir.path(),
        "in1",
        [mapped_pair("a", "ACGTACGT", 200), mapped_pair("c", "ACGTACGT", 5_000)]
            .into_iter()
            .flatten()
            .collect(),
    );
    let in2 = write_template_coordinate_bam(
        dir.path(),
        "in2",
        [mapped_pair("b", "TGCATGCA", 1_000), mapped_pair("d", "TGCATGCA", 8_000)]
            .into_iter()
            .flatten()
            .collect(),
    );

    let merged = dir.path().join("merged.bam");
    let status = std::process::Command::new(FGUMI)
        .args([
            "merge",
            "-o",
            merged.to_str().unwrap(),
            "--order",
            "template-coordinate",
            in1.to_str().unwrap(),
            in2.to_str().unwrap(),
        ])
        .status()
        .expect("spawn fgumi merge");
    assert!(status.success(), "fgumi merge failed");
    assert!(merged.exists(), "merged BAM not created");

    // The whole point of merge is the output claim: verify it holds.
    assert_bam_sorted(&merged, "template-coordinate", Some("mi"));
}

// -----------------------------------------------------------------------------
// Inputs that reuse an @RG/@PG ID: identical records are combined, and a record
// whose ID is already used for different content gets a fresh ID, which that
// input's read tags follow.
// -----------------------------------------------------------------------------

/// A `chr1` header with no `@HD` sort order (so inputs are verified record by
/// record during the merge) plus the tab-separated @RG/@PG `lines`.
fn header_with_lines(lines: &[&str]) -> Header {
    let mut text = String::from("@SQ\tSN:chr1\tLN:10000\n");
    for line in lines {
        text.push_str(line);
        text.push('\n');
    }
    text.parse().expect("valid SAM header text")
}

/// A mapped 20M record on chr1 at the 1-based `pos`, with the given `RG`/`PG` tags.
fn tagged_record(name: &[u8], pos: i32, rg: Option<&str>, pg: Option<&str>) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name)
        .ref_id(0)
        .pos(pos - 1)
        .mapq(60)
        .cigar_ops(&[20 << 4])
        .sequence(b"ACGTACGTACGTACGTACGT")
        .qualities(&[30; 20]);
    if let Some(rg) = rg {
        b.add_string_tag(SamTag::RG, rg.as_bytes());
    }
    if let Some(pg) = pg {
        b.add_string_tag(SamTag::PG, pg.as_bytes());
    }
    b.build()
}

/// `(read name, RG, PG)` for every record of `path`, in file order.
fn read_name_rg_pg(path: &Path) -> Vec<(String, Option<String>, Option<String>)> {
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::data::field::Value;
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    let string_tag = |rec: &noodles::sam::alignment::RecordBuf, tag: SamTag| match rec
        .data()
        .get(&Tag::from(tag))
    {
        Some(Value::String(value)) => Some(value.to_string()),
        _ => None,
    };
    reader
        .record_bufs(&header)
        .map(|r| {
            let rec = r.unwrap();
            let name = String::from_utf8(rec.name().unwrap().to_vec()).unwrap();
            (name, string_tag(&rec, SamTag::RG), string_tag(&rec, SamTag::PG))
        })
        .collect()
}

/// The @PG line `fgumi merge` (run by [`merge`]) adds, with ID `id`, chained to `previous`.
fn merge_pg_line(id: &str, previous: Option<&str>) -> String {
    merge_pg_line_with_command_line(id, "fgumi merge", previous)
}

/// [`merge_pg_line`] with `command_line` as the recorded `CL`.
fn merge_pg_line_with_command_line(id: &str, command_line: &str, previous: Option<&str>) -> String {
    let line = format!(
        "@PG\tID:{id}\tPN:fgumi\tVN:{}\tCL:{command_line}",
        fgumi_lib::version::VERSION.as_str()
    );
    match previous {
        Some(pp) => format!("{line}\tPP:{pp}"),
        None => line,
    }
}

/// The @RG and @PG lines of the header of `path`, in header order, as SAM text.
fn read_group_and_program_lines(path: &Path) -> Vec<String> {
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    let mut writer = noodles::sam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    String::from_utf8(writer.get_ref().clone())
        .unwrap()
        .lines()
        .filter(|line| line.starts_with("@RG") || line.starts_with("@PG"))
        .map(str::to_string)
        .collect()
}

/// Two inputs reuse `RG:A` and `PG:bwa` for different read groups and programs: the
/// second input's are renamed `A.1` and `bwa.1`, and its reads' tags follow, in every
/// merge order. A tag naming an ID its input's header does not declare is kept.
#[rstest::rstest]
#[case::coordinate(SortOrderArg::Coordinate)]
#[case::queryname(SortOrderArg::Queryname)]
#[case::queryname_natural(SortOrderArg::QuerynameNatural)]
#[case::template_coordinate(SortOrderArg::TemplateCoordinate)]
fn test_merge_rewrites_read_tags_of_conflicting_ids(#[case] order: SortOrderArg) {
    let dir = TempDir::new().unwrap();
    let in1 = dir.path().join("in1.bam");
    let in2 = dir.path().join("in2.bam");
    write_bam(
        &in1,
        &header_with_lines(&["@RG\tID:A\tLB:libX", "@PG\tID:bwa\tVN:1"]),
        &[tagged_record(b"r1", 100, Some("A"), Some("bwa"))],
    );
    write_bam(
        &in2,
        &header_with_lines(&["@RG\tID:A\tLB:libY", "@PG\tID:bwa\tVN:2"]),
        &[
            tagged_record(b"r2", 200, Some("A"), Some("bwa")),
            tagged_record(b"r3", 300, Some("undeclared"), None),
        ],
    );

    let merged = dir.path().join("merged.bam");
    merge(&merged, vec![in1, in2], order).expect("merge should succeed");

    assert_eq!(
        read_group_and_program_lines(&merged),
        [
            "@RG\tID:A\tLB:libX".to_string(),
            "@RG\tID:A.1\tLB:libY".to_string(),
            "@PG\tID:bwa\tVN:1".to_string(),
            "@PG\tID:bwa.1\tVN:2".to_string(),
            merge_pg_line("fgumi", Some("bwa.1")),
        ]
    );
    let mut tags = read_name_rg_pg(&merged);
    tags.sort();
    let owned = |name: &str, rg: Option<&str>, pg: Option<&str>| {
        (name.to_string(), rg.map(str::to_string), pg.map(str::to_string))
    };
    assert_eq!(
        tags,
        [
            owned("r1", Some("A"), Some("bwa")),
            owned("r2", Some("A.1"), Some("bwa.1")),
            owned("r3", Some("undeclared"), None),
        ]
    );
}

/// Shards of one sample share identical @RG/@PG records: each is written once and the
/// reads' tags are unchanged (`samtools merge` would rename them without `-c`/`-p`).
#[test]
fn test_merge_combines_identical_shard_headers() {
    let dir = TempDir::new().unwrap();
    let lines = ["@RG\tID:A\tLB:libX", "@PG\tID:bwa\tCL:bwa ref.fa"];
    let in1 = dir.path().join("in1.bam");
    let in2 = dir.path().join("in2.bam");
    write_bam(
        &in1,
        &header_with_lines(&lines),
        &[tagged_record(b"r1", 100, Some("A"), Some("bwa"))],
    );
    write_bam(
        &in2,
        &header_with_lines(&lines),
        &[tagged_record(b"r2", 200, Some("A"), Some("bwa"))],
    );

    let merged = dir.path().join("merged.bam");
    merge(&merged, vec![in1, in2], SortOrderArg::Coordinate).expect("merge should succeed");

    let mut expected_lines: Vec<String> = lines.iter().map(|line| (*line).to_string()).collect();
    expected_lines.push(merge_pg_line("fgumi", Some("bwa")));
    assert_eq!(read_group_and_program_lines(&merged), expected_lines);
    let tags = read_name_rg_pg(&merged);
    let expected: Vec<_> = ["r1", "r2"]
        .iter()
        .map(|name| (name.to_string(), Some("A".to_string()), Some("bwa".to_string())))
        .collect();
    assert_eq!(tags, expected);
}

/// The template-coordinate key orders templates at the same position by library. Both
/// inputs call their read group `A`, with libraries `libA` and `libZ`; once the second
/// input's reads are retagged `A.1` (`libZ`), its read `b` sorts after `a` (`libA`) at
/// position 300. Were `b` keyed by the first input's `A` (`libA`), the two would tie on
/// library and the name hash, which puts `b` first, would decide. The `refill` case puts
/// another record before each tie, so `a` and `b` are each read after their input's
/// first record rather than as it.
#[rstest::rstest]
#[case::first_record(&[], &[], &["a", "b"])]
#[case::refill(&[("c", 100)], &[("d", 50)], &["d", "c", "a", "b"])]
fn test_merge_template_coordinate_orders_by_renamed_read_group_library(
    #[case] in1_before: &[(&str, i32)],
    #[case] in2_before: &[(&str, i32)],
    #[case] expected: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let records = |before: &[(&str, i32)], tied: &str| -> Vec<RawRecord> {
        before
            .iter()
            .map(|(name, pos)| tagged_record(name.as_bytes(), *pos, Some("A"), None))
            .chain(std::iter::once(tagged_record(tied.as_bytes(), 300, Some("A"), None)))
            .collect()
    };
    let in1 = dir.path().join("in1.bam");
    let in2 = dir.path().join("in2.bam");
    write_bam(&in1, &header_with_lines(&["@RG\tID:A\tLB:libA"]), &records(in1_before, "a"));
    write_bam(&in2, &header_with_lines(&["@RG\tID:A\tLB:libZ"]), &records(in2_before, "b"));

    let merged = dir.path().join("merged.bam");
    merge(&merged, vec![in1, in2], SortOrderArg::TemplateCoordinate).expect("merge should succeed");

    let names: Vec<String> = read_name_rg_pg(&merged).into_iter().map(|(name, ..)| name).collect();
    assert_eq!(names, expected);
}

/// A combined @PG is logged by both commands, and identical records are not.
#[rstest::rstest]
#[case::command_lines_differ("bwa b.fq", true)]
#[case::identical("bwa a.fq", false)]
fn combined_programs_are_logged(
    #[case] second_command_line: &str,
    #[case] logged: bool,
    #[values("merge", "sort")] command: &str,
) {
    let dir = TempDir::new().unwrap();
    let paths = ["bwa a.fq", second_command_line].map(|command_line| {
        let path = dir.path().join(format!("{}.bam", fs::read_dir(dir.path()).unwrap().count()));
        let header = header_with_lines(&[&format!("@PG\tID:bwa\tCL:{command_line}")]);
        write_bam(&path, &header, &[tagged_record(b"r", 100, None, None)]);
        path
    });
    let mut cli = std::process::Command::new(FGUMI);
    cli.env("RUST_LOG", "info").args([command, "--order", "coordinate", "-o"]);
    cli.arg(dir.path().join("out.bam"));
    for path in &paths {
        if command == "sort" {
            cli.arg("-i");
        }
        cli.arg(path);
    }
    let output = cli.output().unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    assert_eq!(stderr.contains("@PG bwa: combining input definitions"), logged, "{stderr}");
}

/// Merging sorted inputs gives the same @RG/@PG records (beside each command's own @PG)
/// and the same read tags as sorting those inputs together.
#[rstest::rstest]
#[case::command_lines_differ(
    ["@PG\tID:bwa\tVN:1\tCL:bwa a.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a", "@RG\tID:A\tLB:x\tPG:zip"],
    ["@PG\tID:bwa\tVN:1\tCL:bwa b.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper b", "@RG\tID:A\tLB:x\tPG:zip"],
    &[
        "@RG\tID:A\tLB:x\tPG:zip",
        "@PG\tID:bwa\tVN:1\tCL:bwa a.fq",
        "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a",
    ],
    ("A", "zip")
)]
#[case::versions_differ(
    ["@PG\tID:bwa\tVN:1\tCL:bwa a.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a", "@RG\tID:A\tLB:x\tPG:zip"],
    ["@PG\tID:bwa\tVN:2\tCL:bwa b.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper b", "@RG\tID:A\tLB:x\tPG:zip"],
    &[
        "@RG\tID:A\tLB:x\tPG:zip",
        "@RG\tID:A.1\tLB:x\tPG:zip.1",
        "@PG\tID:bwa\tVN:1\tCL:bwa a.fq",
        "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a",
        "@PG\tID:bwa.1\tVN:2\tCL:bwa b.fq",
        "@PG\tID:zip.1\tPN:fgumi\tPP:bwa.1\tCL:fgumi zipper b",
    ],
    ("A.1", "zip.1")
)]
#[case::subcommands_differ(
    ["@PG\tID:bwa\tVN:1\tCL:bwa a.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a", "@RG\tID:A\tLB:x"],
    ["@PG\tID:bwa\tVN:1\tCL:bwa b.fq", "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi sort b", "@RG\tID:A\tLB:x"],
    &[
        "@RG\tID:A\tLB:x",
        "@PG\tID:bwa\tVN:1\tCL:bwa a.fq",
        "@PG\tID:zip\tPN:fgumi\tPP:bwa\tCL:fgumi zipper a",
        "@PG\tID:zip.1\tPN:fgumi\tPP:bwa\tCL:fgumi sort b",
    ],
    ("A", "zip.1")
)]
fn merge_and_sort_reconcile_headers_alike(
    #[case] first: [&str; 3],
    #[case] second: [&str; 3],
    #[case] expected_lines: &[&str],
    #[case] second_tags: (&str, &str),
) {
    let dir = TempDir::new().unwrap();
    let in1 = dir.path().join("in1.bam");
    let in2 = dir.path().join("in2.bam");
    for (path, lines, name, pos) in [(&in1, first, "r1", 100), (&in2, second, "r2", 200)] {
        let record = tagged_record(name.as_bytes(), pos, Some("A"), Some("zip"));
        write_bam(path, &header_with_lines(&lines), &[record]);
    }

    let merged = dir.path().join("merged.bam");
    merge(&merged, vec![in1.clone(), in2.clone()], SortOrderArg::Coordinate)
        .expect("merge should succeed");
    let sorted = dir.path().join("sorted.bam");
    let status = std::process::Command::new(FGUMI)
        .args(["sort", "--order", "coordinate", "-i"])
        .arg(&in1)
        .arg("-i")
        .arg(&in2)
        .arg("-o")
        .arg(&sorted)
        .status()
        .unwrap();
    assert!(status.success(), "sort failed: {status}");

    let (rg, pg) = second_tags;
    let tags = [("r1", "A", "zip"), ("r2", rg, pg)]
        .map(|(name, rg, pg)| (name.to_string(), Some(rg.to_string()), Some(pg.to_string())));
    for output in [&merged, &sorted] {
        let lines: Vec<String> = read_group_and_program_lines(output)
            .into_iter()
            .filter(|line| !line.starts_with("@PG\tID:fgumi\t"))
            .collect();
        assert_eq!(lines, expected_lines, "{}", output.display());
        assert_eq!(read_name_rg_pg(output), tags, "{}", output.display());
    }
}

/// `fgumi merge` adds one @PG of its own, with its command line, chained to the newest
/// program in the merged header (the last chain end in header order), as every other
/// fgumi command does, and under a fresh ID when an input already has `ID:fgumi`. A
/// single input is recorded too.
#[rstest::rstest]
#[case::no_input_programs(vec![vec![], vec![]], vec![merge_pg_line("fgumi", None)])]
#[case::single_input(
    vec![vec!["@PG\tID:bwa\tCL:bwa ref.fa"]],
    vec!["@PG\tID:bwa\tCL:bwa ref.fa".to_string(), merge_pg_line("fgumi", Some("bwa"))],
)]
#[case::chains_to_newest_program(
    vec![
        vec!["@PG\tID:bwa\tCL:bwa ref.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools sort"],
        vec!["@PG\tID:bwa\tCL:bwa ref.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools sort"],
    ],
    vec![
        "@PG\tID:bwa\tCL:bwa ref.fa".to_string(),
        "@PG\tID:samtools\tPP:bwa\tCL:samtools sort".to_string(),
        merge_pg_line("fgumi", Some("samtools")),
    ],
)]
#[case::fresh_id_after_fgumi_programs(
    vec![
        vec!["@PG\tID:bwa\tCL:bwa ref.fa", "@PG\tID:fgumi\tPP:bwa\tCL:fgumi zipper"],
        vec!["@PG\tID:bwa\tCL:bwa ref.fa", "@PG\tID:fgumi\tPP:bwa\tCL:fgumi zipper"],
    ],
    vec![
        "@PG\tID:bwa\tCL:bwa ref.fa".to_string(),
        "@PG\tID:fgumi\tPP:bwa\tCL:fgumi zipper".to_string(),
        merge_pg_line("fgumi.1", Some("fgumi")),
    ],
)]
// Sharded fgumi runs: the inputs' fgumi @PGs differ only in `CL`, so they are combined.
#[case::combines_fgumi_programs_that_differ_only_in_command_line(
    vec![vec!["@PG\tID:fgumi\tPN:fgumi\tCL:fgumi zipper a"], vec!["@PG\tID:fgumi\tPN:fgumi\tCL:fgumi zipper b"]],
    vec![
        "@PG\tID:fgumi\tPN:fgumi\tCL:fgumi zipper a".to_string(),
        merge_pg_line("fgumi.1", Some("fgumi")),
    ],
)]
// The inputs' fgumi @PGs differ in `VN`, so the second is renamed `fgumi.1` and the
// merge's own @PG takes the next free ID and chains to it.
#[case::fresh_id_after_conflicting_fgumi_programs(
    vec![vec!["@PG\tID:fgumi\tVN:1"], vec!["@PG\tID:fgumi\tVN:2"]],
    vec![
        "@PG\tID:fgumi\tVN:1".to_string(),
        "@PG\tID:fgumi.1\tVN:2".to_string(),
        merge_pg_line("fgumi.2", Some("fgumi.1")),
    ],
)]
fn test_merge_adds_its_own_program_record(
    #[case] inputs: Vec<Vec<&str>>,
    #[case] expected_programs: Vec<String>,
) {
    let dir = TempDir::new().unwrap();
    let paths: Vec<PathBuf> = inputs
        .iter()
        .enumerate()
        .map(|(i, lines)| {
            let path = dir.path().join(format!("in{i}.bam"));
            let pos = 100 * (i32::try_from(i).unwrap() + 1);
            let name = format!("r{i}");
            write_bam(
                &path,
                &header_with_lines(lines),
                &[tagged_record(name.as_bytes(), pos, None, None)],
            );
            path
        })
        .collect();

    let merged = dir.path().join("merged.bam");
    merge(&merged, paths, SortOrderArg::Coordinate).expect("merge should succeed");

    assert_eq!(read_group_and_program_lines(&merged), expected_programs);
}

/// The merge's @PG records the command line it was run with, not a fixed string, with
/// the tab a SAM header cannot hold turned into a space rather than failing the output.
#[test]
fn test_merge_program_record_records_command_line() {
    let dir = TempDir::new().unwrap();
    let paths: Vec<PathBuf> = (0..2)
        .map(|i| {
            let path = dir.path().join(format!("in{i}.bam"));
            let name = format!("r{i}");
            write_bam(
                &path,
                &header_with_lines(&[]),
                &[tagged_record(name.as_bytes(), 100 * (i + 1), None, None)],
            );
            path
        })
        .collect();

    let merged = dir.path().join("merged.bam");
    merge_with_command_line(
        &merged,
        paths,
        SortOrderArg::Coordinate,
        "fgumi merge --order coordinate\t-o merged.bam in0.bam in1.bam",
    )
    .expect("merge should succeed");

    assert_eq!(
        read_group_and_program_lines(&merged),
        [merge_pg_line_with_command_line(
            "fgumi",
            "fgumi merge --order coordinate -o merged.bam in0.bam in1.bam",
            None,
        )]
    );
}

// -----------------------------------------------------------------------------
// The chain-native merge: record and header identity with the stable merge,
// the full template key, empty inputs, a mid-file order violation, and
// non-seekable (pipe) inputs.
// -----------------------------------------------------------------------------

use crate::helpers::merge_fixtures::{
    header_text_without_pg, merge_cli, read_raw, sort_for, sorted_inputs, write_raw_bam,
};
use fgumi_pipeline_io::sort::testing::reference_sort_full_template;
use fgumi_sort::{QuerynameComparator, SortOrder, create_output_header, input_order_violation};
use std::io::Write as _;
use std::time::Duration;

const ORDERS: [(&str, SortOrder); 4] = [
    ("coordinate", SortOrder::Coordinate),
    ("queryname", SortOrder::Queryname(QuerynameComparator::Lexicographic)),
    ("queryname::natural", SortOrder::Queryname(QuerynameComparator::Natural)),
    ("template-coordinate", SortOrder::TemplateCoordinate),
];

/// Record-byte and header identity with the stable merge (review I10). Ties
/// across inputs resolve in input order. Catches: a lost/duplicated record,
/// ties in the wrong order, a narrowed template key, a header other than the
/// inputs' (beside the merge's own @PG).
#[rstest::rstest]
fn merge_records_and_header_match_the_reference(
    #[values(0usize, 1, 2, 3)] which: usize,
    #[values(1usize, 4)] threads: usize,
) {
    let (flag, order) = ORDERS[which];
    let dir = TempDir::new().unwrap();
    let (inputs, header, concat) = sorted_inputs(dir.path(), order, 3_000, 3, 11);
    let out = dir.path().join("merged.bam");
    let log = merge_cli(&inputs, &out, flag, threads);
    assert!(log.contains("Merging from 3 sources"), "{log}");
    let (got_header, got) = read_raw(&out);
    assert_eq!(got, sort_for(order, &header, &concat));
    assert_eq!(
        header_text_without_pg(&got_header),
        header_text_without_pg(&create_output_header(order, &header)),
        "the same header, beside the merge's own @PG"
    );
    assert_eq!(got_header.programs().as_ref().len(), 1, "one @PG: this merge's");
}

/// `mapped_pair` with `CB` on both mates when given.
fn mapped_pair_cb(name: &str, umi: &str, start: i32, cb: Option<&str>) -> Vec<RawRecord> {
    let mate = |first: bool| {
        let mut r = SamBuilder::new();
        let (flag, pos, mate_pos, tlen) = if first {
            (flags::PAIRED | flags::FIRST_SEGMENT, start, start + 100, 108)
        } else {
            (flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE, start + 100, start, -108)
        };
        r.read_name(name.as_bytes())
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(flag)
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .cigar_ops(&[8 << 4])
            .mate_ref_id(0)
            .mate_pos(mate_pos)
            .template_length(tlen)
            .add_string_tag(SamTag::RX, umi.as_bytes())
            .add_string_tag(SamTag::MC, b"8M");
        if let Some(cb) = cb {
            r.add_string_tag(SamTag::CB, cb.as_bytes());
        }
        r.build()
    };
    vec![mate(true), mate(false)]
}

/// Review Focus 3: input 0's first record has no CB; later inputs' records do.
/// A key narrowed from input 0's first record would drop the CB lane.
#[test]
fn template_merge_keeps_cb_when_the_first_record_has_none() {
    let dir = TempDir::new().unwrap();
    let header = create_output_header(
        SortOrder::TemplateCoordinate,
        &create_minimal_header("chr1", 100_000),
    );
    // Same positions and UMIs in every input: only CB separates the templates.
    let pair = |name: &str, cb: Option<&str>| mapped_pair_cb(name, "ACGTACGT", 1_000, cb);
    let inputs: Vec<(PathBuf, Vec<RawRecord>)> = [
        ("in0", vec![pair("a0", None), pair("a1", Some("TTTT"))]),
        ("in1", vec![pair("b0", Some("AAAA")), pair("b1", Some("GGGG"))]),
        ("in2", vec![pair("c0", Some("CCCC"))]),
    ]
    .into_iter()
    .map(|(n, pairs)| {
        let recs: Vec<RawRecord> = pairs.concat();
        let sorted = reference_sort_full_template(&header, &recs, Some(SamTag::CB));
        let p = dir.path().join(format!("{n}.bam"));
        write_raw_bam(&p, &header, &sorted);
        (p, sorted.into_iter().map(RawRecord::from).collect())
    })
    .collect();
    let concat: Vec<RawRecord> = inputs.iter().flat_map(|(_, r)| r.clone()).collect();
    let out = dir.path().join("merged.bam");
    merge_cli(
        &inputs.iter().map(|(p, _)| p.clone()).collect::<Vec<_>>(),
        &out,
        "template-coordinate",
        2,
    );
    assert_eq!(read_raw(&out).1, reference_sort_full_template(&header, &concat, Some(SamTag::CB)));
}

#[test]
fn empty_inputs_merge_to_empty() {
    let dir = TempDir::new().unwrap();
    let header = create_output_header(SortOrder::Coordinate, &create_minimal_header("chr1", 1_000));
    let inputs: Vec<PathBuf> = (0..3)
        .map(|i| {
            let p = dir.path().join(format!("e{i}.bam"));
            write_bam(&p, &header, &[]);
            p
        })
        .collect();
    let out = dir.path().join("merged.bam");
    merge_cli(&inputs, &out, "coordinate", 2);
    let (h, records) = read_raw(&out);
    assert!(records.is_empty());
    assert_eq!(header_text_without_pg(&h), header_text_without_pg(&header));
}

/// Review Focus 4: a violation deep in input 1 (record 151) names the input
/// and the record index; no output appears. Catches: the check missing (a
/// silently unsorted merge), the wrong index, or a partial output left behind.
#[test]
fn unsorted_input_mid_file_is_rejected_with_the_record_index() {
    let dir = TempDir::new().unwrap();
    let mk = |name: &str, positions: Vec<i32>| {
        let p = dir.path().join(name);
        let records: Vec<RawRecord> = positions
            .iter()
            .enumerate()
            .map(|(i, &pos)| mapped_record(format!("{name}-{i}").as_bytes(), pos))
            .collect();
        write_bam(&p, &bare_header(), &records);
        p
    };
    let good = mk("good.bam", (1..=300).collect());
    let mut bad_positions: Vec<i32> = (1..=300).collect();
    // File order …149, 151, 150, …: the 151st record (1-based) sorts before
    // its predecessor.
    bad_positions.swap(149, 150);
    let bad = mk("bad.bam", bad_positions);
    let out = dir.path().join("merged.bam");
    let err = merge(&out, vec![good, bad.clone()], SortOrderArg::Coordinate).unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(&input_order_violation(&bad.display().to_string(), "coordinate", 151)),
        "{msg}"
    );
    assert!(!out.exists(), "no partial output");
    assert_no_leftover_temp(dir.path());
}

/// Feed `src` into a new FIFO at `fifo` from a thread, `chunk` bytes at a time
/// with `pause` between writes. Returns the writer's handle.
#[cfg(unix)]
fn fifo_feed(
    fifo: &Path,
    src: PathBuf,
    chunk: usize,
    pause: Duration,
) -> std::thread::JoinHandle<()> {
    assert!(std::process::Command::new("mkfifo").arg(fifo).status().unwrap().success());
    let fifo = fifo.to_path_buf();
    std::thread::spawn(move || {
        let bytes = std::fs::read(src).unwrap();
        // Blocks until the merge opens the FIFO for reading.
        let mut w = std::fs::OpenOptions::new().write(true).open(fifo).unwrap();
        for c in bytes.chunks(chunk) {
            w.write_all(c).unwrap();
            std::thread::sleep(pause);
        }
    })
}

/// Catches: ESPIPE on a pipe, a lost header (prefix not replayed), reordering.
#[cfg(unix)]
#[rstest::rstest]
fn merge_from_fifos_is_byte_identical_to_files(#[values(0usize, 1, 2, 3)] which: usize) {
    let (flag, order) = ORDERS[which];
    let dir = TempDir::new().unwrap();
    let (inputs, header, concat) = sorted_inputs(dir.path(), order, 3_000, 3, 5);
    let from_files = dir.path().join("files.bam");
    merge_cli(&inputs, &from_files, flag, 2);
    assert_eq!(
        read_raw(&from_files).1,
        sort_for(order, &header, &concat),
        "the file merge is the oracle"
    );
    let fifos: Vec<PathBuf> = (0..3).map(|i| dir.path().join(format!("fifo{i}"))).collect();
    let writers: Vec<_> = fifos
        .iter()
        .zip(&inputs)
        .map(|(f, i)| fifo_feed(f, i.clone(), 1 << 16, Duration::ZERO))
        .collect();
    let from_fifos = dir.path().join("fifos.bam");
    let log = merge_cli(&fifos, &from_fifos, flag, 2);
    for w in writers {
        w.join().unwrap();
    }
    assert_eq!(
        read_raw(&from_fifos).1,
        read_raw(&from_files).1,
        "the same records from pipes as from files:\n{log}"
    );
    assert_eq!(
        header_text_without_pg(&read_raw(&from_fifos).0),
        header_text_without_pg(&read_raw(&from_files).0)
    );
}

/// Process substitution, mixing pipe and file inputs.
#[cfg(unix)]
#[test]
fn merge_from_process_substitution_is_byte_identical_to_files() {
    let dir = TempDir::new().unwrap();
    let (inputs, _, _) = sorted_inputs(dir.path(), SortOrder::Coordinate, 3_000, 3, 9);
    let from_files = dir.path().join("files.bam");
    merge_cli(&inputs, &from_files, "coordinate", 2);
    let out = dir.path().join("subst.bam");
    let script = "exec \"$0\" merge --order coordinate --threads 2 -o \"$1\" <(cat \"$2\") <(cat \"$3\") \"$4\"";
    let st = std::process::Command::new("bash")
        .args(["-c", script, FGUMI])
        .arg(&out)
        .args(&inputs)
        .status()
        .unwrap();
    assert!(st.success());
    assert_eq!(read_raw(&out).1, read_raw(&from_files).1);
}

/// Review r2 S3: a slow producer, sized so the run takes ~2 s (about 40
/// writes, 50 ms apart, on the largest input) under a 20 s watchdog, so a
/// regression that doubles the time still passes but a stall does not.
#[cfg(unix)]
#[test]
fn pipe_input_with_a_slow_producer_completes() {
    let dir = TempDir::new().unwrap();
    let (inputs, _, _) = sorted_inputs(dir.path(), SortOrder::Coordinate, 3_000, 3, 13);
    let size = usize::try_from(std::fs::metadata(&inputs[0]).unwrap().len()).unwrap();
    let chunk = size.div_ceil(40).max(1);
    let from_files = dir.path().join("files.bam");
    merge_cli(&inputs, &from_files, "coordinate", 2);
    let fifo = dir.path().join("slow");
    let writer = fifo_feed(&fifo, inputs[0].clone(), chunk, Duration::from_millis(50));
    let out = dir.path().join("slow.bam");
    let (tx, rx) = std::sync::mpsc::channel();
    let args = (vec![fifo.clone(), inputs[1].clone(), inputs[2].clone()], out.clone());
    std::thread::spawn(move || {
        merge_cli(&args.0, &args.1, "coordinate", 2);
        tx.send(()).unwrap();
    });
    match rx.recv_timeout(Duration::from_secs(20)) {
        Ok(()) => {}
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("merge stalled on a slow pipe"),
        Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
            panic!("the merge thread panicked; see its output above")
        }
    }
    writer.join().unwrap();
    assert_eq!(read_raw(&out).1, read_raw(&from_files).1);
}

/// How a [`coupled_feed`] producer writes.
#[cfg(unix)]
#[derive(Clone, Copy, Debug)]
struct Coupling {
    /// Bytes written to each FIFO per turn.
    chunk: usize,
    /// Open the FIFOs in the opposite of input order.
    reversed: bool,
    /// Once input 0 has been written up to `.0` bytes, write its next `.1`
    /// bytes in one go before the next turn: one input running ahead.
    burst: Option<(usize, usize)>,
}

/// A coupled producer, as `tee` or a demultiplexer is: one writer for every
/// FIFO in `fifos`. It opens them one at a time (each open blocks until the
/// merge opens that FIFO for reading), in input order or, if
/// `coupling.reversed`, in the opposite order, then writes `coupling.chunk`
/// bytes of each source to its FIFO in turn, round robin (with
/// `coupling.burst`, if any), so it blocks on whichever pipe the merge is not
/// draining and feeds none of the others meanwhile. Returns the writer's
/// handle; a write the merge never reads (it was killed) is an error, not a
/// panic.
#[cfg(unix)]
fn coupled_feed(
    fifos: &[PathBuf],
    srcs: &[PathBuf],
    coupling: Coupling,
) -> std::thread::JoinHandle<std::io::Result<()>> {
    for fifo in fifos {
        assert!(std::process::Command::new("mkfifo").arg(fifo).status().unwrap().success());
    }
    let fifos = fifos.to_vec();
    let data: Vec<Vec<u8>> = srcs.iter().map(|s| std::fs::read(s).unwrap()).collect();
    std::thread::spawn(move || {
        let mut order: Vec<usize> = (0..fifos.len()).collect();
        if coupling.reversed {
            order.reverse();
        }
        let mut opened: Vec<Option<std::fs::File>> = (0..fifos.len()).map(|_| None).collect();
        for i in order {
            opened[i] = Some(std::fs::OpenOptions::new().write(true).open(&fifos[i])?);
        }
        let mut ws: Vec<std::fs::File> = opened.into_iter().map(Option::unwrap).collect();
        let mut offs = vec![0usize; data.len()];
        let mut burst = coupling.burst;
        loop {
            if let Some((at, len)) = burst
                && offs[0] >= at
            {
                let end = (offs[0] + len).min(data[0].len());
                ws[0].write_all(&data[0][offs[0]..end])?;
                offs[0] = end;
                burst = None;
            }
            let mut wrote = false;
            for ((w, d), off) in ws.iter_mut().zip(&data).zip(offs.iter_mut()) {
                if *off < d.len() {
                    let end = (*off + coupling.chunk).min(d.len());
                    w.write_all(&d[*off..end])?;
                    *off = end;
                    wrote = true;
                }
            }
            if !wrote {
                return Ok(());
            }
        }
    })
}

/// `fgumi merge` as a subprocess, killed if it has not exited within
/// `timeout`; returns its exit status, or `None` if it was killed. Its stderr
/// is in `output` with the extension `log`.
#[cfg(unix)]
fn merge_cli_within(
    inputs: &[PathBuf],
    output: &Path,
    threads: usize,
    timeout: Duration,
) -> Option<std::process::ExitStatus> {
    let log = output.with_extension("log");
    let mut child = std::process::Command::new(FGUMI)
        .env("RUST_LOG", "info")
        .args(["merge", "--order", "coordinate", "--threads", &threads.to_string(), "-o"])
        .arg(output)
        .args(inputs)
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(fs::File::create(&log).unwrap())
        .spawn()
        .expect("spawn fgumi merge");
    let deadline = std::time::Instant::now() + timeout;
    while std::time::Instant::now() < deadline {
        if let Some(status) = child.try_wait().unwrap() {
            return Some(status);
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    child.kill().unwrap();
    child.wait().unwrap();
    None
}

/// Merge `inputs` from FIFOs fed by one [`coupled_feed`] producer at
/// `--threads threads` under a 90 s watchdog (under nextest's 120 s kill, so a
/// hang fails here, with the merge's log, and the merge is killed), and
/// assert the output is the file merge's, records and header.
#[cfg(unix)]
fn assert_coupled_merge_completes(
    dir: &Path,
    inputs: &[PathBuf],
    threads: usize,
    coupling: Coupling,
) {
    let from_files = dir.join("files.bam");
    merge_cli(inputs, &from_files, "coordinate", threads);
    let fifos: Vec<PathBuf> = (0..inputs.len()).map(|i| dir.join(format!("fifo{i}"))).collect();
    let writer = coupled_feed(&fifos, inputs, coupling);
    let out = dir.join("coupled.bam");
    let status = merge_cli_within(&fifos, &out, threads, Duration::from_secs(90));
    let log = fs::read_to_string(out.with_extension("log")).unwrap_or_default();
    let case = format!("--threads {threads}, {} inputs, {coupling:?}", inputs.len());
    let status = status.unwrap_or_else(|| panic!("{case}: the merge deadlocked:\n{log}"));
    assert!(status.success(), "{case}: the merge failed:\n{log}");
    writer.join().unwrap().unwrap();
    let (got_header, got) = read_raw(&out);
    let (want_header, want) = read_raw(&from_files);
    assert!(!want.is_empty());
    assert_eq!(got, want, "{case}");
    assert_eq!(header_text_without_pg(&got_header), header_text_without_pg(&want_header), "{case}");
}

/// A coupled (tee-like, lockstep) producer feeding every input of a merge
/// through FIFOs must not deadlock it, whichever order it opens its FIFOs in
/// and at a pool with fewer workers than inputs (`--threads` 1 over 3 inputs
/// and 2 over 6: 2 and 4 workers) as well as more (8 over 3): the merge must
/// open every pipe at once and drain each whatever it is reading next, or the
/// producer blocks on the pipe (or FIFO open) it is left on and starves the
/// one the merge waits on. The inputs are past a pipe's buffer and a read
/// fill, written 4 KiB at a time. Catches: inputs opened or read one after
/// another (any case), pipe reads that depend on a free pool worker (the
/// fewer-workers cases), and a header lost or garbled through the pump.
#[cfg(unix)]
#[rstest::rstest]
#[case::one_thread_three_inputs(1, 3)]
#[case::two_threads_six_inputs(2, 6)]
#[case::eight_threads_three_inputs(8, 3)]
fn a_coupled_producer_feeding_every_input_does_not_deadlock_the_merge(
    #[case] threads: usize,
    #[case] k: usize,
    #[values(false, true)] reversed: bool,
) {
    let dir = TempDir::new().unwrap();
    let (inputs, _, _) = sorted_inputs(dir.path(), SortOrder::Coordinate, 150_000, k, 17);
    for i in &inputs {
        let len = std::fs::metadata(i).unwrap().len();
        assert!(len > 512 << 10, "{} is {len} bytes: too small to fill the pipes", i.display());
    }
    let coupling = Coupling { chunk: 4096, reversed, burst: None };
    assert_coupled_merge_completes(dir.path(), &inputs, threads, coupling);
}

/// `k` coordinate-sorted BAMs of `per_input` 150 bp reads each, with
/// pseudo-random bases and qualities (so they compress little, as reads do),
/// record `i` of the interleaved whole at position `i + 1` going to input
/// `i % k`. Large inputs fast: nothing is sorted.
#[cfg(unix)]
fn read_like_inputs(dir: &Path, per_input: usize, k: usize) -> Vec<PathBuf> {
    let header = create_coordinate_sorted_header("chr1", 10_000_000);
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = move || {
        state =
            state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        state >> 33
    };
    let mut records: Vec<Vec<RawRecord>> = (0..k).map(|_| Vec::with_capacity(per_input)).collect();
    for i in 0..per_input * k {
        let seq: Vec<u8> = (0..150).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
        let quals: Vec<u8> = (0..150).map(|_| 2 + (next() % 39) as u8).collect();
        let mut b = SamBuilder::new();
        b.read_name(format!("r{i}").as_bytes())
            .ref_id(0)
            .pos(i32::try_from(i).unwrap())
            .mapq(60)
            .cigar_ops(&[150 << 4])
            .sequence(&seq)
            .qualities(&quals);
        records[i % k].push(b.build());
    }
    records
        .iter()
        .enumerate()
        .map(|(j, recs)| {
            let p = dir.join(format!("reads{j}.bam"));
            write_raw_bam(&p, &header, recs);
            p
        })
        .collect()
}

/// A coupled producer that runs one input ahead (5 MB of input 0 in one go,
/// 1 MB in, then lockstep again) at one thread (two pool workers, three
/// inputs), over read-like inputs. The merge must keep reading the input that
/// is ahead while the others have nothing: a read issued for a stream with
/// nothing buffered holds a pool worker until the producer writes to that
/// stream, which it does only once the input that is ahead is drained, and
/// with both workers so held nothing drains it. Catches, some of the time (it
/// is a race the producer must win): a stream read issued before the stream is
/// ready, which every lockstep case above misses. Without that check this hung
/// in 1 of 3 runs; `planner_issues_a_stream_read_only_once_the_stream_is_ready`
/// pins the check itself.
#[cfg(unix)]
#[test]
fn a_coupled_producer_running_one_input_ahead_does_not_deadlock_the_merge() {
    let dir = TempDir::new().unwrap();
    let inputs = read_like_inputs(dir.path(), 40_000, 3);
    let len = std::fs::metadata(&inputs[0]).unwrap().len();
    assert!(len > 6_500_000, "input 0 is {len} bytes: too small for the burst");
    let coupling = Coupling { chunk: 4096, reversed: false, burst: Some((1_000_000, 5_000_000)) };
    assert_coupled_merge_completes(dir.path(), &inputs, 1, coupling);
}

/// A pipe input that closes before writing anything fails the merge with the
/// stream's own diagnosis, which names the input and points at the upstream
/// stage, not a header-parse error, and leaves no output — at once, though an
/// earlier input's producer has opened its pipe and written nothing yet.
/// Catches: the diagnosis lost now that the input is classified on its pump
/// thread, a failed pump that hangs the merge instead of failing it, and a
/// failure that waits for another input's header first.
#[cfg(unix)]
#[test]
fn an_empty_pipe_input_fails_with_the_upstream_diagnosis() {
    let dir = TempDir::new().unwrap();
    let (inputs, _, _) = sorted_inputs(dir.path(), SortOrder::Coordinate, 300, 1, 29);
    let (stalled, empty) = (dir.path().join("stalled"), dir.path().join("empty"));
    for fifo in [&stalled, &empty] {
        assert!(std::process::Command::new("mkfifo").arg(fifo).status().unwrap().success());
    }
    let (release, held) = std::sync::mpsc::channel::<()>();
    let writers = [
        // Opens its FIFO and writes nothing until the merge is over.
        std::thread::spawn({
            let fifo = stalled.clone();
            move || {
                let w = std::fs::OpenOptions::new().write(true).open(fifo).unwrap();
                let _ = held.recv();
                drop(w);
            }
        }),
        // Opens its FIFO (once the merge opens it to read) and closes it.
        std::thread::spawn({
            let fifo = empty.clone();
            move || drop(std::fs::OpenOptions::new().write(true).open(fifo).unwrap())
        }),
    ];
    let out = dir.path().join("merged.bam");
    let inputs = [stalled.clone(), inputs[0].clone(), empty.clone()];
    let status = merge_cli_within(&inputs, &out, 2, Duration::from_secs(90));
    drop(release);
    // The merge can fail before its pump opens a FIFO (`empty` fails it while
    // `stalled` is still unopened), leaving that writer blocked in `open`. A
    // non-blocking open for reading never waits, and releases such a writer;
    // the read ends stay open until the writers are joined, so a writer that
    // wakes late still finds a reader.
    let _readers: Vec<_> = [&stalled, &empty]
        .into_iter()
        .filter_map(|fifo| {
            use rustix::fs::{Mode, OFlags};
            rustix::fs::open(fifo, OFlags::RDONLY | OFlags::NONBLOCK, Mode::empty()).ok()
        })
        .collect();
    for w in writers {
        w.join().unwrap();
    }
    let log = fs::read_to_string(out.with_extension("log")).unwrap();
    let status = status.unwrap_or_else(|| panic!("the merge hung on an empty pipe:\n{log}"));
    assert_eq!(status.code(), Some(1), "an error, not a panic or success:\n{log}");
    assert!(
        log.contains(&format!("No records read from {}", empty.display())),
        "the upstream diagnosis, naming the input:\n{log}"
    );
    assert!(!log.contains("Failed to read header"), "not a header-parse error:\n{log}");
    assert!(!out.exists(), "no partial output");
}

/// Pipes with independent producers and regular files, mixed, at one thread
/// and at many: the same bytes as the file merge, records and header. Catches:
/// a pipe input read out of order or short once it is drained ahead of the
/// merge, at a pool smaller or larger than the input count.
#[cfg(unix)]
#[rstest::rstest]
fn independent_pipes_and_files_merge_like_files(#[values(1usize, 8)] threads: usize) {
    let dir = TempDir::new().unwrap();
    let (inputs, _, _) = sorted_inputs(dir.path(), SortOrder::Coordinate, 60_000, 4, 23);
    let from_files = dir.path().join("files.bam");
    merge_cli(&inputs, &from_files, "coordinate", threads);
    let fifos: Vec<PathBuf> = (0..2).map(|i| dir.path().join(format!("fifo{i}"))).collect();
    // Inputs 0 and 2 arrive through FIFOs, 1 KB a write; 1 and 3 are files.
    let writers: Vec<_> = fifos
        .iter()
        .zip([&inputs[0], &inputs[2]])
        .map(|(f, i)| fifo_feed(f, i.clone(), 1000, Duration::ZERO))
        .collect();
    let mixed = [fifos[0].clone(), inputs[1].clone(), fifos[1].clone(), inputs[3].clone()];
    let out = dir.path().join("mixed.bam");
    let log = merge_cli(&mixed, &out, "coordinate", threads);
    for w in writers {
        w.join().unwrap();
    }
    let (got_header, got) = read_raw(&out);
    let (want_header, want) = read_raw(&from_files);
    assert!(!want.is_empty());
    assert_eq!(got, want, "--threads {threads}:\n{log}");
    assert_eq!(header_text_without_pg(&got_header), header_text_without_pg(&want_header));
}

/// A malformed input record fails the merge with an error naming the input and
/// the record, in every order, never a panic (exit 101): a record shorter than
/// the 32-byte BAM core, and one whose core declares a read name longer than
/// the record. `fgumi sort` rejects the same inputs at ingest.
#[rstest::rstest]
fn a_malformed_input_record_is_an_error_naming_the_input_and_record(
    #[values("coordinate", "queryname", "template-coordinate")] order: &str,
    #[values("short", "name_overrun")] shape: &str,
) {
    let dir = TempDir::new().unwrap();
    let bad = dir.path().join("bad.bam");
    let good: RawRecord = mapped_record(b"r0", 100);
    let malformed: Vec<u8> = if shape == "short" {
        good.as_ref()[..10].to_vec()
    } else {
        let mut r = good.as_ref().to_vec();
        r[8] = 200; // l_read_name far past the record's end
        r
    };
    crate::helpers::merge_fixtures::write_raw_bam(
        &bad,
        &bare_header(),
        &[good.as_ref().to_vec(), malformed],
    );
    let out = dir.path().join("merged.bam");
    let result = std::process::Command::new(FGUMI)
        .args(["merge", "--order", order, "-o"])
        .arg(&out)
        .arg(&bad)
        .output()
        .expect("spawn fgumi merge");
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.code(), Some(1), "{order} {shape}: an error, not a panic:\n{stderr}");
    assert!(
        stderr.contains(&format!("Input '{}': record 2", bad.display()))
            && stderr.contains("block_size"),
        "{order} {shape}: {stderr}"
    );
    assert!(!out.exists(), "no partial output");
}

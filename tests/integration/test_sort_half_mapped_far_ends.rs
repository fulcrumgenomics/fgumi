//! What `sort` and `merge` say on a pair across contigs about its far end: `sort` sets
//! [`TemplateCoordinateTag::NO_HALF_MAPPED_FAR`] in the "cross-first" `tc` of a pair with no stamped
//! half-mapped template at its far end, and `merge`, whose inputs were sorted apart, clears it.

use std::path::{Path, PathBuf};
use std::process::Command;

use fgumi_raw_bam::{
    RawRecord, RawRecordView, SamBuilder, SamTag, TemplateCoordinateTag, aux_data_slice, flags,
    mark_half_mapped_far_end,
};
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::{create_minimal_header, transcode_bam_to_sam, write_bam};
use crate::helpers::cli::run_and_capture_logs;
use crate::helpers::merge_fixtures::{merge_cli, read_raw};

/// Every read is 10M, so a reverse read's 5' end is 9 past its start.
const READ_LEN: i32 = 10;

/// An end: reference ID, 1-based unclipped 5' position and strand, as in `tc`.
type End = (i32, i32, bool);

/// The ends of the pair across contigs under test.
const LOWER: End = (0, 500, false);
const FAR: End = (1, 800, true);

/// The value of the bit under test.
const BIT: i32 = TemplateCoordinateTag::NO_HALF_MAPPED_FAR;

/// A read at `end` (unmapped when `None`) with its mate at `mate`.
fn read(
    name: &str,
    flag: u16,
    end: Option<End>,
    mate: Option<End>,
    tc: Option<[i32; 6]>,
) -> RawRecord {
    let start = |(_, pos, reverse): End| if reverse { pos - READ_LEN } else { pos - 1 };
    // An unmapped read of a half-mapped pair takes its mate's place.
    let (own, other) = (end.or(mate).expect("a mapped end"), mate.or(end).expect("a mapped end"));
    let mut flag = flag | flags::PAIRED;
    for (end, unmapped, reverse) in
        [(end, flags::UNMAPPED, flags::REVERSE), (mate, flags::MATE_UNMAPPED, flags::MATE_REVERSE)]
    {
        flag |= end.map_or(unmapped, |e| if e.2 { reverse } else { 0 });
    }
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .flags(flag)
        .ref_id(own.0)
        .pos(start(own))
        .mate_ref_id(other.0)
        .mate_pos(start(other))
        .mapq(60)
        .sequence(b"ACGTACGTAC")
        .qualities(&[30; 10]);
    if end.is_some() {
        b.cigar_ops(&[10 << 4]);
    }
    if mate.is_some() {
        b.add_string_tag(SamTag::MC, b"10M");
    }
    if let Some(tc) = tc {
        b.add_array_i32(SamTag::TC, &tc);
    }
    b.build()
}

/// The pair across contigs and a supplementary record of its R1, stamped as `zipper` stamps them;
/// `bit_before` is what the input already says about the far end.
fn cross_contig_pair(bit_before: bool) -> Vec<RawRecord> {
    let mut tc = TemplateCoordinateTag::cross_first(LOWER, FAR).to_values();
    if bit_before {
        tc[5] |= BIT;
    }
    vec![
        read("cross", flags::FIRST_SEGMENT, Some(LOWER), Some(FAR), Some(tc)),
        read("cross", flags::LAST_SEGMENT, Some(FAR), Some(LOWER), Some(tc)),
        read(
            "cross",
            flags::FIRST_SEGMENT | flags::SUPPLEMENTARY,
            Some((1, 5_000, false)),
            Some(FAR),
            Some(tc),
        ),
    ]
}

/// A half-mapped template with its R2 mapped at `end`, stamped as `zipper` stamps it or not.
fn half_mapped(end: End, stamped: bool) -> Vec<RawRecord> {
    let tc = stamped.then(|| TemplateCoordinateTag::one_primary_first(end).to_values());
    vec![
        read("half", flags::FIRST_SEGMENT, None, Some(end), tc),
        read("half", flags::LAST_SEGMENT, Some(end), None, tc),
    ]
}

/// `count` pairs on one contig, enough to make a sort take the path a test asks for.
fn filler(count: usize) -> Vec<RawRecord> {
    (0..count)
        .flat_map(|i| {
            let at = i32::try_from(1_000 + (i * 7_919) % 900_000).expect("small");
            let (a, b): (End, End) = ((0, at, false), (0, at + 200, true));
            let name = format!("f{i}");
            [
                read(&name, flags::FIRST_SEGMENT, Some(a), Some(b), None),
                read(&name, flags::LAST_SEGMENT, Some(b), Some(a), None),
            ]
        })
        .collect()
}

fn header() -> noodles::sam::Header {
    let mut header = create_minimal_header("chr1", 10_000_000);
    let other = create_minimal_header("chr2", 10_000_000);
    header.reference_sequences_mut().extend(other.reference_sequences().clone());
    header
}

/// The `tc` strand value's bit on each record of the pair across contigs, in file order.
fn far_end_bits(path: &Path) -> Vec<bool> {
    let (_, records) = read_raw(path);
    records
        .iter()
        .filter(|r| RawRecordView::new(r).read_name() == b"cross")
        .map(|r| {
            let tc = TemplateCoordinateTag::from_aux_data(aux_data_slice(r)).expect("a tc tag");
            assert!(tc.is_cross_first(), "sort and merge keep the form: {tc:?}");
            assert_eq!(tc.pair_coordinates(), (LOWER, FAR));
            tc.has_no_half_mapped_far()
        })
        .collect()
}

/// Asserts that `output` holds the records of the BAM files `inputs` and no others, whatever their
/// order and the bit under test.
fn assert_same_records(output: &Path, inputs: &[&Path]) {
    let records = |paths: &[&Path]| {
        let mut records: Vec<_> = paths.iter().flat_map(|path| read_raw(path).1).collect();
        for record in &mut records {
            mark_half_mapped_far_end(record, |_| false);
        }
        records.sort_unstable();
        records
    };
    let (got, expected) = (records(&[output]), records(inputs));
    assert_eq!(got.len(), expected.len(), "the number of records");
    assert!(got == expected, "the records differ");
}

fn sort(input: &Path, output: &Path, extra: &[&str]) -> String {
    run_and_capture_logs(
        "sort",
        input,
        output,
        &[&["--order", "template-coordinate"], extra].concat(),
    )
}

/// The bit is set on every record of the pair exactly when no stamped half-mapped template is at
/// its far end, whatever the input said, from BAM and from SAM.
#[rstest]
#[case::no_half_mapped_template(None, true)]
#[case::at_the_far_end(Some((FAR, true)), false)]
#[case::on_the_other_strand(Some(((1, 800, false), true)), true)]
#[case::one_base_away(Some(((1, 801, true), true)), true)]
#[case::at_the_far_position_on_the_lower_contig(Some(((0, 800, true), true)), true)]
#[case::at_the_lower_end_only(Some((LOWER, true)), true)]
#[case::unstamped_at_the_far_end(Some((FAR, false)), true)]
fn sort_says_which_far_ends_have_no_half_mapped_template(
    #[case] half: Option<(End, bool)>,
    #[case] expected: bool,
    #[values(false, true)] bit_before: bool,
    #[values(false, true)] from_sam: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().expect("tempdir");
    let mut records = cross_contig_pair(bit_before);
    records.extend(half.into_iter().flat_map(|(end, stamped)| half_mapped(end, stamped)));
    records.extend(filler(3));
    let bam = dir.path().join("in.bam");
    write_bam(&bam, &header(), &records);
    let mut input = bam.clone();
    if from_sam {
        input = dir.path().join("in.sam");
        transcode_bam_to_sam(&bam, &input);
    }
    let output = dir.path().join("out.bam");
    sort(&input, &output, &["--threads", threads]);
    assert_same_records(&output, &[&bam]);
    assert_eq!(far_end_bits(&output), [expected; 3]);
    assert_bam_sorted(&output, "template-coordinate", None);

    let again = dir.path().join("again.bam");
    sort(&output, &again, &["--threads", threads]);
    assert_eq!(read_raw(&again).1, read_raw(&output).1, "sorting the output changes nothing");
}

/// The bit is the same whichever way the sort writes its output, with the half-mapped template read
/// long after the pair. `log` pins the path each case is there for.
#[rstest]
#[case::in_memory(4, 40_000, "1G", false, "Spill runs: ", false)]
#[case::serial_merge(1, 40_000, "4M", true, "Sort merge mode: serial", true)]
#[case::range_merge(4, 60_000, "2M", false, "Sort merge mode: range", true)]
fn every_output_path_marks_far_ends(
    #[case] threads: usize,
    #[case] pairs: usize,
    #[case] memory: &str,
    #[case] force_serial: bool,
    #[case] log: &str,
    #[case] logged: bool,
    #[values(false, true)] half_at_far_end: bool,
) {
    let dir = TempDir::new().expect("tempdir");
    let mut records = cross_contig_pair(half_at_far_end);
    records.extend(filler(pairs));
    if half_at_far_end {
        records.extend(half_mapped(FAR, true));
    }
    let (input, output) = (dir.path().join("in.bam"), dir.path().join("out.bam"));
    write_bam(&input, &header(), &records);
    let mut command = Command::new(env!("CARGO_BIN_EXE_fgumi"));
    command
        .env("RUST_LOG", "info")
        .args(["sort", "--order", "template-coordinate", "--sort-stats", "--max-memory", memory])
        .args(["--memory-per-thread", "false", "--threads", &threads.to_string(), "-i"])
        .arg(&input)
        .arg("-o")
        .arg(&output);
    if force_serial {
        command.env("FGUMI_SORT_SERIAL_MERGE", "1");
    }
    let result = command.output().expect("run fgumi sort");
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stderr}");
    assert_eq!(stderr.contains(log), logged, "{stderr}");
    assert_same_records(&output, &[&input]);
    assert_eq!(far_end_bits(&output), [!half_at_far_end; 3]);
}

/// `merge` clears the bit even when no input has a template at the far end, since it does not look;
/// sorting the merged file decides it again.
#[rstest]
#[case::half_mapped_template_in_the_other_input(true)]
#[case::none(false)]
fn merge_clears_the_bit(#[case] half_in_other_input: bool, #[values(1, 4)] threads: usize) {
    let dir = TempDir::new().expect("tempdir");
    let other = if half_in_other_input { half_mapped(FAR, true) } else { filler(3) };
    let sorted: Vec<_> = [cross_contig_pair(false), other]
        .iter()
        .enumerate()
        .map(|(i, records)| {
            let input = dir.path().join(format!("in{i}.bam"));
            let output = dir.path().join(format!("sorted{i}.bam"));
            write_bam(&input, &header(), records);
            sort(&input, &output, &[]);
            assert_same_records(&output, &[&input]);
            output
        })
        .collect();
    assert_eq!(far_end_bits(&sorted[0]), [true; 3], "sorted alone, the pair has no copy");

    let merged = dir.path().join("merged.bam");
    merge_cli(&sorted, &merged, "template-coordinate", threads);
    let sorted: Vec<&Path> = sorted.iter().map(PathBuf::as_path).collect();
    assert_same_records(&merged, &sorted);
    assert_eq!(far_end_bits(&merged), [false; 3]);

    let resorted = dir.path().join("resorted.bam");
    sort(&merged, &resorted, &[]);
    assert_same_records(&resorted, &sorted);
    assert_eq!(far_end_bits(&resorted), [!half_in_other_input; 3]);
}

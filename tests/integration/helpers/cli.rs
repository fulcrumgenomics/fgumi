//! Helpers for spawning the compiled `fgumi` binary and capturing its stderr.
//!
//! A handful of tests need to observe a real logged banner or warning line
//! (not just a command's exit status or output BAM), which requires spawning
//! the actual binary rather than calling `Command::execute()` in-process: the
//! in-process log-capture harness (`fgumi_lib::commands::common::test_log_capture`)
//! is `pub(crate)` inside `fgumi_lib` and unreachable from this external
//! integration-test crate.

use std::ffi::OsStr;
use std::path::Path;

/// Spawn `fgumi <subcommand> -i <input> -o <output> <extra_args>...` and
/// return its captured stderr, asserting the run succeeded.
///
/// `RUST_LOG=info` is set so the run's `info!`/`warn!` banners reach stderr.
pub fn run_and_capture_logs(
    subcommand: &str,
    input: &Path,
    output: &Path,
    extra_args: &[&str],
) -> String {
    let mut args: Vec<&OsStr> = vec![subcommand.as_ref(), "-i".as_ref(), input.as_os_str()];
    args.extend([OsStr::new("-o"), output.as_os_str()]);
    args.extend(extra_args.iter().map(OsStr::new));
    run_args_and_capture_logs(&args)
}

/// `path` as a `&str`, for a command-line argument; panics if it is not
/// valid UTF-8.
pub fn utf8_path(path: &std::path::Path) -> &str {
    path.to_str().expect("test path is valid UTF-8")
}

/// Spawn `fgumi <args>...` and return its captured stderr, asserting the run
/// succeeded. For command lines that do not fit [`run_and_capture_logs`]'s
/// `-i`/`-o` shape (e.g. `fgumi sort --verify`, which takes no output).
///
/// `RUST_LOG=info` is set so the run's `info!`/`warn!` banners reach stderr.
pub fn run_args_and_capture_logs(args: &[&OsStr]) -> String {
    let display = args.iter().map(|a| a.to_string_lossy()).collect::<Vec<_>>().join(" ");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .env("RUST_LOG", "info")
        .args(args)
        .output()
        .unwrap_or_else(|e| panic!("failed to spawn `fgumi {display}`: {e}"));
    let stderr = String::from_utf8_lossy(&result.stderr).into_owned();
    assert!(result.status.success(), "fgumi {display} failed:\n{stderr}");
    stderr
}

/// What a joining `group` or `dedup` run says it spilled, from its log; all zero
/// if it spilled nothing.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Spilled {
    /// Parked templates or groups of them.
    pub records: u64,
    /// Position groups moved to the disk part of the pending groups' queue.
    pub groups: u64,
    /// Bytes of those groups written to a file.
    pub queue_file_bytes: u64,
    /// Position groups queued in memory behind the disk part.
    pub queued_behind: u64,
    /// Position groups read back from a file while others waited in memory behind them.
    pub read_behind: u64,
    /// Sorted runs (of held keys, of leftovers, or of dedup's finished groups).
    pub runs: u64,
    /// Bytes written, over every file.
    pub bytes: u64,
    /// The most bytes on disk at once.
    pub peak_bytes: u64,
    /// Spilled to disk for pairs across contigs: group's set-aside groups, dedup's far ends.
    pub far_ends: u64,
}

/// The numbers of the line a half-mapped join logs when it spills, in its order.
pub fn half_mapped_spilled(logs: &str) -> Spilled {
    let Some(line) = logs.lines().find(|line| line.contains("Half-mapped join spilled to disk"))
    else {
        return Spilled::default();
    };
    let numbers: Vec<u64> = line
        .split(|c: char| !c.is_ascii_digit())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().unwrap())
        .collect();
    assert!(numbers.len() >= 9, "unexpected spill line: {line}");
    let [
        records,
        groups,
        queue_file_bytes,
        queued_behind,
        read_behind,
        runs,
        bytes,
        peak_bytes,
        far_ends,
    ] = numbers[numbers.len() - 9..].try_into().unwrap();
    Spilled {
        records,
        groups,
        queue_file_bytes,
        queued_behind,
        read_behind,
        runs,
        bytes,
        peak_bytes,
        far_ends,
    }
}

/// Runs one cell of a test matrix: its result, or the message it panicked with (a failed run or
/// assertion), so the matrix can name the cell and go on to the next.
pub fn run_cell<T>(cell: impl FnOnce() -> T) -> Result<T, String> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(cell)).map_err(|payload| {
        payload
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| payload.downcast_ref::<&str>().map(|s| (*s).to_owned()))
            .unwrap_or_else(|| "a panic without a message".to_owned())
    })
}

/// A SAM record for [`clipped_mixed_input`]: name, flag, position, CIGAR, mate position, mate
/// CIGAR (`None`: mate unmapped) and extra tags.
type SamRow<'a> = (&'a str, u16, u32, &'a str, u32, Option<&'a str>, &'a str);

/// Writes, under `dir`, stamped input in which `fgumi clip` leaves both kinds of half-mapped
/// template, and returns it sorted in template-coordinate order. Three templates on `chr1` share
/// R1 at 501 (forward, `20M`) and the UMI `AAAA-CCCC`: `full`, a pair whose R2 maps reverse at
/// 701 (`20M`); `scopy`, a half-mapped copy stamped by zipper (the "first" `tc`); and `victim`, a
/// pair whose R2 maps reverse at 711 (`10M`, the same 5' end as `full`'s). `fgumi clip
/// --read-two-five-prime 10` clips every R2's first 10 bases, which unmaps `victim`'s R2 and so
/// makes `victim` a half-mapped template that zipper never stamped.
pub fn clipped_mixed_input(dir: &Path) -> std::path::PathBuf {
    use std::fmt::Write as _;
    let reference = super::create_test_reference(dir);
    // The reference's bases (`ACGT` repeated), from which each read's sequence is taken.
    let bases = "ACGT".repeat(2_500);
    let mut sam =
        String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n@RG\tID:A\tSM:s\tLB:l\n");
    let seq = |len: usize| &bases[500..500 + len];
    let tags = "RG:Z:A\tRX:Z:AAAA-CCCC";
    let records: [SamRow; 6] = [
        ("full", 0x63, 501, "20M", 701, Some("20M"), ""),
        ("full", 0x93, 701, "20M", 501, Some("20M"), ""),
        ("scopy", 0x49, 501, "20M", 501, None, "\ttc:B:i,0,501,0,-1,0,0"),
        ("scopy", 0x85, 501, "*", 501, Some("20M"), "\ttc:B:i,0,501,0,-1,0,0"),
        ("victim", 0x63, 501, "20M", 711, Some("10M"), ""),
        ("victim", 0x93, 711, "10M", 501, Some("20M"), ""),
    ];
    for (name, flag, pos, cigar, mate_pos, mate_cigar, tc) in records {
        let len = if cigar == "10M" { 10 } else { 20 };
        let mapq = if cigar == "*" { 0 } else { 60 };
        let mc = mate_cigar.map(|c| format!("\tMC:Z:{c}")).unwrap_or_default();
        writeln!(
            sam,
            "{name}\t{flag}\tchr1\t{pos}\t{mapq}\t{cigar}\t=\t{mate_pos}\t0\t{}\t{}\t{tags}{mc}{tc}",
            seq(len),
            "I".repeat(len),
        )
        .unwrap();
    }
    let [unsorted, queryname, clipped, sorted] =
        ["in.sam", "queryname.bam", "clipped.bam", "clipped.sorted.bam"].map(|f| dir.join(f));
    std::fs::write(&unsorted, sam).unwrap();
    run_and_capture_logs("sort", &unsorted, &queryname, &["--order", "queryname"]);
    run_and_capture_logs(
        "clip",
        &queryname,
        &clipped,
        &["-r", utf8_path(&reference), "--read-two-five-prime", "10"],
    );
    run_and_capture_logs("sort", &clipped, &sorted, &["--order", "template-coordinate"]);
    sorted
}

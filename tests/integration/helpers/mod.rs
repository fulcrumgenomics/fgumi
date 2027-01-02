//! Helper utilities for integration tests.
//!
//! Individual helpers are used by different subsets of the test modules
//! (some of which are feature-gated), so some helpers appear unused under
//! certain feature combinations. Silence the resulting warnings wholesale
//! so `--no-default-features` stays clean.

#![allow(dead_code, unused_imports)]

pub mod aligner;
pub mod assertions;
pub mod bam_generator;
pub mod chain_spec;
pub mod cli;
pub mod copy_umi_fixtures;
pub mod cram;
pub mod cutover;
pub mod fastq;
pub mod half_mapped;
pub mod merge_fixtures;
pub mod qc_pdf;
pub mod umi_routing;
pub mod zipper;

pub use aligner::*;
pub use assertions::*;
pub use bam_generator::*;
pub use cli::*;
pub use copy_umi_fixtures::*;
pub use cutover::*;
pub use fastq::*;
pub use umi_routing::*;

/// Writes `contents` to `dir/name` and returns the path.
///
/// Shared by the `compare` integration tests (`test_compare_metrics_command.rs`,
/// `test_compare_mutation.rs`) for building ad hoc TSV fixtures.
pub fn write_tsv(dir: &std::path::Path, name: &str, contents: &str) -> std::path::PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, contents).expect("failed to write temp TSV");
    path
}

/// Extracts the record count from `sort --verify`'s "Records checked: N" line.
///
/// `--verify` writes no output file, so its log is the only place the number of
/// records it actually read is observable. That couples this to the log wording
/// in `Sort::execute_verify`; the panic below says so explicitly, so a reworded
/// log line reads as "update this marker" rather than a mysterious parse failure.
pub const RECORDS_CHECKED_MARKER: &str = "Records checked:";

pub fn records_checked(stderr: &str) -> usize {
    let Some(count) = stderr.lines().find_map(|line| line.split(RECORDS_CHECKED_MARKER).nth(1))
    else {
        panic!(
            "no {RECORDS_CHECKED_MARKER:?} line in sort --verify output — if the log wording \
             changed, update RECORDS_CHECKED_MARKER. Full output:\n{stderr}"
        );
    };

    count.trim().parse().unwrap_or_else(|e| {
        panic!("{RECORDS_CHECKED_MARKER:?} was not followed by a number ({e}): {count:?}")
    })
}

/// Extracts the violation count from `sort --verify`'s "Violations: N" line.
///
/// Paired with [`records_checked`]: a format-specific record-boundary bug could
/// preserve the record total while corrupting order-violation detection, so a
/// parity test that compares only the count would still pass. Same coupling to
/// the log wording, and the same explicit panic when it changes.
pub const VIOLATIONS_MARKER: &str = "Sort order violations:";

pub fn violations(stderr: &str) -> usize {
    let Some(count) = stderr.lines().find_map(|line| line.split(VIOLATIONS_MARKER).nth(1)) else {
        panic!(
            "no {VIOLATIONS_MARKER:?} line in sort --verify output — if the log wording \
             changed, update VIOLATIONS_MARKER. Full output:\n{stderr}"
        );
    };

    count.trim().parse().unwrap_or_else(|e| {
        panic!("{VIOLATIONS_MARKER:?} was not followed by a number ({e}): {count:?}")
    })
}

/// Reads a BAM's entire header and records, for comparing two runs' outputs.
///
/// Comparing the header as well as the records is what makes a dropped `@SQ`,
/// `@RG` or sort-order line a test failure rather than something only the
/// records would have to expose. The one part that legitimately differs between
/// runs is normalized away: fgumi stamps a `@PG` line whose `CL` field is the
/// command line, which names the input path.
pub fn read_bam_output(
    path: &std::path::Path,
) -> (noodles::sam::Header, Vec<noodles::sam::alignment::RecordBuf>) {
    use noodles::sam::header::record::value::map::program::tag;

    let mut reader = noodles::bam::io::Reader::new(std::io::BufReader::new(
        std::fs::File::open(path).expect("open output BAM"),
    ));
    let mut header = reader.read_header().expect("read output header");
    let records = reader
        .record_bufs(&header)
        .collect::<std::io::Result<Vec<_>>>()
        .expect("read output records");

    for (_, program) in header.programs_mut().as_mut() {
        if let Some(command_line) = program.other_fields_mut().get_mut(&tag::COMMAND_LINE) {
            *command_line = bstr::BString::from("<normalized>");
        }
    }

    (header, records)
}

/// Waits for `child` to exit and returns its status, or kills and reaps it and
/// returns `None` if it is still running after `timeout`: a watchdog for a
/// test whose failure mode is a hung subprocess. Unlike [`run_with_timeout`],
/// it leaves nothing running. The caller drains any piped output (on another
/// thread, so a full pipe cannot stall the child).
///
/// # Panics
///
/// If the child cannot be polled.
pub fn wait_or_kill(
    child: &mut std::process::Child,
    timeout: std::time::Duration,
) -> Option<std::process::ExitStatus> {
    let deadline = std::time::Instant::now() + timeout;
    loop {
        if let Some(status) = child.try_wait().expect("poll child") {
            return Some(status);
        }
        if std::time::Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            return None;
        }
        std::thread::sleep(std::time::Duration::from_millis(50));
    }
}

/// Runs `f` on a detached thread and returns its result, or panics if `f`
/// does not finish within `timeout`: a liveness watchdog for tests whose
/// failure mode is a hang.
///
/// A panic inside `f` is re-raised as itself, not reported as a timeout. On a
/// timeout the thread is left running (it cannot be cancelled); the test
/// fails at the deadline rather than joining a hung run.
///
/// # Panics
///
/// On a timeout, or with `f`'s own panic.
pub fn run_with_timeout<T: Send + 'static>(
    context: &str,
    timeout: std::time::Duration,
    f: impl FnOnce() -> T + Send + 'static,
) -> T {
    use std::sync::mpsc::RecvTimeoutError;
    let (tx, rx) = std::sync::mpsc::channel();
    let handle = std::thread::spawn(move || {
        let _ = tx.send(f());
    });
    match rx.recv_timeout(timeout) {
        Ok(out) => out,
        Err(RecvTimeoutError::Disconnected) => match handle.join() {
            Err(panic) => std::panic::resume_unwind(panic),
            Ok(()) => panic!("{context}: the run exited without a result"),
        },
        Err(RecvTimeoutError::Timeout) => panic!("{context}: no result within {timeout:?}"),
    }
}

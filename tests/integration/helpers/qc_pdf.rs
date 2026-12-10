//! Assertion shared by the duplex- and simplex-metrics QC PDF tests.

use std::fs;
use std::path::PathBuf;

use clap::Parser;
use fgumi_lib::commands::command::Command;
use tempfile::TempDir;

/// Runs `subcommand` twice on the BAM that `write_input_bam` writes and asserts that both runs
/// write a `<prefix>.<pdf_suffix>` PDF and that the two are byte-identical.
pub fn assert_pdf_byte_identical_across_runs<C: Parser + Command>(
    subcommand: &str,
    pdf_suffix: &str,
    write_input_bam: impl FnOnce(&PathBuf),
) {
    let temp_dir = TempDir::new().expect("Failed to create temp dir");
    let input_bam = temp_dir.path().join("input.bam");
    write_input_bam(&input_bam);

    let render = |run: &str| {
        let output_prefix = temp_dir.path().join(run);
        let cmd = C::try_parse_from([
            subcommand,
            "--input",
            input_bam.to_str().unwrap(),
            "--output",
            output_prefix.to_str().unwrap(),
        ])
        .unwrap_or_else(|e| panic!("failed to parse {subcommand} args: {e}"));
        cmd.execute(&format!("fgumi {subcommand}"))
            .unwrap_or_else(|e| panic!("{subcommand} command failed: {e}"));
        fs::read(format!("{}.{pdf_suffix}", output_prefix.display())).expect("PDF not created")
    };
    let first = render("first");
    assert!(first.starts_with(b"%PDF"), "output is not a PDF");
    assert!(first == render("second"), "PDF bytes differ between identical runs");
}

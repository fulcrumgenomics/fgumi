//! Shared helpers for command-cutover parity tests.
//!
//! A "cutover" test proves that routing a command through the declarative chain
//! builder produces output byte-identical to the pre-cutover owned-engine
//! baseline binary. Every such test needs the same three primitives: resolve the
//! baseline binary from the environment, and compare two BAMs' decompressed
//! record bytes with the necessarily-differing `@PG` line stripped. They live
//! here so each per-command cutover test (`test_sort_cutover_parity.rs`,
//! `test_retag_cutover_parity.rs`, and later ones) shares one copy.

use std::path::{Path, PathBuf};

/// Resolves the saved owned-engine baseline binary to compare a cutover against.
///
/// The baseline path comes solely from the `FGUMI_BASELINE_BIN` env var; when it
/// is unset (or names a missing file) this returns `None` — "no baseline oracle
/// available", never a passing result. Callers layer the baseline byte-parity
/// check on top of an always-available oracle (e.g. `fgumi sort --verify`, or a
/// self-consistency check); a missing baseline just drops the byte-parity half,
/// it never skips the case outright. No hardcoded fallback: a baseline binary is
/// host-specific and must never be a path committed into the repo.
#[must_use]
pub fn baseline_bin() -> Option<PathBuf> {
    let path = PathBuf::from(std::env::var_os("FGUMI_BASELINE_BIN")?);
    if path.is_file() {
        return Some(path);
    }
    eprintln!(
        "FGUMI_BASELINE_BIN={} does not name an existing file; baseline oracle unavailable",
        path.display()
    );
    None
}

/// Removes every `@PG` line from a SAM header text blob.
///
/// Both a cutover build and the baseline binary stamp a single `@PG` line whose
/// `VN` (git-describe version) and `CL` (command line, naming argv[0] — a
/// different binary path for each side — and the per-run output path) necessarily
/// differ between two independent invocations. Stripping the whole line (not just
/// normalizing those two sub-fields) is simplest and correct because neither side
/// emits more than one `@PG` record for these inputs (the test BAMs carry no
/// pre-existing `@PG`).
#[must_use]
pub fn strip_pg_lines(text: &str) -> String {
    // Empty in, empty out: `"".split('\n')` yields `[""]`, which the
    // trailing-newline logic below would otherwise turn into `"\n"`.
    if text.is_empty() {
        return String::new();
    }
    let mut lines: Vec<&str> = text.split('\n').collect();
    let had_trailing_newline = lines.last() == Some(&"");
    if had_trailing_newline {
        lines.pop();
    }
    lines.retain(|line| !line.starts_with("@PG"));
    let mut out = lines.join("\n");
    // Restore the trailing newline iff the source had one — never synthesize one
    // the source lacked.
    if had_trailing_newline {
        out.push('\n');
    }
    out
}

/// Reads a BAM file's raw BGZF stream, decompresses it, strips the `@PG` line(s)
/// from the embedded SAM header text, and returns the resulting bytes (new header
/// + unmodified `n_ref`/reference-list/record bytes).
///
/// This compares the two writers' *decompressed* output rather than
/// `RecordBuf`-parsed records or raw file bytes: BGZF block boundaries and
/// compression levels differ between the two writers even when the logical
/// content is identical, so raw file bytes never match; parsing into `RecordBuf`
/// and re-encoding risks masking a real tag-order or binary-layout regression by
/// normalizing it away. Operating directly on the decompressed BAM binary format
/// keeps everything except the `@PG` line an exact, uninterpreted byte comparison.
#[must_use]
pub fn decompressed_records_without_pg(path: &Path) -> Vec<u8> {
    decompressed_records_with_header_text(path, strip_pg_lines)
}

/// Replaces the value of the `VN` field of every fgumi `@PG` line (`PN:fgumi`)
/// in a SAM header text blob with `*`, leaving every other line and field,
/// and every `@PG` line itself, in place.
///
/// For comparing the output of two builds whose stamped version differs (a
/// git hash): unlike [`strip_pg_lines`], a writer that drops or adds a `@PG`
/// record, or changes any of its other fields, still compares unequal. Only
/// fgumi's own version is build-dependent: another program's (say an
/// aligner's `@PG ID:bwa VN:...`) is compared as written.
#[must_use]
pub fn normalize_pg_versions(text: &str) -> String {
    let normalize = |line: &str| {
        if !line.starts_with("@PG") || !line.split('\t').any(|field| field == "PN:fgumi") {
            return line.to_string();
        }
        line.split('\t')
            .map(|field| if field.starts_with("VN:") { "VN:*" } else { field })
            .collect::<Vec<_>>()
            .join("\t")
    };
    text.split('\n').map(normalize).collect::<Vec<_>>().join("\n")
}

/// As [`decompressed_records_without_pg`], but with every `@PG` line kept and
/// only fgumi's `VN`s normalized ([`normalize_pg_versions`]).
#[must_use]
pub fn decompressed_records_with_pg_versions_normalized(path: &Path) -> Vec<u8> {
    decompressed_records_with_header_text(path, normalize_pg_versions)
}

/// A BAM file's decompressed bytes with its SAM header text replaced by
/// `header_text(text)` (and `l_text` updated to match); the reference list
/// and records are left untouched.
fn decompressed_records_with_header_text(
    path: &Path,
    header_text: impl Fn(&str) -> String,
) -> Vec<u8> {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let mut reader = noodles::bgzf::io::Reader::new(std::io::BufReader::new(file));
    let mut raw = Vec::new();
    std::io::Read::read_to_end(&mut reader, &mut raw)
        .unwrap_or_else(|e| panic!("decompress BGZF stream for {}: {e}", path.display()));

    assert!(
        raw.len() >= 8 && &raw[0..4] == b"BAM\x01",
        "{} does not decompress to a BAM binary stream (missing magic)",
        path.display()
    );
    let l_text = i32::from_le_bytes(raw[4..8].try_into().expect("4 bytes"));
    let l_text = usize::try_from(l_text).expect("l_text is non-negative");
    let text_start = 8;
    let text_end = text_start + l_text;
    assert!(raw.len() >= text_end, "{} header text runs past end of stream", path.display());

    let text = String::from_utf8_lossy(&raw[text_start..text_end]);
    let new_text = header_text(&text);

    let mut out = Vec::with_capacity(raw.len());
    out.extend_from_slice(b"BAM\x01");
    let new_l_text = i32::try_from(new_text.len()).expect("rewritten header text fits i32");
    out.extend_from_slice(&new_l_text.to_le_bytes());
    out.extend_from_slice(new_text.as_bytes());
    out.extend_from_slice(&raw[text_end..]); // n_ref, reference list, and all records, untouched
    out
}

/// The binary under test: `FGUMI_CURRENT_BIN` when set (a release build to
/// compare against [`baseline_bin`] in strict mode), else the one cargo built.
#[must_use]
pub fn current_bin() -> PathBuf {
    std::env::var_os("FGUMI_CURRENT_BIN")
        .map_or_else(|| PathBuf::from(env!("CARGO_BIN_EXE_fgumi")), PathBuf::from)
}

/// The `VN` of every `@PG` line in a BAM's header, in header order (`""` for
/// a line without one). This is the version a binary stamps into what it
/// writes (`fgumi_lib::version::VERSION`, with the git hash when it has one),
/// unlike `--version`, which prints only the package version.
///
/// # Panics
///
/// Panics if `path` is not a readable BAM.
#[must_use]
pub fn pg_versions(path: &Path) -> Vec<String> {
    let mut reader = noodles::bam::io::reader::Builder
        .build_from_path(path)
        .unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let header = reader.read_header().unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    let mut writer = noodles::sam::io::Writer::new(Vec::new());
    writer.write_header(&header).expect("render the header");
    String::from_utf8_lossy(writer.get_ref())
        .lines()
        .filter(|line| line.starts_with("@PG"))
        .map(|line| {
            line.split('\t')
                .find_map(|field| field.strip_prefix("VN:"))
                .unwrap_or_default()
                .to_string()
        })
        .collect()
}

/// Runs `bin` as `argv[0] = "fgumi"` with `dir` as its working directory, so
/// two binaries given the same relative arguments stamp the same `@PG CL`. A
/// relative `bin` (say `FGUMI_BASELINE_BIN=./target/release/fgumi`) is resolved
/// against this process's working directory first, not against `dir`.
/// `RUST_LOG` and the pipeline-stats switch are left to `env`. Every
/// `FGUMI_SORT_*` diagnostic knob of the calling environment is removed
/// first, so an ambient one cannot move both runs into another regime; `env`
/// sets the ones a run asks for.
///
/// # Panics
///
/// Panics if `bin` cannot be spawned.
pub fn run_in(bin: &Path, dir: &Path, args: &[&str], env: &[(&str, &str)]) -> std::process::Output {
    use std::os::unix::process::CommandExt as _;
    let bin = std::path::absolute(bin).unwrap_or_else(|e| panic!("resolve {}: {e}", bin.display()));
    let mut command = std::process::Command::new(&bin);
    for (key, _) in std::env::vars_os() {
        if key.to_string_lossy().starts_with("FGUMI_SORT_") {
            command.env_remove(key);
        }
    }
    command
        .arg0("fgumi")
        .current_dir(dir)
        .args(args)
        .envs(env.iter().copied())
        .output()
        .unwrap_or_else(|e| panic!("spawn {}: {e}", bin.display()))
}

/// The `step` column of the first end-of-run stats table in `stderr` (printed
/// under `FGUMI_PIPELINE_STATS=1 RUST_LOG=info`), in order: the `N` rows
/// after the `Pipeline stats (N steps):` line and the table header (the
/// table may go on with `cap` rows and a `wake` section).
///
/// # Panics
///
/// Panics if `stderr` holds no such table, or the table does not list `N` steps.
#[must_use]
pub fn stats_step_names(stderr: &str) -> Vec<String> {
    let body = |line: &str| line.split_once("] ").map_or(line, |(_, rest)| rest).to_string();
    let mut lines = stderr.lines().map(body);
    let n: usize = lines
        .by_ref()
        .find_map(|l| {
            l.strip_prefix("Pipeline stats (")
                .and_then(|rest| rest.strip_suffix(" steps):"))
                .map(|n| n.parse().expect("a step count"))
        })
        .unwrap_or_else(|| panic!("no `Pipeline stats (N steps):` table in:\n{stderr}"));
    let header = lines.next().expect("the stats table's header");
    assert_eq!(header.split_whitespace().next(), Some("step"), "{header}");
    let names: Vec<String> = lines
        .take(n)
        .map(|l| l.split_whitespace().next().expect("a step row").to_string())
        .collect();
    assert_eq!(names.len(), n, "stats table rows: {names:?}");
    assert!(
        names.iter().all(|name| name != "cap" && name != "wake"),
        "stats table rows: {names:?}"
    );
    names
}

/// FNV-1a over `bytes`: a stable digest for a committed expectation of output bytes.
#[must_use]
pub fn fnv1a(bytes: &[u8]) -> u64 {
    bytes
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |hash, &b| (hash ^ u64::from(b)).wrapping_mul(0x100_0000_01b3))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    const HD: &str = "@HD\tVN:1.6\tSO:coordinate\n";

    /// The aligner's `@PG` both headers share after fgumi's.
    const BWA_PG: &str = "@PG\tID:bwa\tPN:bwa\tVN:stand-in\tPP:fgumi\n";

    /// Only fgumi's `@PG` version is normalized: two headers that differ only
    /// in it compare equal; a `@PG` record missing, differing in any other
    /// field, or another program's differing version still differs. `@HD VN`
    /// is the format version and is kept.
    #[rstest]
    #[case::version_only(
        "@PG\tID:fgumi\tPN:fgumi\tVN:1.0-abc\tCL:fgumi sort\n@PG\tID:bwa\tPN:bwa\tVN:stand-in\tPP:fgumi\n",
        true
    )]
    #[case::missing_pg("", false)]
    #[case::other_field(
        "@PG\tID:fgumi\tPN:fgumi\tVN:1.0-def\tCL:fgumi sort -t 2\n@PG\tID:bwa\tPN:bwa\tVN:stand-in\tPP:fgumi\n",
        false
    )]
    #[case::extra_pg(
        "@PG\tID:fgumi\tPN:fgumi\tVN:1.0-def\tCL:fgumi sort\n@PG\tID:bwa\tPN:bwa\tVN:stand-in\tPP:fgumi\n@PG\tID:bwa.1\tPN:bwa\tPP:bwa\n",
        false
    )]
    #[case::other_program_version(
        "@PG\tID:fgumi\tPN:fgumi\tVN:1.0-abc\tCL:fgumi sort\n@PG\tID:bwa\tPN:bwa\tVN:wrong\tPP:fgumi\n",
        false
    )]
    fn normalize_pg_versions_keeps_all_but_the_version(
        #[case] other_pg: &str,
        #[case] equal: bool,
    ) {
        let baseline = format!("{HD}@PG\tID:fgumi\tPN:fgumi\tVN:1.0-def\tCL:fgumi sort\n{BWA_PG}");
        let other = format!("{HD}{other_pg}");
        assert_eq!(normalize_pg_versions(&baseline) == normalize_pg_versions(&other), equal);
        assert!(normalize_pg_versions(&baseline).starts_with(HD), "@HD VN is kept");
    }

    /// A relative `bin` names the binary from this process's working
    /// directory, not from the run's `dir`.
    #[test]
    fn run_in_resolves_a_relative_binary_from_the_test_directory() {
        let tmp = tempfile::tempdir().unwrap();
        let bin_dir = tmp.path().join("bin");
        let run_dir = tmp.path().join("run");
        std::fs::create_dir_all(&bin_dir).unwrap();
        std::fs::create_dir_all(&run_dir).unwrap();
        // The link's target absolute: a relative `FGUMI_CURRENT_BIN` names the
        // binary from this process's working directory, not from `bin/`.
        let link_target = std::path::absolute(current_bin()).unwrap();
        std::os::unix::fs::symlink(link_target, bin_dir.join("fgumi")).unwrap();
        // `bin/fgumi` relative to this process's working directory.
        let cwd = std::env::current_dir().unwrap();
        let up = "../".repeat(cwd.components().count() - 1);
        let target = bin_dir.join("fgumi");
        let relative = PathBuf::from(up).join(target.strip_prefix("/").unwrap());
        assert!(relative.is_relative() && relative.is_file(), "{}", relative.display());
        let out = run_in(&relative, &run_dir, &["--version"], &[]);
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    }
}

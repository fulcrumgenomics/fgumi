//! Outputs staged beside their destinations and published only when the run
//! succeeded: a sort's ([`StagedSortOutput`]) and a chain's text outputs
//! ([`StagedOutputs`], used by `fgumi fastq`).
//!
//! # Text outputs
//!
//! [`StagedOutputs::stage`] gives the chain's sink a temp to write in place of
//! a regular-file destination. Run as a success-only hook, [`StagedOutputs`]
//! then renames every temp into place, so a run that fails earlier leaves each
//! destination as it was. Stdout, descriptor aliases, FIFOs and devices cannot
//! be renamed onto and are written directly ([`writes_in_place`]).
//!
//! Each rename is atomic, but several outputs are not replaced as a set: if one
//! rename fails, those before it stay in place, and the error says which
//! outputs were written and which were not.
//!
//! # Sort outputs
//!
//! A sort also publishes only when it wrote every record it read.
//!
//! `fgumi sort`, `fgumi_lib::sort::sort_bam` and `fgumi simulate` all write
//! through [`StagedSortOutput`]: the chain's sink writes a temp
//! ([`fgumi_sort::MergeOutputTarget`]: stdout streamed directly, a symlinked
//! destination followed, a non-regular destination refused, the file's mode
//! re-stamped on publish), and the BAI the sink derives beside it. A failed
//! run, or one whose record counts disagree, publishes nothing: the
//! destination (and its index) keep whatever they held.
//!
//! Publishing an indexed output (`--write-index`) takes three steps: the
//! destination's old BAI is removed, the BAM is renamed into place, then the
//! BAI. A failure (or a crash) between them leaves a BAM with no index, never a
//! BAM beside an index of another BAM, whose offsets would answer region
//! queries with the wrong records and no error. The price is that a failure to
//! publish the BAM, after the old index was removed, leaves the old BAM without
//! its index.
//!
//! That guarantee holds for indexed runs only. A run without an index publishes
//! the BAM and does not touch an existing sidecar, as `samtools sort` does: an
//! earlier run's `.bai` beside the destination is left in place, and it is
//! stale once the new BAM replaces the one it indexed.

use std::path::{Path, PathBuf};

use anyhow::{Context as _, Result, bail, ensure};

use super::SinkSpec;
use super::finalize::FinalizeHook;
use super::sink_spec::IndexKind;
use crate::commands::common::{names_a_standard_stream, paths_refer_to_same_file};
use crate::inline_metrics_collector::names_one_file_ignoring_case;

/// A staged sort output (see the module docs).
pub(crate) struct StagedSortOutput {
    target: fgumi_sort::MergeOutputTarget,
    output: PathBuf,
    /// The staged index the sink writes (`.bai` or `.crai`), removed unless
    /// published; `None` when not indexing.
    staged_index: RemoveOnDrop,
    /// Keeps a termination signal from killing the process while the staged
    /// files exist, so they are removed as the cancelled command unwinds.
    /// Declared last: it is released after the files are.
    _termination_scope: crate::termination::Scope,
}

/// A file (if any) removed on drop unless disarmed.
struct RemoveOnDrop(Option<PathBuf>);

impl RemoveOnDrop {
    /// Stop guarding the file, returning its path.
    fn disarm(&mut self) -> Option<PathBuf> {
        self.0.take()
    }
}

impl Drop for RemoveOnDrop {
    fn drop(&mut self) {
        if let Some(path) = self.0.take() {
            let _ = std::fs::remove_file(path);
        }
    }
}

impl StagedSortOutput {
    /// Stage `command`'s output for `output`, with its index (`.bai`, or
    /// `.crai` for a `*.cram` output) when `write_index`.
    ///
    /// # Errors
    ///
    /// An index requested for stdout, or a destination that cannot be staged.
    pub(crate) fn create(output: &Path, write_index: bool, command: &str) -> Result<Self> {
        let termination_scope = crate::termination::scope();
        if write_index && fgumi_bam_io::is_stdout_path(output) {
            let kind = IndexKind::for_path(output).name();
            bail!("a {kind} index needs a file output, not stdout");
        }
        let target = fgumi_sort::MergeOutputTarget::create_for(output, command)?;
        let staged_index =
            RemoveOnDrop(write_index.then(|| IndexKind::for_path(output).sidecar(target.path())));
        Ok(Self {
            target,
            output: output.to_path_buf(),
            staged_index,
            _termination_scope: termination_scope,
        })
    }

    /// Protect the input from the final sidecar, not just the staged one.
    pub(crate) fn validate_input(&self, input: &Path) -> Result<()> {
        if self.staged_index.0.is_some() {
            crate::commands::common::reject_writes_aliasing_inputs(
                &[(input, "--input")],
                &[(&destination_index(&self.output), "--write-index sidecar")],
            )?;
        }
        Ok(())
    }

    /// Protect every multi-sort input from the resolved destination and final
    /// sidecar. Re-check after staging in case resolving a symlink changed the
    /// destination seen by the command's preflight guard. Single-input sorts
    /// keep [`Self::validate_input`] so in-place sorting remains supported.
    pub(crate) fn validate_inputs(&self, paths: &[PathBuf]) -> Result<()> {
        let inputs: Vec<_> = paths.iter().map(|path| (path.as_path(), "--input")).collect();
        let mut outputs = Vec::new();
        if let fgumi_sort::MergeOutputTarget::Temp { dest, .. } = &self.target {
            outputs.push((dest.as_path(), "--output (resolved destination)"));
        }
        let index = destination_index(&self.output);
        if self.staged_index.0.is_some() {
            outputs.push((index.as_path(), "--write-index sidecar"));
        }
        crate::commands::common::reject_writes_aliasing_inputs(&inputs, &outputs)
    }

    /// The sink the chain writes: the staged output, with its index when
    /// indexing, in the format the destination's name selects.
    pub(crate) fn sink(&self) -> SinkSpec {
        let path = self.target.path().to_path_buf();
        SinkSpec::alignment(path, &self.output, self.staged_index.0.is_some())
    }

    /// Build `spec` (whose sink is [`Self::sink`]); a refusal to index the
    /// output names the destination, not the staged temp the chain writes.
    ///
    /// # Errors
    ///
    /// Any [`build_for`](crate::pipeline::chains::build_for) error.
    pub(crate) fn build(
        &self,
        spec: crate::pipeline::chains::ChainSpec,
    ) -> Result<crate::pipeline::chains::BuiltPipeline> {
        use fgumi_bam_io::BaiReferenceTooLong;
        crate::pipeline::chains::build_for(spec).map_err(|e| {
            if e.is::<BaiReferenceTooLong>() {
                BaiReferenceTooLong::new(&self.output).into()
            } else {
                e
            }
        })
    }

    /// The staged output's path.
    #[cfg(test)]
    pub(crate) fn path(&self) -> &Path {
        self.target.path()
    }

    /// Publish the output after a successful run whose `stats` record every
    /// record read as written (the sort's permutation guard); otherwise
    /// nothing is published.
    ///
    /// # Errors
    ///
    /// The counts disagree, the destination's old index cannot be removed, or
    /// publishing the BAM or its index failed (see the module docs for what
    /// each failure leaves behind).
    pub(crate) fn finish(mut self, stats: &fgumi_sort::SortStats) -> Result<()> {
        // A termination request that landed after the run finished: leave the
        // destination alone (dropping `self` removes the staged files).
        crate::termination::check()?;
        ensure_all_written(stats, &self.output)?;
        // The staged index stays armed in `self` (removed on any early return)
        // until it is renamed into place.
        if self.staged_index.0.is_some() {
            // This run writes an index: never let the new BAM sit beside the
            // old BAM's index. A run without one leaves any sidecar alone (see
            // the module docs).
            let dest = destination_index(&self.output);
            if let fgumi_sort::MergeOutputTarget::Temp { dest: primary, .. } = &self.target {
                ensure!(
                    !crate::commands::common::paths_refer_to_same_file(primary, &dest),
                    "the index {} and resolved output {} are the same file; choose a different path",
                    dest.display(),
                    primary.display()
                );
            }
            match std::fs::remove_file(&dest) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => bail!("failed to remove the old index {}: {e}", dest.display()),
            }
        }
        self.target.persist()?;
        if let Some(staged) = self.staged_index.disarm() {
            let dest = destination_index(&self.output);
            if let Err(e) = std::fs::rename(&staged, &dest) {
                let _ = std::fs::remove_file(&staged);
                bail!("failed to publish the index {}: {e}", dest.display());
            }
        }
        Ok(())
    }
}

/// The destination's index sidecar: `.crai` beside a CRAM, `.bai` beside a BAM.
fn destination_index(output: &Path) -> PathBuf {
    IndexKind::for_path(output).sidecar(output)
}

/// The sort's permutation guard: every record read was written.
fn ensure_all_written(stats: &fgumi_sort::SortStats, output: &Path) -> Result<()> {
    ensure!(
        stats.total_records == stats.output_records,
        "sort lost records: read {} but wrote {} (differ by {}); nothing was written to {}",
        stats.total_records,
        stats.output_records,
        stats.total_records.abs_diff(stats.output_records),
        output.display()
    );
    Ok(())
}

/// Whether `path` is written directly rather than staged: stdout, a descriptor
/// alias (`/dev/fd/N`, even one open on a regular file, which the process that
/// opened it owns), or an existing path that is not a regular file.
fn writes_in_place(path: &Path) -> bool {
    names_a_standard_stream(path) || std::fs::metadata(path).is_ok_and(|m| !m.file_type().is_file())
}

/// One output written to a temp.
struct StagedOutput {
    /// The option and path that asked for it, such as `--out1 r1.fq`.
    requested: String,
    target: fgumi_sort::MergeOutputTarget,
}

/// Outputs a chain writes to temps beside their destinations. As a success-only
/// hook it renames each onto its destination; dropped unrun, it removes them.
///
/// Stage only while a termination scope is open (`build_for` opens one), or a
/// signal leaves the temps behind.
#[derive(Default)]
pub(crate) struct StagedOutputs {
    outputs: Vec<StagedOutput>,
}

impl StagedOutputs {
    /// The path the sink for `dest`, given by option `flag`, must open: a new
    /// temp for a regular-file destination, `dest` itself for one written
    /// directly ([`writes_in_place`]). `command` names the temp.
    ///
    /// The destination itself is not opened again until the run has succeeded,
    /// so whatever can be foreseen to stop it being written is an error here.
    ///
    /// # Errors
    ///
    /// A temp that cannot be created in the destination's directory; a
    /// destination that names a directory, exists but cannot be opened for
    /// writing, or is the same file as one already staged.
    pub(crate) fn stage(&mut self, dest: &Path, flag: &str, command: &str) -> Result<PathBuf> {
        if writes_in_place(dest) {
            return Ok(dest.to_path_buf());
        }
        let target = fgumi_sort::MergeOutputTarget::create_for(dest, command)?;
        if let Some(resolved) = resolved_destination(&target) {
            ensure_writable_file(resolved)?;
            if let Some(prior) = self.outputs.iter().find(|prior| {
                resolved_destination(&prior.target).is_some_and(|prior| same_file(prior, resolved))
            }) {
                bail!(
                    "it is the same file as {}; give one of them a different path",
                    prior.requested
                );
            }
        }
        let path = target.path().to_path_buf();
        self.outputs.push(StagedOutput { requested: format!("{flag} {}", dest.display()), target });
        Ok(path)
    }

    /// Whether nothing was staged.
    pub(crate) fn is_empty(&self) -> bool {
        self.outputs.is_empty()
    }
}

impl FinalizeHook for StagedOutputs {
    fn finalize(self: Box<Self>) -> Result<()> {
        // A termination request that landed after the run finished: leave every
        // destination alone.
        crate::termination::check()?;
        let mut written = Vec::new();
        let mut outputs = self.outputs.into_iter();
        while let Some(StagedOutput { requested, target }) = outputs.next() {
            if let Err(e) = target.persist() {
                // Consuming the remaining outputs removes their temps.
                let not_written: Vec<String> =
                    std::iter::once(requested).chain(outputs.map(|o| o.requested)).collect();
                let written = if written.is_empty() { "none".into() } else { written.join(", ") };
                return Err(e.context(format!(
                    "could not put every output in place (written: {written}; not written: {})",
                    not_written.join(", ")
                )));
            }
            written.push(requested);
        }
        Ok(())
    }
}

/// Where `target` will be renamed to, with symlinks followed.
fn resolved_destination(target: &fgumi_sort::MergeOutputTarget) -> Option<&Path> {
    match target {
        fgumi_sort::MergeOutputTarget::Temp { dest, .. } => Some(dest),
        fgumi_sort::MergeOutputTarget::Stdout(_) => None,
    }
}

/// Refuse a destination that writing it directly would have refused: a rename
/// ignores a file's own write permission, and fails only after the run for a
/// path that cannot name a file.
fn ensure_writable_file(dest: &Path) -> Result<()> {
    let name = dest.as_os_str().as_encoded_bytes();
    ensure!(
        !name.ends_with(b"/") && !name.ends_with(b"/."),
        "{} names a directory, not a file",
        dest.display()
    );
    // Opened without truncating, so an existing file keeps its contents.
    match std::fs::OpenOptions::new().write(true).open(dest) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            Err(e).with_context(|| format!("failed to open output {}", dest.display()))
        }
        _ => Ok(()),
    }
}

/// Whether two resolved destinations are one file, which need not exist yet.
fn same_file(a: &Path, b: &Path) -> bool {
    paths_refer_to_same_file(a, b) || names_one_file_ignoring_case(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    /// The names in `dir` of outputs still staged.
    fn staged_leftovers(dir: &Path) -> Vec<String> {
        std::fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|name| name.starts_with(".fgumi-"))
            .collect()
    }

    /// Regular files, present or not and through links, are staged; anything a
    /// rename would replace or cannot reach is written directly. Relative
    /// paths are resolved in a directory holding one entry of each kind.
    #[cfg(unix)]
    #[rstest]
    #[case::new_file("new.fq", false)]
    #[case::existing_file("file", false)]
    #[case::symlink_to_file("link_to_file", false)]
    #[case::dangling_symlink("dangling", false)]
    #[case::symlink_to_fifo("link_to_fifo", true)]
    #[case::symlink_to_descriptor("link_to_fd", true)]
    #[case::fifo("fifo", true)]
    #[case::directory("dir", true)]
    #[case::dev_stdout("/dev/stdout", true)]
    #[case::dev_stderr("/dev/stderr", true)]
    #[case::dev_fd("/dev/fd/1", true)]
    #[case::dev_null("/dev/null", true)]
    fn only_regular_files_are_staged(#[case] name: &str, #[case] in_place: bool) {
        use std::os::unix::fs::symlink;
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| dir.path().join(name);
        std::fs::write(at("file"), b"previous").unwrap();
        std::fs::create_dir(at("dir")).unwrap();
        assert!(std::process::Command::new("mkfifo").arg(at("fifo")).status().unwrap().success());
        symlink("file", at("link_to_file")).unwrap();
        symlink("missing", at("dangling")).unwrap();
        symlink("fifo", at("link_to_fifo")).unwrap();
        symlink("/dev/fd/1", at("link_to_fd")).unwrap();

        // `join` keeps an absolute `name` as it is.
        let dest = at(name);
        assert_eq!(writes_in_place(&dest), in_place);

        let mut outputs = StagedOutputs::default();
        let path = outputs.stage(&dest, "--output", "fastq").unwrap();
        assert_eq!(path == dest, in_place, "{}", path.display());
        assert_eq!(staged_leftovers(dir.path()).len(), usize::from(!in_place));
        assert_eq!(outputs.is_empty(), in_place);
    }

    /// `-` is stdout, not a file of that name.
    #[test]
    fn a_dash_is_written_directly() {
        assert!(writes_in_place(Path::new("-")));
    }

    /// A destination that cannot be written is refused before the run, and left
    /// as it was. Catches: a write-protected file replaced, as a rename allows,
    /// and a path that only the final rename would reject.
    #[cfg(unix)]
    #[rstest]
    #[case::write_protected("protected", "Permission denied")]
    #[case::link_to_write_protected("link_to_protected", "Permission denied")]
    #[case::new_directory("new/", "names a directory")]
    #[case::new_directory_dot("new/.", "names a directory")]
    #[case::link_to_new_directory("link_to_new_dir", "names a directory")]
    #[case::file_as_directory("protected/.", "names a directory")]
    #[case::name_too_long(&"n".repeat(300), "File name too long")]
    #[case::missing_directory("missing/new", "failed to create a fastq temp file")]
    fn an_unwritable_destination_is_refused(#[case] name: &str, #[case] expected: &str) {
        use std::os::unix::fs::{PermissionsExt, symlink};
        let dir = tempfile::tempdir().unwrap();
        let protected = dir.path().join("protected");
        std::fs::write(&protected, b"previous").unwrap();
        std::fs::set_permissions(&protected, std::fs::Permissions::from_mode(0o444)).unwrap();
        symlink("protected", dir.path().join("link_to_protected")).unwrap();
        symlink("new/", dir.path().join("link_to_new_dir")).unwrap();
        if expected == "Permission denied"
            && std::fs::OpenOptions::new().write(true).open(&protected).is_ok()
        {
            println!("SKIP an_unwritable_destination_is_refused: running as root");
            return;
        }

        let mut outputs = StagedOutputs::default();
        // Joined as text: `Path::join` would keep the spelling too, but this
        // makes plain that a trailing `/` or `/.` reaches `stage`.
        let dest = PathBuf::from(format!("{}/{name}", dir.path().display()));
        let err = outputs.stage(&dest, "--output", "fastq").unwrap_err();

        assert!(format!("{err:#}").contains(expected), "{err:#}");
        assert!(outputs.is_empty());
        assert_eq!(staged_leftovers(dir.path()), Vec::<String>::new());
        assert_eq!(std::fs::read(&protected).unwrap(), b"previous");
    }

    /// Whether two names are one file.
    #[derive(Clone, Copy, Debug)]
    enum Alias {
        Yes,
        No,
        /// Only where the filesystem ignores case.
        IfCaseIgnored,
    }

    /// Two outputs that are one file which does not exist yet are refused:
    /// otherwise the second rename would replace the first output. Outputs that
    /// only look alike are not. Links are relative unless named `abs`.
    #[cfg(unix)]
    #[rstest]
    #[case::links_to_one_target("rel_x", "rel_x2", Alias::Yes)]
    #[case::link_and_its_target("rel_x", "x", Alias::Yes)]
    #[case::absolute_and_relative_links("abs_x", "rel_x", Alias::Yes)]
    #[case::link_in_a_subdirectory("sub/up_x", "x", Alias::Yes)]
    #[case::names_differing_in_case("x", "X", Alias::IfCaseIgnored)]
    #[case::link_to_a_name_differing_in_case("rel_x", "X", Alias::IfCaseIgnored)]
    #[case::distinct_names("x", "y", Alias::No)]
    #[case::links_to_distinct_targets("rel_x", "rel_y", Alias::No)]
    #[case::one_name_in_two_directories("x", "sub/x", Alias::No)]
    fn outputs_naming_one_new_file_are_refused(
        #[case] first: &str,
        #[case] second: &str,
        #[case] alias: Alias,
    ) {
        use std::os::unix::fs::symlink;
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| dir.path().join(name);
        std::fs::create_dir(at("sub")).unwrap();
        symlink("x", at("rel_x")).unwrap();
        symlink("x", at("rel_x2")).unwrap();
        symlink("y", at("rel_y")).unwrap();
        symlink(at("x"), at("abs_x")).unwrap();
        symlink("../x", at("sub/up_x")).unwrap();
        std::fs::write(at("case"), b"").unwrap();
        let refused = match alias {
            Alias::Yes => true,
            Alias::No => false,
            Alias::IfCaseIgnored => at("CASE").exists(),
        };

        let mut outputs = StagedOutputs::default();
        outputs.stage(&at(first), "--out2", "fastq").unwrap();
        let result = outputs.stage(&at(second), "--out1", "fastq");

        assert_eq!(result.is_err(), refused, "{result:?}");
        if let Err(e) = result {
            let prior = format!("same file as --out2 {}", at(first).display());
            assert!(e.to_string().contains(&prior), "{e:#}");
        }
    }

    /// When one rename fails, the outputs before it stay in place, the rest are
    /// left as they were, and the error says which is which.
    #[test]
    fn a_failed_rename_reports_what_was_written() {
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| dir.path().join(name);
        std::fs::write(at("c"), b"previous").unwrap();
        let mut outputs = StagedOutputs::default();
        for (flag, name) in [("--out2", "a"), ("--out0", "b"), ("--out1", "c")] {
            let staged = outputs.stage(&at(name), flag, "fastq").unwrap();
            std::fs::write(staged, name).unwrap();
        }
        // A file cannot be renamed onto a directory.
        std::fs::create_dir(at("b")).unwrap();

        let err = Box::new(outputs).finalize().unwrap_err();

        let expected = format!(
            "(written: --out2 {}; not written: --out0 {}, --out1 {})",
            at("a").display(),
            at("b").display(),
            at("c").display()
        );
        assert!(err.to_string().contains(&expected), "{err:#}");
        assert_eq!(std::fs::read(at("a")).unwrap(), b"a");
        assert_eq!(std::fs::read(at("c")).unwrap(), b"previous");
        assert_eq!(staged_leftovers(dir.path()), Vec::<String>::new());
    }

    /// Publishing renames every temp onto its destination, with the mode
    /// `File::create` would leave, and follows a symlink to its target.
    #[cfg(unix)]
    #[test]
    fn publishing_renames_every_staged_output() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| dir.path().join(name);
        let mode = |name: &str| std::fs::metadata(at(name)).unwrap().permissions().mode() & 0o777;
        std::fs::write(at("existing"), b"previous").unwrap();
        std::fs::set_permissions(at("existing"), std::fs::Permissions::from_mode(0o640)).unwrap();
        std::fs::write(at("target"), b"previous").unwrap();
        std::os::unix::fs::symlink("target", at("link")).unwrap();
        std::fs::File::create(at("reference")).unwrap();

        let mut outputs = StagedOutputs::default();
        for name in ["new", "existing", "link"] {
            let staged = outputs.stage(&at(name), "--output", "fastq").unwrap();
            std::fs::write(staged, name).unwrap();
        }
        Box::new(outputs).finalize().unwrap();

        assert_eq!(std::fs::read(at("new")).unwrap(), b"new");
        assert_eq!(std::fs::read(at("existing")).unwrap(), b"existing");
        assert_eq!(std::fs::read(at("target")).unwrap(), b"link");
        assert!(at("link").is_symlink());
        assert_eq!(mode("new"), mode("reference"));
        assert_eq!(mode("existing"), 0o640);
        assert_eq!(staged_leftovers(dir.path()), Vec::<String>::new());
    }

    /// How staged outputs end without being published.
    #[derive(Clone, Copy, Debug)]
    enum Unpublished {
        /// The build or the run failed, was cancelled or panicked, so the hook
        /// never ran.
        NotRun,
        /// A termination request arrived between the end of the run and the hook.
        TerminationRequested,
    }

    /// Outputs that are not published are removed, and the destination keeps
    /// its bytes.
    #[rstest]
    fn unpublished_outputs_are_removed(
        #[values(Unpublished::NotRun, Unpublished::TerminationRequested)] ending: Unpublished,
    ) {
        let dir = tempfile::tempdir().unwrap();
        let (existing, new) = (dir.path().join("existing"), dir.path().join("new"));
        std::fs::write(&existing, b"previous").unwrap();
        let mut outputs = StagedOutputs::default();
        for dest in [&existing, &new] {
            std::fs::write(outputs.stage(dest, "--output", "fastq").unwrap(), b"partial").unwrap();
        }
        assert_eq!(staged_leftovers(dir.path()).len(), 2);

        match ending {
            Unpublished::NotRun => drop(outputs),
            Unpublished::TerminationRequested => {
                crate::termination::set_test_request_on_this_thread(true);
                let result = Box::new(outputs).finalize();
                crate::termination::set_test_request_on_this_thread(false);
                assert!(crate::termination::is_cancellation(&result.unwrap_err()));
            }
        }

        assert_eq!(std::fs::read(&existing).unwrap(), b"previous");
        assert!(!new.exists());
        assert_eq!(staged_leftovers(dir.path()), Vec::<String>::new());
    }

    /// The sink's format, index and CRAM file ID follow the destination name
    /// and `--write-index`, while it writes to the staged path. Catches: the
    /// format or the CRAM file ID taken from the staged temp's name.
    #[rstest]
    #[case::bam("out.bam", false, false, false, None)]
    #[case::bam_indexed("out.bam", true, false, true, Some("out.bam.bai"))]
    #[case::cram("out.cram", false, true, false, None)]
    #[case::cram_indexed("out.cram", true, true, true, Some("out.cram.crai"))]
    fn the_sink_follows_the_destination_name(
        #[case] name: &str,
        #[case] write_index: bool,
        #[case] is_cram: bool,
        #[case] has_index: bool,
        #[case] dest_index: Option<&str>,
    ) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join(name);
        let staged = StagedSortOutput::create(&out, write_index, "sort").unwrap();
        let sink = staged.sink();
        assert_eq!(sink.is_cram(), is_cram);
        assert_eq!(sink.has_index(), has_index);
        assert_eq!(sink.cram_name(), is_cram.then_some(out.as_path()));
        assert_eq!(sink.path().map(PathBuf::as_path), Some(staged.path()), "writes the stage");
        assert_ne!(staged.path(), out.as_path());
        let staged_index = staged.staged_index.0.clone();
        let sink_index = sink.index().map(|(_, sidecar)| sidecar);
        assert_eq!(staged_index, sink_index, "the staged index is the sink's");
        assert_eq!(
            write_index.then(|| destination_index(&out)),
            dest_index.map(|n| dir.path().join(n))
        );
    }

    /// Publishing must not replace the primary file with its own sidecar.
    #[cfg(unix)]
    #[rstest]
    #[case::bam("out.bam")]
    #[case::cram("out.cram")]
    fn a_sidecar_aliasing_the_resolved_destination_is_rejected(#[case] name: &str) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join(name);
        let index = destination_index(&out);
        std::fs::write(&index, b"previous").unwrap();
        std::os::unix::fs::symlink(index.file_name().unwrap(), &out).unwrap();
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        std::fs::write(staged.path(), b"alignment").unwrap();
        std::fs::write(staged.staged_index.0.as_ref().unwrap(), b"index").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 1, output_records: 1, runs_written: 0 };
        let err = staged.finish(&stats).unwrap_err();
        assert!(err.to_string().contains("same file"), "{err:#}");
        assert_eq!(std::fs::read(&index).unwrap(), b"previous");
        assert!(out.is_symlink());
    }

    /// A symlink destination remains supported when its sidecar is distinct.
    #[cfg(unix)]
    #[rstest]
    #[case::bam("out.bam")]
    #[case::cram("out.cram")]
    fn a_distinct_symlink_destination_is_published(#[case] name: &str) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join(name);
        let target = dir.path().join("alignment");
        std::fs::write(&target, b"previous").unwrap();
        std::os::unix::fs::symlink("alignment", &out).unwrap();
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        std::fs::write(staged.path(), b"alignment").unwrap();
        std::fs::write(staged.staged_index.0.as_ref().unwrap(), b"index").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 1, output_records: 1, runs_written: 0 };
        staged.finish(&stats).unwrap();
        assert_eq!(std::fs::read(&target).unwrap(), b"alignment");
        assert_eq!(std::fs::read(destination_index(&out)).unwrap(), b"index");
        assert!(out.is_symlink());
    }

    /// Library sorting shares the command's final-sidecar input protection.
    #[rstest]
    #[case::bam("out.bam")]
    #[cfg_attr(feature = "cram", case::cram("out.cram"))]
    fn library_sort_rejects_input_at_the_final_index(#[case] name: &str) {
        let dir = tempfile::tempdir().unwrap();
        let output = dir.path().join(name);
        let input = destination_index(&output);
        fgumi_bam_io::create_raw_bam_writer(&input, &noodles::sam::Header::default(), 1, 1)
            .unwrap()
            .finish()
            .unwrap();
        let before = std::fs::read(&input).unwrap();
        let config = crate::sort::SortConfig {
            input: input.clone(),
            output: output.clone(),
            order: crate::commands::sort::SortOrderArg::Coordinate,
            threads: 1,
            max_memory: Some(64 << 20),
            tmp_dirs: vec![],
            compression: 1,
            write_index: true,
            key_types: fgumi_sort::KeyTypesSpec::Auto,
        };
        let err = crate::sort::sort_bam(&config).unwrap_err();
        assert!(err.to_string().contains("same file"), "{err:#}");
        assert_eq!(std::fs::read(input).unwrap(), before);
        assert!(!output.exists());
    }

    /// An index for stdout is refused, naming the index the name selects.
    #[test]
    fn an_index_for_stdout_is_refused() {
        let err = StagedSortOutput::create(Path::new("-"), true, "sort").err().unwrap();
        assert_eq!(err.to_string(), "a BAI index needs a file output, not stdout");
    }

    /// A count mismatch publishes nothing: the staged BAM and BAI are removed
    /// and an existing destination keeps its bytes. Catches: a short output
    /// published (the retired engine's `enforce_record_count`).
    #[test]
    fn a_record_count_mismatch_publishes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        std::fs::write(&out, b"previous").unwrap();
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        let (bam, bai) =
            (staged.path().to_path_buf(), fgumi_bam_io::bai_sidecar_path(staged.path()));
        std::fs::write(&bam, b"short").unwrap();
        std::fs::write(&bai, b"index").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 10, output_records: 9, runs_written: 0 };
        let err = staged.finish(&stats).unwrap_err();
        assert!(err.to_string().contains("read 10 but wrote 9"), "{err:#}");
        assert_eq!(std::fs::read(&out).unwrap(), b"previous", "the destination is untouched");
        assert!(!bam.exists() && !bai.exists(), "the staged files are removed");
        assert!(!fgumi_bam_io::bai_sidecar_path(&out).exists());
    }

    /// A good run publishes the BAM and its index under the destination's
    /// names. Catches: the index left at the staged name.
    #[test]
    fn a_complete_run_publishes_the_bam_and_its_index() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        assert!(matches!(staged.sink(), SinkSpec::BamWithIndex(_)));
        std::fs::write(staged.path(), b"bam").unwrap();
        std::fs::write(fgumi_bam_io::bai_sidecar_path(staged.path()), b"bai").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 3, output_records: 3, runs_written: 0 };
        staged.finish(&stats).unwrap();
        assert_eq!(std::fs::read(&out).unwrap(), b"bam");
        assert_eq!(std::fs::read(fgumi_bam_io::bai_sidecar_path(&out)).unwrap(), b"bai");
        let leftovers: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .filter_map(Result::ok)
            .filter(|e| e.file_name().to_string_lossy().starts_with(".fgumi-"))
            .collect();
        assert!(leftovers.is_empty(), "{leftovers:?}");
    }

    /// An index that fails to publish leaves the new BAM with no index, not
    /// beside the previous run's index (whose offsets point into the old
    /// BAM). The staged BAI is missing here, so its rename fails.
    #[test]
    fn a_failed_index_publish_leaves_no_stale_index() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let dest_bai = fgumi_bam_io::bai_sidecar_path(&out);
        std::fs::write(&out, b"old bam").unwrap();
        std::fs::write(&dest_bai, b"old bai").unwrap();
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        std::fs::write(staged.path(), b"new bam").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 1, output_records: 1, runs_written: 0 };
        let err = staged.finish(&stats).unwrap_err();
        assert!(err.to_string().contains("failed to publish the index"), "{err:#}");
        assert_eq!(std::fs::read(&out).unwrap(), b"new bam");
        assert!(!dest_bai.exists(), "the old BAM's index must not survive beside the new BAM");
    }

    /// An old index that cannot be removed (here a non-empty directory at
    /// its path) fails the publish before the BAM is touched; a missing old
    /// index is not an error (`a_complete_run_publishes_the_bam_and_its_index`).
    #[test]
    fn an_unremovable_old_index_publishes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let dest_bai = fgumi_bam_io::bai_sidecar_path(&out);
        std::fs::write(&out, b"old bam").unwrap();
        std::fs::create_dir(&dest_bai).unwrap();
        std::fs::write(dest_bai.join("keep"), b"x").unwrap();
        let staged = StagedSortOutput::create(&out, true, "sort").unwrap();
        std::fs::write(staged.path(), b"new bam").unwrap();
        std::fs::write(fgumi_bam_io::bai_sidecar_path(staged.path()), b"new bai").unwrap();
        let stats = fgumi_sort::SortStats { total_records: 1, output_records: 1, runs_written: 0 };
        let err = staged.finish(&stats).unwrap_err();
        assert!(err.to_string().contains("failed to remove the old index"), "{err:#}");
        assert_eq!(std::fs::read(&out).unwrap(), b"old bam", "the BAM is not replaced");
    }
}

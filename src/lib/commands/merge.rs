//! Merge pre-sorted BAM files into a single sorted BAM.
//!
//! Performs a k-way merge of BAM files that are already sorted in the same
//! order, producing a single merged output that preserves the sort order.
//!
//! Similar to `samtools merge`, but supports template-coordinate order and
//! uses the same high-performance merge infrastructure as `fgumi sort`.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use crate::logging::OperationTimer;
use crate::sam::SamTag;
use crate::validation::validate_file_exists;
use anyhow::{Context as _, Result, bail};
use bstr::{BStr, BString};
use clap::Parser;
#[cfg(test)]
use fgumi_bam_io::create_bam_reader;
use fgumi_bam_io::header::{suffixed_id, with_renamed_reference};
use indexmap::IndexMap;
use log::{info, warn};
use noodles::sam::Header;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::program::tag as program_tag;
use noodles::sam::header::record::value::map::read_group::tag as read_group_tag;
use noodles::sam::header::record::value::map::{Program, ReadGroup};
use parking_lot::Mutex;

use crate::commands::command::Command;
use crate::commands::sort::SortOrderArg;

/// Merge pre-sorted BAM files.
///
/// Performs a k-way merge of multiple BAM files that are already sorted in
/// the same order, similar to `samtools merge`. Input files must all be
/// sorted in the specified order.
#[derive(Debug, Parser)]
#[command(
    name = "merge",
    about = "\x1b[38;5;72m[ALIGNMENT]\x1b[0m      \x1b[36mMerge pre-sorted BAM files into a single sorted BAM\x1b[0m",
    long_about = r#"
Merge pre-sorted BAM files into a single sorted BAM.

Performs a k-way merge of multiple BAM files that are already sorted in the
same order, producing a single merged output that preserves the sort order.
Similar to `samtools merge`, but supports template-coordinate order.

Input files must all be sorted in the specified sort order.

@RG and @PG records from all inputs are combined. A record that appears with
identical content in several inputs is written once; records count as identical
only if the @PG their `PP` (@PG) or `PG` (@RG) names is identical too. When
inputs reuse an ID for different records (e.g. read group `A` with different
libraries), each distinct later record is written under a fresh ID (`A.1`,
`A.2`, ...), and the `RG`/`PG` tags on that input's reads, the `PP` of its @PG
records and the `PG` of its @RG records are rewritten to match, so every read
keeps its own read group and program. Each rename is logged. Unlike `samtools
merge`, identical records are combined without `-c`/`-p`, and fresh IDs are
deterministic. The output gets one @PG for this merge, chained to the last
input's program chain; `samtools merge` adds one per input chain.

EXAMPLES:

  # Merge coordinate-sorted BAMs
  fgumi merge -o merged.bam sorted1.bam sorted2.bam sorted3.bam

  # Merge template-coordinate sorted BAMs
  fgumi merge -o merged.bam --order template-coordinate tc1.bam tc2.bam

  # Merge from a file listing input BAMs (one per line)
  fgumi merge -o merged.bam -b input_list.txt --order queryname

  # Merge with multiple threads
  fgumi merge -o merged.bam -@ 4 sorted1.bam sorted2.bam

"#
)]
pub struct Merge {
    /// Include hard clips in template-coordinate endpoints (default: soft clips only).
    /// Use the same setting when producing `tc` tags, sorting, grouping and collecting metrics.
    #[arg(long = "include-hard-clips", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_hard_clips: bool,

    /// Output BAM or CRAM file (CRAM requires a build with `--features cram`).
    #[arg(short = 'o', long = "output")]
    pub output: PathBuf,

    /// Input BAM files to merge (positional).
    #[arg(required_unless_present = "input_list")]
    pub inputs: Vec<PathBuf>,

    /// File containing a list of input BAM paths, one per line.
    ///
    /// Can be combined with positional inputs.
    #[arg(short = 'b', long = "input-list")]
    pub input_list: Option<PathBuf>,

    /// Sort order of the input files.
    #[arg(long = "order", default_value = "template-coordinate", value_parser = SortOrderArg::parse)]
    pub order: SortOrderArg,

    /// Number of threads that compress the output.
    ///
    /// The merge adds one worker per input, at most this many, that reads and
    /// decompresses the inputs while the output is compressed, so it runs
    /// `--threads` + min(inputs, `--threads`) workers (two at the default) plus
    /// the merge thread. The merge's read-ahead is sized from `--threads`.
    /// Each input that is not a regular BGZF file (a pipe, FIFO, process
    /// substitution, SAM or gzip) also gets a thread of its own that drains it
    /// into a buffer of about 4 MiB as its producer writes, so a producer
    /// feeding several inputs at once (`tee`) is held back by the merge's
    /// reading order only once one input runs that far, plus its read-ahead,
    /// ahead of the others.
    #[arg(short = '@', short_alias = 't', long = "threads", default_value = "1")]
    pub threads: usize,

    /// Deadlock watchdog (`--deadlock-timeout`).
    #[command(flatten)]
    pub deadlock: crate::commands::common::DeadlockTimeoutOptions,

    /// Compression level for output BAM (1-12).
    ///
    /// Level 1 is fastest with larger files.
    /// Level 6 (default) balances speed and file size.
    /// Level 12 produces smallest files but is slowest.
    #[arg(long = "compression-level", default_value_t = 6)]
    pub compression_level: u32,
}

impl Command for Merge {
    fn execute(&self, command_line: &str) -> Result<()> {
        fgumi_bam_io::validate_alignment_output(&self.output)?;
        if self.include_hard_clips && self.order != SortOrderArg::TemplateCoordinate {
            bail!("--include-hard-clips requires --order template-coordinate");
        }
        let clipping_policy =
            crate::commands::common::molecular_clipping_policy(self.include_hard_clips);

        let mut input_paths: Vec<PathBuf> = self.inputs.clone();

        if let Some(ref list_path) = self.input_list {
            validate_file_exists(list_path, "Input list")?;
            let contents = std::fs::read_to_string(list_path)?;
            for line in contents.lines() {
                let line = line.trim();
                if !line.is_empty() && !line.starts_with('#') {
                    input_paths.push(PathBuf::from(line));
                }
            }
        }

        if input_paths.is_empty() {
            bail!("No input files specified");
        }

        for path in &input_paths {
            validate_file_exists(path, "Input BAM")?;
        }

        // Check output doesn't alias any input
        if let Ok(output_canon) = std::fs::canonicalize(&self.output) {
            for path in &input_paths {
                if let Ok(input_canon) = std::fs::canonicalize(path)
                    && output_canon == input_canon
                {
                    bail!(
                        "Output file '{}' is the same as input file '{}'",
                        self.output.display(),
                        path.display()
                    );
                }
            }
        }

        let cell_tag = crate::commands::sort::parse_cell_tag(self.order)?;

        let timer = OperationTimer::new("Merging BAMs");

        info!("Starting Merge");
        info!("Inputs: {} files", input_paths.len());
        for path in &input_paths {
            info!("  {}", path.display());
        }
        info!("Output: {}", self.output.display());
        info!("Sort order: {:?}", self.order);
        if let Some(ct) = cell_tag {
            let ct_bytes = *ct;
            info!("Cell tag: {}{}", ct_bytes[0] as char, ct_bytes[1] as char);
        }

        // Warn before opening anything: the inputs stay open for the whole
        // merge, so an over-budget merge fails inside the open loop below, and
        // this is the explanation for that failure.
        if !fgumi_sort::fits_nofile_budget(fgumi_sort::soft_nofile(), input_paths.len()) {
            warn!("{}", fd_budget_warning(input_paths.len()));
        }
        // Open every input once: a file positionally, a stream (pipe, FIFO,
        // process substitution) sequentially, its header parsed through the
        // source so the bytes the parse consumes are replayed to the merge.
        // A stream is opened and drained on a thread of its own, and every
        // stream's header is parsed at once: one producer may feed several
        // of them (`tee`), opening each FIFO in turn (in its own order, not
        // ours) and writing to none until all are open, then writing to each
        // in turn, so no stream's open or header may wait on another's.
        reject_repeated_streams(&input_paths)?;
        let pending = input_paths
            .iter()
            .map(|path| open_merge_input(path))
            .collect::<Result<Vec<OpenedInput>>>()?;
        // Watch the streams from now (their headers can stall too) until the
        // merge returns, when the guard is dropped.
        let _stall_watch = CoupledStallWatch::start(
            input_paths
                .iter()
                .zip(&pending)
                .filter_map(|(path, input)| match input {
                    OpenedInput::Stream(source) => {
                        Some((path.clone(), std::sync::Arc::clone(source)))
                    }
                    OpenedInput::File(_) => None,
                })
                .collect(),
        );
        // Each stream's header is parsed on a thread of its own, and the
        // first failure, from any input, is reported at once rather than after
        // a header whose producer may never write (that thread is abandoned).
        let n = input_paths.len();
        let mut slots: Vec<Option<(fgumi_pipeline_io::sort::MergeInput, Header)>> =
            (0..n).map(|_| None).collect();
        let (tx, rx) = std::sync::mpsc::channel();
        let mut threads = 0usize;
        for (i, (path, input)) in input_paths.iter().zip(pending).enumerate() {
            match input {
                OpenedInput::File(opened) => slots[i] = Some(*opened),
                OpenedInput::Stream(source) => {
                    let (tx, name) = (tx.clone(), path.clone());
                    std::thread::Builder::new()
                        .name("fgumi-merge-header".to_string())
                        .spawn(move || {
                            let result =
                                catch_header_panic(&name, || read_stream_header(&name, source));
                            let _ = tx.send((i, result));
                        })
                        .with_context(|| {
                            format!(
                                "cannot start a thread to read the header of {}",
                                path.display()
                            )
                        })?;
                    threads += 1;
                }
            }
        }
        drop(tx);
        for _ in 0..threads {
            // Every thread sends, a panic included (`catch_header_panic`), so
            // the channel closes early only if a thread died outside it.
            let (i, result) = rx
                .recv()
                .map_err(|_| anyhow::anyhow!("a header reader exited without a result"))?;
            slots[i] = Some(result?);
        }
        let mut opened = Vec::with_capacity(n);
        let mut headers = Vec::with_capacity(n);
        for (input, header) in slots.into_iter().map(|s| s.expect("every header was read")) {
            opened.push(input);
            headers.push(header);
        }

        if self.order == SortOrderArg::TemplateCoordinate {
            for header in &headers {
                crate::commands::common::require_matching_clipping_policy(header, clipping_policy)?;
            }
        }

        // Merge the headers (also validates each input's declared sort order
        // against --order; MERGE3-01 fast check).
        let MergedHeader { header, input_renames } =
            merge_headers_from(&input_paths, headers, self.order)?;
        log_renames(&input_paths, &input_renames);
        // Record this merge with one @PG, as every fgumi command does, chained to the last
        // program chain end in merged-header order, which is the last input's when inputs
        // carry separate chains. `samtools merge` instead adds one @PG per chain end; fgumi
        // adds one per command (see `fgumi_bam_io::header::add_pg_record`).
        let header = crate::commands::common::add_pg_record(header, command_line)?;
        let rewriter = std::sync::Arc::new(Mutex::new(ReadTagRewriter::new(
            input_paths.clone(),
            input_renames,
        )));
        let rewrite: Option<fgumi_sort::RecordRewrite> = rewriter.lock().any_renames.then(|| {
            let rewriter = std::sync::Arc::clone(&rewriter);
            std::sync::Arc::new(move |input: u32, record: &mut Vec<u8>| {
                rewriter.lock().rewrite(input as usize, record);
            }) as fgumi_sort::RecordRewrite
        });

        let order: fgumi_sort::SortOrder = self.order.into();
        let template_ctx = (order == fgumi_sort::SortOrder::TemplateCoordinate).then(|| {
            fgumi_sort::TemplateKeySeed::from_header(
                &header,
                cell_tag,
                fgumi_sort::KeyTypesSpec::Full,
                clipping_policy,
            )
            .merge_context()
        });
        let output_header = fgumi_sort::create_output_header(order, &header, clipping_policy);

        // Stage the output; it replaces the destination only once the merge
        // has succeeded, so a failed merge leaves no partial output. The
        // termination scope, opened first and so dropped after the staged
        // file, lets a termination signal remove it rather than leave it.
        let _termination_scope = crate::termination::scope();
        let target = fgumi_sort::MergeOutputTarget::create(&self.output)?;
        let stats_slot = std::sync::Arc::new(parking_lot::Mutex::new(None));
        let built = crate::pipeline::chains::build_merge(crate::pipeline::chains::MergeSpec {
            inputs: opened,
            header: output_header,
            order,
            order_name: self.order.flag_value(),
            template_ctx,
            rewrite,
            output: target.path().to_path_buf(),
            output_name: self.output.clone(),
            compression: self.compression_level,
            threads: self.threads,
            deadlock_timeout_secs: self.deadlock.deadlock_timeout,
            stats_slot: std::sync::Arc::clone(&stats_slot),
        })?;
        built.run()?;
        // A request that landed after the run finished: publish nothing.
        crate::termination::check()?;
        target.persist()?;
        rewriter.lock().log_undeclared_summary();
        let records_merged = stats_slot.lock().as_ref().map_or(0, |s| s.output_records);

        info!("=== Summary ===");
        info!("Records merged: {records_merged}");
        info!("Output: {}", self.output.display());

        timer.log_completion(records_merged);
        Ok(())
    }
}

/// One merge input, opened once: a regular BGZF file read positionally, its
/// header already parsed, or a stream (pipe, FIFO, process substitution) or
/// SAM / plain-gzip file, read in order through a
/// [`SequentialSource`](fgumi_bam_io::pread::SequentialSource) whose pump is
/// already opening and draining it, its header still to parse
/// ([`read_stream_header`]).
enum OpenedInput {
    /// A regular BGZF file and its header (boxed: a parsed header is large).
    File(Box<(fgumi_pipeline_io::sort::MergeInput, Header)>),
    /// A stream, its pump already opening and draining it.
    Stream(std::sync::Arc<fgumi_bam_io::pread::SequentialSource>),
}

/// Run one header reader, turning a panic into an error naming its input. Its
/// thread must always send a result: the merge waits on the channel, and while
/// another reader's producer stalls that wait would never end.
fn catch_header_panic<T>(path: &Path, read: impl FnOnce() -> Result<T>) -> Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(read)).map_err(|payload| {
        let cause = fgumi_bam_io::panic_message(payload.as_ref(), "unknown cause");
        anyhow::anyhow!("the header reader of {} panicked: {cause}", path.display())
    })?
}

/// A stream input and its header, parsed through the source, whose prefix the
/// source then replays to the merge. When the parse fails because the stream
/// itself failed (it could not be opened, was empty, was neither BAM nor SAM,
/// or its producer broke it), that error is reported as is: it names the
/// input and the cause, which a header-parse error would hide.
fn read_stream_header(
    path: &Path,
    source: std::sync::Arc<fgumi_bam_io::pread::SequentialSource>,
) -> Result<(fgumi_pipeline_io::sort::MergeInput, Header)> {
    let header = match noodles::bam::io::Reader::new(source.header_reader()).read_header() {
        Ok(header) => header,
        Err(parse) => {
            if let Some(stream) = source.stream_error() {
                return Err(anyhow::Error::new(stream));
            }
            return Err(anyhow::Error::new(parse)
                .context(format!("Failed to read header from: {}", path.display())));
        }
    };
    let input = fgumi_pipeline_io::sort::MergeInput {
        path: path.to_path_buf(),
        prefix_len: Some(source.prefix_len()),
        source,
        len: None,
    };
    Ok((input, header))
}

/// Open one merge input. A regular BGZF file is read positionally and its
/// header parsed now (reading a file waits on no producer). Anything else —
/// a stream, or a SAM / plain-gzip file — becomes a
/// [`SequentialSource`](fgumi_bam_io::pread::SequentialSource), whose pump
/// thread opens it (a FIFO's open waits for its writer), normalizes it to BGZF
/// (classifying it reads its first bytes) and drains it from then on; this
/// returns without waiting for any of that. The classification is the one
/// every positional reader applies ([`fgumi_bam_io::pread::open_seekable_bgzf`]),
/// and it opens nothing that is not a regular file.
fn open_merge_input(path: &Path) -> Result<OpenedInput> {
    use fgumi_bam_io::pread::{SeekableInput, SequentialSource, open_seekable_bgzf};
    use std::sync::Arc;
    let opened = open_seekable_bgzf(path)
        .with_context(|| format!("failed to open merge input {}", path.display()))?;
    if let SeekableInput::Bgzf { file, len } = opened {
        // The header is parsed through the same handle; the merge then reads
        // the file positionally, so the cursor this leaves does not matter.
        let header = noodles::bam::io::Reader::new(&file)
            .read_header()
            .with_context(|| format!("Failed to read header from: {}", path.display()))?;
        let input = fgumi_pipeline_io::sort::MergeInput {
            path: path.to_path_buf(),
            source: Arc::new(file),
            len: Some(len),
            prefix_len: None,
        };
        return Ok(OpenedInput::File(Box::new((input, header))));
    }
    let source = SequentialSource::open_normalized(path)
        .with_context(|| format!("failed to open merge input {}", path.display()))?;
    Ok(OpenedInput::Stream(Arc::new(source)))
}

/// Fail if a stream input (anything but a regular file, which is read
/// positionally and may be listed twice) is listed more than once: a stream
/// can be read only once, and two readers would split its bytes between them.
/// The stdin aliases (`-`, `/dev/stdin`) are one stream.
fn reject_repeated_streams(paths: &[PathBuf]) -> Result<()> {
    let mut seen: HashMap<PathBuf, &Path> = HashMap::new();
    for path in paths {
        let stdin = fgumi_bam_io::is_stdin_path(path);
        if !stdin && std::fs::metadata(path).is_ok_and(|m| m.is_file()) {
            continue;
        }
        let key = if stdin {
            PathBuf::from("/dev/stdin")
        } else {
            std::fs::canonicalize(path).unwrap_or_else(|_| path.clone())
        };
        if let Some(first) = seen.insert(key, path) {
            bail!(
                "Merge input {} is listed more than once (as {} and {}): it is a stream, which \
                 can be read only once",
                path.display(),
                first.display(),
                path.display()
            );
        }
    }
    Ok(())
}

/// How long one stream input must stay backlogged while another is starved
/// before [`CoupledStallWatch`] warns.
const COUPLED_STALL_WARN_AFTER: std::time::Duration = std::time::Duration::from_secs(30);

/// Tracks whether some stream input has stayed backlogged (its buffer full,
/// so its producer is blocked) while another has stayed starved (nothing to
/// read), sample after sample, for [`COUPLED_STALL_WARN_AFTER`]. That is the
/// shape of a coupled producer that has run one input further ahead of the
/// merge than the merge buffers: it is blocked writing the backlogged input,
/// so it never writes the starved one the merge is waiting on.
#[derive(Debug, Default)]
struct StallWatch {
    /// The (backlogged, starved) pair seen at every sample since `.1`.
    current: Option<((usize, usize), std::time::Instant)>,
    /// A warning was given (once per merge).
    warned: bool,
}

impl StallWatch {
    /// Observe one sample of each stream's `(backlogged, starved)` state at
    /// `now`; returns the pair to warn about, once, when the same pair has
    /// held at every sample for `after`.
    fn observe(
        &mut self,
        now: std::time::Instant,
        states: &[(bool, bool)],
        after: std::time::Duration,
    ) -> Option<(usize, usize)> {
        let full = states.iter().position(|&(backlogged, _)| backlogged);
        let empty = states.iter().position(|&(_, starved)| starved);
        let pair = full.zip(empty);
        match (pair, self.current) {
            (None, _) => self.current = None,
            (Some(p), Some((q, _))) if p == q => {}
            (Some(p), _) => self.current = Some((p, now)),
        }
        match self.current {
            Some((p, since)) if !self.warned && now.duration_since(since) >= after => {
                self.warned = true;
                Some(p)
            }
            _ => None,
        }
    }
}

/// While alive, samples the stream inputs once a second on a thread of its
/// own and warns, once, if one stays backlogged while another stays starved
/// for [`COUPLED_STALL_WARN_AFTER`] ([`StallWatch`]): a merge that has stopped
/// because a producer writing several of its inputs is blocked on one it is
/// far ahead on would otherwise wait forever without a word. Advisory only;
/// nothing is interrupted. Dropping it stops and joins the thread.
struct CoupledStallWatch {
    stop: Option<std::sync::mpsc::Sender<()>>,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl CoupledStallWatch {
    /// Watch `streams` (path, source); a no-op for fewer than two, or if the
    /// thread cannot be started (that only costs the warning).
    fn start(
        streams: Vec<(PathBuf, std::sync::Arc<fgumi_bam_io::pread::SequentialSource>)>,
    ) -> Self {
        if streams.len() < 2 {
            return Self { stop: None, thread: None };
        }
        let (stop, stopped) = std::sync::mpsc::channel::<()>();
        let thread = std::thread::Builder::new()
            .name("fgumi-merge-stall-watch".to_string())
            .spawn(move || {
                let mut watch = StallWatch::default();
                while let Err(std::sync::mpsc::RecvTimeoutError::Timeout) =
                    stopped.recv_timeout(std::time::Duration::from_secs(1))
                {
                    let states: Vec<(bool, bool)> =
                        streams.iter().map(|(_, s)| (s.is_backlogged(), s.is_starved())).collect();
                    if let Some((full, empty)) =
                        watch.observe(std::time::Instant::now(), &states, COUPLED_STALL_WARN_AFTER)
                    {
                        warn!("{}", coupled_stall_warning(&streams[full].0, &streams[empty].0));
                    }
                }
            })
            .ok();
        Self { stop: Some(stop), thread }
    }
}

impl Drop for CoupledStallWatch {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// The warning for a stream input `full` that has been backlogged while
/// `empty` has been starved for [`COUPLED_STALL_WARN_AFTER`].
fn coupled_stall_warning(full: &Path, empty: &Path) -> String {
    format!(
        "Merge input {} has had a full buffer, and input {} nothing to read, for {} s: if one \
         producer writes both (tee, a demultiplexer), it is blocked writing the first and the \
         merge cannot continue. The merge drains each input only about 4 MiB, plus its \
         read-ahead, ahead of the others in merge order.",
        full.display(),
        empty.display(),
        COUPLED_STALL_WARN_AFTER.as_secs()
    )
}

/// The warning for a merge whose inputs exceed the open-file budget.
fn fd_budget_warning(num_inputs: usize) -> String {
    let budget = fgumi_sort::soft_nofile().map_or_else(
        || "unknown".to_string(),
        |soft| soft.saturating_sub(fgumi_sort::FD_RESERVE).to_string(),
    );
    format!(
        "Merging {num_inputs} inputs opens {num_inputs} files at once, which exceeds this \
         process's open file budget of about {budget}. Raise it with `ulimit -n`, or merge in \
         stages, if this fails with \"Too many open files\"."
    )
}

/// A BAM header's *declared* sort order, as far as merge validation cares.
///
/// `classify_declared_order` returns `None` when the header asserts no usable
/// order (`SO` absent, or `SO:unsorted` without the template-coordinate
/// sub-sort). Those inputs pass the fast header check and are instead verified
/// record-by-record during the merge (the streaming monotonicity check).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DeclaredOrder {
    Coordinate,
    Queryname,
    TemplateCoordinate,
}

impl DeclaredOrder {
    fn as_str(self) -> &'static str {
        match self {
            DeclaredOrder::Coordinate => "coordinate",
            DeclaredOrder::Queryname => "queryname",
            DeclaredOrder::TemplateCoordinate => "template-coordinate",
        }
    }
}

/// Classifies a header's declared sort order for merge-input validation.
fn classify_declared_order(header: &Header) -> Option<DeclaredOrder> {
    use noodles::sam::header::record::value::map::header::sort_order::{COORDINATE, QUERY_NAME};
    if fgumi_sam::is_template_coordinate_sorted(header) {
        Some(DeclaredOrder::TemplateCoordinate)
    } else if fgumi_sam::is_sorted(header, COORDINATE) {
        Some(DeclaredOrder::Coordinate)
    } else if fgumi_sam::is_sorted(header, QUERY_NAME) {
        Some(DeclaredOrder::Queryname)
    } else {
        None
    }
}

/// The declared order an input must carry to be compatible with merge `order`.
fn expected_declared_order(order: SortOrderArg) -> DeclaredOrder {
    match order {
        SortOrderArg::Coordinate => DeclaredOrder::Coordinate,
        SortOrderArg::Queryname | SortOrderArg::QuerynameNatural => DeclaredOrder::Queryname,
        SortOrderArg::TemplateCoordinate => DeclaredOrder::TemplateCoordinate,
    }
}

/// MERGE3-01 (fast header check): reject an input whose header *declares* a sort
/// order that conflicts with the requested merge `order`.
///
/// The k-way merge only yields globally-sorted output if every input is already
/// sorted in `order`; a coordinate-sorted BAM fed to the default
/// `--order template-coordinate` merge (or any declared mismatch) silently
/// corrupts the output with a success exit. This catches the common footgun
/// before any records are read. Inputs that declare no usable order pass here
/// and are verified record-by-record during the merge instead.
///
/// # Errors
///
/// Returns an error if the header declares an order that conflicts with `order`.
fn check_input_declared_order(header: &Header, order: SortOrderArg, source: &str) -> Result<()> {
    let expected = expected_declared_order(order);
    if let Some(declared) = classify_declared_order(header)
        && declared != expected
    {
        // `{source}` names the input for identification only; the remediation
        // command uses a `<input>` placeholder (matching the streaming-verify
        // error) so a path with shell metacharacters can't turn the
        // copy-pasteable hint into something unexpected.
        bail!(
            "Input '{source}' is sorted by {declared} but merge was asked for --order \
                 {requested}. Every input must already be sorted in the merge order, or the \
                 k-way merge silently corrupts the output.\n\nEither merge in the inputs' \
                 existing order:\n  fgumi merge --order {declared} ...\nor sort the inputs to \
                 {requested} first:\n  fgumi sort -i <input> -o sorted.bam --order {requested}",
            declared = declared.as_str(),
            requested = order.flag_value(),
        );
    }
    Ok(())
}

/// The merged output header, and how each input's IDs map into it.
#[derive(Debug)]
struct MergedHeader {
    header: Header,
    /// One entry per input, in input order.
    input_renames: Vec<InputIdRenames>,
}

/// The @RG and @PG IDs one input's records are written under in the merged header,
/// for the IDs that changed, plus the IDs that input's header declares.
#[derive(Debug, Default)]
struct InputIdRenames {
    read_groups: HashMap<BString, BString>,
    programs: HashMap<BString, BString>,
    declared_read_groups: HashSet<BString>,
    declared_programs: HashSet<BString>,
}

impl InputIdRenames {
    /// Whether no ID of this input was renamed, so its reads pass through unchanged.
    fn is_empty(&self) -> bool {
        self.read_groups.is_empty() && self.programs.is_empty()
    }
}

/// Merge headers from multiple BAM files.
///
/// Uses the first input's reference sequences and header line as the base.
/// Combines read groups and program records from all inputs, in input order: a
/// record with the same ID and content as one already written is written once,
/// and a record whose ID is already used for different content is written under a
/// fresh ID (see [`merge_records`]). Returns, per input, the IDs that were renamed,
/// so its reads can be rewritten to follow them. Validates that all inputs share the
/// same reference sequences (names and order) and that each input's declared sort
/// order is compatible with `order` (MERGE3-01 fast check).
#[cfg(test)]
fn merge_headers(input_paths: &[PathBuf], order: SortOrderArg) -> Result<MergedHeader> {
    // Read all headers once (raw reader; records aren't consumed here).
    let headers: Vec<Header> = input_paths
        .iter()
        .map(|path| {
            let (_, header) = fgumi_bam_io::create_raw_bam_reader(path, 1)?;
            Ok(header)
        })
        .collect::<Result<Vec<_>>>()?;
    merge_headers_from(input_paths, headers, order)
}

/// `merge_headers` over headers the caller already read (one per input,
/// in input order).
fn merge_headers_from(
    input_paths: &[PathBuf],
    headers: Vec<Header>,
    order: SortOrderArg,
) -> Result<MergedHeader> {
    if input_paths.is_empty() {
        bail!("No input files to merge headers from");
    }

    // MERGE3-01: reject any input whose declared order conflicts with the merge
    // order (validated for every input, including the single-input case, since
    // the output header is stamped with the requested order regardless).
    for (path, header) in input_paths.iter().zip(headers.iter()) {
        check_input_declared_order(header, order, &path.display().to_string())?;
    }

    let first_header = &headers[0];
    let tc_policy = crate::commands::common::validated_tc_tag_policy(first_header)?;
    for (path, header) in input_paths.iter().zip(&headers).skip(1) {
        let policy = crate::commands::common::validated_tc_tag_policy(header)?;
        if policy != tc_policy {
            bail!(
                "Incompatible tc tag provenance in {}: all merge inputs must have the same recognized @HD tc policy, or all omit it. Rerun fgumi zipper consistently; a known declaration cannot certify unversioned tags.",
                path.display()
            );
        }
    }

    if headers.len() == 1 {
        return Ok(MergedHeader {
            header: first_header.clone(),
            input_renames: vec![InputIdRenames::default()],
        });
    }

    // Verify reference sequences match across all inputs
    let first_refs = first_header.reference_sequences();
    for (i, (path, header)) in input_paths[1..].iter().zip(headers[1..].iter()).enumerate() {
        let other_refs = header.reference_sequences();
        if first_refs.len() != other_refs.len() {
            bail!(
                "Reference sequence count mismatch: {} has {} references, {} has {}",
                input_paths[0].display(),
                first_refs.len(),
                path.display(),
                other_refs.len()
            );
        }
        for ((name1, _), (name2, _)) in first_refs.iter().zip(other_refs.iter()) {
            if name1 != name2 {
                bail!(
                    "Reference sequence mismatch at input {}: '{}' has '{}', '{}' has '{}'",
                    i + 2,
                    input_paths[0].display(),
                    String::from_utf8_lossy(name1.as_ref()),
                    path.display(),
                    String::from_utf8_lossy(name2.as_ref()),
                );
            }
        }
    }

    let mut builder = Header::builder();

    // Reference sequences from first input
    for (name, seq) in first_header.reference_sequences() {
        builder = builder.add_reference_sequence(name.clone(), seq.clone());
    }

    // Header line from first input
    if let Some(hdr) = first_header.header() {
        builder = builder.set_header(hdr.clone());
    }

    // Fresh IDs avoid every ID declared by any input, so a later input's own ID can
    // never collide with one generated for an earlier input.
    let mut reserved_read_group_ids: HashSet<BString> =
        headers.iter().flat_map(|h| h.read_groups().keys().cloned()).collect();
    let mut reserved_program_ids: HashSet<BString> =
        headers.iter().flat_map(|h| h.programs().as_ref().keys().cloned()).collect();

    let mut read_groups: IndexMap<BString, Map<ReadGroup>> = IndexMap::new();
    let mut programs: IndexMap<BString, Map<Program>> = IndexMap::new();
    let mut minted_read_group_ids = MintedIds::new();
    let mut minted_program_ids = MintedIds::new();
    let mut input_renames = Vec::with_capacity(headers.len());
    for header in &headers {
        let input_programs: Vec<(&BString, &Map<Program>)> =
            header.programs().as_ref().iter().collect();
        let program_renames = merge_records(
            &input_programs,
            &mut programs,
            &mut minted_program_ids,
            &mut reserved_program_ids,
            |pg, renames| with_renamed_reference(pg, program_tag::PREVIOUS_PROGRAM_ID, renames),
        );
        let input_read_groups: Vec<(&BString, &Map<ReadGroup>)> =
            header.read_groups().iter().collect();
        let read_group_renames = merge_records(
            &input_read_groups,
            &mut read_groups,
            &mut minted_read_group_ids,
            &mut reserved_read_group_ids,
            |rg, _| with_renamed_reference(rg, read_group_tag::PROGRAM, &program_renames),
        );
        input_renames.push(InputIdRenames {
            read_groups: read_group_renames,
            programs: program_renames,
            declared_read_groups: header.read_groups().keys().cloned().collect(),
            declared_programs: header.programs().as_ref().keys().cloned().collect(),
        });
    }
    for (id, rg) in read_groups {
        builder = builder.add_read_group(id, rg);
    }
    for (id, pg) in programs {
        builder = builder.add_program(id, pg);
    }

    // Comments from first input only (matching samtools behavior)
    for comment in first_header.comments() {
        builder = builder.add_comment(comment.clone());
    }

    Ok(MergedHeader { header: builder.build(), input_renames })
}

/// For each original @RG/@PG ID, the fresh IDs earlier inputs' records were written
/// under, so a later input holding the same record can reuse one instead of minting
/// another.
type MintedIds = HashMap<BString, Vec<BString>>;

/// Adds one input's @RG or @PG records to the merged `output` records, and returns the
/// IDs it renamed.
///
/// `translate` rewrites a record's cross-references (`PP` for @PG, `PG` for @RG) through
/// this input's renames. A record whose translated content equals the output record with
/// its ID is combined with it. Otherwise, if its ID is already used in `output`, it is
/// combined with an identical record an earlier input wrote under a fresh ID minted from
/// the same original ID (`minted`), or written under a new fresh `{id}.{n}` not in
/// `reserved`. A record whose ID is not yet used keeps it.
///
/// Renaming a @PG changes the translation of a record whose `PP` names it, which can
/// change that record's decision in turn, so every decision is recomputed from the
/// previous pass's renames until they stop changing. Records are written only after
/// that, so nothing written by an earlier input is ever replaced. A `PP` cycle can keep
/// the decisions from settling; then every record whose ID is used is written under a
/// fresh ID, which is always consistent. Records are appended in input order.
fn merge_records<T>(
    records: &[(&BString, &Map<T>)],
    output: &mut IndexMap<BString, Map<T>>,
    minted: &mut MintedIds,
    reserved: &mut HashSet<BString>,
    translate: impl Fn(&Map<T>, &HashMap<BString, BString>) -> Map<T>,
) -> HashMap<BString, BString>
where
    T: noodles::sam::header::record::value::map::Inner,
    Map<T>: PartialEq,
{
    // Fresh IDs are only reserved once used, so this is stable across passes, and
    // distinct original IDs never share one (see `suffixed_id`).
    let fresh = |id: &BString| suffixed_id(id, |candidate| reserved.contains(candidate));

    let mut renames: HashMap<BString, BString> = HashMap::new();
    let mut settled = false;
    for _ in 0..=records.len() {
        let mut next: HashMap<BString, BString> = HashMap::new();
        for (id, record) in records {
            let Some(existing) = output.get(*id) else { continue };
            let translated = translate(record, &renames);
            if translated == *existing {
                continue;
            }
            let reused = minted
                .get(*id)
                .and_then(|ids| ids.iter().find(|m| output.get(*m) == Some(&translated)));
            next.insert((*id).clone(), reused.cloned().unwrap_or_else(|| fresh(id)));
        }
        if next == renames {
            settled = true;
            break;
        }
        renames = next;
    }
    if !settled {
        renames = records
            .iter()
            .filter(|(id, _)| output.contains_key(*id))
            .map(|(id, _)| ((*id).clone(), fresh(id)))
            .collect();
    }

    for (id, record) in records {
        let translated = translate(record, &renames);
        let target = renames.get(*id).unwrap_or(id);
        if let Some(existing) = output.get(target) {
            // Settled decisions combine only with an identical record.
            debug_assert!(*existing == translated, "combined records must be identical");
            continue;
        }
        if renames.contains_key(*id) {
            reserved.insert(target.clone());
            minted.entry((*id).clone()).or_default().push(target.clone());
        }
        output.insert(target.clone(), translated);
    }
    renames
}

/// Logs, per input, each @RG/@PG ID written under a different ID in the merged header.
fn log_renames(input_paths: &[PathBuf], input_renames: &[InputIdRenames]) {
    for (path, renames) in input_paths.iter().zip(input_renames) {
        for (record_type, ids) in [("@RG", &renames.read_groups), ("@PG", &renames.programs)] {
            let mut ids: Vec<_> = ids.iter().collect();
            ids.sort();
            for (from, to) in ids {
                info!(
                    "{}: {record_type} {from} differs from an earlier input's {from}; \
                     writing it, and this input's reads' tags, as {to}",
                    path.display()
                );
            }
        }
    }
}

/// Rewrites the `RG` and `PG` tags of each input's reads to the IDs that input's read
/// groups and programs are written under in the merged header.
///
/// When no input has a renamed ID, every read passes through untouched, at no
/// per-record cost, so an undeclared `PG` tag that happens to equal the ID of the
/// merge's own @PG (`fgumi`, ...) goes unreported and resolves to it. Otherwise every read's tags are checked: a tag naming a renamed ID
/// is rewritten, and a tag naming an ID its input's header does not declare is left
/// unchanged and reported (once per input and tag, then as a count). When that ID is a
/// fresh ID minted for a renamed record, the read now joins that record, so the
/// collision is reported separately.
struct ReadTagRewriter {
    input_paths: Vec<PathBuf>,
    input_renames: Vec<InputIdRenames>,
    any_renames: bool,
    /// The fresh @RG IDs minted for any input's renamed read groups.
    fresh_read_group_ids: HashSet<BString>,
    /// The fresh @PG IDs minted for any input's renamed programs.
    fresh_program_ids: HashSet<BString>,
    /// Reads seen with an undeclared tag value, per `(input, tag)`.
    undeclared: HashMap<(usize, SamTag), u64>,
    /// Reads seen with an undeclared tag value that is a fresh ID, per `(input, tag)`.
    fresh_id_collisions: HashMap<(usize, SamTag), u64>,
}

impl ReadTagRewriter {
    fn new(input_paths: Vec<PathBuf>, input_renames: Vec<InputIdRenames>) -> Self {
        let any_renames = input_renames.iter().any(|renames| !renames.is_empty());
        let fresh_read_group_ids = input_renames
            .iter()
            .flat_map(|renames| renames.read_groups.values().cloned())
            .collect();
        let fresh_program_ids =
            input_renames.iter().flat_map(|renames| renames.programs.values().cloned()).collect();
        Self {
            input_paths,
            input_renames,
            any_renames,
            fresh_read_group_ids,
            fresh_program_ids,
            undeclared: HashMap::new(),
            fresh_id_collisions: HashMap::new(),
        }
    }

    /// Rewrites the `RG` and `PG` tags of `record`, a raw BAM record from input `input`.
    fn rewrite(&mut self, input: usize, record: &mut Vec<u8>) {
        if !self.any_renames {
            return;
        }
        self.rewrite_tag(input, record, SamTag::RG);
        self.rewrite_tag(input, record, SamTag::PG);
    }

    fn rewrite_tag(&mut self, input: usize, record: &mut Vec<u8>, tag: SamTag) {
        let renames = &self.input_renames[input];
        let (ids, declared, fresh, record_type) = if tag == SamTag::RG {
            (&renames.read_groups, &renames.declared_read_groups, &self.fresh_read_group_ids, "@RG")
        } else {
            (&renames.programs, &renames.declared_programs, &self.fresh_program_ids, "@PG")
        };
        let aux = fgumi_raw_bam::aux_data_slice(record);
        let Some(value) = fgumi_raw_bam::find_string_tag(aux, tag) else { return };
        let value = BStr::new(value);
        if let Some(renamed) = ids.get(value) {
            fgumi_raw_bam::update_string_tag(record, tag, renamed);
        } else if !declared.contains(value) {
            let [t0, t1] = *tag;
            if fresh.contains(value) {
                let count = self.fresh_id_collisions.entry((input, tag)).or_insert(0);
                *count += 1;
                if *count == 1 {
                    warn!(
                        "{}: a read's {}{}:Z:{value} tag names no {record_type} in that input's \
                         header, but {value} is the fresh ID a renamed {record_type} is written \
                         under; leaving it unchanged, so the read joins that {record_type}",
                        self.input_paths[input].display(),
                        t0 as char,
                        t1 as char,
                    );
                }
            }
            let count = self.undeclared.entry((input, tag)).or_insert(0);
            *count += 1;
            if *count == 1 {
                warn!(
                    "{}: a read's {}{}:Z:{value} tag names no {record_type} in that input's \
                     header; leaving it unchanged",
                    self.input_paths[input].display(),
                    t0 as char,
                    t1 as char,
                );
            }
        }
    }

    /// Logs how many reads, per input and tag, named an undeclared ID, and how many of
    /// those named a fresh ID, where more than the one already warned about did.
    fn log_undeclared_summary(&self) {
        for (counts, what) in [
            (&self.undeclared, "naming no record in that input's header"),
            (&self.fresh_id_collisions, "naming a renamed record's fresh ID"),
        ] {
            let mut counts: Vec<_> = counts.iter().filter(|(_, count)| **count > 1).collect();
            counts.sort_by_key(|((input, tag), _)| (*input, **tag));
            for ((input, tag), count) in counts {
                let [t0, t1] = **tag;
                warn!(
                    "{}: {count} read(s) had an {}{} tag {what}",
                    self.input_paths[*input].display(),
                    t0 as char,
                    t1 as char,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bstr::BString;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::ReadGroup;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use std::num::NonZeroUsize;

    /// A header reader that panics still yields a result, an error naming its
    /// input and the panic: its thread must send one, or the merge would wait
    /// on the channel for as long as another reader's producer stalls.
    #[test]
    fn a_panicking_header_reader_yields_an_error_naming_its_input() {
        let err = catch_header_panic(Path::new("in.fifo"), || -> Result<()> {
            panic!("bad header");
        })
        .expect_err("a panic is an error");
        let msg = format!("{err:#}");
        assert!(msg.contains("in.fifo"), "names the input: {msg}");
        assert!(msg.contains("bad header"), "carries the panic: {msg}");
        assert_eq!(catch_header_panic(Path::new("in.fifo"), || Ok(7)).unwrap(), 7);
    }

    /// The stall watch warns once, only after one pair (a backlogged stream
    /// and a starved one) has held at every sample for the whole period; a
    /// sample without such a pair, or with a different one, restarts it.
    #[test]
    fn stall_watch_warns_once_after_a_sustained_backlogged_starved_pair() {
        let t0 = std::time::Instant::now();
        let at = |s: u64| t0 + std::time::Duration::from_secs(s);
        let after = std::time::Duration::from_secs(30);
        let stalled = [(true, false), (false, true), (false, false)];
        let mut w = StallWatch::default();
        assert_eq!(w.observe(at(0), &stalled, after), None);
        assert_eq!(w.observe(at(29), &stalled, after), None, "not yet");
        // A sample where the starved input has bytes again restarts the clock.
        assert_eq!(
            w.observe(at(30), &[(true, false), (false, false), (false, false)], after),
            None
        );
        assert_eq!(w.observe(at(31), &stalled, after), None);
        assert_eq!(w.observe(at(60), &stalled, after), None, "29 s since the restart");
        // A different pair restarts it too.
        assert_eq!(w.observe(at(61), &[(true, false), (false, false), (false, true)], after), None);
        assert_eq!(
            w.observe(at(91), &[(true, false), (false, false), (false, true)], after),
            Some((0, 2))
        );
        assert_eq!(w.observe(at(200), &stalled, after), None, "once per merge");
    }

    /// A stream input listed twice (or stdin under two aliases) is an error
    /// naming it; a regular file listed twice is not.
    #[cfg(unix)]
    #[test]
    fn a_stream_listed_twice_is_rejected_but_a_file_is_not() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("in.bam");
        std::fs::write(&file, b"x").unwrap();
        assert!(reject_repeated_streams(&[file.clone(), file.clone()]).is_ok());
        let fifo = dir.path().join("fifo");
        assert!(std::process::Command::new("mkfifo").arg(&fifo).status().unwrap().success());
        let err = reject_repeated_streams(&[fifo.clone(), file, fifo.clone()]).unwrap_err();
        assert!(err.to_string().contains("listed more than once"), "{err}");
        assert!(err.to_string().contains(&fifo.display().to_string()), "{err}");
        let err = reject_repeated_streams(&[PathBuf::from("-"), PathBuf::from("/dev/stdin")])
            .unwrap_err();
        assert!(err.to_string().contains("can be read only once"), "{err}");
    }

    /// Create a BAM with the given read group IDs and return its path.
    fn write_bam_with_read_groups(dir: &std::path::Path, name: &str, rg_ids: &[&str]) -> PathBuf {
        use noodles::sam::header::record::value::map::{Program, ReferenceSequence};

        let mut header_builder = Header::builder();

        // Add one reference sequence so we can write mapped records
        let map = Map::<ReferenceSequence>::new(
            NonZeroUsize::new(200_000_000).expect("non-zero reference length"),
        );
        header_builder = header_builder.add_reference_sequence(BString::from("chr1"), map);

        for rg_id in rg_ids {
            let rg = Map::<ReadGroup>::builder()
                .insert(rg_tag::LIBRARY, format!("Lib_{rg_id}"))
                .build()
                .expect("valid RG");
            header_builder = header_builder.add_read_group(BString::from(*rg_id), rg);
        }

        // Add a program record
        let pg = Map::<Program>::default();
        header_builder = header_builder.add_program(BString::from("test"), pg);

        let header = header_builder.build();

        // Write a minimal BAM with this header (no records needed for header tests)
        let path = dir.join(format!("{name}.bam"));
        let file = std::fs::File::create(&path).expect("failed to create BAM file");
        let mut writer = noodles::bam::io::Writer::new(file);
        writer.write_header(&header).expect("failed to write BAM header");
        // write EOF
        drop(writer);
        path
    }

    #[test]
    fn test_merge_headers_single_input() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam = write_bam_with_read_groups(dir.path(), "single", &["RG1", "RG2"]);

        let header = merge_headers(std::slice::from_ref(&bam), SortOrderArg::Coordinate)
            .expect("merge_headers should succeed")
            .header;

        // Should be the same header (same RGs)
        let rg_ids: Vec<String> =
            header.read_groups().iter().map(|(id, _)| id.to_string()).collect();
        assert_eq!(rg_ids.len(), 2);
        assert!(rg_ids.contains(&"RG1".to_string()));
        assert!(rg_ids.contains(&"RG2".to_string()));
    }

    #[test]
    fn test_merge_headers_combines_read_groups() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam_a = write_bam_with_read_groups(dir.path(), "a", &["RG1"]);
        let bam_b = write_bam_with_read_groups(dir.path(), "b", &["RG2"]);

        let header = merge_headers(&[bam_a, bam_b], SortOrderArg::Coordinate)
            .expect("merge_headers should succeed")
            .header;

        let rg_ids: Vec<String> =
            header.read_groups().iter().map(|(id, _)| id.to_string()).collect();
        assert_eq!(rg_ids.len(), 2, "expected 2 read groups, got {rg_ids:?}");
        assert!(rg_ids.contains(&"RG1".to_string()));
        assert!(rg_ids.contains(&"RG2".to_string()));
    }

    #[test]
    fn test_merge_headers_deduplicates_read_groups() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        // Both BAMs have an identical RG1 (`write_bam_with_read_groups` derives the
        // library from the ID), so it is written once
        let bam_a = write_bam_with_read_groups(dir.path(), "a", &["RG1"]);
        let bam_b = write_bam_with_read_groups(dir.path(), "b", &["RG1", "RG2"]);

        let header = merge_headers(&[bam_a, bam_b], SortOrderArg::Coordinate)
            .expect("merge_headers should succeed")
            .header;

        let rg_ids: Vec<String> =
            header.read_groups().iter().map(|(id, _)| id.to_string()).collect();
        // The shared RG1 is combined, RG2 from the second input is added => 2 total
        assert_eq!(rg_ids.len(), 2, "expected 2 unique read groups, got {rg_ids:?}");
        assert!(rg_ids.contains(&"RG1".to_string()));
        assert!(rg_ids.contains(&"RG2".to_string()));

        // Verify RG1's library comes from the first input
        let (_, rg1) = header
            .read_groups()
            .iter()
            .find(|(id, _)| <BString as AsRef<[u8]>>::as_ref(id) == b"RG1")
            .expect("RG1 read group not found in merged header");
        let lib = rg1.other_fields().get(&rg_tag::LIBRARY).map(|v| v.to_string());
        assert_eq!(lib, Some("Lib_RG1".to_string()));
    }

    /// Writes a header-only BAM whose header is one `chr1` reference plus `lines`, the
    /// tab-separated @RG/@PG lines, and returns its path.
    fn write_bam_with_header_lines(dir: &std::path::Path, name: &str, lines: &[&str]) -> PathBuf {
        let mut text = String::from("@SQ\tSN:chr1\tLN:1000\n");
        for line in lines {
            text.push_str(line);
            text.push('\n');
        }
        let header: Header = text.parse().expect("valid SAM header text");
        let path = dir.join(format!("{name}.bam"));
        let file = std::fs::File::create(&path).expect("failed to create BAM file");
        let mut writer = noodles::bam::io::Writer::new(file);
        writer.write_header(&header).expect("failed to write BAM header");
        drop(writer);
        path
    }

    /// The @RG and @PG lines of `header`, in header order, as SAM text.
    fn read_group_and_program_lines(header: &Header) -> Vec<String> {
        let mut writer = noodles::sam::io::Writer::new(Vec::new());
        writer.write_header(header).expect("failed to write SAM header");
        String::from_utf8(writer.get_ref().clone())
            .expect("SAM header is UTF-8")
            .lines()
            .filter(|line| line.starts_with("@RG") || line.starts_with("@PG"))
            .map(str::to_string)
            .collect()
    }

    /// One input's expected renamed `(from, to)` @RG IDs, then @PG IDs.
    type RenamedIds = (Vec<(&'static str, &'static str)>, Vec<(&'static str, &'static str)>);

    /// Sorted `(from, to)` ID pairs.
    type IdPairs = Vec<(String, String)>;

    /// The renamed @RG and @PG IDs of one input, as sorted `(from, to)` pairs.
    fn renamed_ids(renames: &InputIdRenames) -> (IdPairs, IdPairs) {
        let sorted = |ids: &HashMap<BString, BString>| {
            let mut pairs: Vec<(String, String)> =
                ids.iter().map(|(from, to)| (from.to_string(), to.to_string())).collect();
            pairs.sort();
            pairs
        };
        (sorted(&renames.read_groups), sorted(&renames.programs))
    }

    /// Inputs that reuse an @RG/@PG ID: identical records are written once, and a record
    /// whose ID is already used for different content gets a fresh `{id}.{n}` ID, with
    /// its input's `PP` (@PG) and `PG` (@RG) references rewritten to follow it.
    /// `expected_renames` lists, per input, the renamed `(from, to)` @RG and @PG IDs.
    #[rstest::rstest]
    #[case::identical_records_combined(
        vec![
            vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
            vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
        ],
        vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
        vec![(vec![], vec![]), (vec![], vec![])],
    )]
    #[case::conflicting_read_group_renamed(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y", "@RG\tID:B\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y", "@RG\tID:B\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![])],
    )]
    #[case::fresh_id_skips_ids_of_the_same_input(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y", "@RG\tID:A.1\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.2\tLB:y", "@RG\tID:A.1\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.2")], vec![])],
    )]
    #[case::fresh_id_skips_ids_of_later_inputs(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A.1\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.2\tLB:y", "@RG\tID:A.1\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.2")], vec![]), (vec![], vec![])],
    )]
    #[case::program_rename_rewrites_pp(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa"],
            vec!["@PG\tID:bwa\tCL:bwa ref2.fa", "@PG\tID:fgumi\tPP:bwa\tCL:fgumi zipper"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
            "@PG\tID:fgumi\tPP:bwa.1\tCL:fgumi zipper",
        ],
        vec![(vec![], vec![]), (vec![], vec![("bwa", "bwa.1")])],
    )]
    // `samtools` is listed before the `bwa` it follows, so a single pass in header order
    // would compare it before `bwa` is renamed and wrongly combine it.
    #[case::program_rename_cascades_through_pp(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:samtools\tPP:bwa\tCL:samtools view", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:samtools\tPP:bwa\tCL:samtools view",
            "@PG\tID:samtools.1\tPP:bwa.1\tCL:samtools view",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
        ],
        vec![(vec![], vec![]), (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")])],
    )]
    #[case::read_group_follows_renamed_program(
        vec![
            vec!["@RG\tID:A\tLB:x\tPG:bwa", "@PG\tID:bwa\tCL:bwa ref1.fa"],
            vec!["@RG\tID:A\tLB:x\tPG:bwa", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@RG\tID:A\tLB:x\tPG:bwa",
            "@RG\tID:A.1\tLB:x\tPG:bwa.1",
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
        ],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![("bwa", "bwa.1")])],
    )]
    // Later inputs that share a definition conflicting with the first input's reuse one
    // fresh ID rather than each minting their own.
    #[case::later_inputs_share_a_fresh_id(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A\tLB:y"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![]), (vec![("A", "A.1")], vec![])],
    )]
    #[case::third_definition_gets_its_own_fresh_id(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y", "@RG\tID:A.2\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![]), (vec![("A", "A.2")], vec![])],
    )]
    // The third input repeats the second's renamed chain, `samtools` listed before the
    // `bwa` it follows: `samtools` matches `samtools.1` only once `bwa` resolves to
    // `bwa.1`, so the reuse must be decided after the cascade, not before it.
    #[case::later_inputs_share_a_renamed_pp_chain(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:bwa\tCL:bwa ref2.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:samtools\tPP:bwa\tCL:samtools view", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:samtools\tPP:bwa\tCL:samtools view",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
            "@PG\tID:samtools.1\tPP:bwa.1\tCL:samtools view",
        ],
        vec![
            (vec![], vec![]),
            (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")]),
            (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")]),
        ],
    )]
    fn test_merge_headers_renames_conflicting_ids(
        #[case] inputs: Vec<Vec<&str>>,
        #[case] expected_lines: Vec<&str>,
        #[case] expected_renames: Vec<RenamedIds>,
    ) {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let paths: Vec<PathBuf> = inputs
            .iter()
            .enumerate()
            .map(|(i, lines)| write_bam_with_header_lines(dir.path(), &format!("in{i}"), lines))
            .collect();

        let merged =
            merge_headers(&paths, SortOrderArg::Coordinate).expect("merge_headers should succeed");

        assert_eq!(read_group_and_program_lines(&merged.header), expected_lines);
        let owned = |pairs: &[(&str, &str)]| -> Vec<(String, String)> {
            pairs.iter().map(|(from, to)| ((*from).to_string(), (*to).to_string())).collect()
        };
        let actual: Vec<_> = merged.input_renames.iter().map(renamed_ids).collect();
        let expected: Vec<_> =
            expected_renames.iter().map(|(rg, pg)| (owned(rg), owned(pg))).collect();
        assert_eq!(actual, expected);
    }

    /// When the rename decisions never settle (as a `PP` cycle could make them), every
    /// record whose ID is taken is written under a fresh ID, with the content translated
    /// through those renames, rather than combined with a record it may not match.
    #[test]
    fn test_merge_records_falls_back_to_fresh_ids_when_decisions_do_not_settle() {
        let record = |library: &str| {
            Map::<ReadGroup>::builder().insert(rg_tag::LIBRARY, library).build().expect("valid RG")
        };
        let id = BString::from("A");
        let mut output: IndexMap<BString, Map<ReadGroup>> =
            IndexMap::from([(id.clone(), record("x"))]);
        let mut minted = MintedIds::new();
        let mut reserved: HashSet<BString> = HashSet::from([id.clone()]);
        let input = record("in");
        // Differs from the output record with no renames and matches it with any, so
        // every pass flips the previous pass's decision.
        let translate = |_: &Map<ReadGroup>, renames: &HashMap<BString, BString>| {
            if renames.is_empty() { record("y") } else { record("x") }
        };

        let renames =
            merge_records(&[(&id, &input)], &mut output, &mut minted, &mut reserved, translate);

        assert_eq!(renames, HashMap::from([(id.clone(), BString::from("A.1"))]));
        let ids: Vec<&BString> = output.keys().collect();
        assert_eq!(ids, [&id, &BString::from("A.1")]);
        assert_eq!(output[&BString::from("A.1")], record("x"));
        assert!(reserved.contains(&BString::from("A.1")));
    }

    /// Create a BAM with the given reference sequence names and return its path.
    fn write_bam_with_refs(dir: &std::path::Path, name: &str, ref_names: &[&str]) -> PathBuf {
        use noodles::sam::header::record::value::map::ReferenceSequence;

        let mut header_builder = Header::builder();

        for ref_name in ref_names {
            let map = Map::<ReferenceSequence>::new(
                NonZeroUsize::new(200_000_000).expect("non-zero reference length"),
            );
            header_builder = header_builder.add_reference_sequence(BString::from(*ref_name), map);
        }

        let header = header_builder.build();

        let path = dir.join(format!("{name}.bam"));
        let file = std::fs::File::create(&path).expect("failed to create BAM file");
        let mut writer = noodles::bam::io::Writer::new(file);
        writer.write_header(&header).expect("failed to write BAM header");
        drop(writer);
        path
    }

    #[test]
    fn test_merge_headers_rejects_different_ref_count() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam_a = write_bam_with_refs(dir.path(), "a", &["chr1", "chr2"]);
        let bam_b = write_bam_with_refs(dir.path(), "b", &["chr1"]);

        let result = merge_headers(&[bam_a, bam_b], SortOrderArg::Coordinate);
        assert!(result.is_err());
        let msg = result.unwrap_err().to_string();
        assert!(msg.contains("Reference sequence count mismatch"), "unexpected error: {msg}");
    }

    #[test]
    fn test_merge_headers_rejects_different_ref_names() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam_a = write_bam_with_refs(dir.path(), "a", &["chr1", "chr2"]);
        let bam_b = write_bam_with_refs(dir.path(), "b", &["chr1", "chrX"]);

        let result = merge_headers(&[bam_a, bam_b], SortOrderArg::Coordinate);
        assert!(result.is_err());
        let msg = result.unwrap_err().to_string();
        assert!(msg.contains("Reference sequence mismatch"), "unexpected error: {msg}");
    }

    #[test]
    fn test_merge_output_aliasing_input() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam = write_bam_with_read_groups(dir.path(), "input", &["RG1"]);

        let merge = Merge {
            include_hard_clips: false,
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            output: bam.clone(),
            inputs: vec![bam.clone()],
            input_list: None,
            order: SortOrderArg::Coordinate,
            threads: 1,
            compression_level: 6,
        };

        let result = merge.execute("test");
        assert!(result.is_err());
        let msg = result.unwrap_err().to_string();
        assert!(msg.contains("is the same as input file"), "unexpected error: {msg}");
    }

    #[test]
    fn test_merge_empty_bams_produces_output() {
        let dir = tempfile::tempdir().expect("failed to create temp dir");
        let bam_a = write_bam_with_read_groups(dir.path(), "a", &["RG1"]);
        let bam_b = write_bam_with_read_groups(dir.path(), "b", &["RG2"]);
        let output = dir.path().join("merged.bam");

        let merge = Merge {
            include_hard_clips: false,
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            output: output.clone(),
            inputs: vec![bam_a, bam_b],
            input_list: None,
            order: SortOrderArg::Coordinate,
            threads: 1,
            compression_level: 6,
        };

        let result = merge.execute("test");
        assert!(result.is_ok(), "merge failed: {:?}", result.unwrap_err());
        assert!(output.exists(), "output BAM was not created");

        // Verify the output is a valid BAM by reading its header
        let (_, header) = create_bam_reader(&output, 1).expect("failed to read merged BAM output");
        let rg_ids: Vec<String> =
            header.read_groups().iter().map(|(id, _)| id.to_string()).collect();
        assert_eq!(rg_ids.len(), 2);
    }

    /// MERGE3-01 fast header check: an input whose header *declares* an order
    /// conflicting with `--order` is rejected; matching or undeclared inputs pass
    /// (undeclared ones are verified record-by-record during the merge instead).
    #[rstest::rstest]
    // Declared coordinate.
    #[case::coord_ok("@HD\tVN:1.6\tSO:coordinate\n", SortOrderArg::Coordinate, true)]
    #[case::coord_into_tc("@HD\tVN:1.6\tSO:coordinate\n", SortOrderArg::TemplateCoordinate, false)]
    #[case::coord_into_qname("@HD\tVN:1.6\tSO:coordinate\n", SortOrderArg::Queryname, false)]
    // Declared queryname (both lex and natural merges accept a queryname header).
    #[case::qname_ok("@HD\tVN:1.6\tSO:queryname\n", SortOrderArg::Queryname, true)]
    #[case::qname_natural_ok("@HD\tVN:1.6\tSO:queryname\n", SortOrderArg::QuerynameNatural, true)]
    #[case::qname_into_coord("@HD\tVN:1.6\tSO:queryname\n", SortOrderArg::Coordinate, false)]
    #[case::qname_into_tc("@HD\tVN:1.6\tSO:queryname\n", SortOrderArg::TemplateCoordinate, false)]
    // Declared template-coordinate.
    #[case::tc_ok(
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n",
        SortOrderArg::TemplateCoordinate,
        true
    )]
    #[case::tc_into_coord(
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n",
        SortOrderArg::Coordinate,
        false
    )]
    #[case::tc_into_qname(
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n",
        SortOrderArg::Queryname,
        false
    )]
    // Undeclared: bare, plain unsorted, or query-grouped-without-SS → pass here.
    #[case::bare_any("@HD\tVN:1.6\n", SortOrderArg::Coordinate, true)]
    #[case::unsorted_any("@HD\tVN:1.6\tSO:unsorted\n", SortOrderArg::TemplateCoordinate, true)]
    #[case::query_grouped_no_ss(
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\n",
        SortOrderArg::TemplateCoordinate,
        true
    )]
    fn test_check_input_declared_order(
        #[case] header_str: &str,
        #[case] order: SortOrderArg,
        #[case] expect_ok: bool,
    ) {
        let header: Header = header_str.parse().expect("parse header");
        let result = check_input_declared_order(&header, order, "in.bam");
        assert_eq!(result.is_ok(), expect_ok, "header {header_str:?} into --order {order:?}");
        if let Err(e) = result {
            let msg = e.to_string();
            assert!(msg.contains("in.bam"), "message missing source: {msg}");
            assert!(msg.contains(order.flag_value()), "message missing order hint: {msg}");
        }
    }

    /// MERGE3-01 hardening: the copy-pasteable remediation command must use a
    /// fixed `<input>` placeholder, never the interpolated source path, so a
    /// filename with shell metacharacters can't turn the hint into an unintended
    /// command. The source is still named in the diagnostic text for identification.
    #[test]
    fn test_declared_order_error_does_not_interpolate_source_into_shell_command() {
        // A coordinate header into a queryname merge triggers the declared-order
        // conflict; the source path carries shell metacharacters.
        let header: Header = "@HD\tVN:1.6\tSO:coordinate\n".parse().expect("parse header");
        let malicious = "a'; rm -rf ~; echo '.bam";
        let err = check_input_declared_order(&header, SortOrderArg::Queryname, malicious)
            .expect_err("coordinate header into queryname merge must be rejected");
        let msg = err.to_string();

        // The remediation command uses the fixed placeholder...
        assert!(
            msg.contains("fgumi sort -i <input> -o sorted.bam"),
            "remediation must use the <input> placeholder: {msg}"
        );
        // ...and the source path is never spliced into any `-i` argument.
        assert!(
            !msg.contains(&format!("-i '{malicious}'")),
            "source path must not be interpolated into the sort command: {msg}"
        );
        assert!(
            !msg.contains(&format!("-i {malicious}")),
            "source path must not be interpolated into the sort command: {msg}"
        );
        // The source is still named for identification (in the descriptive text).
        assert!(msg.contains(malicious), "message should still name the source: {msg}");
    }

    /// A read whose tag names an ID its own input does not declare is left unchanged,
    /// and counted as a collision only when that ID is a fresh ID minted for a renamed
    /// record, since the read then silently joins that record.
    #[rstest::rstest]
    #[case::rg_names_another_inputs_fresh_id(0, SamTag::RG, b"A.1", true)]
    #[case::pg_names_another_inputs_fresh_id(0, SamTag::PG, b"P.1", true)]
    #[case::rg_names_its_own_inputs_fresh_id(1, SamTag::RG, b"A.1", true)]
    #[case::pg_names_its_own_inputs_fresh_id(1, SamTag::PG, b"P.1", true)]
    #[case::rg_names_an_unrelated_id(0, SamTag::RG, b"B", false)]
    #[case::pg_names_an_unrelated_id(0, SamTag::PG, b"Q", false)]
    fn test_read_tag_rewriter_reports_undeclared_tags_naming_fresh_ids(
        #[case] input: usize,
        #[case] tag: SamTag,
        #[case] value: &[u8],
        #[case] collides: bool,
    ) {
        let input_paths = [PathBuf::from("a.bam"), PathBuf::from("b.bam")];
        let input_renames = vec![
            InputIdRenames {
                declared_read_groups: HashSet::from([BString::from("A")]),
                declared_programs: HashSet::from([BString::from("P")]),
                ..InputIdRenames::default()
            },
            InputIdRenames {
                read_groups: HashMap::from([(BString::from("A"), BString::from("A.1"))]),
                programs: HashMap::from([(BString::from("P"), BString::from("P.1"))]),
                declared_read_groups: HashSet::from([BString::from("A")]),
                declared_programs: HashSet::from([BString::from("P")]),
            },
        ];
        let mut rewriter = ReadTagRewriter::new(input_paths.to_vec(), input_renames);
        let mut record =
            fgumi_raw_bam::SamBuilder::new().add_string_tag(tag, value).build().into_inner();

        rewriter.rewrite(input, &mut record);

        let aux = fgumi_raw_bam::aux_data_slice(&record);
        assert_eq!(fgumi_raw_bam::find_string_tag(aux, tag), Some(value), "tag left unchanged");
        assert_eq!(rewriter.undeclared.get(&(input, tag)), Some(&1));
        assert_eq!(rewriter.fresh_id_collisions.get(&(input, tag)).copied(), collides.then_some(1));
    }
}

//! Sort BAM files by various orderings.
//!
//! Uses high-performance raw-bytes sorting with radix sort for in-memory
//! chunks and O(1) merge comparisons via pre-computed sort keys.
//!
//! # Sort Orders
//!
//! - **Template-coordinate**: Groups paired-end reads by template position (for `fgumi group`)
//! - **Queryname**: Groups reads by read name (for `fgumi zipper`)
//! - **Coordinate**: Standard genomic coordinate order (for IGV, `fgumi review`)
//!
//! # Performance
//!
//! - 1.9x faster than samtools on template-coordinate sort
//! - Handles BAM files larger than available RAM via spill-to-disk
//! - Uses parallel sorting for in-memory chunks
//! - Configurable temp file compression (--temp-compression)
//!
//! # Verification
//!
//! Use `--verify` to check if a BAM file is correctly sorted without writing output.

use crate::logging::OperationTimer;
use crate::sam::SamTag;
use crate::validation::validate_input_exists;
use anyhow::{Result, bail};
use bytesize::ByteSize;
use clap::Parser;
use fgumi_bam_io::is_stdout_path;
use fgumi_sort::{KeyTypesSpec, QuerynameComparator, SortOrder, verify_sort_order};

use log::{debug, info, warn};
use std::path::PathBuf;

use crate::commands::command::Command;
use crate::commands::common::{
    CompressionOptions, MaxTempFiles, MemoryLimit, MemoryReserve, QueueMemoryOptions,
    SchedulerOptions, ThreadingOptions, log_check_crc, parse_max_temp_files, parse_memory,
    parse_memory_reserve, parse_read_buffer, resolve_check_crc, resolve_memory_budget,
};
use crate::pipeline::chains::{ChainSpec, SinkSpec, SourceSpec, Stage, StageOptionsBag};
use crate::pipeline::core::builder::InstrumentationLevel;

/// Sort order for BAM files.
///
/// Queryname sort supports sub-sort specification via `::` syntax:
/// - `queryname` — lexicographic ordering (default, fast)
/// - `queryname::lexicographic` — explicit lexicographic ordering
/// - `queryname::natural` — natural numeric ordering (samtools-compatible)
///
/// The `@HD SS` sub-sort for lexicographic queryname is emitted with the
/// SAM-spec spelling `lexicographical` (accepted back as `queryname::lexicographical`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SortOrderArg {
    /// Coordinate sort (tid → pos → strand)
    Coordinate,
    /// Queryname sort with lexicographic ordering (default)
    Queryname,
    /// Queryname sort with natural numeric ordering
    QuerynameNatural,
    /// Template-coordinate sort (for UMI grouping)
    TemplateCoordinate,
}

impl SortOrderArg {
    /// The `--order` value naming this order, as [`Self::parse`] accepts it: the
    /// one table every error hint and test uses.
    #[must_use]
    pub fn flag_value(self) -> &'static str {
        match self {
            Self::Coordinate => "coordinate",
            Self::Queryname => "queryname",
            Self::QuerynameNatural => "queryname::natural",
            Self::TemplateCoordinate => "template-coordinate",
        }
    }

    /// Parse a sort order string, supporting `::` sub-sort syntax for queryname.
    ///
    /// Valid values:
    /// - `coordinate`
    /// - `queryname` (default: lexicographic)
    /// - `queryname::lex`
    /// - `queryname::lexicographic`
    /// - `queryname::lexicographical` (alias; fgumi emits `queryname:lexicographical` in `@HD` SS)
    /// - `queryname::natural`
    /// - `template-coordinate`
    ///
    /// # Errors
    ///
    /// Returns an error if the string is not a valid sort order or has an
    /// unrecognized sub-sort specifier.
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "coordinate" => Ok(Self::Coordinate),
            "queryname"
            | "queryname::lex"
            | "queryname::lexicographic"
            | "queryname::lexicographical" => Ok(Self::Queryname),
            "queryname::natural" => Ok(Self::QuerynameNatural),
            "template-coordinate" => Ok(Self::TemplateCoordinate),
            other => {
                if other.starts_with("queryname::") {
                    let sub =
                        other.strip_prefix("queryname::").expect("guarded by starts_with check");
                    Err(format!(
                        "unknown queryname sub-sort '{sub}', expected 'lex', 'lexicographic', \
                         'lexicographical', or 'natural'"
                    ))
                } else {
                    Err(format!(
                        "unknown sort order '{other}', expected 'coordinate', 'queryname', \
                         'queryname::lex', 'queryname::lexicographic', \
                         'queryname::lexicographical', 'queryname::natural', \
                         or 'template-coordinate'"
                    ))
                }
            }
        }
    }
}

impl From<SortOrderArg> for SortOrder {
    fn from(arg: SortOrderArg) -> Self {
        match arg {
            SortOrderArg::Coordinate => SortOrder::Coordinate,
            SortOrderArg::Queryname => SortOrder::Queryname(QuerynameComparator::Lexicographic),
            SortOrderArg::QuerynameNatural => SortOrder::Queryname(QuerynameComparator::Natural),
            SortOrderArg::TemplateCoordinate => SortOrder::TemplateCoordinate,
        }
    }
}

/// Sort a BAM file.
///
/// Sorts BAM files using high-performance external merge-sort, supporting
/// multiple sort orders required by the fgumi pipeline.
#[derive(Debug, Parser)]
#[command(
    name = "sort",
    about = "\x1b[38;5;72m[ALIGNMENT]\x1b[0m      \x1b[36mSort BAM file by coordinate, queryname, or template-coordinate\x1b[0m",
    long_about = r#"
Sort alignment files using high-performance external merge-sort.

Repeat -i/--input to sort multiple inputs together, in the order given. Inputs
need not be sorted. Reference names, lengths and order must match. Conflicting
read-group and program IDs are renamed and their record tags updated. Programs
that differ only in their command line (CL) are combined, keeping the first
input's, unless they ran different fgumi or samtools subcommands.
Multiple inputs support BAM and SAM (and CRAM with feature cram), and require a
destination distinct from every input. --verify takes one input. Streams must
not be repeated, including aliases of stdin or one FIFO. Use an independent
producer for each stream: one program writing several (such as tee) can block on
a stream that is not being read yet and never finish. With several
streams, a warning names the input waited on for 30 seconds.
CRC verification defaults to on for multiple inputs, including stdin; use
--no-check-crc to disable it. Multiple inputs are read sequentially, not with
positional --read-streams. For heterogeneous CB/MI tags in template-coordinate
sorts, --key-types full keeps all optional key lanes instead of inferring them
from the first record across all inputs.

This tool provides efficient BAM sorting with support for multiple sort orders:

SORT ORDERS:

  coordinate              Standard genomic coordinate sort (tid → pos → strand).
                          Use for IGV visualization, variant calling, `fgumi review`.

  queryname                Lexicographic read name sort (fast, default sub-sort).
  queryname::lex           Short alias for lexicographic ordering (same as above).
  queryname::lexicographic Explicit lexicographic ordering (same as above).
  queryname::lexicographical Alias for the above; fgumi emits `queryname:lexicographical` in @HD SS.
  queryname::natural       Natural numeric ordering (samtools-compatible).
                          Use for `fgumi zipper`, template-level operations.

  template-coordinate      Template-level position sort for UMI grouping.
                          Use for `fgumi group`, `fgumi dedup`, and `fgumi downsample` input.
                          Also marks, in its `tc` tag, each pair across contigs that `fgumi
                          zipper` stamped if the file is known to have no stamped half-mapped
                          template at the pair's far end. Other records are written unchanged.

PERFORMANCE:

  - 1.9x faster than samtools on template-coordinate sort
  - Handles BAM files larger than available RAM via spill-to-disk
  - Uses parallel sorting (--threads) for in-memory chunks
  - Configurable temp file compression (--temp-compression)
  - Default 768M per-thread memory limit (samtools-compatible); pass
    `--max-memory auto` to detect system memory (opt-in)
  - Spilled runs are consolidated once they reach `--max-temp-files`
    (default "auto": sized to the process's open-file limit, `ulimit -n`);
    consolidation rewrites already-sorted data, so raising that limit
    avoids it on very large inputs

EXAMPLES:

  # Sort for fgumi group input
  fgumi sort -i aligned.bam -o sorted.bam --order template-coordinate

  # Sort by coordinate for IGV
  fgumi sort -i input.bam -o sorted.bam --order coordinate

  # Sort multiple unsorted inputs into one output
  fgumi sort -i lane1.bam -i lane2.sam -o sorted.bam --order coordinate

  # Sort by queryname for zipper
  fgumi sort -i input.bam -o sorted.bam --order queryname

  # Multi-threaded sort (default 768M per thread)
  fgumi sort -i input.bam -o sorted.bam --order template-coordinate --threads 8

  # Override the per-thread memory limit
  fgumi sort -i input.bam -o sorted.bam -m 2GiB --threads 8

  # Opt in to auto-detected system memory (subtracts --memory-reserve)
  fgumi sort -i input.bam -o sorted.bam -m auto --threads 8

  # Reserve extra memory for bwa mem running in a pipeline
  fgumi sort -i input.bam -o sorted.bam --memory-reserve 12GiB --threads 4

  # Skip CRC32 verification on a file you trust (stdin input already skips
  # by default; pass --check-crc to force verification on)
  fgumi sort -i input.bam -o sorted.bam --no-check-crc

  # Cede cores to the aligner during ingest, but keep the merge wide
  bwa mem -t 32 ref.fa r1.fq r2.fq | fgumi sort -i - -o sorted.bam -@ 8 --sort-threads 4

  # Allow more spilled runs before consolidating (fewer consolidation passes)
  fgumi sort -i input.bam -o sorted.bam --order coordinate --max-temp-files 512

  # Verify a BAM file is correctly sorted
  fgumi sort -i sorted.bam --verify --order template-coordinate

  # Spread spill chunks across multiple temp dirs (round-robin, free-space aware)
  fgumi sort -i in.bam -o out.bam -T /mnt/ssd1 -T /mnt/ssd2

  # Same via FGUMI_TMP_DIRS env var (PATH-style list)
  FGUMI_TMP_DIRS=/mnt/ssd1:/mnt/ssd2 fgumi sort -i in.bam -o out.bam
"#
)]
#[allow(clippy::struct_excessive_bools)]
pub struct Sort {
    /// Input alignment file. Repeat -i/--input to sort multiple files together.
    ///
    /// Inputs are read in the order given and need not be sorted. Their
    /// reference names, lengths and order must match. Conflicting read-group
    /// and program IDs are renamed; programs differing only in CL are combined
    /// with the first input's retained, unless they ran different
    /// subcommands of one tool. With multiple inputs,
    /// --verify and in-place output are not supported, and CRC checks default
    /// to on even when one input is stdin. Streams must not be repeated, even
    /// through aliases, and need independent producers: one program writing
    /// several (such as tee) can block and never finish.
    #[arg(short = 'i', long = "input", required = true, action = clap::ArgAction::Append, num_args = 1)]
    pub input: Vec<PathBuf>,

    /// Output BAM file (required unless --verify is used).
    #[arg(short = 'o', long = "output")]
    pub output: Option<PathBuf>,

    /// Force CRC32 verification on while decoding the input BAM.
    ///
    /// Without either `--check-crc` or `--no-check-crc`, sorting verifies for
    /// file input and skips verification for stdin input: a freshly-piped
    /// aligner stream is trusted, since any corruption there is a bug in the
    /// upstream process rather than data at rest, while a file may have been
    /// archived, transferred, or copied since it was written, where a flipped
    /// bit is exactly what CRC32 exists to catch. Pass `--check-crc` to force
    /// verification on (e.g. for stdin input you don't trust). Mutually
    /// exclusive with `--no-check-crc`. Applies to the sort's own record
    /// decode; the BAM header block is always verified, and `--verify` mode is
    /// unaffected. Every run logs a `CRC verify:` line at startup stating what
    /// actually happened. With multiple inputs, verification defaults to on
    /// for every input, including stdin.
    #[arg(long = "check-crc", default_value_t = false, conflicts_with = "no_check_crc")]
    pub check_crc: bool,

    /// Skip CRC32 verification while decoding the input BAM.
    ///
    /// Trades the CRC32 integrity check for faster decode. See `--check-crc`
    /// for the default policy this overrides. Mutually exclusive with
    /// `--check-crc`.
    #[arg(long = "no-check-crc", default_value_t = false, conflicts_with = "check_crc")]
    pub no_check_crc: bool,

    /// Verify the input file is correctly sorted (no output written).
    ///
    /// Reads records sequentially and checks that each record's sort key
    /// is >= the previous record's key. Exits 0 if sorted correctly,
    /// non-zero if any records are out of order.
    #[arg(long = "verify", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub verify: bool,

    /// Sort order.
    ///
    /// Queryname sort supports sub-sort specifiers:
    ///   `queryname`                  Lexicographic byte ordering (default, fast)
    ///   `queryname::lexicographic`   Explicit lexicographic ordering (alias: `queryname::lex`)
    ///   `queryname::lexicographical` Alias; written as `queryname:lexicographical` in `@HD` SS
    ///   `queryname::natural`         Natural numeric ordering (samtools-compatible)
    #[arg(long = "order", default_value = "template-coordinate", value_parser = SortOrderArg::parse)]
    pub order: SortOrderArg,

    /// Which optional lanes to keep in the template-coordinate sort key.
    ///
    /// Smaller keys use less memory and spill less. Only meaningful for
    /// `--order template-coordinate`; ignored for other orders.
    ///
    ///   (omitted)            Auto-detect from the first record + verify (default).
    ///   full                 Keep all lanes (CB + MI). Largest key.
    ///   none                 Drop all optional lanes (smallest, bulk pre-group).
    ///   cb,mi                Comma/space list; keep the named lanes.
    ///
    /// The library is always part of the key. The `library` token is still
    /// accepted for compatibility and has no effect (`library` alone is auto).
    /// For a header with more than 16,383 reference sequences the CB lane is
    /// always kept: it also carries the strands and library, which no longer fit
    /// beside the wider tids.
    ///
    /// A record carrying a value in a dropped lane aborts the sort with a message
    /// naming the field and the token to re-include it.
    #[arg(long = "key-types", value_parser = parse_key_types)]
    pub key_types: Option<KeyTypesSpec>,

    /// Maximum memory for in-memory sorting.
    ///
    /// Default is "768M" per thread (matching samtools behavior). Pass "auto"
    /// to detect system memory and subtract --memory-reserve, leaving room
    /// for the OS and co-running processes (e.g. an aligner). Explicit values
    /// like "512M", "1G", "4GiB" are per-thread when --memory-per-thread is
    /// enabled (default).
    ///
    /// When the limit is reached, sorted chunks spill to temporary files.
    ///
    /// The record buffer's budget covers the records and their sort refs (24 to
    /// 56 bytes per record, by sort order and key lanes): a run holds records
    /// until the records plus their refs reach it, the refs estimated from the
    /// previous run's mean record size (a run of much shorter records than the
    /// one before it can exceed the budget). The queue budget is separate from
    /// it, as is the final merge's spill read-ahead. For input from a pipe,
    /// --read-buffer is taken out of the record buffer's budget.
    /// So is an eighth of it (at most 64 MiB, or 512 MiB if an input is CRAM)
    /// while several inputs are read, if any is not BGZF or some of their
    /// read-group or program IDs must be renamed; a log line then gives the sizes.
    ///
    /// This bounds two budgets: the in-memory record buffer (the dominant
    /// consumer) and the bytes held in the queues between pipeline stages
    /// (applied, but not separately logged). The "Max memory" log line reports
    /// the total; for streamed input the record buffer is that total less the
    /// read buffer, both shown on the "Read buffer" line. It is
    /// not a hard cap on total process RSS: ingest decompression/parse buffers add
    /// a few percent, and the final k-way merge's spill read-ahead adds to the
    /// buffer rather than being subtracted from it. The last sorted run is merged
    /// from memory, so up to one full buffer stays resident through the merge,
    /// alongside the read-ahead: a target R of one sixteenth of the total
    /// (between 64 MiB and 512 MiB), at most max(R, k x cold + 48 MiB) for k
    /// spill runs, plus one carried block per run and their decompressed blocks
    /// (the --sort-stats "Spill supply" line prints the bound for a run). When
    /// sorting in a pipe alongside an aligner, size the budget to leave headroom
    /// for the aligner's resident index on top of this.
    ///
    /// The two budgets scale by different thread counts: the record buffer by
    /// the effective sort-phase thread count, min(--threads, --sort-threads)
    /// (the sort phase fills it), the queue budget by --threads (the width of
    /// the ingest/output plumbing), so their resolved totals differ when
    /// --sort-threads is below --threads.
    /// Raising this value does not raise the queues' per-stage backpressure marks,
    /// so a large or `auto` value bounds the queues at those marks, not the full
    /// total; only a value below them tightens the queues.
    #[arg(short = 'm', long = "max-memory", default_value = DEFAULT_SORT_MAX_MEMORY, value_parser = parse_memory)]
    pub max_memory: MemoryLimit,

    /// Memory to reserve for other processes when --max-memory=auto.
    ///
    /// "auto" (default) reserves min(10 GiB, 50% of system memory). Explicit
    /// values like "10G", "8GiB" set a fixed reservation. Set higher when
    /// running alongside a memory-intensive aligner (e.g. `bwa mem` with a
    /// human genome index uses ~8 GiB).
    ///
    /// Ignored when --max-memory is set to an explicit value.
    #[arg(long = "memory-reserve", default_value = "auto", value_parser = parse_memory_reserve)]
    pub memory_reserve: MemoryReserve,

    /// Scale memory limit by thread count (samtools behavior).
    ///
    /// When enabled (default), --max-memory specifies memory per thread. Total
    /// memory = `max_memory` × the effective sort-phase thread count,
    /// min(--threads, --sort-threads), since the sort phase is what fills the
    /// in-memory buffer. Disable for fixed total memory.
    ///
    /// This formula is for the in-memory sort buffer. --max-memory also bounds
    /// the inter-stage queue budget (see its docs), which scales by --threads
    /// alone, so the two totals differ when --sort-threads is below --threads.
    #[arg(long = "memory-per-thread", value_name = "true|false", default_value = "true", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub memory_per_thread: bool,

    /// Temporary directory for intermediate files. Repeatable.
    ///
    /// Pass `-T <path>` one or more times to spread spill chunks across multiple
    /// directories in free-space-aware round-robin order. Useful when one
    /// filesystem is too small or slower than the aggregate of several.
    ///
    /// If no flags are given and the `FGUMI_TMP_DIRS` environment variable is
    /// set, its value is parsed as a `PATH`-style list (colon-separated on
    /// Unix, semicolon-separated on Windows) and used instead.
    ///
    /// If neither is provided, the system default temp directory is used.
    /// For best performance, use fast SSDs.
    #[arg(short = 'T', long = "tmp-dir", action = clap::ArgAction::Append)]
    pub tmp_dirs: Vec<PathBuf>,

    /// Number of threads for parallel operations.
    ///
    /// Pool workers for the whole run and the ceiling for both per-phase
    /// counts: `--sort-threads` and `--merge-threads` can lower a phase's
    /// share but never raise it past this.
    ///
    /// Also the `--max-memory --memory-per-thread` multiplier unless
    /// `--sort-threads` lowers the sort phase (the phase that fills the
    /// buffer); `--merge-threads` never resizes it.
    #[arg(short = '@', short_alias = 't', long = "threads", default_value = "1")]
    pub threads: usize,

    /// Pool workers the sort phase may use, at most --threads (a larger value
    /// warns and is clamped).
    ///
    /// Lower it to cede cores to an upstream producer while keeping the merge
    /// wide: with `-@ 8 --sort-threads 4` at most 4 workers inflate and
    /// compress spills at any moment, while the merge still uses 8 because it
    /// cannot start until the input is exhausted, by which point the producer
    /// has finished writing. While a run's parallel sort runs it holds the
    /// whole limit, so the capped pool steps (inflate, spill compression)
    /// pause until it finishes; the serial coordination thread is not counted.
    /// Unset, nothing is capped. Also sizes the memory budget
    /// (`--memory-per-thread` multiplies by this count): a value below
    /// --threads shrinks the buffer and spills sooner, and one above --threads
    /// no longer raises it. The output is byte-identical either way.
    #[arg(long = "sort-threads")]
    pub sort_threads: Option<usize>,

    /// Pool workers the merge phase may use, at most --threads (a larger value
    /// warns and is clamped).
    ///
    /// Caps concurrent spill decompression, output compression and the
    /// in-memory fast-path gather. While the parallel gather runs it holds the
    /// whole limit, so the capped pool steps (decompression, output
    /// compression) pause until it finishes; the serial merge thread is not
    /// counted. Unset, nothing is capped. Never
    /// resizes the memory budget; the output is byte-identical.
    #[arg(long = "merge-threads")]
    pub merge_threads: Option<usize>,

    /// Compression options for output BAM.
    #[command(flatten)]
    pub compression: CompressionOptions,

    /// Deadlock watchdog (`--deadlock-timeout`).
    #[command(flatten)]
    pub deadlock: crate::commands::common::DeadlockTimeoutOptions,

    /// Compression level for temporary chunk files (0-9).
    ///
    /// Applies to the codec selected by `--temp-codec`:
    ///   * For `bgzf`, level 0 produces uncompressed (stored) BGZF blocks
    ///     (fastest, uses most disk space); 1..=9 are libdeflate levels.
    ///   * For `zstd`, only 1..=9 are valid; level 0 is rejected because zstd
    ///     has no equivalent "stored" mode and silently remapping it to 1
    ///     would surprise users counting on uncompressed spill.
    ///
    /// Level 1 (default) provides fast compression with reasonable space savings.
    /// Higher levels (up to 9) provide better compression but are slower.
    #[arg(long = "temp-compression", default_value = "1", value_parser = clap::value_parser!(u32).range(0..=9))]
    pub temp_compression: u32,

    /// Codec used for temporary spill chunks: `zstd` (default) or `bgzf`.
    ///
    /// zstd is significantly faster than bgzf at comparable compression
    /// ratios for BAM-record data; we default to zstd because spill files
    /// are internal to the sort and never read by other tools. Pass `bgzf`
    /// to fall back to the legacy on-disk format.
    #[arg(long = "temp-codec", default_value = "zstd")]
    pub temp_codec: fgumi_sort::SpillCodec,

    /// Maximum number of live temporary spill runs; adjacent runs are merged
    /// when the limit is reached.
    ///
    /// Large inputs spill many sorted runs to disk. When the number of live
    /// runs reaches this limit, adjacent runs are merged together — the
    /// smallest first — until the count is back under it, so the final k-way
    /// merge opens fewer files at once. That merge is the only reason the limit
    /// exists: it opens every remaining run at once, so the limit bounds how
    /// many file descriptors the sort needs. Output is unchanged either way.
    ///
    /// Consolidation rewrites data that is already sorted, so it is pure
    /// overhead whenever the descriptor budget could have carried the runs.
    /// Raising this avoids it on very large inputs (at the cost of more open
    /// file descriptors during the final merge); lowering it keeps fewer files
    /// open. Must be at least 2; to effectively disable consolidation, pass a
    /// value larger than the number of runs you expect to spill.
    ///
    /// "auto" (default) sizes the limit to the process's soft open-file limit
    /// (`ulimit -n`), less a reserve for the input, output and index handles,
    /// and capped at a tested maximum. Explicit values like "64", "256" pin it;
    /// a pinned value larger than the open-file budget is reported at startup.
    /// Must be at least 2.
    #[arg(long = "max-temp-files", default_value = "auto", value_parser = parse_max_temp_files)]
    pub max_temp_files: MaxTempFiles,

    /// Write a coordinate index alongside the output: `.bai` for BAM, `.crai`
    /// for a `*.cram` output (feature `cram`).
    ///
    /// Only valid for coordinate sort, and not with output to stdout (`-` /
    /// `/dev/stdout`): an index needs a seekable file and a sidecar path, so
    /// that combination is rejected rather than silently skipped. A BAI cannot
    /// address a reference longer than 2^29 bp, so a BAM output whose header has
    /// one is refused before anything is written; such a BAM needs a CSI index,
    /// which this option cannot write (`samtools index -c` can).
    ///
    /// The index file will be written to `<output>.bai` (or `<output>.crai`).
    /// Output compression stays multi-threaded (scales with `--threads`); the
    /// index is built as blocks or containers are written, so indexing does
    /// not serialize compression.
    #[arg(long = "write-index", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub write_index: bool,

    /// Concurrent positional reads to fetch the input BAM with: `auto`, or a
    /// fixed count (`1` = the plain sequential reader).
    ///
    /// One blocking read keeps only about one read-ahead window outstanding at
    /// the device, which on network-attached storage is far below what it can
    /// serve -- and no buffer size fixes it, because a bigger single request is
    /// not more concurrency. How much that matters depends entirely on the
    /// storage: on EBS gp3 a 38 GB coordinate sort ran ~14% faster at four
    /// streams, while on a direct-attached instance-store SSD one stream is
    /// already faster than four are on gp3 and adding more costs 1.8%.
    ///
    /// `auto` therefore measures instead of guessing. It starts at one stream
    /// and doubles the count (up to 8) whenever the device starved the input
    /// framer for more than 25% of a window of eight 4 MiB fills; it never
    /// decreases. It
    /// climbs to four or more on gp3 and stays at one on `NVMe` without being
    /// told which is which.
    ///
    /// Streams are not extra threads: each read is a task on the pipeline's
    /// worker pool, so concurrency is bounded by the pool (and by
    /// `--sort-threads`). The merge's spill reads adopt the input's stream
    /// count; when the input is read sequentially, an explicit count still
    /// applies to the spill reads (spill files are always seekable) and `auto`
    /// reads them with one stream. SAM, plain-gzip, stdin and other non-seekable
    /// inputs are read sequentially. Multiple alignment inputs also use the
    /// sequential reader; an explicit count above one warns, while auto falls
    /// back silently. The setting still applies to spill reads.
    #[arg(long = "read-streams", default_value_t = fgumi_bam_io::ReadStreams::Auto)]
    pub read_streams: fgumi_bam_io::ReadStreams,

    /// Read-ahead buffer for input that arrives as a stream (stdin, a FIFO or
    /// process substitution); `0` reads the stream directly.
    ///
    /// Each time the sort seals a run -- sorts it, compresses it and writes it
    /// to a temporary file -- it stops consuming its input for a few seconds. A
    /// pipe holds very little, so the process writing into it (an aligner or a
    /// duplicate marker upstream) blocks until the sort reads again. With a
    /// buffer, a dedicated thread keeps reading the pipe into it in the
    /// meantime, so the upstream process keeps running.
    ///
    /// Size it to hold everything the upstream process writes during the
    /// longest seal: its output rate times the seal's duration. A seal takes
    /// longer the larger the sort buffer, so with a large --max-memory the
    /// default can be too small: at 400 MB/s a 15 s seal needs about 6 GB. The
    /// line logged when the input is closed says how often the buffer was full
    /// and for how long; if that is not zero, raise --read-buffer.
    ///
    /// The buffer is taken out of --max-memory, which stays the total: the
    /// in-memory sort buffer is smaller by the same amount, so the sort may
    /// spill once or twice more. It is capped at a quarter of the resolved
    /// memory budget, so a small budget is not mostly read buffer. The final
    /// merge starts after the input has been read and the buffer released, so
    /// its spill read-ahead is sized from the whole budget. The size in force
    /// is logged at startup ("Read buffer: ..."), and how full it got when the
    /// input is closed. A regular file (including stdin redirected from one) is
    /// read without one and keeps the whole budget; so is stdin on non-Unix
    /// systems, where it cannot be inspected. Sizes are parsed like
    /// --max-memory ("512M", "2GiB"; a plain number is MiB). The sorted records
    /// and their order are identical at any size; only the @PG command line
    /// records the option.
    #[arg(long = "read-buffer", default_value = "2GiB", value_parser = parse_read_buffer)]
    pub read_buffer: usize,

    /// Emit the sort's performance diagnostics.
    ///
    /// Whenever the k-way merge runs -- any sort that spills, or that keeps
    /// more than one in-memory chunk -- prints the `SortMerge` merge-loop
    /// diagnostic ("Sort merge diag: ..."): stalls (merge-loop passes that were
    /// input-starved waiting on decompress and found nothing when they
    /// registered to be woken), contention (dispatches that produced nothing),
    /// and output-backpressure counts. When the merge reads spill files it is
    /// followed by the merge-demand lines ("Merge demand:", "Awaited slot at
    /// stall:", "Pool at stall:", "Merge prediction:", "Consumer served
    /// itself:"): stall episodes and their time, wakes the spill supply
    /// delivered to the parked merge, the awaited spill file's state at each
    /// stall, the merge's requests for a pool worker, how often its next-file
    /// prediction was right, and the stalls it served itself from already-read
    /// blocks (see the performance tuning guide). Every k-way merge, spilled or
    /// not, then prints "Merge output: ...": how many merged records it emitted
    /// in place from a decompressed spill block or a shared in-memory chunk
    /// (borrowed) versus first copied into its scratch buffer (assembled).
    /// Only when the sort
    /// spills nothing *and* fits in a single in-memory chunk is there no merge
    /// to diagnose -- there it instead prints a one-line note ("Sort fast-path
    /// diag: ...") saying the single-chunk in-memory fast path was taken.
    /// A merge over spill files also reports its supply: the read-ahead budget
    /// and the merge's memory bound above the sort buffer ("Spill supply:
    /// read-ahead budget ..."), the spill reads ("Byte fetch: ...", "Spill
    /// blocks: ...", "Spill disk read: ...") and the raw stash ("Spill supply:
    /// frames ...").
    /// Off by default: it is instrumentation for performance work, read from a
    /// log with a grep, and it is not something a normal run should show.
    ///
    /// This is the sort-engine's own k-way-merge-loop diagnostic; see
    /// `--pipeline-stats` for the whole-chain per-step timing/throughput report.
    #[arg(long = "sort-stats", default_value_t = false, hide = true)]
    pub sort_stats: bool,

    /// Print detailed pipeline statistics at completion (per-step timing,
    /// throughput, contention). Hidden diagnostic; mirrors the `--pipeline-stats`
    /// flag every chain-builder command flattens from `SchedulerOptions`. See
    /// `--sort-stats` for the sort-engine's own merge-loop diagnostic instead.
    #[arg(long = "pipeline-stats", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true, hide = true)]
    pub pipeline_stats: bool,

    /// Per-edge instrumentation level: off | summary | timeline | deep.
    ///
    /// `summary` adds per-edge throughput/occupancy/latency + a bottleneck
    /// verdict to the end-of-run report; `timeline` also writes a per-tick TSV
    /// (see `--pipeline-trace-out`); `deep` adds direct dwell/park-time latency.
    /// Diagnostic only — throughput is slightly depressed under tracing; confirm
    /// final wall/RSS with the flag off. Overridable via `FGUMI_PIPELINE_TRACE`.
    ///
    /// Typed `InstrumentationLevel`, parsed by its `FromStr` (no `value_parser`),
    /// so an invalid value is rejected at parse time — matching `--temp-codec`.
    #[arg(long = "pipeline-trace", default_value = "off", hide = true)]
    pub pipeline_trace: InstrumentationLevel,

    /// Path for the `--pipeline-trace timeline` per-tick TSV
    /// (default `pipeline-trace.tsv` in the working directory).
    #[arg(long = "pipeline-trace-out", hide = true)]
    pub pipeline_trace_out: Option<std::path::PathBuf>,
}

/// Sort-stage tuning, projected out of the [`Sort`] CLI struct for the chain
/// builder's `add_sort` (which reads these values from the
/// [`crate::pipeline::chains::StageOptionsBag`] rather than from `Sort`
/// directly).
#[fgumi_cli_macros::multi_options("sort", "Sort Options")]
#[derive(Debug, Clone, clap::Args)]
#[allow(clippy::struct_excessive_bools)]
pub struct SortOptions {
    /// Sort order.
    ///
    /// Queryname sort supports sub-sort specifiers:
    ///   `queryname`                  Lexicographic byte ordering (default, fast)
    ///   `queryname::lexicographic`   Explicit lexicographic ordering (alias: `queryname::lex`)
    ///   `queryname::lexicographical` Alias; written as `queryname:lexicographical` in `@HD` SS
    ///   `queryname::natural`         Natural numeric ordering (samtools-compatible)
    #[arg(long = "order", default_value = "template-coordinate", value_parser = SortOrderArg::parse)]
    pub order: SortOrderArg,

    /// Which optional lanes to keep in the template-coordinate sort key.
    ///
    /// Smaller keys use less memory and spill less. Only meaningful for
    /// `--order template-coordinate`; ignored for other orders.
    ///
    ///   (omitted)            Auto-detect from the first record + verify (default).
    ///   full                 Keep all lanes (CB + MI). Largest key.
    ///   none                 Drop all optional lanes (smallest, bulk pre-group).
    ///   cb,mi                Comma/space list; keep the named lanes.
    ///
    /// The library is always part of the key. The `library` token is still
    /// accepted for compatibility and has no effect (`library` alone is auto).
    /// For a header with more than 16,383 reference sequences the CB lane is
    /// always kept: it also carries the strands and library, which no longer fit
    /// beside the wider tids.
    ///
    /// A record carrying a value in a dropped lane aborts the sort with a message
    /// naming the field and the token to re-include it.
    #[arg(long = "key-types", value_parser = parse_key_types)]
    pub key_types: Option<KeyTypesSpec>,

    /// Maximum memory for in-memory sorting.
    ///
    /// Default is "768M" per thread (matching samtools behavior). Pass "auto"
    /// to detect system memory and subtract --memory-reserve, leaving room
    /// for the OS and co-running processes (e.g. an aligner). Explicit values
    /// like "512M", "1G", "4GiB" are per-thread when --memory-per-thread is
    /// enabled (default).
    ///
    /// When the limit is reached, sorted chunks spill to temporary files.
    ///
    /// The record buffer's budget covers the records and their sort refs (24 to
    /// 56 bytes per record, by sort order and key lanes): a run holds records
    /// until the records plus their refs reach it, the refs estimated from the
    /// previous run's mean record size (a run of much shorter records than the
    /// one before it can exceed the budget). The queue budget is separate from
    /// it, as is the final merge's spill read-ahead. If any of several
    /// inputs is not BGZF, or some of their read-group or program IDs must be
    /// renamed, an eighth of the record buffer's budget (at most 64 MiB, or 512
    /// MiB if an input is CRAM) goes to that while they are read.
    ///
    /// The two budgets scale by different thread counts: the record buffer by
    /// the effective sort-phase thread count (the sort phase fills it) —
    /// min(`--sort::sort-threads`, worker pool) when that flag is set, else
    /// --threads — and the queue budget by --threads (the width of the
    /// ingest/output plumbing), so their resolved totals can differ.
    #[arg(short = 'm', long = "max-memory", default_value = DEFAULT_SORT_MAX_MEMORY, value_parser = parse_memory)]
    pub max_memory: MemoryLimit,

    /// Memory to reserve for other processes when --max-memory=auto.
    ///
    /// "auto" (default) reserves min(10 GiB, 50% of system memory). Explicit
    /// values like "10G", "8GiB" set a fixed reservation. Set higher when
    /// running alongside a memory-intensive aligner (e.g. `bwa mem` with a
    /// human genome index uses ~8 GiB).
    ///
    /// Ignored when --max-memory is set to an explicit value.
    #[arg(long = "memory-reserve", default_value = "auto", value_parser = parse_memory_reserve)]
    pub memory_reserve: MemoryReserve,

    /// Scale memory limit by thread count (samtools behavior).
    ///
    /// When enabled (default), --max-memory specifies memory per thread. Total
    /// memory = `max_memory` × the effective sort-phase thread count —
    /// min(`--sort::sort-threads`, worker pool) when that flag is set, else
    /// --threads — since the sort phase is what fills the in-memory buffer. A
    /// `--sort::sort-threads` below --threads therefore shrinks the buffer.
    /// Disable for fixed total memory.
    ///
    /// This formula is for the in-memory sort buffer. --max-memory also bounds
    /// the inter-stage queue budget (see its docs), which scales by --threads
    /// alone, so the two totals can differ.
    #[arg(long = "memory-per-thread", value_name = "true|false", default_value = "true", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub memory_per_thread: bool,

    /// Temporary directory for intermediate files. Repeatable.
    ///
    /// Pass `-T <path>` one or more times to spread spill chunks across multiple
    /// directories in free-space-aware round-robin order. Useful when one
    /// filesystem is too small or slower than the aggregate of several.
    ///
    /// If no flags are given and the `FGUMI_TMP_DIRS` environment variable is
    /// set, its value is parsed as a `PATH`-style list (colon-separated on
    /// Unix, semicolon-separated on Windows) and used instead.
    ///
    /// If neither is provided, the system default temp directory is used.
    /// For best performance, use fast SSDs.
    #[arg(short = 'T', long = "tmp-dir", action = clap::ArgAction::Append)]
    pub tmp_dirs: Vec<PathBuf>,

    /// Workers the sort phase may use, at most the chain's worker pool:
    /// --threads, raised to 4 when the chain has a zipper or subprocess-aligner
    /// stage (a larger value warns and is clamped).
    ///
    /// Bounds the sort ingest steps, spill compression and the per-run sort
    /// together. While a run's parallel sort runs it holds the whole limit, so
    /// the capped ingest and spill-compression steps pause until it finishes;
    /// the serial coordination thread is not counted. Unset, nothing is capped.
    /// Also sizes the memory budget (`--memory-per-thread`
    /// multiplies by this count; unset, by --threads), so a value below
    /// --threads shrinks the buffer and spills sooner. The output is
    /// byte-identical either way.
    #[arg(long = "sort-threads")]
    pub sort_threads: Option<usize>,

    /// Workers the merge phase may use, at most the chain's worker pool:
    /// --threads, raised to 4 when the chain has a zipper or subprocess-aligner
    /// stage (a larger value warns and is clamped).
    ///
    /// Caps concurrent spill decompression and the in-memory fast-path gather,
    /// and output compression only when sort is the only runall stage
    /// (--start-from sort --stop-after sort). While the parallel gather runs it
    /// holds the whole limit, so the capped steps pause until it finishes; the
    /// serial merge thread is not counted. Unset, nothing is capped.
    /// Never resizes the memory budget; the output is byte-identical.
    #[arg(long = "merge-threads")]
    pub merge_threads: Option<usize>,

    /// Compression level for temporary chunk files (0-9).
    ///
    /// Applies to the codec selected by `--temp-codec`:
    ///   * For `bgzf`, level 0 produces uncompressed (stored) BGZF blocks
    ///     (fastest, uses most disk space); 1..=9 are libdeflate levels.
    ///   * For `zstd`, only 1..=9 are valid; the standalone `sort` command
    ///     rejects level 0 with `--temp-codec zstd` at start-up
    ///     (`Sort::execute_sort`), since zstd has no equivalent "stored" mode
    ///     and silently remapping it to 1 would surprise users counting on
    ///     uncompressed spill. Clap only enforces the per-field range (0..=9)
    ///     here; the cross-field zstd/level-0 check lives in
    ///     [`SortOptions::validate_spill_settings`] (shared with
    ///     `Sort::execute_sort`). A chain consumer that builds a sort stage from
    ///     a `SortOptions`/`MultiSortOptions` must call
    ///     `validate_spill_settings()` before stage construction to reject the
    ///     combination up front rather than failing on the first spill.
    ///
    /// Level 1 (default) provides fast compression with reasonable space savings.
    /// Higher levels (up to 9) provide better compression but are slower.
    #[arg(long = "temp-compression", default_value = "1", value_parser = clap::value_parser!(u32).range(0..=9))]
    pub temp_compression: u32,

    /// Codec used for temporary spill chunks: `zstd` (default) or `bgzf`.
    ///
    /// zstd is significantly faster than bgzf at comparable compression
    /// ratios for BAM-record data; we default to zstd because spill files
    /// are internal to the sort and never read by other tools. Pass `bgzf`
    /// to fall back to the legacy on-disk format.
    #[arg(long = "temp-codec", default_value = "zstd")]
    pub temp_codec: fgumi_sort::SpillCodec,

    /// Maximum number of live temporary spill runs; adjacent runs are merged
    /// when the limit is reached.
    ///
    /// Large inputs spill many sorted runs to disk. When the number of live
    /// runs reaches this limit, adjacent runs are merged together — the
    /// smallest first — until the count is back under it, so the final k-way
    /// merge opens fewer files at once. That merge is the only reason the limit
    /// exists: it opens every remaining run at once, so the limit bounds how
    /// many file descriptors the sort needs. Output is unchanged either way.
    ///
    /// Consolidation rewrites data that is already sorted, so it is pure
    /// overhead whenever the descriptor budget could have carried the runs.
    /// Raising this avoids it on very large inputs (at the cost of more open
    /// file descriptors during the final merge); lowering it keeps fewer files
    /// open. Must be at least 2 (enforced by the shared clap value parser); to
    /// effectively disable consolidation, pass a value larger than the number
    /// of runs you expect to spill.
    ///
    /// "auto" (default) sizes the limit to the process's soft open-file limit
    /// (`ulimit -n`), less a reserve for the input, output and index handles,
    /// and capped at a tested maximum. Explicit values like "64", "256" pin it.
    /// The standalone `sort` command reports at start-up (`Sort::execute_sort`)
    /// when a pinned value exceeds the open-file budget; this field itself
    /// carries no such check, so nothing warns on a `SortOptions`/
    /// `MultiSortOptions` value that overruns the budget until (and unless) a
    /// future consumer applies it.
    #[arg(long = "max-temp-files", default_value = "auto", value_parser = parse_max_temp_files)]
    pub max_temp_files: MaxTempFiles,

    /// Emit the sort's performance diagnostics (`--sort-stats`).
    #[arg(long = "sort-stats", default_value_t = false, hide = true)]
    pub sort_stats: bool,
}

impl Default for SortOptions {
    fn default() -> Self {
        Self {
            order: SortOrderArg::TemplateCoordinate,
            key_types: None,
            max_memory: parse_memory(DEFAULT_SORT_MAX_MEMORY).expect("valid default"),
            memory_reserve: parse_memory_reserve("auto").expect("valid default"),
            memory_per_thread: true,
            tmp_dirs: Vec::new(),
            sort_threads: None,
            merge_threads: None,
            temp_compression: 1,
            temp_codec: fgumi_sort::SpillCodec::Zstd,
            max_temp_files: parse_max_temp_files("auto").expect("valid default"),
            sort_stats: false,
        }
    }
}

/// Rejects the one invalid temp-codec/compression pairing: zstd with level 0.
///
/// zstd has no level-0 "stored" (uncompressed) mode, so silently remapping to 1
/// would surprise users who pass `--temp-compression 0` to disable temp
/// compression (which works for BGZF). This is the single cross-field check
/// shared by the standalone `sort` command ([`Sort::execute_sort`]) and by
/// [`SortOptions::validate_spill_settings`] so a chain consumer (e.g. a fused `runall`) can
/// reject the combination before constructing the spill stages, rather than
/// failing later during lazy compressor creation on the first spill.
fn reject_zstd_uncompressed(
    temp_compression: u32,
    temp_codec: fgumi_sort::SpillCodec,
) -> Result<()> {
    if temp_compression == 0 && matches!(temp_codec, fgumi_sort::SpillCodec::Zstd) {
        bail!(
            "--temp-compression 0 is only supported with --temp-codec bgzf; \
             zstd does not have an uncompressed mode. Pass --temp-codec bgzf \
             to keep level-0 spill, or pick a zstd level >= 1."
        );
    }
    Ok(())
}

impl SortOptions {
    /// Validates the cross-field spill settings that clap's per-field parsers
    /// cannot express.
    ///
    /// Named distinctly from the macro-generated `MultiSortOptions::validate`
    /// (which only checks required-ness while converting a `MultiSortOptions`
    /// into a `SortOptions`, and does *not* run this check): a chain consumer
    /// holding a `SortOptions` must call this explicitly so the zstd/level-0
    /// combination (zstd has no uncompressed mode) is rejected up front rather
    /// than during the first spill. A chain consumer that builds a sort stage
    /// from a `SortOptions`/`MultiSortOptions` (e.g. a fused `runall`) should
    /// call this before stage construction.
    pub fn validate_spill_settings(&self) -> Result<()> {
        reject_zstd_uncompressed(self.temp_compression, self.temp_codec)
    }
}

impl Sort {
    /// Preserve the single-input file/stdin policy; multiple inputs default to
    /// verification even when an input is stdin.
    fn verify_crc(&self) -> bool {
        if let [input] = self.input.as_slice() {
            resolve_check_crc(self.check_crc, self.no_check_crc, input)
        } else {
            self.check_crc || !self.no_check_crc
        }
    }

    /// Projects the parsed CLI flags into [`SortOptions`] for the chain builder.
    #[must_use]
    pub fn to_sort_options(&self) -> SortOptions {
        SortOptions {
            order: self.order,
            key_types: self.key_types,
            max_memory: self.max_memory,
            memory_reserve: self.memory_reserve,
            memory_per_thread: self.memory_per_thread,
            tmp_dirs: self.tmp_dirs.clone(),
            sort_threads: self.sort_threads,
            merge_threads: self.merge_threads,
            temp_compression: self.temp_compression,
            temp_codec: self.temp_codec,
            max_temp_files: self.max_temp_files,
            sort_stats: self.sort_stats,
        }
    }

    /// Projects the sort command's single memory budget onto the pipeline's
    /// inter-stage queue budget ([`QueueMemoryOptions`]).
    ///
    /// The sort command exposes exactly one memory knob (`--max-memory`, plus
    /// `--memory-reserve` and `--memory-per-thread`), so that one knob bounds
    /// *both* the sorter's in-memory record buffer (via [`Self::to_sort_options`])
    /// and the bytes held in the queues between pipeline stages. Without this the
    /// chain hardcoded `QueueMemoryOptions::default()` (768 MiB/thread), so a small
    /// `--max-memory` shrank the record buffer while the queues stayed large.
    ///
    /// The two budgets do not resolve to the same *number*: the sorter scales by
    /// the effective sort-phase count (`PhaseThreads::memory_budget_threads`:
    /// an explicit `--sort-threads` within the worker pool, else `--threads`),
    /// since the sort phase is what fills the buffer, whereas the queue budget scales by plain `--threads`
    /// (the width of the ingest/output plumbing the queues track). So a run with
    /// `--sort-threads` < `--threads` resolves a smaller per-command sorter
    /// budget than queue budget for the same `--max-memory`; that asymmetry is
    /// intentional, not a drift.
    ///
    /// Two consequences of sharing the flag are deliberate and benign:
    /// - The default queue budget now follows `--max-memory`'s default (`"768M"`
    ///   = 768 MB decimal via the size parser), marginally below the former
    ///   hardcoded `QueueMemoryOptions::default()` of 768 MiB. This aligns the
    ///   queue default with the sorter's own default rather than leaving the two
    ///   at different units.
    /// - A large or `auto` `--max-memory` does not balloon queue memory: the
    ///   queue budget is a ceiling (see [`QueueMemoryOptions`]). At startup,
    ///   each budgeted queue gets `min(declared limit, share)`, where share
    ///   is `max(total budget / budgeted queue count, 1 MiB)`, independently of
    ///   whether the budget exceeds the sum of the declared limits. The floor
    ///   never grows a queue declared below 1 MiB, but can make the combined
    ///   limits exceed a very small budget. Fixed-limit queues keep their
    ///   declared limits and are excluded from the split.
    #[must_use]
    pub fn queue_memory_options(&self) -> QueueMemoryOptions {
        crate::commands::common::sort_chain_runtime(
            self.max_memory,
            self.memory_reserve,
            self.memory_per_thread,
        )
        .1
    }

    /// Builds the declarative [`ChainSpec`] that `fgumi sort` runs.
    ///
    /// Extracted from [`Self::execute_sort`] so the wiring is unit-testable: the
    /// spec's `queue_memory` (see [`Self::queue_memory_options`]), `stages`,
    /// `threading`, and `write_index`-selected sink are all otherwise only
    /// exercised through a full run, where a dropped knob is invisible (it does
    /// not change output bytes).
    ///
    /// `sink` is the staged output's (`StagedSortOutput::sink`), the one place
    /// the output format and index kind are derived from the destination name.
    ///
    /// `resolved_tmp_dirs` is the already-resolved temp-dir list (CLI flags with
    /// the `FGUMI_TMP_DIRS` fallback applied); it is baked into the `SortOptions`
    /// verbatim because `add_sort` reads `SortOptions.tmp_dirs` and never consults
    /// the environment.
    ///
    /// `resolved_max_temp_files` is the already-resolved `--max-temp-files`
    /// value (see [`Self::resolved_max_temp_files`]), computed once by the
    /// caller from a single `RLIMIT_NOFILE` snapshot and baked in here as
    /// `MaxTempFiles::Fixed`. This avoids the chain builder re-resolving
    /// `MaxTempFiles::Auto` itself from a second, independent snapshot that
    /// could disagree with the one used for the startup banner.
    fn build_sort_chain_spec(
        &self,
        sink: SinkSpec,
        resolved_tmp_dirs: Vec<PathBuf>,
        resolved_max_temp_files: usize,
        read_buffer: usize,
        command_line: &str,
    ) -> ChainSpec {
        let (scheduler, queue_memory) = crate::commands::common::sort_chain_runtime(
            self.max_memory,
            self.memory_reserve,
            self.memory_per_thread,
        );
        let mut sort_options = self.to_sort_options();
        sort_options.tmp_dirs = resolved_tmp_dirs;
        // Bake in the already-resolved value so the chain builder does not
        // re-resolve `Auto` itself (which would take an independent
        // `RLIMIT_NOFILE` snapshot that could disagree with the one used for
        // the startup banner above).
        sort_options.max_temp_files = MaxTempFiles::Fixed(resolved_max_temp_files);

        let stage_opts = StageOptionsBag { sort: Some(sort_options), ..Default::default() };
        ChainSpec {
            stages: vec![Stage::Sort],
            source: if let [input] = self.input.as_slice() {
                SourceSpec::Bam(input.clone())
            } else {
                SourceSpec::alignment_files(self.input.clone())
                    .expect("execute checks input count before building the sort spec")
            },
            sink,
            stage_opts,
            threading: ThreadingOptions { threads: Some(self.threads) },
            compression: self.compression.clone(),
            // The runtime every sort-chain command shares (`sort_chain_runtime`:
            // the deadlock monitor on, and the inter-stage queue budget bounded by
            // the same `--max-memory` as the sorter buffer, see
            // `queue_memory_options`). The queue budget scales by `--threads`; the
            // sorter's by the effective sort-phase count
            // (`PhaseThreads::memory_budget_threads`). The sort command's
            // diagnostic flags are forwarded on top (sort does not flatten
            // `SchedulerOptions`) — this is what makes
            // `fgumi sort --pipeline-trace <level>` reach the chain.
            scheduler: SchedulerOptions {
                deadlock: self.deadlock,
                pipeline_stats: self.pipeline_stats,
                pipeline_trace: self.pipeline_trace,
                pipeline_trace_out: self.pipeline_trace_out.clone(),
                ..scheduler
            },
            queue_memory,
            async_reader: false,
            // Already sized by `effective_read_buffer` (zero for a regular file);
            // the chain builder takes it out of the sort's budget.
            read_buffer,
            // Thread the sort command's --read-streams into the chain's BAM
            // source: anything but Fixed(1) over a regular BGZF file selects the
            // chain-native input reads (Auto ratchets the stream count, Fixed(n)
            // pins it); Fixed(1) is the plain sequential reader.
            read_streams: self.read_streams,
            // Single input keeps the file/stdin policy; multiple inputs default
            // to verification, including stdin. The spliced block source and
            // both decode paths use this same setting.
            verify_crc: self.verify_crc(),
            command_line: command_line.to_string(),
            side_outputs: Vec::new(),
        }
    }
}

/// Environment variable name for the fallback temp-dir list, parsed as a
/// `PATH`-style list when no `-T/--tmp-dir` flags are passed.
pub(crate) const TMP_DIRS_ENV: &str = "FGUMI_TMP_DIRS";

/// `--max-memory`'s default (samtools-compatible), and the value a fused
/// runall sort uses for `--sort::max-memory auto`.
pub(crate) const DEFAULT_SORT_MAX_MEMORY: &str = "768M";

/// Resolve the final list of temp directories for a sort run.
///
/// Precedence: CLI flags (if non-empty) > `FGUMI_TMP_DIRS` env var > empty.
/// Empty strings and whitespace-only entries are filtered out of the env-var
/// value so that `FGUMI_TMP_DIRS=:` or trailing separators don't produce bogus
/// paths.
pub(crate) fn resolve_tmp_dirs(cli: &[PathBuf], env_value: Option<&str>) -> Vec<PathBuf> {
    if !cli.is_empty() {
        return cli.to_vec();
    }

    let Some(value) = env_value else { return Vec::new() };
    if value.is_empty() {
        return Vec::new();
    }

    std::env::split_paths(value)
        .filter(|p| !p.as_os_str().is_empty())
        .filter(|p| !p.to_string_lossy().trim().is_empty())
        .collect()
}

/// Parse the cell tag for template-coordinate sort/verify, returning `None`
/// for other sort orders.
pub(crate) fn parse_cell_tag(order: SortOrderArg) -> Result<Option<SamTag>> {
    if matches!(order, SortOrderArg::TemplateCoordinate) { Ok(Some(SamTag::CB)) } else { Ok(None) }
}

/// Parse `--key-types` into a [`KeyTypesSpec`].
///
/// `full` | `none`/`""` | comma/space list of `cb`,`mi`. Unknown tokens are
/// rejected. `mi` maps to the `tertiary` lane. `library` is accepted and ignored:
/// the library ordinal is always in the key (the `secondary` lane). A list that
/// names only `library` is therefore the same as omitting the option (auto).
pub(crate) fn parse_key_types(s: &str) -> Result<KeyTypesSpec, String> {
    let s = s.trim();
    if s.eq_ignore_ascii_case("full") {
        return Ok(KeyTypesSpec::Full);
    }
    if s.is_empty() || s.eq_ignore_ascii_case("none") {
        return Ok(KeyTypesSpec::None);
    }
    let mut cb = false;
    let mut tertiary = false;
    let mut only_library = true;
    for tok in s.split([',', ' ']).filter(|t| !t.is_empty()) {
        let tok = tok.to_ascii_lowercase();
        only_library &= tok == "library";
        match tok.as_str() {
            "cb" => cb = true,
            "mi" => tertiary = true,
            "library" => {}
            other => {
                return Err(format!(
                    "unknown --key-types token '{other}', expected 'full', 'none', \
                     or a list of 'cb','mi'"
                ));
            }
        }
    }
    if only_library {
        return Ok(KeyTypesSpec::Auto);
    }
    Ok(KeyTypesSpec::Explicit { cb, tertiary })
}

/// Whether a sort failed on a record whose CB or MI key lane the first record
/// did not have. The error is string-backed, so it is recognised by its text.
pub(crate) fn is_key_lane_error(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        let message = cause.to_string();
        message.contains("value absent from the input's first record;")
            && message.contains("re-run with --key-types")
    })
}

/// What to do about [`is_key_lane_error`] with several inputs, `flag` being the
/// command's name for `--key-types`.
pub(crate) fn several_inputs_key_lane_advice(flag: &str) -> String {
    format!(
        "with multiple inputs, optional key lanes are inferred from the first record across all \
         inputs; use {flag} full for heterogeneous CB/MI tags"
    )
}

impl Command for Sort {
    fn execute(&self, command_line: &str) -> Result<()> {
        if self.input.is_empty() {
            bail!("at least one --input is required");
        }
        if self.verify && self.input.len() != 1 {
            bail!(
                "--verify requires exactly one input; multiple inputs are only supported for sorting"
            );
        }
        if self.verify && self.output.is_some() {
            bail!("--verify cannot be used with --output");
        }
        if self.verify && self.write_index {
            bail!("--write-index cannot be used with --verify");
        }
        // A BAI is written to a sidecar path beside a seekable file, and a pipe
        // is neither. Rejected up front rather than at the writer, so the run
        // fails before streaming a BAM it could never index.
        if self.write_index && self.output.as_deref().is_some_and(is_stdout_path) {
            bail!(
                "--write-index cannot be used with output to stdout: an index requires a \
                 seekable file, so give --output a path"
            );
        }

        // Validate inputs. Exempt stdin paths (`-` / `/dev/stdin`): the sort
        // engine reads stdin in a single pass (a `TeeReader` reads the header,
        // then a `ChainedReader` replays it and streams the rest), so a
        // file-existence check would spuriously reject it — matching the stdin
        // exemption in group/dedup/clip. `--verify` takes the same single-pass
        // path, so it is not an exception.
        for input in &self.input {
            validate_input_exists(input, "Input BAM")?;
        }

        // Either --output or --verify must be specified
        if !self.verify && self.output.is_none() {
            bail!("Either --output or --verify must be specified");
        }

        if self.verify {
            // `--verify` reads through a separate noodles-backed reader that
            // always verifies CRC, so the chain's `--check-crc`/`--no-check-crc`
            // policy never reaches it. Warn rather than silently ignore a flag
            // the user set.
            if self.check_crc || self.no_check_crc {
                warn!(
                    "--check-crc/--no-check-crc have no effect with --verify: verification always \
                     reads and checks every block; the flags apply only when sorting to --output"
                );
            }
            return self.execute_verify();
        }

        self.execute_sort(command_line)
    }
}

impl Sort {
    /// The effective per-phase thread counts for this run — the same resolver
    /// the chain builder's `add_sort` sizes the chain with, so the banner
    /// below reports exactly the counts the chain runs with.
    fn phase_threads(&self) -> crate::commands::common::PhaseThreads {
        crate::commands::common::PhaseThreads::resolve(
            self.threads,
            self.sort_threads,
            self.merge_threads,
        )
    }

    /// The spill-file consolidation limit this command will use.
    ///
    /// The engine's own default is a fixed, portable value; sizing it to the
    /// host's descriptor budget is a decision the command line makes, so it is
    /// resolved here and passed down. Resolving in one place keeps the number
    /// that gets logged identical to the number the engine is handed.
    fn resolved_max_temp_files(&self, soft_nofile: Option<u64>) -> usize {
        match self.max_temp_files {
            MaxTempFiles::Auto => fgumi_sort::temp_file_limit_from_nofile(soft_nofile),
            MaxTempFiles::Fixed(limit) => limit,
        }
    }

    /// Parse the cell tag for template-coordinate sort/verify, returning `None`
    /// for other sort orders.
    fn parse_cell_tag(&self) -> Result<Option<SamTag>> {
        parse_cell_tag(self.order)
    }
}

/// The line naming the spill-file limit in force, for the run configuration log.
///
/// Returns the string rather than logging it so the wording — in particular
/// whether the number was asked for, derived from a budget this line then names,
/// or fell back to the portable default — is assertable without a log capture.
fn max_temp_files_log_line(
    setting: MaxTempFiles,
    resolved: usize,
    soft_nofile: Option<u64>,
) -> String {
    match (setting, soft_nofile) {
        (MaxTempFiles::Fixed(_), _) => format!("Max temp files: {resolved}"),
        (MaxTempFiles::Auto, Some(soft)) => {
            format!("Max temp files: {resolved} (derived from RLIMIT_NOFILE soft limit {soft})")
        }
        (MaxTempFiles::Auto, None) => format!("Max temp files: {resolved} (default)"),
    }
}

/// The warning for a spill-file limit that overruns the process's descriptor
/// budget, or `None` when `resolved` fits.
///
/// Checked for explicit limits too, not just derived ones. A derived limit is
/// clamped to the budget and can only fall short of it when the budget is below
/// the floor; an explicit limit can overrun it outright, which makes it the case
/// more likely to fail — so the advice names `--max-temp-files` only when the
/// user actually set it, and otherwise points at `ulimit -n`, the only lever
/// left.
fn fd_budget_warning(
    setting: MaxTempFiles,
    resolved: usize,
    soft_nofile: Option<u64>,
) -> Option<String> {
    if fgumi_sort::fits_nofile_budget(soft_nofile, resolved) {
        return None;
    }
    let advice = if matches!(setting, MaxTempFiles::Fixed(_)) {
        "lower --max-temp-files or raise the open file limit with `ulimit -n`"
    } else {
        "raise the open file limit with `ulimit -n`"
    };
    Some(format!(
        "A spill-file limit of {resolved} exceeds this process's open file budget; \
         {advice} if the sort fails with \"Too many open files\"."
    ))
}

/// The read buffer may take at most `1 / READ_BUFFER_BUDGET_DIVISOR` of the
/// resolved memory budget (a quarter), so a small budget stays mostly sort
/// buffer.
const READ_BUFFER_BUDGET_DIVISOR: usize = 4;

/// The read buffer the sort runs with: `requested` (`--read-buffer`), capped at
/// a quarter of `memory_budget` (the resolved `--max-memory` total, out of
/// which the buffer is taken), and `0` when the input is not a stream (a
/// regular file has no writer to block, so it keeps the whole budget).
fn effective_read_buffer(requested: usize, memory_budget: usize, input_is_stream: bool) -> usize {
    if input_is_stream { requested.min(memory_budget / READ_BUFFER_BUDGET_DIVISOR) } else { 0 }
}

/// The startup line naming the read buffer in force and where it came from.
///
/// Returned rather than logged so the wording is assertable without a log
/// capture.
fn read_buffer_log_line(
    requested: usize,
    effective: usize,
    memory_budget: usize,
    input_is_stream: bool,
) -> String {
    let size = |bytes: usize| ByteSize(bytes as u64);
    if requested == 0 {
        "Read buffer: off (--read-buffer 0)".to_string()
    } else if !input_is_stream {
        "Read buffer: off (the input is not a pipe, FIFO or other stream)".to_string()
    } else if effective < requested {
        format!(
            "Read buffer: {} (--read-buffer {} capped at a quarter of the {} memory budget; sort \
             buffer {})",
            size(effective),
            size(requested),
            size(memory_budget),
            size(memory_budget - effective)
        )
    } else {
        format!(
            "Read buffer: {} (taken from the {} memory budget; sort buffer {})",
            size(effective),
            size(memory_budget),
            size(memory_budget - effective)
        )
    }
}

impl Sort {
    /// Execute sort mode: read, sort, and write output.
    fn execute_sort(&self, command_line: &str) -> Result<()> {
        let output = self.output.as_ref().expect("output required for sort mode");
        #[cfg(not(feature = "cram"))]
        if fgumi_bam_io::is_cram_path(output) {
            bail!("{}", crate::pipeline::chains::validate::cram_requires_feature(output));
        }
        if self.input.len() > 1 {
            crate::pipeline::steps::source::spliced_alignment::validate_paths(&self.input)?;
            let inputs: Vec<_> =
                self.input.iter().map(|path| (path.as_path(), "--input")).collect();
            let index =
                crate::pipeline::chains::sink_spec::IndexKind::for_path(output).sidecar(output);
            let mut outputs = vec![(output.as_path(), "--output")];
            if self.write_index {
                outputs.push((index.as_path(), "--write-index sidecar"));
            }
            crate::commands::common::reject_writes_aliasing_inputs(&inputs, &outputs)?;
        }

        // --write-index only valid for coordinate sort
        if self.write_index && !matches!(self.order, SortOrderArg::Coordinate) {
            bail!("--write-index is only valid for coordinate sort");
        }

        // zstd has no level-0 "stored" mode; silently remapping to 1 would
        // surprise users who pass --temp-compression 0 to disable temp
        // compression (which works for BGZF). Reject the combination
        // explicitly, via the same shared check `SortOptions::validate_spill_settings` uses.
        reject_zstd_uncompressed(self.temp_compression, self.temp_codec)?;

        // The "Sorting BAM ..." start line and its completion line are both owned
        // by the chain's `SortSummaryFinalizeHook` timer (`add_sort` constructs an
        // `OperationTimer::new("Sorting BAM")` there). execute_sort no longer
        // builds its own timer — doing so logged the identical start line twice.

        // Resolve the per-phase thread contract once, warn about clamped
        // overrides once (never in the chain builder, which runs once per
        // command anyway), and size the budget by the effective sort-phase
        // count.
        let phases = self.phase_threads();
        phases.warn_if_clamped(
            "",
            crate::commands::common::PhaseThreads::budget_scales_per_thread(
                self.max_memory,
                self.memory_per_thread,
            ),
        );
        let budget_threads = phases.memory_budget_threads();
        let effective_memory = resolve_memory_budget(
            self.max_memory,
            self.memory_reserve,
            budget_threads,
            self.memory_per_thread,
        )?;

        let cell_tag = self.parse_cell_tag()?;

        // One reading of the descriptor budget serves the whole run: the limit
        // handed to the sorter, the budget named in the log line, and the check
        // the warning makes all derive from this value, so they cannot describe
        // different limits if `RLIMIT_NOFILE` changes mid-run.
        let soft_nofile = fgumi_sort::soft_nofile();
        let stream_handles =
            crate::pipeline::steps::source::spliced_alignment::stream_handle_reservation(
                &self.input,
            );
        let spill_nofile = soft_nofile.map(|soft| soft.saturating_sub(stream_handles));

        debug!("Starting Sort");
        if let [input] = self.input.as_slice() {
            info!("Input: {}", input.display());
        } else {
            for (index, input) in self.input.iter().enumerate() {
                info!("Input {}: {}", index + 1, input.display());
            }
        }
        info!("Output: {}", output.display());
        info!("Sort order: {:?}", self.order);
        if let [input] = self.input.as_slice() {
            log_check_crc(self.check_crc, self.no_check_crc, input);
        } else {
            let reason = if self.check_crc {
                " (--check-crc)"
            } else if self.no_check_crc {
                " (--no-check-crc)"
            } else {
                " (multiple inputs)"
            };
            info!("CRC verify: {}{reason}", if self.verify_crc() { "on" } else { "off" });
        }
        if let Some(ct) = cell_tag {
            let ct_bytes = *ct;
            info!("Cell tag: {}{}", ct_bytes[0] as char, ct_bytes[1] as char);
        }
        if let MemoryLimit::Fixed(per_thread) = self.max_memory {
            if self.memory_per_thread {
                // `resolve_memory_budget` sizes one global budget for the whole
                // run; the multiplier is the effective sort-phase count
                // (`PhaseThreads::memory_budget_threads`) -- never `--merge-threads`.
                // Name the flag it came from so this line and the per-phase
                // counts below cannot be read as disagreeing.
                info!(
                    "Max memory: {} ({}/thread x {} threads, from {})",
                    ByteSize(effective_memory as u64),
                    ByteSize(per_thread as u64),
                    budget_threads,
                    phases.memory_budget_threads_flag()
                );
            } else {
                info!("Max memory: {} (fixed)", ByteSize(effective_memory as u64));
            }
        }
        // Report the effective per-phase thread counts (not the raw --threads,
        // which is only where --sort-threads/--merge-threads default from):
        // logging the flag alone reports 1 thread for a run that asked for more.
        info!("Threads: {}", fgumi_sort::format_thread_counts(phases.phase1, phases.phase2));
        info!("Temp compression level: {}", self.temp_compression);
        // The resolved max-temp-files the sort will actually consolidate at,
        // sourced the same way as the thread counts above so the banner cannot
        // drift from the value handed to the sort.
        let max_temp_files = self.resolved_max_temp_files(spill_nofile);
        if stream_handles > 0 {
            info!(
                "Reserved input stream handles: {stream_handles} (subtracted from the spill descriptor budget)"
            );
        }
        info!("{}", max_temp_files_log_line(self.max_temp_files, max_temp_files, soft_nofile));
        if let Some(warning) = fd_budget_warning(self.max_temp_files, max_temp_files, spill_nofile)
        {
            warn!("{warning}");
        }
        if self.write_index {
            info!("Write index: enabled");
        }
        let input_is_stream = self.input.iter().any(fgumi_bam_io::is_stream_input);
        let read_buffer =
            effective_read_buffer(self.read_buffer, effective_memory, input_is_stream);
        info!(
            "{}",
            read_buffer_log_line(self.read_buffer, read_buffer, effective_memory, input_is_stream)
        );
        let env_value = std::env::var(TMP_DIRS_ENV).ok();
        let resolved_tmp_dirs = resolve_tmp_dirs(&self.tmp_dirs, env_value.as_deref());
        if !resolved_tmp_dirs.is_empty() {
            let joined = resolved_tmp_dirs
                .iter()
                .map(|p| p.display().to_string())
                .collect::<Vec<_>>()
                .join(", ");
            info!("Temp directories: {joined}");
        }

        // `--read-streams` and `--sort-stats` are threaded end-to-end (into the
        // chain's BAM source and `SortMerge` respectively, below); no warn shim
        // needed for either.

        // --- cutover: run via the chain instead of sorter.sort() ---
        // (The banner's thread numbers come from `phase_threads()` above, the
        //  same resolver the chain builder uses.)
        //
        // `output` is already bound at the top of this method (validated in `execute`),
        // and `resolved_tmp_dirs` was resolved above for the banner; hand both to the
        // (unit-tested) spec builder, along with `max_temp_files` (already resolved
        // above from a single `RLIMIT_NOFILE` snapshot) so the chain builder does not
        // re-resolve `Auto` itself from a second, independent snapshot.
        // `resolved_tmp_dirs` is moved here — its last borrow was the banner log above.
        // The chain writes a staged temp (and its BAI); it replaces the
        // destination only after a successful run that wrote every record it
        // read (`StagedSortOutput`), so a failed sort leaves the destination as
        // it was.
        let staged = crate::pipeline::chains::staged_output::StagedSortOutput::create(
            output,
            self.write_index,
            "sort",
        )?;
        if let [input] = self.input.as_slice() {
            staged.validate_input(input)?;
        } else {
            staged.validate_inputs(&self.input)?;
        }
        let spec = self.build_sort_chain_spec(
            staged.sink(),
            resolved_tmp_dirs,
            max_temp_files,
            read_buffer,
            command_line,
        );
        let built = staged.build(spec)?;
        let slot = built.sort_stats_slot.clone();
        built.run().map_err(|error| {
            if self.input.len() > 1 && is_key_lane_error(&error) {
                error.context(several_inputs_key_lane_advice("--key-types"))
            } else {
                error
            }
        })?;
        staged.finish(&slot.and_then(|s| *s.lock()).unwrap_or_default())?;
        info!("Output: {}", output.display());
        Ok(())
    }

    /// Execute verify mode: read records and check sort order.
    fn execute_verify(&self) -> Result<()> {
        use fgumi_sort::open_raw_bam_record_reader_with_header;
        use fgumi_sort::{
            LibraryLookup, RawQuerynameKey, RawQuerynameLexKey, RawSortKey, SortContext, TidLayout,
            cb_hasher, extract_coordinate_key_inline, extract_template_key_inline,
        };
        use std::cmp::Ordering;

        let cell_tag = self.parse_cell_tag()?;

        let [input] = self.input.as_slice() else {
            bail!("--verify requires exactly one input");
        };
        let timer = OperationTimer::new("Verifying BAM sort order");

        debug!("Starting Sort Verification");
        info!("Input: {}", input.display());
        info!("Expected order: {:?}", self.order);
        if let Some(ct) = cell_tag {
            let ct_bytes = *ct;
            info!("Cell tag: {}{}", ct_bytes[0] as char, ct_bytes[1] as char);
        }

        // One open yields both the header and the records: the header is parsed
        // through a tee and the consumed bytes replayed. Reading the path twice
        // is what used to make `--verify` reject a pipe.
        let (raw_reader, header) = open_raw_bam_record_reader_with_header(input)?;

        let (total_records, violations, first_violation) = match self.order {
            SortOrderArg::Coordinate => {
                let nref = header.reference_sequences().len() as u32;
                verify_sort_order(
                    raw_reader,
                    |bam| extract_coordinate_key_inline(bam, nref),
                    |key, prev| key < prev,
                )?
            }
            SortOrderArg::Queryname => {
                let ctx = SortContext::from_header(&header);
                verify_sort_order(
                    raw_reader,
                    |bam| RawQuerynameLexKey::extract(bam, &ctx),
                    |key, prev| key < prev,
                )?
            }
            SortOrderArg::QuerynameNatural => {
                let ctx = SortContext::from_header(&header);
                verify_sort_order(
                    raw_reader,
                    |bam| RawQuerynameKey::extract(bam, &ctx),
                    |key, prev| key < prev,
                )?
            }
            SortOrderArg::TemplateCoordinate => {
                let lib_lookup = LibraryLookup::from_header(&header);
                let hasher = cb_hasher();
                let layout = TidLayout::for_header(&header);
                verify_sort_order(
                    raw_reader,
                    |bam| extract_template_key_inline(bam, &lib_lookup, cell_tag, &hasher, layout),
                    // Use core_cmp to ignore name_hash tie-breaker differences, so
                    // samtools-sorted files pass too (except where several CB or MI
                    // values share a position, see `TemplateKey::core_cmp`, and where
                    // half-mapped templates carry the "first" `tc` form, which samtools
                    // ignores)
                    |key, prev| key.core_cmp(prev) == Ordering::Less,
                )?
            }
        };

        // Summary
        info!("=== Verification Summary ===");
        info!("Records checked: {total_records}");
        info!("Sort order violations: {violations}");

        if violations > 0 {
            if let Some((record_num, name)) = first_violation {
                info!("First violation at record {record_num}: {name}");
            }
            timer.log_completion(total_records);
            bail!(
                "BAM file is NOT correctly sorted by {:?}: {violations} violations found",
                self.order
            );
        }

        info!("Result: PASS - file is correctly sorted by {:?}", self.order);
        timer.log_completion(total_records);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;
    // Memory-budget helpers moved to `commands::common`; import the `pub(crate)`
    // items these tests exercise that are not re-exported through `super::*`.
    use crate::commands::common::{MIN_MEMORY_PER_THREAD, detect_total_memory, resolve_reserve};
    use clap::{CommandFactory, Parser};
    use rstest::rstest;

    // ========================================================================
    // Help-text tests
    // ========================================================================

    /// Returns true if `help` names the `fgumi` binary as a standalone token.
    ///
    /// Splits on every character that cannot appear inside a Rust identifier, so
    /// a bare `fgumi`, a trailing `fgumi`, and punctuated forms (`` `fgumi` ``,
    /// `fgumi.`, `fgumi-sort`) all match, while `fgumi` embedded in a longer word
    /// (`fgumidocs`) and identifier-shaped mentions (`fgumi_sort`) do not.
    fn names_the_binary(help: &str) -> bool {
        help.split(|c: char| !c.is_ascii_alphanumeric() && c != '_').any(|token| token == "fgumi")
    }

    #[rstest]
    #[case::bare_invocation("run fgumi sort to order records", true)]
    #[case::trailing_token("this flag mirrors fgumi", true)]
    #[case::followed_by_period("see fgumi.", true)]
    #[case::backticked("see `fgumi` for details", true)]
    #[case::hyphenated("see fgumi-sort", true)]
    #[case::embedded_in_word("see the fgumidocs site", false)]
    #[case::suffix_of_word("see myfgumi", false)]
    #[case::rust_identifier("handled by fgumi_sort::run", false)]
    #[case::no_mention("Sort records by template coordinate", false)]
    fn test_names_the_binary(#[case] help: &str, #[case] expected: bool) {
        assert_eq!(names_the_binary(help), expected, "help was: {help}");
    }

    /// `Sort` is `#[command(flatten)]`-ed into other binaries, so its
    /// per-argument help renders under a program name that is not `fgumi` — a
    /// concrete `fgumi ...` invocation there tells those users to run a command
    /// they do not have. Per-argument help must therefore describe the flag
    /// without naming the binary.
    ///
    /// The command-level `long_about` is deliberately exempt, and is not walked
    /// here: a wrapper replaces it wholesale, so its EXAMPLES block is the right
    /// home for worked `fgumi sort` invocations.
    #[test]
    fn test_arg_help_does_not_name_the_binary() {
        let command = Sort::command();

        // Guard against a vacuous pass: an empty (or trivially short) arg walk
        // would satisfy the loop below without checking anything.
        let arg_count = command.get_arguments().count();
        assert!(arg_count > 10, "expected Sort to expose its flags, walked only {arg_count}");

        for arg in command.get_arguments() {
            let help = format!(
                "{} {}",
                arg.get_help().map(ToString::to_string).unwrap_or_default(),
                arg.get_long_help().map(ToString::to_string).unwrap_or_default(),
            );
            assert!(
                !names_the_binary(&help),
                "help for `--{}` names the `fgumi` binary; describe the flag instead and put \
                 worked invocations in the command-level EXAMPLES block. Help was: {help}",
                arg.get_id()
            );
        }
    }

    /// The advanced performance-instrumentation flags are hidden from generated
    /// help. The performance-tuning guide documents them as available but hidden,
    /// and surfacing them in `fgumi sort --help` would bury the handful of
    /// options a normal run cares about. They stay parseable; only their help
    /// rendering is suppressed.
    #[rstest]
    #[case::sort_stats("sort-stats")]
    fn test_advanced_flags_are_hidden_from_help(#[case] long: &str) {
        let command = Sort::command();
        let arg = command
            .get_arguments()
            .find(|arg| arg.get_long() == Some(long))
            .unwrap_or_else(|| panic!("`--{long}` not found on `fgumi sort`"));
        assert!(arg.is_hide_set(), "`--{long}` must be hidden from generated help");
    }

    // Boolean-flag help is guarded repo-wide in `src/main.rs`'s `mod tests`,
    // which walks every command rather than `Sort` alone and identifies boolean
    // flags by their parser's accepted set rather than by `num_args`.

    // ========================================================================
    // Temp-dir resolution tests
    // ========================================================================

    #[test]
    fn test_resolve_tmp_dirs_empty() {
        assert!(resolve_tmp_dirs(&[], None).is_empty());
        assert!(resolve_tmp_dirs(&[], Some("")).is_empty());
    }

    #[test]
    fn test_resolve_tmp_dirs_cli_only() {
        let cli = vec![PathBuf::from("/tmp/a"), PathBuf::from("/tmp/b")];
        let got = resolve_tmp_dirs(&cli, None);
        assert_eq!(got, cli);
    }

    #[test]
    fn test_resolve_tmp_dirs_env_only() {
        #[cfg(unix)]
        let env = "/tmp/x:/tmp/y";
        #[cfg(windows)]
        let env = "C:/tmp/x;C:/tmp/y";

        let got = resolve_tmp_dirs(&[], Some(env));
        assert_eq!(got.len(), 2);
        assert!(got[0].to_string_lossy().ends_with('x'));
        assert!(got[1].to_string_lossy().ends_with('y'));
    }

    #[test]
    fn test_resolve_tmp_dirs_cli_overrides_env() {
        let cli = vec![PathBuf::from("/tmp/cli")];
        #[cfg(unix)]
        let env = "/tmp/env1:/tmp/env2";
        #[cfg(windows)]
        let env = "C:/tmp/env1;C:/tmp/env2";

        let got = resolve_tmp_dirs(&cli, Some(env));
        assert_eq!(got, cli, "CLI flags must take precedence over env var");
    }

    #[test]
    fn test_resolve_tmp_dirs_skips_empty_segments() {
        // Trailing separator / empty segment must not produce a bogus empty PathBuf.
        #[cfg(unix)]
        let env = "/tmp/a::/tmp/b:";
        #[cfg(windows)]
        let env = "C:/tmp/a;;C:/tmp/b;";

        let got = resolve_tmp_dirs(&[], Some(env));
        assert_eq!(got.len(), 2, "empty path segments must be filtered: {got:?}");
    }

    // ========================================================================
    // Clap parsing tests for repeatable -T flag
    // ========================================================================

    #[rstest]
    #[case::zero(&[], vec![])]
    #[case::single_short(&["-T", "/tmp/a"], vec![PathBuf::from("/tmp/a")])]
    #[case::multiple_short(
        &["-T", "/tmp/a", "-T", "/tmp/b", "-T", "/tmp/c"],
        vec![PathBuf::from("/tmp/a"), PathBuf::from("/tmp/b"), PathBuf::from("/tmp/c")],
    )]
    #[case::multiple_long(
        &["--tmp-dir", "/tmp/a", "--tmp-dir", "/tmp/b"],
        vec![PathBuf::from("/tmp/a"), PathBuf::from("/tmp/b")],
    )]
    fn test_clap_tmp_dir_repeatable(#[case] extra: &[&str], #[case] expected: Vec<PathBuf>) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        assert_eq!(sort.tmp_dirs, expected);
    }

    /// Pin the `--temp-codec` parser default and explicit override so a flipped
    /// default (or a removed `default_value`) fails at unit-test time.
    #[rstest]
    #[case::default_omitted(&[], fgumi_sort::SpillCodec::Zstd)]
    #[case::explicit_zstd(&["--temp-codec", "zstd"], fgumi_sort::SpillCodec::Zstd)]
    #[case::explicit_bgzf(&["--temp-codec", "bgzf"], fgumi_sort::SpillCodec::Bgzf)]
    fn test_clap_temp_codec_default(
        #[case] extra: &[&str],
        #[case] expected: fgumi_sort::SpillCodec,
    ) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        assert_eq!(sort.temp_codec, expected);
    }

    /// The per-phase flags must parse and reach the command struct, defaulting
    /// to `None` (which the builder resolves to `--threads`) when not passed.
    #[rstest]
    #[case::neither(&[], None, None)]
    #[case::sort_only(&["--sort-threads", "4"], Some(4), None)]
    #[case::merge_only(&["--merge-threads", "3"], None, Some(3))]
    #[case::both(&["--sort-threads", "2", "--merge-threads", "8"], Some(2), Some(8))]
    fn test_parse_per_phase_threads(
        #[case] extra: &[&str],
        #[case] expected_sort: Option<usize>,
        #[case] expected_merge: Option<usize>,
    ) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        assert_eq!(sort.sort_threads, expected_sort);
        assert_eq!(sort.merge_threads, expected_merge);
    }

    /// The spill read depth is derived from `--max-memory`; the former hidden
    /// `--block-batch` and `--file-granularity` decompress knobs are gone, and
    /// clap rejects them by name rather than accepting a silent no-op.
    #[rstest]
    #[case::block_batch(&["--block-batch", "4"], "--block-batch")]
    #[case::file_granularity(&["--file-granularity"], "--file-granularity")]
    fn removed_decompress_knobs_are_rejected(#[case] extra: &[&str], #[case] flag: &str) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let err = Sort::try_parse_from(args).expect_err("a removed flag must not parse");
        assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument, "{err}");
        assert!(err.to_string().contains(flag), "the error must name {flag}: {err}");
    }

    /// The single `--max-memory` knob must drive the pipeline's queue budget too,
    /// not just the sorter buffer. The helper projects the command's three memory
    /// flags 1:1 onto `QueueMemoryOptions`, so a run's queue budget agrees with its
    /// sorter budget on those fields (one flag, both budgets). Assert against the
    /// parsed command fields rather than hardcoded byte counts — the byte math is
    /// the memory-size parser's contract, not this projection's.
    #[rstest]
    #[case::defaults(&[])]
    #[case::small_fixed(&["-m", "64KiB"])]
    #[case::auto_with_reserve(&["-m", "auto", "--memory-reserve", "8GiB"])]
    #[case::fixed_total(&["-m", "2GiB", "--memory-per-thread", "false"])]
    fn test_queue_memory_options_projects_command_flags(#[case] extra: &[&str]) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let sort = Sort::try_parse_from(args).expect("parse should succeed");

        let queue = sort.queue_memory_options();
        assert_eq!(queue.max_memory, sort.max_memory);
        assert_eq!(queue.memory_reserve, sort.memory_reserve);
        assert_eq!(queue.memory_per_thread, sort.memory_per_thread);

        // One flag drives both budgets: the queue options must agree with the
        // sorter options on the three shared memory fields.
        let sorter = sort.to_sort_options();
        assert_eq!(queue.max_memory, sorter.max_memory);
        assert_eq!(queue.memory_reserve, sorter.memory_reserve);
        assert_eq!(queue.memory_per_thread, sorter.memory_per_thread);
    }

    /// Regression guard for the exact bug this follow-up fixes: before threading
    /// `--max-memory` into `queue_memory`, the chain hardcoded
    /// `QueueMemoryOptions::default()` (768 MiB/thread), so a small `--max-memory`
    /// shrank the sorter buffer while the queues stayed large. A small explicit
    /// value must now move the queue budget off that default.
    #[test]
    fn small_max_memory_moves_queue_budget_off_default() {
        let sort = Sort::try_parse_from([
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--order",
            "coordinate",
            "-m",
            "64KiB",
        ])
        .expect("parse should succeed");

        let queue = sort.queue_memory_options();
        assert_ne!(
            queue.max_memory,
            QueueMemoryOptions::default().max_memory,
            "a small --max-memory must move the queue budget off the 768 MiB default",
        );
        assert_eq!(queue.max_memory, sort.max_memory);
    }

    /// The projection helper being correct is not enough: the whole point of this
    /// change is line-of-code wiring — that `execute_sort`'s `ChainSpec` actually
    /// carries `queue_memory_options()` (and the other flag-derived fields). That
    /// wiring is invisible to a full run (the queue budget does not change output
    /// bytes) and to the isolated helper tests, so reverting it to
    /// `QueueMemoryOptions::default()` would keep every other test green. Assert on
    /// the built spec directly. `QueueMemoryOptions` has no `PartialEq`, so compare
    /// its fields rather than the whole struct.
    ///
    /// The sink the spec carries is the caller's (`StagedSortOutput::sink`,
    /// whose flag-to-sink derivation is tested in `staged_output`).
    #[test]
    fn build_sort_chain_spec_wires_flags_into_the_spec() {
        let args = vec![
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--order",
            "coordinate",
            "-m",
            "64KiB",
            "-@",
            "3",
        ];
        let sort = Sort::try_parse_from(args).expect("parse should succeed");

        let resolved_max_temp_files = sort.resolved_max_temp_files(fgumi_sort::soft_nofile());
        let spec = sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from("out.bam")),
            Vec::new(),
            resolved_max_temp_files,
            0,
            "fgumi sort (test)",
        );

        // The spec must carry the already-resolved `Fixed` value, not the raw
        // `Auto` -- proving the chain builder is handed a single resolution
        // instead of re-resolving `--max-temp-files auto` itself from a second,
        // independent `RLIMIT_NOFILE` snapshot.
        assert_eq!(sort.max_temp_files, MaxTempFiles::Auto);
        assert_eq!(
            spec.stage_opts.sort.as_ref().expect("sort options must be set").max_temp_files,
            MaxTempFiles::Fixed(resolved_max_temp_files),
        );

        // The queue budget must carry the parsed --max-memory, not the default.
        assert_eq!(spec.queue_memory.max_memory, sort.max_memory);
        assert_eq!(spec.queue_memory.memory_reserve, sort.memory_reserve);
        assert_eq!(spec.queue_memory.memory_per_thread, sort.memory_per_thread);
        assert_ne!(
            spec.queue_memory.max_memory,
            QueueMemoryOptions::default().max_memory,
            "the spec must carry the parsed --max-memory, proving the wiring is live",
        );

        // The other flag-derived spec fields the run relies on.
        assert_eq!(spec.stages, vec![Stage::Sort]);
        assert_eq!(spec.threading.threads, Some(sort.threads));
        assert!(matches!(spec.source, SourceSpec::Bam(_)));
        // File input with neither CRC flag: the file-vs-stdin default verifies.
        assert!(spec.verify_crc, "file input must verify CRC by default");
        // --read-streams reaches the chain's BAM source (defaulted to Auto here),
        // proving the field is wired even without an explicit flag.
        assert_eq!(spec.read_streams, sort.read_streams);
        assert_eq!(spec.sink.path().map(PathBuf::as_path), Some(Path::new("out.bam")));
    }

    /// `--check-crc` / `--no-check-crc` reach `ChainSpec.verify_crc` through the
    /// shared `resolve_check_crc` policy: explicit flag wins, else file input
    /// verifies and stdin is trusted. This is the default-behavior change #931
    /// signed off on (stdin used to always verify).
    #[rstest]
    #[case::file_default_verifies("in.bam", &[], true)]
    #[case::file_no_check_crc_skips("in.bam", &["--no-check-crc"], false)]
    #[case::file_check_crc_verifies("in.bam", &["--check-crc"], true)]
    #[case::stdin_default_skips("-", &[], false)]
    #[case::dev_stdin_default_skips("/dev/stdin", &[], false)]
    #[case::stdin_check_crc_verifies("-", &["--check-crc"], true)]
    #[case::stdin_no_check_crc_skips("-", &["--no-check-crc"], false)]
    fn build_sort_chain_spec_resolves_verify_crc(
        #[case] input: &str,
        #[case] extra: &[&str],
        #[case] expected: bool,
    ) {
        let mut args = vec!["sort", "-i", input, "-o", "out.bam", "--order", "coordinate"];
        args.extend_from_slice(extra);
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        let spec = sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from("out.bam")),
            Vec::new(),
            sort.resolved_max_temp_files(fgumi_sort::soft_nofile()),
            0,
            "fgumi sort (test)",
        );
        assert_eq!(spec.verify_crc, expected);
    }

    /// The two CRC flags are mutually exclusive at the CLI layer, exactly as on
    /// `BamIoOptions`.
    #[test]
    fn check_crc_flags_conflict() {
        let err = Sort::try_parse_from([
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--check-crc",
            "--no-check-crc",
        ])
        .expect_err("--check-crc and --no-check-crc must conflict");
        assert_eq!(err.kind(), clap::error::ErrorKind::ArgumentConflict);
    }

    /// `--deadlock-timeout` reaches the chain's watchdog; without it the sort
    /// keeps the shared default (issue #1068: the timeout used to be hardcoded).
    #[rstest]
    #[case::default(None, 10)]
    #[case::raised(Some("120"), 120)]
    #[case::disabled(Some("0"), 0)]
    fn build_sort_chain_spec_honours_deadlock_timeout(
        #[case] flag: Option<&str>,
        #[case] expected: u64,
    ) {
        let mut args = vec!["sort", "-i", "in.bam", "-o", "out.bam"];
        if let Some(secs) = flag {
            args.extend(["--deadlock-timeout", secs]);
        }
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        let resolved_max_temp_files = sort.resolved_max_temp_files(fgumi_sort::soft_nofile());
        let spec = sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from("out.bam")),
            Vec::new(),
            resolved_max_temp_files,
            0,
            "fgumi sort (test)",
        );
        assert_eq!(spec.scheduler.deadlock_timeout_secs(), expected);
    }

    /// `fgumi sort` does not flatten `SchedulerOptions`, so its `--pipeline-stats`
    /// / `--pipeline-trace` / `--pipeline-trace-out` diagnostic flags must be
    /// forwarded by hand into the chain spec's scheduler. A dropped forward is
    /// invisible to a full run (tracing does not change output bytes), so assert
    /// on the built spec directly.
    #[test]
    fn build_sort_chain_spec_forwards_pipeline_diagnostic_flags() {
        let sort = Sort::try_parse_from([
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--pipeline-stats",
            "--pipeline-trace",
            "summary",
            "--pipeline-trace-out",
            "trace.tsv",
        ])
        .expect("parse should succeed");

        let resolved_max_temp_files = sort.resolved_max_temp_files(fgumi_sort::soft_nofile());
        let spec = sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from("out.bam")),
            Vec::new(),
            resolved_max_temp_files,
            0,
            "fgumi sort (test)",
        );

        assert!(spec.scheduler.collect_stats(), "--pipeline-stats must reach the chain scheduler");
        assert_eq!(spec.scheduler.pipeline_trace, InstrumentationLevel::Summary);
        assert_eq!(spec.scheduler.pipeline_trace_out.as_deref(), Some(Path::new("trace.tsv")));
        // The deadlock timeout the sort spec pins (10s) must survive alongside the
        // forwarded flags — the `..Default::default()` spread must not clobber it.
        assert_eq!(spec.scheduler.deadlock_timeout_secs(), 10);
    }

    /// `--pipeline-trace` is a typed `InstrumentationLevel` parsed via `FromStr`,
    /// so clap rejects an unrecognized value at parse time (rather than the old
    /// string field silently mapping it to `Off`).
    #[test]
    fn pipeline_trace_rejects_an_invalid_value() {
        let err = Sort::try_parse_from([
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--pipeline-trace",
            "bogus",
        ])
        .expect_err("an invalid --pipeline-trace value must be rejected at parse time");
        assert!(
            err.to_string().contains("invalid instrumentation level"),
            "expected the FromStr error to name the invalid level; got: {err}"
        );
    }

    /// The standalone-sort `ChainSpec` for a header-only BAM written into `dir`
    /// (building the chain reads only the header), sorted to `order`, at
    /// `--threads 4`.
    fn sort_spec_for_test(dir: &Path, order: &str) -> crate::pipeline::chains::ChainSpec {
        let input = dir.join("in.bam");
        let output = dir.join("out.bam");
        let header = noodles::sam::Header::builder()
            .add_reference_sequence(
                bstr::BString::from("chr1"),
                noodles::sam::header::record::value::Map::<
                    noodles::sam::header::record::value::map::ReferenceSequence,
                >::new(std::num::NonZeroUsize::new(1000).unwrap()),
            )
            .build();
        fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap().finish().unwrap();
        let (input, output) = (input.to_str().unwrap(), output.to_str().unwrap());
        let sort = Sort::try_parse_from([
            "sort", "-i", input, "-o", output, "--order", order, "-m", "64MiB", "-@", "4",
        ])
        .expect("parse should succeed");
        let resolved_max_temp_files = sort.resolved_max_temp_files(fgumi_sort::soft_nofile());
        sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from(output)),
            vec![dir.to_path_buf()],
            resolved_max_temp_files,
            0,
            "fgumi sort (test)",
        )
    }

    /// A final index must never overwrite the input, including through aliases.
    #[cfg(feature = "cram")]
    #[rstest]
    #[case::direct("out.cram.crai", false)]
    #[case::hard_link("in.bam", true)]
    fn sort_rejects_input_aliasing_the_final_crai(#[case] input_name: &str, #[case] link: bool) {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join(input_name);
        let output = dir.path().join("out.cram");
        fgumi_bam_io::create_raw_bam_writer(&input, &noodles::sam::Header::default(), 1, 1)
            .unwrap()
            .finish()
            .unwrap();
        let before = std::fs::read(&input).unwrap();
        if link {
            std::fs::hard_link(&input, fgumi_bam_io::crai_sidecar_path(&output)).unwrap();
        }
        let sort = Sort::try_parse_from([
            "sort",
            "-i",
            input.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "--order",
            "coordinate",
            "--write-index",
        ])
        .unwrap();
        let err = sort.execute("fgumi sort (test)").unwrap_err();
        assert!(err.to_string().contains("same file"), "{err:#}");
        assert_eq!(std::fs::read(&input).unwrap(), before);
        assert!(!output.exists());
    }

    /// A standalone sort (BAM arena front, drain-first) installs `refill-drain`
    /// over a `Reverse` base with one source, fed at `SortSpillDecompress`.
    #[test]
    fn standalone_sort_installs_refill_drain_on_the_decompress_step() {
        let tmp = tempfile::tempdir().unwrap();
        let built = crate::pipeline::chains::build_for(sort_spec_for_test(
            tmp.path(),
            "template-coordinate",
        ))
        .unwrap();
        assert_eq!(built.config.scheduler.name(), "refill-drain");
        let debug = format!("{:?}", built.config.scheduler);
        assert!(debug.contains("base: Reverse"), "{debug}");
        assert_eq!(debug.matches("RefillSource {").count(), 1, "{debug}");
        let names = built.pipeline.stats().snapshot().steps;
        let feed = names
            .iter()
            .position(|(name, _)| *name == "SortSpillDecompress")
            .expect("a SortSpillDecompress step");
        assert!(debug.contains(&format!("refill_through: StepIdx({feed})")), "{debug}");
    }

    /// The command resolves its phase counts through `PhaseThreads`, the same
    /// resolver `add_sort` sizes the chain with: `--threads` is the ceiling,
    /// `0` clamps to 1, and an override above the ceiling is clamped.
    #[rstest]
    #[case::defaults(2, None, None, 2, 2)]
    #[case::narrow_sort(2, Some(1), Some(4), 1, 2)]
    #[case::narrow_merge(2, Some(4), Some(1), 2, 1)]
    #[case::sort_only(2, Some(3), None, 2, 2)]
    #[case::merge_only(4, None, Some(3), 4, 3)]
    #[case::zero_sort_override_clamps(4, Some(0), None, 1, 4)]
    #[case::zero_merge_override_clamps(4, None, Some(0), 4, 1)]
    fn test_phase_threads_follow_the_min_contract(
        #[case] threads: usize,
        #[case] sort_threads: Option<usize>,
        #[case] merge_threads: Option<usize>,
        #[case] expected_phase1: usize,
        #[case] expected_phase2: usize,
    ) {
        let mut sort = make_sort(SortOrderArg::Coordinate);
        sort.threads = threads;
        sort.sort_threads = sort_threads;
        sort.merge_threads = merge_threads;
        let phases = sort.phase_threads();
        assert_eq!(phases.phase1, expected_phase1);
        assert_eq!(phases.phase2, expected_phase2);
    }

    /// The per-thread budget follows the *effective* sort-phase count: down
    /// with a lower `--sort-threads`, never above `--threads`. `-@ 32
    /// --sort-threads 4` therefore resolves a 4-thread budget (the one
    /// user-visible consequence, printed as `from --sort-threads`), and
    /// `--sort-threads 8` with `--threads` unset is clamped to 1.
    #[rstest]
    #[case::defaults(1, None, 100_000_000, "--threads")]
    #[case::threads_only(4, None, 400_000_000, "--threads")]
    #[case::sort_above_threads_clamps(1, Some(8), 100_000_000, "--threads")]
    #[case::sort_below_threads_shrinks(32, Some(4), 400_000_000, "--sort-threads")]
    #[case::sort_equals_threads(4, Some(4), 400_000_000, "--threads")]
    #[case::zero_sort_override_shrinks_budget(4, Some(0), 100_000_000, "--sort-threads")]
    fn test_memory_budget_follows_effective_phase1(
        #[case] threads: usize,
        #[case] sort_threads: Option<usize>,
        #[case] expected_bytes: usize,
        #[case] expected_flag: &str,
    ) {
        let mut sort = make_sort(SortOrderArg::Coordinate);
        sort.threads = threads;
        sort.sort_threads = sort_threads;
        let phases = sort.phase_threads();
        let resolved = resolve_memory_budget(
            MemoryLimit::Fixed(100_000_000),
            MemoryReserve::Auto,
            phases.memory_budget_threads(),
            true,
        )
        .expect("budget should resolve");
        assert_eq!(resolved, expected_bytes);
        assert_eq!(phases.memory_budget_threads_flag(), expected_flag);
    }

    /// `--threads 0` is still rejected by the budget resolver (not clamped up).
    #[test]
    fn test_zero_threads_is_rejected_by_the_budget() {
        let mut sort = make_sort(SortOrderArg::Coordinate);
        sort.threads = 0;
        sort.sort_threads = Some(8);
        let err = resolve_memory_budget(
            MemoryLimit::Fixed(100_000_000),
            MemoryReserve::Auto,
            sort.phase_threads().memory_budget_threads(),
            true,
        )
        .expect_err("--threads 0 must be rejected");
        assert!(err.to_string().contains("--threads must be at least 1"), "got: {err}");
    }

    /// `--max-temp-files` parses onto the struct and defaults to `auto`, which
    /// is also spellable explicitly -- the point of the literal is that the
    /// host-derived behaviour has a name rather than being the absence of a flag.
    #[rstest]
    #[case::unset(&[], MaxTempFiles::Auto)]
    #[case::auto(&["--max-temp-files", "auto"], MaxTempFiles::Auto)]
    #[case::auto_mixed_case(&["--max-temp-files", "AUTO"], MaxTempFiles::Auto)]
    #[case::minimum(&["--max-temp-files", "2"], MaxTempFiles::Fixed(2))]
    #[case::explicit(&["--max-temp-files", "256"], MaxTempFiles::Fixed(256))]
    #[case::large(&["--max-temp-files", "100000"], MaxTempFiles::Fixed(100_000))]
    fn test_parse_max_temp_files(#[case] extra: &[&str], #[case] expected: MaxTempFiles) {
        let base = ["sort", "-i", "in.bam", "-o", "out.bam", "--order", "coordinate"];
        let args: Vec<&str> = base.iter().copied().chain(extra.iter().copied()).collect();
        let sort = Sort::try_parse_from(args).expect("parse should succeed");
        assert_eq!(sort.max_temp_files, expected);
    }

    /// The config log must say where the number came from, because the same
    /// value means different things depending on its provenance: an explicit
    /// limit is what the user asked for, a derived one is a function of a budget
    /// the line then names, and the fallback is neither.
    #[rstest]
    #[case::fixed_omits_provenance(
        MaxTempFiles::Fixed(256),
        256,
        Some(1024),
        "Max temp files: 256"
    )]
    #[case::fixed_ignores_the_soft_limit(
        MaxTempFiles::Fixed(256),
        256,
        None,
        "Max temp files: 256"
    )]
    #[case::auto_names_the_budget_it_came_from(
        MaxTempFiles::Auto,
        992,
        Some(1024),
        "Max temp files: 992 (derived from RLIMIT_NOFILE soft limit 1024)"
    )]
    #[case::auto_without_a_readable_budget_is_the_default(
        MaxTempFiles::Auto,
        64,
        None,
        "Max temp files: 64 (default)"
    )]
    fn test_max_temp_files_log_line(
        #[case] setting: MaxTempFiles,
        #[case] resolved: usize,
        #[case] soft_nofile: Option<u64>,
        #[case] expected: &str,
    ) {
        assert_eq!(max_temp_files_log_line(setting, resolved, soft_nofile), expected);
    }

    /// A limit that fits the descriptor budget must not warn, and one that
    /// cannot must name the lever the user actually has: `--max-temp-files` only
    /// when they set it, and `ulimit -n` either way.
    ///
    /// The budget is supplied rather than read from the host, so every branch
    /// is exercised on every target: a 1024-descriptor budget admits a
    /// merge-width limit of 8 and rejects `usize::MAX`, and a `None` budget
    /// (the non-Unix case) admits everything by design.
    #[rstest]
    #[case::fits_when_explicit(MaxTempFiles::Fixed(8), 8, Some(1024), None)]
    #[case::fits_when_derived(MaxTempFiles::Auto, 8, Some(1024), None)]
    #[case::explicit_overrun_points_at_the_flag(
        MaxTempFiles::Fixed(usize::MAX),
        usize::MAX,
        Some(1024),
        Some("lower --max-temp-files or raise the open file limit with `ulimit -n`")
    )]
    #[case::derived_overrun_points_only_at_ulimit(
        MaxTempFiles::Auto,
        usize::MAX,
        Some(1024),
        Some("raise the open file limit with `ulimit -n`")
    )]
    #[case::unreadable_budget_never_warns(MaxTempFiles::Fixed(usize::MAX), usize::MAX, None, None)]
    fn test_fd_budget_warning(
        #[case] setting: MaxTempFiles,
        #[case] resolved: usize,
        #[case] soft_nofile: Option<u64>,
        #[case] expected_advice: Option<&str>,
    ) {
        let warning = fd_budget_warning(setting, resolved, soft_nofile);
        match expected_advice {
            None => assert_eq!(warning, None, "a limit within the budget must not warn"),
            Some(advice) => {
                let warning = warning.expect("an oversized limit must warn");
                assert!(warning.contains(advice), "advice missing from: {warning}");
                assert!(
                    warning.contains(&format!("limit of {resolved}")),
                    "warning must name the limit: {warning}"
                );
            }
        }
    }

    /// The derived-overrun advice must not mention `--max-temp-files`: the user
    /// never set it, so telling them to lower it is advice they cannot act on.
    #[test]
    fn test_derived_overrun_advice_omits_the_flag_the_user_did_not_set() {
        let warning = fd_budget_warning(MaxTempFiles::Auto, usize::MAX, Some(1024))
            .expect("an oversized limit must warn");
        assert!(!warning.contains("lower --max-temp-files"), "unexpected advice: {warning}");
    }

    /// Invalid values are rejected at parse time rather than silently clamped or
    /// truncated: values below the floor of 2 (a merge needs at least two
    /// inputs), and non-numeric, negative, or overflowing input.
    #[rstest]
    #[case::zero("0")]
    #[case::one("1")]
    #[case::non_numeric("abc")]
    #[case::negative("-1")]
    #[case::overflow("99999999999999999999999999")]
    fn test_parse_max_temp_files_rejects_invalid(#[case] value: &str) {
        let args = [
            "sort",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--order",
            "coordinate",
            "--max-temp-files",
            value,
        ];
        assert!(Sort::try_parse_from(args).is_err(), "--max-temp-files {value} must be rejected");
    }

    /// An explicit limit passes through untouched; `auto` derives one from the
    /// descriptor budget it is handed. The budget is supplied rather than read
    /// from the host, so the expected derived value is a fixed number instead of
    /// one that depends on the machine the test runs on — and it is deliberately
    /// *not* the engine's own default, which stays a fixed portable value now
    /// that the derivation lives in the command.
    #[rstest]
    #[case::set(MaxTempFiles::Fixed(256), Some(1024), 256)]
    #[case::auto_derives_from_the_budget(MaxTempFiles::Auto, Some(1024), 992)]
    #[case::auto_without_a_budget_falls_back(
        MaxTempFiles::Auto,
        None,
        fgumi_sort::FALLBACK_MAX_TEMP_FILES
    )]
    fn test_resolved_max_temp_files(
        #[case] max_temp_files: MaxTempFiles,
        #[case] soft_nofile: Option<u64>,
        #[case] expected: usize,
    ) {
        let mut sort = make_sort(SortOrderArg::Coordinate);
        sort.max_temp_files = max_temp_files;
        assert_eq!(sort.resolved_max_temp_files(soft_nofile), expected);
    }

    /// Separately, the knob must not change what is written. Covers the same
    /// asymmetric splits end-to-end through `execute`.
    #[rstest]
    #[case::defaults(None, None)]
    #[case::narrow_sort(Some(1), Some(4))]
    #[case::narrow_merge(Some(4), Some(1))]
    fn test_execute_with_per_phase_threads_is_output_identical(
        #[case] sort_threads: Option<usize>,
        #[case] merge_threads: Option<usize>,
    ) {
        use fgumi_sam::SamBuilder;

        let mut builder = SamBuilder::new();
        for i in 0..60 {
            let _ = builder
                .add_pair()
                .name(&format!("read{i:04}"))
                .start1((60 - i) * 100 + 1)
                .start2((60 - i) * 100 + 51)
                .build();
        }
        let dir = tempfile::tempdir().expect("tempdir");
        let input = dir.path().join("in.bam");
        builder.write_bam(&input).expect("write bam");

        let run = |st: Option<usize>, mt: Option<usize>, out: PathBuf| {
            let mut sort = make_sort(SortOrderArg::Coordinate);
            sort.input = vec![input.clone()];
            sort.output = Some(out.clone());
            sort.threads = 2;
            sort.sort_threads = st;
            sort.merge_threads = mt;
            sort.execute("fgumi sort (test)").expect("sort should succeed");
            std::fs::read(&out).expect("read output")
        };

        let baseline = run(None, None, dir.path().join("baseline.bam"));
        let actual = run(sort_threads, merge_threads, dir.path().join("actual.bam"));
        assert_eq!(
            actual, baseline,
            "per-phase threads must not change output bytes (sort={sort_threads:?}, \
             merge={merge_threads:?})",
        );
    }

    /// Helper to construct a `Sort` struct with a given order.
    fn make_sort(order: SortOrderArg) -> Sort {
        Sort {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: vec![PathBuf::from("test.bam")],
            output: None,
            check_crc: false,
            no_check_crc: false,
            verify: false,
            order,
            key_types: None,
            max_memory: MemoryLimit::Fixed(512 * 1024 * 1024),
            memory_reserve: MemoryReserve::Auto,
            memory_per_thread: true,
            tmp_dirs: Vec::new(),
            threads: 1,
            sort_threads: None,
            merge_threads: None,
            compression: CompressionOptions::default(),
            temp_compression: 1,
            temp_codec: fgumi_sort::SpillCodec::default(),
            max_temp_files: MaxTempFiles::Auto,
            write_index: false,
            read_streams: fgumi_bam_io::ReadStreams::Auto,
            read_buffer: 0,
            sort_stats: false,
            pipeline_stats: false,
            pipeline_trace: InstrumentationLevel::Off,
            pipeline_trace_out: None,
        }
    }

    #[rstest]
    #[case(SortOrderArg::TemplateCoordinate, Some(SamTag::CB))]
    #[case(SortOrderArg::Coordinate, None)]
    #[case(SortOrderArg::Queryname, None)]
    fn test_parse_cell_tag(#[case] order: SortOrderArg, #[case] expected: Option<SamTag>) {
        let sort = make_sort(order);
        assert_eq!(sort.parse_cell_tag().expect("parse_cell_tag should succeed"), expected);
    }

    /// `--read-buffer` parses like `--max-memory` (a plain number is MiB) and
    /// also takes zero, in any spelling, to turn the buffer off.
    #[rstest]
    #[case::zero("0", Ok(0))]
    #[case::zero_padded("0000", Ok(0))]
    #[case::zero_with_unit("0GiB", Ok(0))]
    #[case::plain_mib("2048", Ok(2048 << 20))]
    #[case::binary("2GiB", Ok(2 << 30))]
    #[case::decimal("128K", Ok(128_000))]
    #[case::negative("-1G", Err(()))]
    #[case::garbage("lots", Err(()))]
    fn read_buffer_parses_like_max_memory_plus_zero(
        #[case] value: &str,
        #[case] expected: Result<usize, ()>,
    ) {
        assert_eq!(parse_read_buffer(value).map_err(|_| ()), expected);
    }

    #[test]
    fn read_buffer_defaults_to_two_gib() {
        let sort = Sort::try_parse_from(["sort", "-i", "-", "-o", "out.bam"]).expect("parse");
        assert_eq!(sort.read_buffer, 2 << 30);
    }

    /// The buffer is capped at a quarter of the resolved budget and is zero for
    /// a regular file or when turned off.
    #[rstest]
    #[case::fits(2 << 30, 20 << 30, true, 2 << 30)]
    #[case::capped_at_a_quarter(2 << 30, 4 << 30, true, 1 << 30)]
    #[case::exactly_a_quarter(1 << 30, 4 << 30, true, 1 << 30)]
    #[case::off(0, 20 << 30, true, 0)]
    #[case::regular_file(2 << 30, 20 << 30, false, 0)]
    fn effective_read_buffer_caps_and_skips_files(
        #[case] requested: usize,
        #[case] budget: usize,
        #[case] input_is_stream: bool,
        #[case] expected: usize,
    ) {
        assert_eq!(effective_read_buffer(requested, budget, input_is_stream), expected);
    }

    #[rstest]
    #[case::off(0, 0, true, "Read buffer: off (--read-buffer 0)")]
    #[case::not_a_stream(
        2 << 30,
        0,
        false,
        "Read buffer: off (the input is not a pipe, FIFO or other stream)"
    )]
    #[case::capped(
        2 << 30,
        1 << 30,
        true,
        "Read buffer: 1.0 GiB (--read-buffer 2.0 GiB capped at a quarter of the 4.0 GiB memory \
         budget; sort buffer 3.0 GiB)"
    )]
    #[case::fits(
        1 << 30,
        1 << 30,
        true,
        "Read buffer: 1.0 GiB (taken from the 4.0 GiB memory budget; sort buffer 3.0 GiB)"
    )]
    fn read_buffer_log_line_states_size_and_source(
        #[case] requested: usize,
        #[case] effective: usize,
        #[case] input_is_stream: bool,
        #[case] expected: &str,
    ) {
        assert_eq!(read_buffer_log_line(requested, effective, 4 << 30, input_is_stream), expected);
    }

    /// The effective buffer reaches the chain spec, which takes it out of the
    /// sort's budget.
    #[test]
    fn build_sort_chain_spec_carries_the_read_buffer() {
        let sort = Sort::try_parse_from(["sort", "-i", "-", "-o", "out.bam"]).expect("parse");
        let spec = sort.build_sort_chain_spec(
            SinkSpec::Bam(PathBuf::from("out.bam")),
            Vec::new(),
            sort.resolved_max_temp_files(fgumi_sort::soft_nofile()),
            12345,
            "fgumi sort (test)",
        );
        assert_eq!(spec.read_buffer, 12345);
    }

    #[test]
    fn test_parse_memory_auto() {
        assert_eq!(
            parse_memory("auto").expect("parse_memory should succeed for 'auto'"),
            MemoryLimit::Auto
        );
        assert_eq!(
            parse_memory("AUTO").expect("parse_memory should succeed for 'AUTO'"),
            MemoryLimit::Auto
        );
        assert_eq!(
            parse_memory("Auto").expect("parse_memory should succeed for 'Auto'"),
            MemoryLimit::Auto
        );
    }

    #[test]
    fn test_parse_memory_plain_numbers_as_mb() {
        // Plain numbers are interpreted as MB (via parse_memory_size)
        assert_eq!(
            parse_memory("768").expect("parse_memory should succeed for 768"),
            MemoryLimit::Fixed(768 * 1024 * 1024)
        );
        assert_eq!(
            parse_memory("1").expect("parse_memory should succeed for 1"),
            MemoryLimit::Fixed(1024 * 1024)
        );
    }

    #[test]
    fn test_parse_memory_human_readable() {
        // Suffixed values use ByteSize (decimal: G=1000^3, M=1000^2)
        assert_eq!(
            parse_memory("512MB").expect("parse_memory should succeed for 512MB"),
            MemoryLimit::Fixed(512 * 1000 * 1000)
        );
        assert_eq!(
            parse_memory("1G").expect("parse_memory should succeed for 1G"),
            MemoryLimit::Fixed(1_000_000_000)
        );
        assert_eq!(
            parse_memory("2GB").expect("parse_memory should succeed for 2GB"),
            MemoryLimit::Fixed(2_000_000_000)
        );
        // Binary suffixes (GiB, MiB)
        assert_eq!(
            parse_memory("1GiB").expect("parse_memory should succeed for 1GiB"),
            MemoryLimit::Fixed(1024 * 1024 * 1024)
        );
        assert_eq!(
            parse_memory("512MiB").expect("parse_memory should succeed for 512MiB"),
            MemoryLimit::Fixed(512 * 1024 * 1024)
        );
    }

    #[test]
    fn test_parse_memory_case_insensitive() {
        assert_eq!(
            parse_memory("512mb").expect("parse_memory should succeed for lowercase 512mb"),
            MemoryLimit::Fixed(512 * 1000 * 1000)
        );
        assert_eq!(
            parse_memory("1gb").expect("parse_memory should succeed for lowercase 1gb"),
            MemoryLimit::Fixed(1_000_000_000)
        );
    }

    #[test]
    fn test_parse_memory_decimal_with_suffix() {
        assert_eq!(
            parse_memory("1.5GB").expect("parse_memory should succeed for 1.5GB"),
            MemoryLimit::Fixed(1_500_000_000)
        );
    }

    #[test]
    fn test_parse_memory_invalid() {
        assert!(parse_memory("").is_err());
        assert!(parse_memory("abc").is_err());
        assert!(parse_memory("-1G").is_err());
    }

    #[test]
    fn test_resolve_memory_limit_fixed() {
        let fixed = MemoryLimit::Fixed(1024 * 1024 * 1024); // 1 GiB
        // Reserve is ignored for fixed limits
        let resolved =
            resolve_memory_budget(fixed, MemoryReserve::Auto, 4, true).expect("should succeed");
        // Fixed + memory_per_thread: total = 1 GiB * 4 = 4 GiB
        assert_eq!(resolved, 4 * 1024 * 1024 * 1024);
    }

    #[test]
    fn test_resolve_memory_limit_fixed_no_per_thread() {
        let fixed = MemoryLimit::Fixed(4 * 1024 * 1024 * 1024); // 4 GiB
        let resolved =
            resolve_memory_budget(fixed, MemoryReserve::Auto, 4, false).expect("should succeed");
        // Fixed + no per-thread: total = 4 GiB
        assert_eq!(resolved, 4 * 1024 * 1024 * 1024);
    }

    #[test]
    fn test_resolve_memory_limit_auto() {
        let total = detect_total_memory();

        let resolved = resolve_memory_budget(MemoryLimit::Auto, MemoryReserve::Auto, 4, true)
            .expect("should succeed");
        // Must be at least the per-thread minimum floor (256 MiB * 4 threads)
        let min_expected = MIN_MEMORY_PER_THREAD.saturating_mul(4).min(total);
        assert!(
            resolved >= min_expected,
            "auto resolved to {resolved} bytes, expected at least {min_expected}"
        );
        // And not more than effective total memory (cgroup-aware), unless total
        // memory is so small that the per-thread floor already exceeds it.
        if total >= MIN_MEMORY_PER_THREAD.saturating_mul(4) {
            assert!(resolved <= total);
        }
    }

    #[test]
    fn test_resolve_memory_limit_auto_no_per_thread() {
        let resolved = resolve_memory_budget(MemoryLimit::Auto, MemoryReserve::Auto, 8, false)
            .expect("should succeed");
        // Auto + no per-thread: should be total budget, not divided by threads
        // Must be at least the minimum floor (256 MB)
        assert!(resolved >= 256 * 1024 * 1024);
    }

    #[test]
    fn test_resolve_reserve_auto() {
        let gib = 1024 * 1024 * 1024;
        // 32 GiB system: min(10 GiB, 16 GiB) = 10 GiB
        assert_eq!(resolve_reserve(MemoryReserve::Auto, 32 * gib), 10 * gib);
        // 16 GiB system: min(10 GiB, 8 GiB) = 8 GiB
        assert_eq!(resolve_reserve(MemoryReserve::Auto, 16 * gib), 8 * gib);
        // 8 GiB system: min(10 GiB, 4 GiB) = 4 GiB
        assert_eq!(resolve_reserve(MemoryReserve::Auto, 8 * gib), 4 * gib);
        // 128 GiB system: min(10 GiB, 64 GiB) = 10 GiB
        assert_eq!(resolve_reserve(MemoryReserve::Auto, 128 * gib), 10 * gib);
    }

    #[test]
    fn test_resolve_reserve_fixed() {
        let gib = 1024 * 1024 * 1024;
        assert_eq!(resolve_reserve(MemoryReserve::Fixed(12 * gib), 64 * gib), 12 * gib);
    }

    #[test]
    fn test_parse_memory_reserve() {
        assert_eq!(parse_memory_reserve("auto").expect("should parse 'auto'"), MemoryReserve::Auto,);
        assert_eq!(
            parse_memory_reserve("10GiB").expect("should parse '10GiB'"),
            MemoryReserve::Fixed(10 * 1024 * 1024 * 1024),
        );
        assert_eq!(
            parse_memory_reserve("8G").expect("should parse '8G'"),
            MemoryReserve::Fixed(8_000_000_000),
        );
    }

    #[test]
    fn test_resolve_memory_limit_auto_with_fixed_reserve() {
        // With a larger fixed reserve, auto should return less memory.
        // Use modest reserve sizes (128 MiB vs 512 MiB) to stay well within
        // CI runner RAM and avoid the per-thread floor clamping both results.
        let large_reserve = resolve_memory_budget(
            MemoryLimit::Auto,
            MemoryReserve::Fixed(512 * 1024 * 1024),
            4,
            true,
        )
        .expect("should succeed");
        let small_reserve = resolve_memory_budget(
            MemoryLimit::Auto,
            MemoryReserve::Fixed(128 * 1024 * 1024),
            4,
            true,
        )
        .expect("should succeed");
        assert!(large_reserve < small_reserve);
    }

    #[test]
    fn test_sort_order_conversion() {
        assert_eq!(SortOrder::from(SortOrderArg::Coordinate), SortOrder::Coordinate);
        assert_eq!(
            SortOrder::from(SortOrderArg::Queryname),
            SortOrder::Queryname(QuerynameComparator::Lexicographic)
        );
        assert_eq!(
            SortOrder::from(SortOrderArg::QuerynameNatural),
            SortOrder::Queryname(QuerynameComparator::Natural)
        );
        assert_eq!(
            SortOrder::from(SortOrderArg::TemplateCoordinate),
            SortOrder::TemplateCoordinate
        );
    }

    // ========================================================================
    // SortOrderArg::parse tests
    // ========================================================================

    #[rstest]
    #[case("coordinate", Ok(SortOrderArg::Coordinate))]
    #[case("queryname", Ok(SortOrderArg::Queryname))]
    #[case("queryname::lexicographic", Ok(SortOrderArg::Queryname))]
    // SORT3-10: the spec-spelling alias is accepted so a user can pass back the
    // `@HD SS:queryname:lexicographical` value fgumi now emits.
    #[case("queryname::lexicographical", Ok(SortOrderArg::Queryname))]
    #[case("queryname::lex", Ok(SortOrderArg::Queryname))]
    #[case("queryname::natural", Ok(SortOrderArg::QuerynameNatural))]
    #[case("template-coordinate", Ok(SortOrderArg::TemplateCoordinate))]
    #[case("queryname::fast", Err("unknown queryname sub-sort 'fast'"))]
    #[case("random", Err("unknown sort order 'random'"))]
    #[case("queryname::", Err("unknown queryname sub-sort ''"))]
    fn test_parse_sort_order(#[case] input: &str, #[case] expected: Result<SortOrderArg, &str>) {
        match expected {
            Ok(order) => assert_eq!(
                SortOrderArg::parse(input).expect("parse should succeed for valid sort order"),
                order
            ),
            Err(msg) => {
                let err = SortOrderArg::parse(input)
                    .expect_err("parse should fail for invalid sort order");
                assert!(err.contains(msg), "expected error containing {msg:?}, got: {err}");
            }
        }
    }

    // ========================================================================
    // Header sub-sort tag tests
    // ========================================================================

    #[test]
    fn test_queryname_lex_header_has_subsort() {
        let order = SortOrder::from(SortOrderArg::Queryname);
        assert_eq!(order.header_so_tag(), "queryname");
        // SORT3-10: the emitted SS sub-sort value uses the spec spelling "lexicographical"
        // (with the `<sort-order>:` prefix retained).
        assert_eq!(order.header_ss_tag(), Some("queryname:lexicographical"));
    }

    #[test]
    fn test_queryname_natural_header_has_subsort() {
        let order = SortOrder::from(SortOrderArg::QuerynameNatural);
        assert_eq!(order.header_so_tag(), "queryname");
        assert_eq!(order.header_ss_tag(), Some("queryname:natural"));
    }

    #[test]
    fn test_coordinate_header_no_subsort() {
        let order = SortOrder::from(SortOrderArg::Coordinate);
        assert_eq!(order.header_so_tag(), "coordinate");
        assert_eq!(order.header_ss_tag(), None);
    }

    #[test]
    fn test_template_coordinate_header_subsort() {
        let order = SortOrder::from(SortOrderArg::TemplateCoordinate);
        assert_eq!(order.header_so_tag(), "unsorted");
        assert_eq!(order.header_ss_tag(), Some("unsorted:template-coordinate"));
    }

    #[test]
    fn test_verify_conflicts_with_output() {
        let sort = Sort {
            verify: true,
            output: Some(PathBuf::from("out.bam")),
            ..make_sort(SortOrderArg::Coordinate)
        };
        let err = sort.execute("test").unwrap_err();
        assert!(err.to_string().contains("--verify cannot be used with --output"));
    }

    #[test]
    fn test_verify_conflicts_with_write_index() {
        let sort = Sort { verify: true, write_index: true, ..make_sort(SortOrderArg::Coordinate) };
        let err = sort.execute("test").unwrap_err();
        assert!(err.to_string().contains("--write-index cannot be used with --verify"));
    }

    #[test]
    fn test_temp_compression_zero_with_zstd_rejected() {
        let sort = Sort {
            output: Some(PathBuf::from("out.bam")),
            temp_compression: 0,
            temp_codec: fgumi_sort::SpillCodec::Zstd,
            ..make_sort(SortOrderArg::Coordinate)
        };
        // Call execute_sort directly to bypass the input-file existence check
        // in execute(); the codec validation lives inside execute_sort.
        let err = sort.execute_sort("test").unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("--temp-compression 0 is only supported with --temp-codec bgzf"),
            "unexpected error: {msg}"
        );
    }

    #[rstest]
    #[case::zstd_level_zero_rejected(0, fgumi_sort::SpillCodec::Zstd, false)]
    #[case::zstd_level_one_ok(1, fgumi_sort::SpillCodec::Zstd, true)]
    #[case::zstd_level_nine_ok(9, fgumi_sort::SpillCodec::Zstd, true)]
    #[case::bgzf_level_zero_ok(0, fgumi_sort::SpillCodec::Bgzf, true)]
    #[case::bgzf_level_one_ok(1, fgumi_sort::SpillCodec::Bgzf, true)]
    fn test_sort_options_validate_temp_codec_compression(
        #[case] temp_compression: u32,
        #[case] temp_codec: fgumi_sort::SpillCodec,
        #[case] expect_ok: bool,
    ) {
        let opts = SortOptions { temp_compression, temp_codec, ..SortOptions::default() };
        let result = opts.validate_spill_settings();
        assert_eq!(result.is_ok(), expect_ok, "unexpected result: {result:?}");
        if !expect_ok {
            let msg = result.unwrap_err().to_string();
            assert!(
                msg.contains("--temp-compression 0 is only supported with --temp-codec bgzf"),
                "unexpected error: {msg}"
            );
        }
    }

    #[test]
    fn test_verify_coordinate_fails_on_unsorted() -> Result<()> {
        use fgumi_sort::RawBamRecordReader;
        use fgumi_sort::extract_coordinate_key_inline;

        // Build BAM with records deliberately out of coordinate order
        let mut builder = crate::sam::builder::SamBuilder::new();
        let _ = builder.add_pair().name("a").contig(1).start1(100).build();
        let _ = builder.add_pair().name("b").contig(0).start1(200).build();

        let dir = tempfile::tempdir()?;
        let bam_path = dir.path().join("unsorted.bam");
        builder.write_bam(&bam_path)?;

        let file = std::fs::File::open(&bam_path)?;
        let (_, header) = fgumi_bam_io::create_bam_reader(&bam_path, 1)?;
        let mut reader = RawBamRecordReader::new(file)?;
        reader.skip_header()?;

        let nref = header.reference_sequences().len() as u32;
        let (total, violations, _) = verify_sort_order(
            reader,
            |bam| extract_coordinate_key_inline(bam, nref),
            |key, prev| key < prev,
        )?;

        assert!(total > 0);
        assert!(violations > 0, "unsorted file should fail coordinate verify");
        Ok(())
    }

    /// Verifies that template-coordinate sort groups reads by CB when pairs share
    /// the same outer genomic coordinates. CB is used as a hash-based tiebreaker,
    /// so reads with the same CB value must appear contiguously in the output.
    #[test]
    fn test_template_coordinate_sorts_by_cell_barcode() -> Result<()> {
        use crate::commands::command::Command;
        use crate::sam::builder::SamBuilder;
        use bstr::ByteSlice;

        let dir = tempfile::tempdir()?;
        let input = dir.path().join("input.bam");
        let output = dir.path().join("output.bam");

        let mut builder = SamBuilder::new();
        // Three pairs at the same position: two with CB=A and one with CB=B interleaved.
        // After sorting, the two CB=A pairs must be adjacent (not split by CB=B).
        let _ = builder.add_pair().name("pair_a1").contig(0).start1(100).attr("CB", "A").build();
        let _ = builder.add_pair().name("pair_b").contig(0).start1(100).attr("CB", "B").build();
        let _ = builder.add_pair().name("pair_a2").contig(0).start1(100).attr("CB", "A").build();
        builder.write_bam(&input)?;

        let mut sort = make_sort(SortOrderArg::TemplateCoordinate);
        sort.input = vec![input];
        sort.output = Some(output.clone());
        sort.execute("test")?;

        let mut reader = noodles::bam::io::reader::Builder.build_from_path(&output)?;
        let header = reader.read_header()?;
        let records: Vec<_> = reader.record_bufs(&header).collect::<std::io::Result<Vec<_>>>()?;

        assert_eq!(records.len(), 6, "should have 6 records (3 pairs × 2 reads)");

        // Collect output record names and find positions of the two CB=A pairs.
        // They must be contiguous — i.e. not interleaved with the CB=B pair.
        let names: Vec<String> = records
            .iter()
            .map(|r| {
                r.name()
                    .map(|n| String::from_utf8_lossy(n.as_bytes()).into_owned())
                    .unwrap_or_default()
            })
            .collect();
        let a_positions: Vec<usize> = names
            .iter()
            .enumerate()
            .filter(|(_, n)| n.starts_with("pair_a"))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(a_positions.len(), 4, "expected 4 reads for the two CB=A pairs");
        let min = a_positions[0];
        let max = *a_positions.last().unwrap();
        assert_eq!(
            max - min,
            3,
            "CB=A reads must be grouped together; got positions {a_positions:?}"
        );

        Ok(())
    }

    // ========================================================================
    // parse_key_types tests
    // ========================================================================

    #[rstest]
    #[case("full", KeyTypesSpec::Full)]
    #[case("none", KeyTypesSpec::None)]
    #[case("", KeyTypesSpec::None)]
    #[case("cb", KeyTypesSpec::Explicit { cb: true, tertiary: false })]
    #[case("library", KeyTypesSpec::Auto)]
    #[case("mi", KeyTypesSpec::Explicit { cb: false, tertiary: true })]
    #[case("library,mi", KeyTypesSpec::Explicit { cb: false, tertiary: true })]
    #[case("cb,mi", KeyTypesSpec::Explicit { cb: true, tertiary: true })]
    #[case("cb library", KeyTypesSpec::Explicit { cb: true, tertiary: false })]
    #[case("FULL", KeyTypesSpec::Full)]
    #[case("None", KeyTypesSpec::None)]
    #[case("CB", KeyTypesSpec::Explicit { cb: true, tertiary: false })]
    #[case("Cb,MI", KeyTypesSpec::Explicit { cb: true, tertiary: true })]
    fn test_parse_key_types_ok(#[case] input: &str, #[case] expected: KeyTypesSpec) {
        assert_eq!(parse_key_types(input).expect("valid"), expected);
    }

    #[rstest]
    #[case("bogus")]
    #[case("cb,bogus")]
    fn test_parse_key_types_err(#[case] input: &str) {
        assert!(parse_key_types(input).is_err());
    }

    #[test]
    fn test_key_types_clap_default_is_none_option() {
        let sort = Sort::try_parse_from(["sort", "-i", "in.bam", "-o", "out.bam"]).expect("parse");
        assert!(sort.key_types.is_none());
    }

    // ─────────────────────────────────────────────────────────────────────
    // SortOptions / MultiSortOptions parity (multi_options)
    // ─────────────────────────────────────────────────────────────────────

    #[derive(clap::Parser, Debug)]
    struct PrefixedSort {
        #[command(flatten)]
        opts: MultiSortOptions,
    }

    /// The long help clap renders for `--<long>` on `command`.
    fn long_help_of(command: &clap::Command, long: &str) -> String {
        let arg = command
            .get_arguments()
            .find(|arg| arg.get_long() == Some(long))
            .unwrap_or_else(|| panic!("--{long} is not an argument of `{}`", command.get_name()));
        arg.get_long_help()
            .or_else(|| arg.get_help())
            .unwrap_or_else(|| panic!("--{long} has no help"))
            .to_string()
    }

    /// The flag docs state the contract: both per-phase flags are caps within
    /// `--threads`, and the budget follows the effective sort-phase count.
    #[rstest]
    #[case::sort_cap("sort-threads", "at most --threads")]
    #[case::sort_warns("sort-threads", "a larger value warns and is clamped")]
    #[case::merge_cap("merge-threads", "at most --threads")]
    #[case::merge_never_resizes("merge-threads", "Never resizes the memory budget")]
    #[case::threads_is_ceiling("threads", "ceiling for both")]
    #[case::budget_follows_effective_phase1("max-memory", "min(--threads, --sort-threads)")]
    #[case::sort_shrinks_budget("sort-threads", "below --threads shrinks the buffer")]
    #[case::sort_no_longer_raises("sort-threads", "above --threads no longer raises it")]
    fn test_sort_help_states_the_phase_cap_contract(#[case] long: &str, #[case] needle: &str) {
        use clap::CommandFactory;
        let help = long_help_of(&Sort::command(), long);
        assert!(help.contains(needle), "`--{long}` help lacks {needle:?}:\n{help}");
    }

    /// `--max-memory` says the record buffer's budget is charged for the sort
    /// refs as well as the records, and that the queue budget is separate —
    /// for standalone `sort` and for runall's `--sort::max-memory`.
    #[rstest]
    #[case::refs("records and their sort refs")]
    #[case::estimate("previous run's mean record size")]
    #[case::queues("queue budget is separate")]
    fn max_memory_help_says_refs_are_charged(#[case] needle: &str) {
        use clap::CommandFactory;
        for (command, long) in
            [(Sort::command(), "max-memory"), (PrefixedSort::command(), "sort::max-memory")]
        {
            let help = long_help_of(&command, long);
            assert!(help.contains(needle), "`--{long}` help lacks {needle:?}:\n{help}");
        }
    }

    /// Catches: help text naming components D-4 deleted.
    #[test]
    fn max_temp_files_help_names_no_deleted_component() {
        use clap::CommandFactory;
        let help = long_help_of(&Sort::command(), "max-temp-files");
        for gone in ["RawExternalSorter", "worker pool", "RunMerger"] {
            assert!(!help.contains(gone), "{gone} in --max-temp-files help: {help}");
        }
    }

    /// `--read-streams` describes the starvation ratchet on the worker pool,
    /// not the retired one-shot probe on per-fill threads.
    #[test]
    fn read_streams_help_describes_the_ratchet() {
        use clap::CommandFactory;
        let help = long_help_of(&Sort::command(), "read-streams");
        for gone in ["scoped OS thread", "independent of `--threads`", "commits once"] {
            assert!(!help.contains(gone), "stale {gone:?} in --read-streams help:\n{help}");
        }
        for needle in ["doubles", "pool", "spill", "sequentially"] {
            assert!(help.contains(needle), "--read-streams help lacks {needle:?}:\n{help}");
        }
    }

    /// The runall-side `--sort::` flags carry the same contract (generated from
    /// `SortOptions`'s docs), naming the chain's worker pool (which a zipper
    /// or aligner floor can raise above --threads) and saying output
    /// compression is capped only when sort is the only runall stage.
    #[rstest]
    #[case::sort_cap("sort::sort-threads", "at most the chain's worker pool")]
    #[case::sort_pool_floor("sort::sort-threads", "raised to 4 when the chain has a zipper")]
    #[case::sort_shrinks_budget("sort::sort-threads", "below --threads shrinks the buffer")]
    #[case::merge_cap("sort::merge-threads", "at most the chain's worker pool")]
    #[case::merge_output_only_when_sole_stage(
        "sort::merge-threads",
        "only when sort is the only runall stage"
    )]
    #[case::budget_follows_effective_phase1(
        "sort::max-memory",
        "min(`--sort::sort-threads`, worker pool)"
    )]
    #[case::per_thread_budget(
        "sort::memory-per-thread",
        "min(`--sort::sort-threads`, worker pool)"
    )]
    fn test_prefixed_sort_help_states_the_phase_cap_contract(
        #[case] long: &str,
        #[case] needle: &str,
    ) {
        use clap::CommandFactory;
        let help = long_help_of(&PrefixedSort::command(), long);
        assert!(help.contains(needle), "`--{long}` help lacks {needle:?}:\n{help}");
    }

    /// The re-exposed `MultiSortOptions` defaults must equal the standalone
    /// `sort` command's defaults, projected through `to_sort_options`. This is
    /// the strong oracle: it fails on a dropped default, a misclassified field,
    /// or a value that only happens to match by coincidence.
    #[test]
    fn multi_sort_options_defaults_match_command() {
        let base = Sort::try_parse_from(["sort", "-i", "in.bam", "-o", "o.bam"])
            .expect("parses")
            .to_sort_options();
        let multi =
            PrefixedSort::try_parse_from(["x"]).expect("parses").opts.validate().expect("valid");

        assert_eq!(multi.order, base.order);
        assert_eq!(multi.order, SortOrderArg::TemplateCoordinate);
        assert_eq!(multi.key_types, base.key_types);
        assert_eq!(multi.max_memory, base.max_memory);
        assert_eq!(multi.max_memory, parse_memory("768M").expect("valid"));
        assert_eq!(multi.memory_reserve, base.memory_reserve);
        assert_eq!(multi.memory_per_thread, base.memory_per_thread);
        assert_eq!(multi.tmp_dirs, base.tmp_dirs);
        assert_eq!(multi.sort_threads, base.sort_threads);
        assert_eq!(multi.merge_threads, base.merge_threads);
        assert_eq!(multi.temp_compression, base.temp_compression);
        assert_eq!(multi.temp_codec, base.temp_codec);
        assert_eq!(multi.max_temp_files, base.max_temp_files);
        assert_eq!(multi.sort_stats, base.sort_stats);
        assert!(!multi.sort_stats);
    }

    /// A supplied prefixed flag must round-trip through
    /// `MultiSortOptions::validate` — a value one, `--sort::max-memory`, and the
    /// boolean `--sort::sort-stats` (whose base default is `false`, so an enabled
    /// value is what proves the mapping is wired and not a parser-accepted no-op).
    #[test]
    fn multi_sort_options_round_trips_a_supplied_flag() {
        let multi =
            PrefixedSort::try_parse_from(["x", "--sort::max-memory", "1G", "--sort::sort-stats"])
                .expect("parses")
                .opts
                .validate()
                .expect("valid");
        assert_eq!(multi.max_memory, parse_memory("1G").expect("valid"));
        assert!(multi.sort_stats, "--sort::sort-stats must round-trip to sort_stats=true");
    }

    /// Guards the hand-written `impl Default for SortOptions` against drifting
    /// from the standalone `sort` command's `#[arg(default_value...)]` literals.
    /// Asserts every default-bearing field matches the standalone command's own
    /// default, parsed with only its required flags.
    #[test]
    fn sort_options_default_matches_cli_defaults() {
        let parsed = Sort::try_parse_from(["sort", "-i", "in.bam", "-o", "o.bam"])
            .expect("parses")
            .to_sort_options();
        let d = SortOptions::default();
        assert_eq!(d.order, parsed.order);
        assert_eq!(d.max_memory, parsed.max_memory);
        assert_eq!(d.memory_reserve, parsed.memory_reserve);
        assert_eq!(d.memory_per_thread, parsed.memory_per_thread);
        assert_eq!(d.temp_compression, parsed.temp_compression);
        assert_eq!(d.temp_codec, parsed.temp_codec);
        assert_eq!(d.max_temp_files, parsed.max_temp_files);
        assert_eq!(d.sort_stats, parsed.sort_stats);
        assert!(!d.sort_stats);
    }
}

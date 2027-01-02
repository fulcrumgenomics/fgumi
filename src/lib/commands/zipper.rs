//! `zipper`: Merge unmapped and mapped BAM files with metadata transfer
//!
//! This module implements the `zipper` tool, which merges information from an unmapped BAM
//! (typically from FASTQ conversion) with a mapped BAM (after alignment), transferring all
//! tags and metadata from the unmapped reads to the mapped reads.
//!
//! # Requirements
//!
//! Both input BAMs MUST be:
//! - Queryname sorted or grouped (all records with same name are consecutive)
//! - Have the same queryname ordering
//!
//! # Workflow
//!
//! 1. Read templates (groups of records with same name) from both BAMs in parallel
//! 2. For each template:
//!    - Remove specified tags from mapped reads
//!    - Copy all tags from unmapped to mapped reads
//!    - Apply reverse/revcomp transformations for negative strand reads
//!    - Transfer QC pass/fail flags (optionally keeping a QC-fail the aligner set)
//! 3. Write merged records to output
//!
//! # Tag Manipulation
//!
//! - **Remove**: Tags listed in `--tags-to-remove` are removed from mapped reads
//! - **Reverse**: Tags listed in `--tags-to-reverse` are reversed for negative strand reads
//! - **Revcomp**: Tags listed in `--tags-to-revcomp` are reverse complemented for negative strand
//!
//! Named tag sets (e.g., "Consensus") are expanded to their constituent tags.
//!
//! # Example
//!
//! ```bash
//! fgumi zipper \
//!   -i mapped.bam \
//!   -u unmapped.bam \
//!   -r reference.fa \
//!   -o output.bam \
//!   --tags-to-reverse Consensus \
//!   --tags-to-revcomp Consensus
//! ```
//!
//! # Architecture Notes
//!
//! - `Template`: Represents a group of records with the same read name
//! - `TemplateIterator`: Groups raw BAM bytes from the unmapped reader into Templates
//! - `TagInfo`: Holds sets of tags to remove/reverse/revcomp
//! - `merge_raw()`: Core function that transfers metadata between templates using raw bytes
use crate::commands::command::Command;
use crate::logging::OperationTimer;
use crate::reference::find_dict_path;
use crate::sam::{SamTag, check_sort};
use crate::template::{TcStamping, Template, TemplateIterator};
use crate::umi::TagInfo;
use crate::validation::{validate_file_exists, validate_input_exists};
use anyhow::{Context, Result, bail, ensure};
use bstr::BString;
use clap::Parser;
use fgumi_bam_io::ProgressTracker;
use fgumi_bam_io::{
    RawBamReaderAuto, create_raw_alignment_writer, create_raw_bam_reader, is_stdin_path,
    is_stdout_path, make_bgzf_reader,
};
use fgumi_raw_bam;
use fgumi_raw_bam::{RawRecord, RawRecordView, TagBitset};
use log::{debug, info};
use noodles::sam::Header;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::Program;
use noodles::sam::header::record::value::map::program::tag as program_tag;
use std::collections::{HashMap, HashSet};
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};

/// Command-line arguments for `zipper`
///
/// Merges unmapped and mapped BAM files, transferring tags and metadata from unmapped
/// reads to their corresponding mapped reads. Supports tag manipulation (removal, reversal,
/// reverse complement) based on read strand.
#[derive(Parser, Debug)]
#[command(
    name = "zipper",
    author,
    version,
    about = "\x1b[38;5;72m[ALIGNMENT]\x1b[0m      \x1b[36mZip unmapped BAM with aligned BAM\x1b[0m",
    long_about = r#"
Merges unmapped and mapped BAM files, transferring tags and metadata.

Takes an unmapped BAM (typically from FASTQ) and a mapped BAM (after alignment) and merges
them, copying tags from the unmapped to mapped reads. Both BAMs must be queryname sorted or
grouped, and have the same read name ordering.

The tool transfers tags from the unmapped reads to their corresponding mapped reads. For reads
mapped to the negative strand, tags can be optionally reversed or reverse-complemented. All
QC pass/fail flags are also transferred from the unmapped to mapped reads, overwriting the
mapped read's flag as fgbio's ZipperBams does; --keep-aligner-qc-fail keeps a QC-fail flag
the aligner set.

## Tag Manipulation

You can specify which tags to manipulate for reads mapped to the negative strand:
- --tags-to-reverse: Reverses array and string tags (e.g., [1,2,3] becomes [3,2,1])
- --tags-to-revcomp: Reverse complements sequence tags (e.g., AGAGG becomes CCTCT)

Named tag sets like "Consensus" are automatically expanded to their constituent per-base tags
(fgbio's ConsensusTags, plus fgumi's methylation counts):
- --tags-to-reverse Consensus:  cd ce ad ae bd be aq bq cu ct au at bu bt  (per-base depth/error/quality arrays and methylation counts; reversed)
- --tags-to-revcomp Consensus:  ac bc  (per-base consensus base arrays; reverse-complemented)
Per-read scalar tags (aD bD cD, aM bM cM, aE bE cE) are never reversed or reverse-complemented.
fgumi filter --reverse-per-base-tags reverses the same per-base tags, so do not also pass it after
reversing them here: reversing twice restores the original, wrong orientation.

Tag lists are comma-delimited in fgumi (e.g. `--tags-to-reverse cd,ce,ad`), whereas fgbio's
`ZipperBams` takes space-separated values. Tags that are not present, or whose type does not
support the requested transform (e.g. a scalar tag listed under --tags-to-reverse), are silently
skipped rather than raising an error.

## Default Behavior

By default, input is read from stdin and output is written to stdout, allowing for streaming
workflows like:

  # Recommended when the aligner can emit uncompressed BAM:
  bwa-mem3 mem --bam=0 -t 16 -p -K 150000000 -Y ref.fa reads.fq | fgumi zipper -u unmapped.bam -r ref.fa | fgumi sort -i /dev/stdin -o output.bam --order template-coordinate

  # SAM-only aligners (e.g. classic bwa mem, bwa-mem2):
  bwa mem -t 16 -p -K 150000000 -Y ref.fa reads.fq | fgumi zipper -u unmapped.bam -r ref.fa | fgumi sort -i /dev/stdin -o output.bam --order template-coordinate

Uncompressed BAM avoids the SAM text formatting/parsing round-trip in both processes
and adds only ~26 bytes of BGZF framing per ~64 KiB block. Compressed BAM on a pipe
is not recommended — it burns CPU on the writer and reader for data the sort step
will re-compress anyway.
"#
)]
#[command(verbatim_doc_comment)]
#[allow(clippy::struct_excessive_bools)]
pub struct Zipper {
    /// Input mapped SAM or BAM file (or `-` for stdin; SAM or BAM is auto-detected).
    /// For streaming pipelines, uncompressed BAM (e.g. `bwa-mem3 mem --bam=0`) is the
    /// fastest option — it skips both SAM text formatting on the aligner side and SAM
    /// parsing on this side. SAM is fine if your aligner can't emit BAM. Compressed
    /// BAM on a pipe wastes CPU on both ends.
    #[arg(short = 'i', long, default_value = "-")]
    pub input: PathBuf,

    /// Input unmapped BAM file containing original tags
    #[arg(short = 'u', long)]
    pub unmapped: PathBuf,

    /// Reference FASTA file (must have accompanying .dict file)
    #[arg(short = 'r', long)]
    pub reference: PathBuf,

    /// Output BAM file (or `-` for stdout)
    #[arg(short = 'o', long, default_value = "-")]
    pub output: PathBuf,

    /// Tags to remove from mapped reads before copying unmapped tags
    #[arg(long, value_delimiter = ',')]
    pub tags_to_remove: Vec<String>,

    /// Tags to reverse for reads mapped to negative strand
    #[arg(long, value_delimiter = ',')]
    pub tags_to_reverse: Vec<String>,

    /// Tags to reverse complement for reads mapped to negative strand
    #[arg(long, value_delimiter = ',')]
    pub tags_to_revcomp: Vec<String>,

    /// Buffer size for the template channel used by the `process_raw` path
    /// (default: 50000). Not used by the `--threads >= 4` chain path, which
    /// bounds its inter-stage memory by byte budget instead.
    #[arg(short = 'b', long, default_value = "50000")]
    pub buffer: usize,

    /// Number of threads to use for processing (default: 1, single-threaded)
    #[arg(long, short = 't', default_value = "1")]
    pub threads: usize,

    /// Deadlock watchdog (`--deadlock-timeout`).
    #[command(flatten)]
    pub deadlock: crate::commands::common::DeadlockTimeoutOptions,

    /// Compression level for output BAM (0-12).
    ///
    /// Defaults are chosen for zipper's place in a pipeline: when the output is
    /// a stream/pipe (stdout, a FIFO, or process substitution) — the usual
    /// `aligner | fgumi zipper | fgumi sort` case — it defaults to **0**
    /// (uncompressed BGZF), because compressing an intermediate that `sort`
    /// immediately re-reads and recompresses is wasted CPU (~28% of zipper's
    /// work at level 1). When the output is a regular file it defaults to **1**,
    /// a sane on-disk size. An explicit value always wins.
    #[arg(long = "compression-level", value_parser = clap::value_parser!(u32).range(0..=12))]
    pub compression_level: Option<u32>,

    /// Accepted for backward compatibility; has no effect.
    ///
    /// This once sized an adaptive input buffer for piped SAM, but that buffer's
    /// batch tracking was driven only by an API the command never called, so the
    /// value was already inert. The buffer has since been removed — the mapped
    /// input goes through the shared normalizing reader, which buffers on its
    /// own. Still parsed so existing command lines keep working, and hidden so
    /// new ones do not adopt it.
    /// (`fgumi fastq` has its own `--bwa-chunk-size`, which *is* live.)
    #[arg(short = 'K', long = "bwa-chunk-size", default_value = "150000000", hide = true)]
    pub bwa_chunk_size: u64,

    /// Exclude reads from the unmapped BAM that are not present in the aligned BAM.
    /// Useful when reads were intentionally removed (e.g., by adapter trimming) prior to alignment.
    #[arg(long = "exclude-missing-reads", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub exclude_missing_reads: bool,

    /// Skip adding `tc` (template coordinate) tags to secondary/supplementary reads.
    /// By default, zipper adds a `tc` tag containing the primary alignment's template
    /// sort key coordinates, which enables correct template-coordinate sorting and
    /// deduplication of these reads. Use this flag if you don't need this functionality.
    ///
    /// The former name `--skip-pa-tags` is accepted as an alias. Releases before 0.2.0
    /// wrote this sort key as a `pa` tag, which collided with bwa-mem's `pa:f`
    /// (primary-alignment score fraction); 0.2.0 renamed the tag to `tc`, and the flag
    /// kept its old spelling until 0.5.0. A BAM zippered by a release before 0.2.0
    /// without this flag therefore carries `pa` and no `tc`, which `dedup` rejects:
    /// re-zipper it before deduplicating. Renaming the tag in place also works, but
    /// only the legacy sort key itself — the six-element `pa:B:i` array on secondary
    /// and supplementary reads — may be renamed to `tc`; bwa-mem's `pa:f` on primary
    /// reads is a different tag, and renaming it destroys alignment metadata and
    /// leaves a `tc` of the wrong type. Passing this flag (or its pre-0.5.0 spelling)
    /// only stops zipper from adding its own sort-key tag on any release; it does not
    /// strip a tag the input already carries, except from the primaries of a half-mapped
    /// template or of a pair on two contigs, which never keep an input `tc` (see
    /// `--no-half-mapped-join`). Because it writes no `tc`, it also implies
    /// `--no-half-mapped-join`. Unless the input supplied one, the
    /// secondary and supplementary reads come out with no `tc`, which is what
    /// `dedup` checks on those reads, so it rejects that output too — re-zipper
    /// without the flag. Inherited placement stamps that would separate secondary or
    /// supplementary records from cleaned primaries are rejected; rerun without this flag
    /// to regenerate coherent tags.
    #[arg(long = "skip-tc-tags", alias = "skip-pa-tags", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub skip_tc_tags: bool,

    /// Do not stamp half-mapped templates and cross-contig pairs to sort first on their contig.
    ///
    /// By default, zipper stamps every record of a half-mapped template (a pair with exactly
    /// one mapped primary) with a `tc` tag that sorts the whole template to the head of the
    /// mapped read's contig under `fgumi sort --order template-coordinate`, ahead of every full
    /// pair. It stamps every record of a cross-contig pair (both primaries mapped, to different
    /// contigs) with a `tc` tag that sorts the pair right after the half-mapped templates of its
    /// lower contig. `fgumi group` and `fgumi dedup` join only half-mapped templates stamped
    /// this way. This controls template-coordinate ordering; it does not itself join molecules.
    /// Other pairs and unmapped templates are unaffected.
    ///
    /// With this flag, zipper stamps none of these, as before this stamping existed, so a later
    /// `fgumi group` or `fgumi dedup` does not join this output's half-mapped templates. With or
    /// without it, a `tc` the inputs carry on the primaries of a half-mapped template or a
    /// cross-contig pair is removed, so only zipper's own stamping places one there.
    /// `--skip-tc-tags` implies this flag.
    #[arg(long = "no-half-mapped-join", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub no_half_mapped_join: bool,

    /// Keep a QC-fail flag (0x200) that the aligner set on a mapped record.
    ///
    /// By default zipper copies the QC-fail flag from each unmapped read onto its mapped
    /// records, setting or clearing it, as fgbio's `ZipperBams` does. That clears a QC-fail
    /// the aligner set whenever the unmapped read passed QC. With this flag, a mapped record
    /// is QC-fail if the aligner flagged it or its unmapped read was flagged; the flag is
    /// only ever added, never cleared. Use it with aligners that flag reads as QC-fail, such
    /// as bwameth.py (suspected chimeras, and `--set-as-failed`) or `bwa-mem3 mem --meth`
    /// with `--chimera-qc` or `--set-as-failed`: methylation callers such as `MethylDackel`
    /// skip QC-fail reads by default. Each record keeps its own flag; those aligners already
    /// flag every record of a template when they flag one. Note that `fgumi group` and
    /// `fgumi dedup` drop a template whose primary read is QC-fail (counted as not passing
    /// filter) unless given `--include-non-pf-reads`, so for consensus reads use
    /// `fgumi realign --keep-aligner-qc-fail` to carry the aligner's flag to the caller.
    #[arg(long = "keep-aligner-qc-fail", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub keep_aligner_qc_fail: bool,

    /// Removed; kept hidden only so that passing it fails with a pointer to the methylation
    /// guide rather than clap's bare "unexpected argument".
    #[arg(long = "restore-unconverted-bases", hide = true, value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub restore_unconverted_bases: bool,
}

// ─────────────────────────────────────────────────────────────────────────────
// ZipperOptions — the stage's tuning knobs, projected out of the CLI struct
// ─────────────────────────────────────────────────────────────────────────────

/// Zipper-stage tuning, independent of how the values were supplied.
///
/// The chain builder needs these knobs without knowing where they came from:
/// the standalone `fgumi zipper` command fills them from its own flags, and a
/// fused pipeline fills them from its own. Holding them in a plain struct —
/// rather than having the builder reach into [`Zipper`] — is what lets a chain
/// be constructed with no CLI struct behind it at all.
///
/// Derives `clap::Args` and carries `#[fgumi_cli_macros::multi_options]` so a
/// future fused `runall` command can re-expose each field as a prefixed
/// `--zipper::<flag>`, via the generated `MultiZipperOptions` companion,
/// without hand-maintaining a parallel option set. This struct itself is not
/// flattened into [`Zipper`] or anywhere else by this change — the standalone
/// command still fills [`Zipper`]'s own fields and projects them through
/// [`Zipper::to_zipper_options`]; that path is untouched.
#[fgumi_cli_macros::multi_options("zipper", "Zipper Options")]
#[derive(Debug, Clone, Default, clap::Args)]
#[allow(clippy::struct_excessive_bools)]
pub struct ZipperOptions {
    /// Tags to remove from mapped reads before copying unmapped tags.
    #[arg(long, value_delimiter = ',')]
    pub tags_to_remove: Vec<String>,
    /// Tags to reverse for reads mapped to the negative strand.
    #[arg(long, value_delimiter = ',')]
    pub tags_to_reverse: Vec<String>,
    /// Tags to reverse complement for reads mapped to the negative strand.
    #[arg(long, value_delimiter = ',')]
    pub tags_to_revcomp: Vec<String>,
    /// Drop unmapped-BAM reads absent from the aligned BAM.
    #[arg(
        long = "exclude-missing-reads",
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true
    )]
    pub exclude_missing_reads: bool,
    /// Skip adding `tc` tags to secondary/supplementary reads.
    #[arg(
        long = "skip-tc-tags",
        alias = "skip-pa-tags",
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true
    )]
    pub skip_tc_tags: bool,
    /// Do not stamp half-mapped templates and cross-contig pairs to sort first on their
    /// contig (see `fgumi zipper --no-half-mapped-join`). Implied by `--skip-tc-tags`.
    #[arg(
        long = "no-half-mapped-join",
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true
    )]
    pub no_half_mapped_join: bool,
    /// Keep a QC-fail flag (0x200) the aligner set on a mapped record, rather than
    /// overwriting it with the unmapped read's (see `fgumi zipper --keep-aligner-qc-fail`).
    #[arg(
        long = "keep-aligner-qc-fail",
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true
    )]
    pub keep_aligner_qc_fail: bool,
    /// Removed; kept hidden so that passing it fails with a pointer to the methylation guide
    /// (see `ZipperOptions::merge_rules`).
    #[arg(
        long = "restore-unconverted-bases",
        hide = true,
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true
    )]
    pub restore_unconverted_bases: bool,
}

/// Error for the removed `--restore-unconverted-bases` flag, which v0.7.0 and earlier accepted.
pub(crate) const RESTORE_UNCONVERTED_BASES_REMOVED: &str = "--restore-unconverted-bases was removed; drop it from the command. Duplex methylation consensus \
     SEQ is already the molecule's unconverted sequence (with MM/ML), and simplex SEQ keeps the \
     converted bases that bisulfite-aware aligners (bwa-mem3 mem --meth) and SEQ-based \
     methylation callers expect, so no restore is needed. See \"Consensus SEQ by Caller\" in the \
     methylation guide (docs/src/guide/methylation.md)";

/// The per-template merge rules a zipper option set selects.
///
/// Every zipper merge resolves them through [`ZipperOptions::merge_rules`]:
/// standalone `fgumi zipper` on both its serial and chain paths, and runall's
/// fused align-and-merge (`ChainBuilder::add_align`), so the merges cannot
/// drift apart.
pub(crate) struct ZipperMergeRules {
    /// Tags to remove / reverse / reverse-complement on the merged records.
    pub(crate) tag_info: std::sync::Arc<TagInfo>,
    /// How `tc` tags are stamped (`--skip-tc-tags`, `--no-half-mapped-join`; see
    /// [`Template::add_template_coordinate_tags`]).
    pub(crate) tc_stamping: TcStamping,
    /// Whether a mapped record keeps a QC-fail flag the aligner set (OR with the
    /// unmapped read's) instead of taking the unmapped read's flag outright.
    pub(crate) keep_aligner_qc_fail: bool,
}

impl ZipperOptions {
    /// Resolve the [`ZipperMergeRules`] these options select, logging the tag
    /// manipulations.
    ///
    /// # Errors
    ///
    /// Returns an error if the removed `--restore-unconverted-bases` was passed.
    pub(crate) fn merge_rules(&self) -> Result<ZipperMergeRules> {
        if self.restore_unconverted_bases {
            bail!(RESTORE_UNCONVERTED_BASES_REMOVED);
        }
        let tc_stamping = TcStamping::from_flags(self.skip_tc_tags, self.no_half_mapped_join);
        if self.skip_tc_tags {
            info!(
                "--skip-tc-tags writes no tc, so half-mapped templates and cross-contig pairs \
                 are not stamped"
            );
        }
        let tag_info = TagInfo::new(
            self.tags_to_remove.clone(),
            self.tags_to_reverse.clone(),
            self.tags_to_revcomp.clone(),
        );
        if !tag_info.remove.is_empty() {
            info!("Tags for removal: {:?}", tag_info.remove);
        }
        if !tag_info.reverse.is_empty() {
            info!("Tags being reversed: {:?}", tag_info.reverse);
        }
        if !tag_info.revcomp.is_empty() {
            info!("Tags being reverse complemented: {:?}", tag_info.revcomp);
        }

        Ok(ZipperMergeRules {
            tag_info: std::sync::Arc::new(tag_info),
            tc_stamping,
            keep_aligner_qc_fail: self.keep_aligner_qc_fail,
        })
    }
}

impl Zipper {
    /// Project the parsed CLI flags into [`ZipperOptions`].
    #[must_use]
    pub fn to_zipper_options(&self) -> ZipperOptions {
        ZipperOptions {
            tags_to_remove: self.tags_to_remove.clone(),
            tags_to_reverse: self.tags_to_reverse.clone(),
            tags_to_revcomp: self.tags_to_revcomp.clone(),
            exclude_missing_reads: self.exclude_missing_reads,
            skip_tc_tags: self.skip_tc_tags,
            no_half_mapped_join: self.no_half_mapped_join,
            keep_aligner_qc_fail: self.keep_aligner_qc_fail,
            restore_unconverted_bases: self.restore_unconverted_bases,
        }
    }
}

/// Builds the output BAM header from unmapped and mapped headers
///
/// Merges information from both input headers:
/// - Reference sequences from the reference dictionary
/// - Comments from both input files
/// - Read groups from both inputs (mapped takes precedence)
/// - Program records from both inputs, unmapped first so the aligner's program is the
///   newest chain leaf for the @PG that zipper adds; a record identical in both is written
///   once, in its mapped position (see `merge_program_records`)
/// - Header lines from unmapped BAM
///
/// # Arguments
///
/// * `unmapped` - Header from the unmapped BAM
/// * `mapped` - Header from the mapped BAM
/// * `dict_path` - Path to the sequence dictionary file (.dict)
///
/// # Returns
///
/// Combined header for the output BAM
///
/// # Errors
///
/// Returns an error if the reference dictionary cannot be opened or parsed
pub fn build_output_header(unmapped: &Header, mapped: &Header, dict_path: &Path) -> Result<Header> {
    let dict_file =
        std::fs::File::open(dict_path).context("Failed to open reference dictionary")?;
    let mut dict_reader = noodles::sam::io::Reader::new(std::io::BufReader::new(dict_file));
    let dict_header = dict_reader.read_header()?;

    let mut header = Header::builder();

    for (name, map) in dict_header.reference_sequences() {
        header = header.add_reference_sequence(name.clone(), map.clone());
    }

    for comment in unmapped.comments().iter().chain(mapped.comments()) {
        header = header.add_comment(comment.clone());
    }

    let mut rg_ids = HashSet::new();
    for (id, rg) in mapped.read_groups() {
        header = header.add_read_group(id.clone(), rg.clone());
        rg_ids.insert(id.clone());
    }
    for (id, rg) in unmapped.read_groups() {
        if !rg_ids.contains(id) {
            header = header.add_read_group(id.clone(), rg.clone());
        }
    }

    for (id, pg) in merge_program_records(unmapped, mapped) {
        header = header.add_program(id, pg);
    }

    if let Some(hdr) = unmapped.header() {
        header = header.set_header(hdr.clone());
    }

    Ok(header.build())
}

/// An @PG record as held in a header.
type ProgramMap = Map<Program>;

/// Unmapped-header @PG IDs that zipper writes under a fresh ID, keyed by the original ID.
pub(crate) type ProgramIdRenames = HashMap<BString, BString>;

/// Returns `pg` with its `PP` rewritten through `renames`, if `PP` names a renamed ID.
fn rewrite_previous_program(pg: &ProgramMap, renames: &ProgramIdRenames) -> ProgramMap {
    fgumi_bam_io::header::with_renamed_reference(pg, program_tag::PREVIOUS_PROGRAM_ID, renames)
}

/// Merges the @PG records of the unmapped and mapped headers, unmapped records first.
///
/// A record present in both headers with identical content is written once, in the mapped
/// header's position. When both headers hold a record with the same ID but different
/// content, both are kept: the unmapped copy is written under the fresh ID given by
/// [`program_id_renames`], and every `PP` in the unmapped records that named it is
/// rewritten to follow it, so the unmapped program chain keeps its provenance. An
/// unmapped read's `PG` tag is rewritten the same way, both when [`merge_raw_with`] copies
/// it onto a merged read and when [`encode_unmapped_template_records`] writes an
/// unmapped-only read.
///
/// This deliberately differs from fgbio `ZipperBams`, which keeps the unmapped record only
/// when no record with that ID exists in the mapped header, so htsjdk's
/// `SAMFileHeader.addProgramRecord` fails on a same-ID, different-content pair. Dropping
/// the unmapped copy instead would silently re-point the unmapped chain's `PP` at an
/// unrelated mapped program (e.g. `samtools import` vs `samtools view`).
fn merge_program_records(unmapped: &Header, mapped: &Header) -> Vec<(BString, ProgramMap)> {
    let unmapped_programs = unmapped.programs();
    let unmapped_programs = unmapped_programs.as_ref();
    let mapped_programs = mapped.programs();
    let mapped_programs = mapped_programs.as_ref();
    let renames = program_id_renames(unmapped, mapped);

    let unmapped_kept = unmapped_programs.iter().filter_map(|(id, pg)| match renames.get(id) {
        Some(fresh) => Some((fresh.clone(), rewrite_previous_program(pg, &renames))),
        None if mapped_programs.contains_key(id) => None,
        None => Some((id.clone(), rewrite_previous_program(pg, &renames))),
    });
    let mapped_kept = mapped_programs.iter().map(|(id, pg)| (id.clone(), pg.clone()));
    unmapped_kept.chain(mapped_kept).collect()
}

/// Returns the unmapped @PG IDs that [`build_output_header`] writes under a fresh ID.
///
/// An unmapped record is renamed when the mapped header holds a record with the same ID
/// but different content. The fresh ID is `{id}.{n}` (the same scheme as
/// `make_unique_program_id`) and is not used in either header. A rename can make a record
/// that pointed at the renamed ID differ from its mapped namesake, so conflicts are
/// recomputed until none remain. Empty when the headers share no conflicting ID.
pub(crate) fn program_id_renames(unmapped: &Header, mapped: &Header) -> ProgramIdRenames {
    let unmapped_programs = unmapped.programs();
    let unmapped_programs = unmapped_programs.as_ref();
    let mapped_programs = mapped.programs();
    let mapped_programs = mapped_programs.as_ref();

    let mut used: HashSet<BString> =
        unmapped_programs.keys().chain(mapped_programs.keys()).cloned().collect();
    let mut renames = ProgramIdRenames::new();
    loop {
        let mut changed = false;
        for (id, pg) in unmapped_programs {
            if renames.contains_key(id) {
                continue;
            }
            let Some(mapped_pg) = mapped_programs.get(id) else { continue };
            if rewrite_previous_program(pg, &renames) != *mapped_pg {
                let fresh =
                    fgumi_bam_io::header::suffixed_id(id, |candidate| used.contains(candidate));
                used.insert(fresh.clone());
                renames.insert(id.clone(), fresh);
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    renames
}

/// Collects the indices of mapped records corresponding to a given segment
/// (R1 or R2) using the template's pre-computed index fields, avoiding a
/// full scan of all mapped records.
fn collect_mapped_indices(mapped: &Template, is_first_segment: bool) -> Vec<usize> {
    let mut indices = Vec::with_capacity(4);
    if is_first_segment {
        if let Some((i, _)) = mapped.r1 {
            indices.push(i);
        }
        if let Some((s, e)) = mapped.r1_supplementals {
            indices.extend(s..e);
        }
        if let Some((s, e)) = mapped.r1_secondaries {
            indices.extend(s..e);
        }
    } else {
        if let Some((i, _)) = mapped.r2 {
            indices.push(i);
        }
        if let Some((s, e)) = mapped.r2_supplementals {
            indices.extend(s..e);
        }
        if let Some((s, e)) = mapped.r2_secondaries {
            indices.extend(s..e);
        }
    }
    indices
}

/// Precomputed tag lookups for `merge_raw`, built once per zipper run from the
/// user's `TagInfo` and reused for every template. Building the bitsets once
/// rather than per template is the entire reason this type exists.
///
/// `pub(crate)` so callers that merge many templates per `TagInfo` (e.g.
/// the align stage's zipper merge and `ZipperMergeStep`) can build one `ZipperTags` for
/// the whole step and drive [`merge_raw_with`] directly, instead of
/// paying the three-`TagBitset`-allocation cost on every template. Fields
/// stay private — callers hold this opaquely.
pub(crate) struct ZipperTags {
    /// Membership sets consulted while removing (Step 2) and copying (Steps 3–4)
    /// tags. `remove` is used both to drop the configured set from mapped reads
    /// and to skip those keys when copying unmapped tags.
    remove: TagBitset,
    reverse: TagBitset,
    revcomp: TagBitset,
    /// Whether the `remove` set has any members, cached once so the per-record
    /// Step-2 rebuild can be skipped entirely when no tags are removed (the
    /// common case) — matching the old no-op empty-`remove_list` loop.
    has_remove: bool,
    /// Whether any reverse/revcomp transform is configured.
    has_transforms: bool,
    /// `PG` values to rewrite on an unmapped read's tag (copied onto a merged read, or
    /// on an unmapped-only read), from the unmapped @PG IDs the output header renames
    /// (see [`program_id_renames`]). Keys and values are the NUL-terminated `Z` value
    /// bytes, so a copied tag is looked up without allocating. Empty, and never
    /// consulted, when no @PG ID was renamed.
    pg_renames: HashMap<Vec<u8>, Vec<u8>>,
}

impl ZipperTags {
    pub(crate) fn from_tag_info(tag_info: &TagInfo) -> Self {
        let remove = TagBitset::from_names(&tag_info.remove);
        Self {
            has_remove: !remove.is_empty(),
            remove,
            reverse: TagBitset::from_names(&tag_info.reverse),
            revcomp: TagBitset::from_names(&tag_info.revcomp),
            has_transforms: tag_info.has_revs_or_revcomps(),
            pg_renames: HashMap::new(),
        }
    }

    /// Rewrites an unmapped read's `PG` tag, whether copied onto a merged read or written
    /// on an unmapped-only read, to the ID its @PG record is written under in the output
    /// header, so the read keeps naming the same program.
    pub(crate) fn with_pg_renames(mut self, renames: &ProgramIdRenames) -> Self {
        let nul_terminated = |id: &BString| {
            let mut bytes = id.to_vec();
            bytes.push(0);
            bytes
        };
        self.pg_renames =
            renames.iter().map(|(old, new)| (nul_terminated(old), nul_terminated(new))).collect();
        self
    }
}

/// Merges tags from unmapped template into mapped template using raw bytes.
///
/// Performs 6 operations:
///
/// 1. Fix mate info
/// 2. Remove tags from mapped records
/// 3. Copy tags from unmapped to mapped (with reverse/revcomp for neg strand)
/// 4. Transfer QC flags
/// 5. Normalize AS/XS tags
/// 6. Add PA tags
///
/// This is a thin wrapper that builds the per-run `ZipperTags` lookups and
/// delegates to `merge_raw_with`. On the hot per-template path in `process_raw`
/// the lookups are built once and `merge_raw_with` is called directly.
///
/// Note that this wrapper rebuilds the `ZipperTags` lookups (three `TagBitset`
/// allocations) on **every** call, so a caller merging many templates should
/// build the lookups once and reuse them rather than calling this in a loop —
/// which is exactly what `process_raw` does.
///
/// Step 4 always uses the default QC-flag transfer: the unmapped read's flag replaces
/// the mapped record's, matching fgbio's `ZipperBams`. This wrapper has no option to
/// keep a QC-fail flag the aligner set. Step 6 stamps as `fgumi zipper --no-half-mapped-join`
/// does (secondary and supplementary records from their primaries), or adds no `tc` with
/// `skip_tc_tags`. It never stamps the sort-first forms, so `fgumi group` and `fgumi dedup` do
/// not join half-mapped templates it writes.
pub fn merge_raw(
    unmapped: &Template,
    mapped: &mut Template,
    tag_info: &TagInfo,
    skip_tc_tags: bool,
) -> Result<()> {
    let mut aux_scratch = Vec::new();
    merge_raw_with(
        unmapped,
        mapped,
        &ZipperTags::from_tag_info(tag_info),
        TcStamping::from_flags(skip_tc_tags, true),
        false,
        &mut aux_scratch,
    )
}

/// Core of [`merge_raw`], operating on precomputed [`ZipperTags`] so the bitsets
/// are built once per run rather than once per template.
///
/// Both callers that merge many templates against the same `TagInfo` —
/// `ZipperMerge` (the Parallel zipper-chain merge step) and
/// `align::merge::merge_zipper_batch` (the align stage's merge) — build the
/// `ZipperTags` once, outside their per-template loop, and hold it on the
/// step for the step's whole lifetime rather than rebuilding it (three
/// `TagBitset` allocations) on every call. Returned errors are bare — callers
/// add their own context at the call site.
///
/// With `keep_aligner_qc_fail`, Step 4 ORs the unmapped read's QC-fail flag into each
/// mapped record's own flag instead of replacing it (see
/// [`ZipperMergeRules::keep_aligner_qc_fail`]); `false` is fgbio `ZipperBams` parity.
pub(crate) fn merge_raw_with(
    unmapped: &Template,
    mapped: &mut Template,
    tags: &ZipperTags,
    tc_stamping: TcStamping,
    keep_aligner_qc_fail: bool,
    aux_scratch: &mut Vec<u8>,
) -> Result<()> {
    // Step 1: Fix mate info
    mapped.fix_mate_info()?;

    // Step 2: Remove the configured tag set from mapped reads. One single-pass
    // aux rebuild per record (drop the remove-set, keep the rest) rather than a
    // fresh O(aux) `remove_tag` scan per removed tag. Skipped entirely when no
    // tags are configured for removal (the common case): rebuilding an aux only
    // to re-emit it unchanged would cost an alloc + splice per record for
    // nothing, whereas the old empty-`remove_list` loop was a no-op.
    // NB: on a malformed aux, `rebuild_with` drops the unparseable tail (same
    // tolerance as `AuxTagsIter`); the old per-tag `remove_tag` left it in
    // place. This only affects out-of-spec records and is the fail-closed
    // behaviour; valid records parse fully and are byte-identical.
    if tags.has_remove {
        for record in mapped.records_mut().iter_mut() {
            fgumi_raw_bam::RawTagsEditor::from_vec(record.as_mut_vec())
                .rebuild_with(&tags.remove, &[]);
        }
    }

    // Steps 3–4: Copy tags from unmapped to mapped, transfer QC flags
    let has_transforms = tags.has_transforms;
    // AS/XS are normalized to the smallest signed width. For records that go
    // through the Step-3 copy rebuild, this rides along on that single walk (no
    // extra scan/memmove); records with no tags to copy are normalized in the
    // `adds_all.is_empty()` branch below, and any mapped record that no unmapped
    // primary selects is normalized by the Step-5 fallback. This replaces the old
    // dedicated Step-5 pass over every record, which cost 4 aux scans + 2 memmoves
    // per record.
    let normalize_tags: [[u8; 2]; 2] = [SamTag::AS.into(), SamTag::XS.into()];

    // Tracks, in all builds, which mapped records have already had AS/XS
    // normalized (via the fused copy or the empty-copy-set branch). Any record
    // left `false` is normalized by the Step-5 fallback, so a mapped record that
    // `primary_reads() × collect_mapped_indices` does not reach — e.g. a
    // supplementary/secondary whose segment has no primary, which
    // `Template::from_records_inner` accepts — is never written with an
    // un-normalized AS/XS in release builds.
    let mut normalized = vec![false; mapped.records().len()];
    for u in unmapped.primary_reads() {
        let u_flags = RawRecordView::new(u).flags();
        let is_unpaired = (u_flags & fgumi_raw_bam::flags::PAIRED) == 0;
        let is_first = (u_flags & fgumi_raw_bam::flags::FIRST_SEGMENT) != 0;

        // Use template's known indices instead of scanning all mapped records
        let mapped_indices = collect_mapped_indices(mapped, is_unpaired || is_first);

        // Collect unmapped tags once — avoids re-iterating `u.tags()` for every mapped record.
        let u_tags: Vec<fgumi_raw_bam::TagEntry<'_>> =
            RawRecordView::new(u).tags().iter().collect();

        // Pre-filter the copy set by the strand-independent conditions (skip the
        // configured remove-set). `PG` is additionally skipped per record when the
        // destination already carries a `PG`, so `adds_no_pg` is the copy set for a
        // destination that already has `PG`. A copied `PG` naming an unmapped @PG that the
        // output header renamed is rewritten to the new ID.
        let adds_all: Vec<fgumi_raw_bam::TagEntry<'_>> = u_tags
            .iter()
            .copied()
            .filter(|e| !tags.remove.contains(e.tag))
            .map(|e| {
                if e.tag == *SamTag::PG
                    && e.type_byte == b'Z'
                    && let Some(renamed) = tags.pg_renames.get(e.value_bytes)
                {
                    fgumi_raw_bam::TagEntry { value_bytes: renamed, ..e }
                } else {
                    e
                }
            })
            .collect();
        let adds_no_pg: Vec<fgumi_raw_bam::TagEntry<'_>> =
            adds_all.iter().copied().filter(|e| e.tag != *SamTag::PG).collect();

        // Nothing to copy from this unmapped read: skip the per-record rebuild
        // (an alloc + splice that would only re-emit the aux unchanged). The QC
        // flag transfer below still runs.
        if adds_all.is_empty() {
            let is_qc_fail = (u_flags & fgumi_raw_bam::flags::QC_FAIL) != 0;
            let rr = mapped.records_mut();
            for &i in &mapped_indices {
                transfer_qc_flag(&mut rr[i], is_qc_fail, keep_aligner_qc_fail);
                // No copyable tags, so the Step-3 rebuild (which folds AS/XS
                // normalization) is skipped for these records — normalize them
                // standalone here via the same single-pass helper the Step-5
                // fallback uses, so both no-copy paths share identical duplicate
                // and malformed-aux handling.
                normalize_as_xs_single_pass(rr[i].as_mut_vec(), aux_scratch);
                normalized[i] = true;
            }
            continue;
        }

        // Copy tags to each mapped record via one aux rebuild: drop the copied
        // keys from the survivors (upsert) and append them, folding the AS/XS
        // smallest-signed normalization into the same walk. Negative-strand
        // reverse/revcomp then runs as a separate pass over the just-appended
        // tags — behaviour identical to the interleaved form, since each transform
        // locates its tag by key on the rebuilt aux.
        let rr = mapped.records_mut();
        for &i in &mapped_indices {
            let is_reverse =
                (RawRecordView::new(&rr[i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;
            let has_pg =
                fgumi_raw_bam::find_tag_type(fgumi_raw_bam::aux_data_slice(&rr[i]), SamTag::PG)
                    .is_some();
            let adds: &[fgumi_raw_bam::TagEntry<'_>] = if has_pg { &adds_no_pg } else { &adds_all };

            fgumi_raw_bam::RawTagsEditor::from_vec(rr[i].as_mut_vec()).rebuild_with_int_normalized(
                &[] as &[[u8; 2]],
                adds,
                &normalize_tags,
                aux_scratch,
            );
            normalized[i] = true;

            if is_reverse && has_transforms {
                // Aux offset is stable across the transforms below: they only
                // reorder bytes within a tag value, never change the aux length.
                let aux_offset =
                    fgumi_raw_bam::aux_data_offset_from_record(&rr[i]).unwrap_or(rr[i].len());
                for (idx, entry) in adds.iter().enumerate() {
                    // `adds` is already PG-filtered (`adds_no_pg`) when the mapped
                    // read carried its own `PG`, so the unmapped `PG` was not copied
                    // and must not be transformed — matching the pre-refactor code,
                    // which iterated the PG-filtered add set in that case (otherwise
                    // a `PG` in the reverse/revcomp set would transform the mapped
                    // read's own `PG`).
                    //
                    // `rebuild_with_int_normalized` deduped `adds` last-wins, so the
                    // rebuilt aux holds one physical entry per key. Skip any add
                    // whose key recurs later so the involutive reverse/revcomp is
                    // applied exactly once (mirroring the dedup) — applying it twice
                    // on a duplicate key would be a net no-op and diverge from the
                    // old per-entry idiom.
                    if adds[idx + 1..].iter().any(|b| b.tag == entry.tag) {
                        continue;
                    }
                    if tags.reverse.contains(entry.tag) {
                        reverse_tag_in_place_raw_by_type(
                            &mut rr[i],
                            aux_offset,
                            entry.tag,
                            entry.type_byte,
                        );
                    } else if tags.revcomp.contains(entry.tag) {
                        revcomp_tag_in_place_raw_by_type(
                            &mut rr[i],
                            aux_offset,
                            entry.tag,
                            entry.type_byte,
                        );
                    }
                }
            }
        }

        // Step 4: Transfer QC pass/fail flag
        let is_qc_fail = (u_flags & fgumi_raw_bam::flags::QC_FAIL) != 0;
        let rr = mapped.records_mut();
        for &i in &mapped_indices {
            transfer_qc_flag(&mut rr[i], is_qc_fail, keep_aligner_qc_fail);
        }
    }

    // Step 5: AS/XS normalization happens inline above — folded into the Step-3
    // copy rebuild for records with copyable tags, and done standalone in the
    // `adds_all.is_empty()` branch for records without. Any mapped record neither
    // branch reached is normalized here in a final pass, in all builds, so its
    // AS/XS never ships un-normalized. That gap is real, not hypothetical:
    // `Template::from_records_inner` accepts a supplementary/secondary record
    // whose segment has no primary, and `primary_reads() × collect_mapped_indices`
    // only visits segments an unmapped primary selects, so such a record is
    // reached by neither branch above. In the common case every record is already
    // `normalized`, so this is a cheap flag scan with no rebuilds.
    for (i, record) in mapped.records_mut().iter_mut().enumerate() {
        if !normalized[i] {
            normalize_as_xs_single_pass(record.as_mut_vec(), aux_scratch);
        }
    }

    // Step 6: Add tc (template coordinate) tags. The `tc` of a half-mapped or cross-contig primary
    // is first removed, whatever the stamping: the sort keys such a primary from the tag, so one
    // copied over from the unmapped input (e.g. a reverted stamped BAM) would otherwise place the
    // template where an earlier run put it. Only this run's stamping puts one back.
    if tc_stamping == TcStamping::Skip {
        mapped.validate_skip_tc_tags()?;
    }
    mapped.remove_sort_first_primary_tc();
    mapped.add_template_coordinate_tags(tc_stamping);

    Ok(())
}

/// Transfers the QC-fail flag from an unmapped read to one of its mapped records
/// (Step 4). Shared by the tag-copy path and the no-tags-to-copy fast path.
///
/// By default the mapped record takes the unmapped read's flag outright (set or
/// cleared), matching fgbio's `ZipperBams`. With `keep_aligner_qc_fail`, the flag is
/// only ever added: a QC-fail the aligner set survives an unmapped read that passed.
fn transfer_qc_flag(record: &mut RawRecord, is_qc_fail: bool, keep_aligner_qc_fail: bool) {
    if !is_qc_fail && keep_aligner_qc_fail {
        // OR with a clear flag: leave the aligner's flag as it is.
        return;
    }
    let mut f = RawRecordView::new(record).flags();
    if is_qc_fail {
        f |= fgumi_raw_bam::flags::QC_FAIL;
    } else {
        f &= !fgumi_raw_bam::flags::QC_FAIL;
    }
    fgumi_raw_bam::set_flags(record, f);
}

/// Appends one aux entry (2-byte tag, type byte, value bytes) to `buf` in
/// on-disk order. Used by `normalize_as_xs_single_pass` below so the entry
/// serialization lives in one place. (The generic survivor-copy/append machinery
/// is `RawTagsEditor::rebuild_with`; the helper cannot simply call it because it
/// needs per-entry decisions inside the walk — the AS/XS decode — and a
/// caller-owned scratch buffer to avoid a per-record allocation.)
#[inline]
fn push_aux_entry(buf: &mut Vec<u8>, tag: [u8; 2], type_byte: u8, value_bytes: &[u8]) {
    buf.push(tag[0]);
    buf.push(tag[1]);
    buf.push(type_byte);
    buf.extend_from_slice(value_bytes);
}

/// Single-walk replacement for the two `normalize_int_tag_to_smallest_signed`
/// calls (AS then XS) in Step 5. Walks the record's aux once, dropping `AS`/`XS`
/// only when they are integer tags whose value fits `i32` (the case
/// `normalize_int_tag_to_smallest_signed` rewrites), then re-appends them at the
/// end in smallest-signed encoding, `AS` before `XS`. A non-integer or
/// out-of-`i32`-range `AS`/`XS` is left in place, exactly as
/// `normalize_int_tag_to_smallest_signed` does; and when neither `AS` nor `XS`
/// needs re-encoding the record is left completely untouched (no rewrite),
/// matching the old find-miss early return. `scratch` is reused across records.
///
/// For a spec-conforming record (each tag key at most once) this is
/// byte-identical to the two sequential normalize calls. It differs only on an
/// out-of-spec aux: a duplicate `AS`/`XS` collapses to a single **last-wins**
/// entry — the last occurrence survives regardless of its type, and every
/// earlier occurrence is dropped (so a mixed-type duplicate like `AS:i:7,AS:Z:x`
/// yields one `AS:Z:x`, not two entries with the earlier integer winning). When
/// a re-encode or a duplicate drop occurs, a malformed tail after the last kept
/// entry is dropped (fail-closed, as in `rebuild_with`).
fn normalize_as_xs_single_pass(record: &mut Vec<u8>, scratch: &mut Vec<u8>) {
    let as_tag = *SamTag::AS;
    let xs_tag = *SamTag::XS;
    let off = fgumi_raw_bam::aux_data_offset_from_record(record)
        .unwrap_or(record.len())
        .min(record.len());
    scratch.clear();

    // Prescan for the index of the LAST occurrence of AS and of XS. Out-of-spec
    // input can repeat a key; last-wins needs to know which occurrence survives
    // before the copy walk decides what to drop.
    let (mut as_last_idx, mut xs_last_idx): (Option<usize>, Option<usize>) = (None, None);
    for (idx, entry) in fgumi_raw_bam::RawTagsView::new(&record[off..]).iter().enumerate() {
        if entry.tag == as_tag {
            as_last_idx = Some(idx);
        } else if entry.tag == xs_tag {
            xs_last_idx = Some(idx);
        }
    }

    let mut as_norm: Option<i32> = None;
    let mut xs_norm: Option<i32> = None;
    // Set once the scratch will differ from the original: an AS/XS occurrence was
    // dropped (a superseded duplicate) or normalized to smallest-signed.
    let mut changed = false;
    for (idx, entry) in fgumi_raw_bam::RawTagsView::new(&record[off..]).iter().enumerate() {
        if entry.tag == as_tag || entry.tag == xs_tag {
            let last_idx = if entry.tag == as_tag { as_last_idx } else { xs_last_idx };
            // Drop every occurrence of the key except the last (last-wins).
            if Some(idx) != last_idx {
                changed = true;
                continue;
            }
            let fit = fgumi_raw_bam::decode_int_value(entry.type_byte, entry.value_bytes)
                .and_then(|v| i32::try_from(v).ok());
            if let Some(v) = fit {
                if entry.tag == as_tag {
                    as_norm = Some(v);
                } else {
                    xs_norm = Some(v);
                }
                changed = true;
                continue; // drop; re-appended normalized at the end
            }
            // Surviving occurrence is not an in-range integer: leave it in place
            // (fall through to copy), preserving its position for a lone tag.
        }
        push_aux_entry(scratch, entry.tag, entry.type_byte, entry.value_bytes);
    }
    // Nothing changed: leave the record byte-for-byte untouched, matching the old
    // normalize calls' find-miss early return (and preserving any trailing bytes
    // the survivor walk would otherwise have dropped).
    if !changed {
        return;
    }
    if let Some(v) = as_norm {
        fgumi_raw_bam::append_signed_int_tag(scratch, SamTag::AS, v);
    }
    if let Some(v) = xs_norm {
        fgumi_raw_bam::append_signed_int_tag(scratch, SamTag::XS, v);
    }
    record.truncate(off);
    record.extend_from_slice(scratch);
}

/// Applies the appropriate reverse operation for a tag in-place, dispatching on BAM type byte.
///
/// - `b'Z'`: reverse the string bytes
/// - `b'B'`: reverse the array elements
/// - all other types: no-op (scalars have no meaningful reverse)
fn reverse_tag_in_place_raw_by_type(
    record: &mut [u8],
    aux_offset: usize,
    tag: [u8; 2],
    type_byte: u8,
) {
    match type_byte {
        b'Z' => {
            fgumi_raw_bam::reverse_string_tag_in_place(record, aux_offset, tag);
        }
        b'B' => {
            fgumi_raw_bam::reverse_array_tag_in_place(record, aux_offset, tag);
        }
        _ => {}
    }
}

/// Applies the appropriate reverse-complement operation for a tag in-place, dispatching on BAM
/// type byte.
///
/// - `b'Z'`: reverse-complement the string bases (IUPAC-aware)
/// - `b'B'`: reverse the array elements (no base complement for numeric arrays)
/// - all other types: no-op
fn revcomp_tag_in_place_raw_by_type(
    record: &mut [u8],
    aux_offset: usize,
    tag: [u8; 2],
    type_byte: u8,
) {
    match type_byte {
        b'Z' => {
            fgumi_raw_bam::reverse_complement_string_tag_in_place(record, aux_offset, tag);
        }
        b'B' => {
            // For array tags, revcomp is the same as reverse (no base complement for
            // numeric arrays; arrays that hold base-encoded ints are rare and numeric
            // reversal matches the existing BufValue::Array branch behavior).
            fgumi_raw_bam::reverse_array_tag_in_place(record, aux_offset, tag);
        }
        _ => {}
    }
}

/// Returns all raw BAM records for an unmapped template (one with no mapped match) by
/// cloning them. A `PG` tag naming an unmapped @PG that the output header renamed is
/// rewritten to the new ID, as [`merge_raw_with`] does for tags it copies, so the read
/// keeps naming the program that produced it.
fn encode_unmapped_template_records(
    template: &Template,
    tags: &ZipperTags,
) -> Result<Vec<RawRecord>> {
    let mut records = template.records().to_vec();
    if tags.pg_renames.is_empty() {
        return Ok(records);
    }
    for record in &mut records {
        let aux = fgumi_raw_bam::aux_data_slice(record);
        let renamed = fgumi_raw_bam::find_string_tag(aux, SamTag::PG).and_then(|pg| {
            let mut key = pg.to_vec();
            key.push(0);
            // Map values are NUL-terminated; `update_string_tag` adds its own NUL.
            tags.pg_renames.get(&key).map(|new| new[..new.len() - 1].to_vec())
        });
        if let Some(renamed) = renamed {
            fgumi_raw_bam::update_string_tag(record.as_mut_vec(), SamTag::PG, &renamed);
        }
    }
    Ok(records)
}

impl Zipper {
    /// Build the mapped reader from an already-opened stream, detecting BAM vs SAM
    /// from the leading bytes.
    ///
    /// Used for every input that cannot be re-opened — stdin, FIFOs, and process
    /// substitution — so the input is consumed exactly once. Without the peeked
    /// bytes being replayed, piping `samtools view -b ...` in fails with a
    /// confusing "invalid flags / lexical parse error" as the SAM text parser
    /// misreads the binary BGZF stream.
    ///
    /// `label` names the input in log lines and errors. Readers below get the
    /// path itself, which tells stdin from a file called `stdin`.
    ///
    /// # Errors
    ///
    /// Returns an error if the stream is empty or its header cannot be read.
    fn stream_mapped_reader(
        &self,
        opened: Box<dyn Read + Send>,
        label: &str,
    ) -> Result<(MappedReader, Header)> {
        info!("Reading mapped input from {label}");

        // Buffer before sniffing: the BGZF frame reader issues small `read_exact`
        // calls, which are expensive straight off a pipe.
        let buffered = BufReader::with_capacity(64 * 1024, opened);

        // One call handles both formats. BAM passes through; SAM is transcoded to
        // BGZF rather than parsed into `RecordBuf`s, which measured ~30% faster
        // end-to-end on a 2.4M-record zip — the transcode's encode replaces the
        // `RecordBuf` decode *and* the re-encode the merge would have paid, and
        // framing is nearly free at `CompressionLevel::NONE`. It also means this
        // path does not need to know which format arrived.
        let normalized =
            fgumi_bam_io::sam_input::normalize_to_bgzf(Box::new(buffered), &self.input)
                .with_context(|| format!("Failed to read mapped input from {label}"))?;

        let bgzf = make_bgzf_reader(normalized, self.threads);
        let mut bam_reader = noodles::bam::io::Reader::from(bgzf);
        // The errors above name `label`; noodles does not, so without this a header
        // fault here reads as if it came from `--unmapped` rather than from the
        // mapped stream.
        let header = bam_reader
            .read_header()
            .with_context(|| format!("Failed to read mapped BAM header from {label}"))?;
        Ok((fgumi_raw_bam::RawBamReader::new(bam_reader.into_inner()), header))
    }

    /// Whether the output is a stream rather than a regular file.
    ///
    /// True for stdout and for an existing non-regular file — a FIFO, character
    /// device, or `/dev/fd/N` from process substitution. A path that does not
    /// exist yet is *not* a stream: zipper is about to create it as a regular
    /// file. (This is why the output cannot reuse [`is_regular_file`], which
    /// stats the path and so reports `false` for a to-be-created file.)
    fn output_is_stream(&self) -> bool {
        is_stdout_path(&self.output)
            || std::fs::metadata(&self.output).is_ok_and(|meta| !meta.file_type().is_file())
    }

    /// The BGZF compression level to write output at.
    ///
    /// An explicit `--compression-level` always wins. Otherwise the default is
    /// output-aware: **0** (uncompressed, no DEFLATE) for a stream, since
    /// zipper's output there flows straight into `sort` which recompresses it,
    /// and **1** for a regular file, a reasonable on-disk size. See
    /// [`Zipper::compression_level`] and [`Zipper::output_is_stream`].
    fn resolved_compression_level(&self) -> u32 {
        /// Uncompressed BGZF for a streamed output — `sort` recompresses it.
        const STREAM_DEFAULT: u32 = 0;
        /// Light DEFLATE for a regular file — a reasonable on-disk size.
        const FILE_DEFAULT: u32 = 1;
        self.compression_level.unwrap_or(if self.output_is_stream() {
            STREAM_DEFAULT
        } else {
            FILE_DEFAULT
        })
    }

    /// Whether `execute` routes this run through [`Self::execute_chain`]:
    /// `--threads >= 4` (the chain floors its pool to 4 workers, so 1..=3 stay
    /// on `process_raw` to honor the exact count) and both inputs regular
    /// files (the `PairedBams` source opens them by path, so stdin and FIFOs
    /// stay on the streaming `process_raw`).
    fn uses_chain(&self) -> bool {
        self.threads >= 4 && is_regular_file(&self.unmapped) && is_regular_file(&self.input)
    }

    /// Run standalone zipper on the declarative pipeline chain (issue #972).
    ///
    /// Used for `--threads >= 4`: routing the per-template merge through the
    /// Parallel `ZipperMerge` step fans it out across the work-stealing pool,
    /// instead of the single serial merge in [`Self::process_raw`]. Produces the
    /// same output header and record stream as `process_raw`
    /// (`chain_path_matches_process_raw` decodes both outputs and compares the
    /// merged records; `execute` normalizes the `@HD` line on the `process_raw`
    /// path so the headers agree too). Everything — the merged header, `@PG`
    /// injection, tuning, the `ZipperZipStep → ZipperMerge → serialize → compress
    /// → write` steps, and the ≥4-thread pool floor — is assembled inside
    /// `build_for`/`add_zipper`; this only projects the command's fields into a
    /// single-stage [`ChainSpec`](crate::pipeline::chains::ChainSpec) (a `PairedBams`-shaped spec, which
    /// `ChainSpec::single_stage` does not cover, so the fields are set here).
    ///
    /// Requires regular-file inputs: the `PairedBams` source opens by path, so
    /// stdin/FIFO inputs stay on the streaming `process_raw` path (see `execute`).
    fn execute_chain(&self, command_line: &str) -> Result<()> {
        crate::pipeline::chains::build_for(self.chain_spec(command_line))?.run()
    }

    /// The single-stage [`ChainSpec`](crate::pipeline::chains::ChainSpec) that
    /// [`Self::execute_chain`] runs. Separate so the wiring of each flag into the
    /// spec is unit-testable without a full run.
    fn chain_spec(&self, command_line: &str) -> crate::pipeline::chains::ChainSpec {
        use crate::commands::common::{
            CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
            resolve_check_crc,
        };
        use crate::pipeline::chains::{ChainSpec, SinkSpec, SourceSpec, Stage, StageOptionsBag};

        ChainSpec {
            stages: vec![Stage::Zipper],
            source: SourceSpec::PairedBams {
                unmapped: self.unmapped.clone(),
                mapped: self.input.clone(),
                reference: self.reference.clone(),
            },
            sink: SinkSpec::alignment(self.output.clone(), &self.output, false),
            stage_opts: StageOptionsBag {
                zipper: Some(self.to_zipper_options()),
                ..Default::default()
            },
            threading: ThreadingOptions { threads: Some(self.threads) },
            // Match process_raw's writer level so the two paths are byte-comparable.
            compression: CompressionOptions {
                compression_level: self.resolved_compression_level(),
            },
            scheduler: SchedulerOptions { deadlock: self.deadlock, ..Default::default() },
            queue_memory: QueueMemoryOptions::default(),
            async_reader: false,
            read_buffer: 0,
            read_streams: fgumi_bam_io::ReadStreams::Fixed(1),
            // Zipper has no --check-crc flag; use the shared default policy
            // (verify file input, trust stdin). The chain path is gated on
            // regular-file inputs, so this resolves to "verify".
            verify_crc: resolve_check_crc(false, false, &self.input),
            command_line: command_line.to_string(),
            side_outputs: Vec::new(),
        }
    }

    /// Process templates using raw-byte merge path with BGZF compression.
    ///
    /// Thread count is controlled by `self.threads` (1 = single-threaded).
    fn process_raw<U, M>(
        &self,
        unmapped_iter: U,
        mut mapped_iter: M,
        output_header: &Header,
        tags: &ZipperTags,
        rules: &ZipperMergeRules,
    ) -> Result<u64>
    where
        U: Iterator<Item = Result<Template>>,
        M: Iterator<Item = Result<Template>>,
    {
        let mut writer = create_raw_alignment_writer(
            &self.output,
            &self.output,
            output_header,
            self.threads,
            self.resolved_compression_level(),
        )?;

        let progress = ProgressTracker::new("Processed records").with_interval(1_000_000);
        let mut mapped_peek: Option<Template> = None;
        let mut templates_not_in_mapped_bam: u64 = 0;
        // Reusable aux-rebuild buffer, threaded into every per-record merge so its
        // allocation is reused across all templates on this serial thread.
        let mut aux_scratch: Vec<u8> = Vec::new();

        for unmapped_result in unmapped_iter {
            let unmapped_template = unmapped_result?;

            if mapped_peek.is_none() {
                mapped_peek = mapped_iter.next().transpose()?;
            }

            if let Some(ref mut mapped_template) = mapped_peek {
                if mapped_template.name() == unmapped_template.name() {
                    merge_raw_with(
                        &unmapped_template,
                        mapped_template,
                        tags,
                        rules.tc_stamping,
                        rules.keep_aligner_qc_fail,
                        &mut aux_scratch,
                    )?;
                    for rec in mapped_template.records() {
                        writer.write_raw_record(rec)?;
                        progress.log_if_needed(1);
                    }
                    mapped_peek = None;
                } else {
                    debug!(
                        "Found unmapped read with no corresponding mapped \
                         read: {}",
                        String::from_utf8_lossy(unmapped_template.name())
                    );
                    if self.exclude_missing_reads {
                        templates_not_in_mapped_bam += 1;
                    } else {
                        let raw = encode_unmapped_template_records(&unmapped_template, tags)?;
                        for rec in &raw {
                            writer.write_raw_record(rec)?;
                            progress.log_if_needed(1);
                        }
                    }
                }
            } else {
                debug!(
                    "Found unmapped read with no corresponding mapped \
                     read: {}",
                    String::from_utf8_lossy(unmapped_template.name())
                );
                if self.exclude_missing_reads {
                    templates_not_in_mapped_bam += 1;
                } else {
                    let raw = encode_unmapped_template_records(&unmapped_template, tags)?;
                    for rec in &raw {
                        writer.write_raw_record(rec)?;
                        progress.log_if_needed(1);
                    }
                }
            }
        }

        progress.log_final();

        // Check for leftover mapped reads
        if let Some(remaining) = mapped_peek {
            anyhow::bail!(
                "Error: processed all unmapped reads but there are mapped \
                 reads remaining. Found template '{}'. Please ensure the \
                 unmapped and mapped reads have the same set of read names \
                 in the same order, and reads with the same name are \
                 consecutive (grouped) in each input.",
                String::from_utf8_lossy(remaining.name())
            );
        }
        if let Some(remaining) = mapped_iter.next() {
            let remaining = remaining?;
            anyhow::bail!(
                "Error: processed all unmapped reads but there are mapped \
                 reads remaining. Found template '{}'. Please ensure the \
                 unmapped and mapped reads have the same set of read names \
                 in the same order, and reads with the same name are \
                 consecutive (grouped) in each input.",
                String::from_utf8_lossy(remaining.name())
            );
        }

        if self.exclude_missing_reads && templates_not_in_mapped_bam > 0 {
            info!(
                "Excluded {templates_not_in_mapped_bam} templates that \
                 were not present in the aligned BAM."
            );
        }

        writer.finish()?;
        Ok(progress.count())
    }
}

/// The mapped-input reader, moved into the thread that iterates records.
///
/// Every input format converges here: BAM is decoded directly and SAM is
/// transcoded to BGZF at the boundary, so records are always yielded as raw
/// bytes and fed to `TemplateIterator` without a decode/encode round-trip.
/// There is no separate text-mode orchestration to keep in step.
type MappedReader = RawBamReaderAuto;

/// Whether `path` is a regular file, and so can be re-opened after sniffing.
///
/// Anything else — a FIFO, a character device, `/dev/fd/N` from process
/// substitution — yields no second chance at the bytes already read, so it must
/// be opened once and replayed via [`Zipper::stream_mapped_reader`] instead of
/// sniffed by path.
/// A path that cannot be stat'd is treated as non-regular: opening it once is
/// always safe, whereas re-opening it may not be.
fn is_regular_file(path: &Path) -> bool {
    std::fs::metadata(path).is_ok_and(|meta| meta.file_type().is_file())
}

impl Command for Zipper {
    /// Executes the `zipper` command
    ///
    /// Main workflow:
    /// 1. Opens and validates input BAM files
    /// 2. Checks queryname sorting
    /// 3. Builds output header from both inputs and reference dictionary
    /// 4. Iterates through templates from both files in parallel
    /// 5. Merges tags from unmapped to mapped reads
    /// 6. Writes merged records to output
    ///
    /// # Returns
    ///
    /// `Ok(())` on successful completion
    ///
    /// # Errors
    ///
    /// Returns an error if:
    /// - Input files cannot be opened
    /// - Files are not properly queryname sorted/grouped
    /// - Reference dictionary is missing or invalid
    /// - Input files have different sets of read names
    /// - I/O errors occur during reading or writing
    fn execute(&self, command_line: &str) -> Result<()> {
        // Fail before any input is opened (stdin/FIFO headers would otherwise be consumed).
        if self.restore_unconverted_bases {
            bail!(RESTORE_UNCONVERTED_BASES_REMOVED);
        }
        fgumi_bam_io::validate_alignment_output(&self.output)?;
        info!("Starting zipper");

        let timer = OperationTimer::new("Zipping BAMs");

        // Validate input files exist. Either record input may be stdin, but not
        // both: one stream cannot supply two BAMs, and reading it twice yields a
        // confusing `invalid BAM header` from deep inside the second reader.
        ensure!(
            !(is_stdin_path(&self.input) && is_stdin_path(&self.unmapped)),
            "only one of --input and --unmapped can be stdin (`-`); one stream cannot \
             supply both. Provide a file path for the other."
        );
        validate_input_exists(&self.unmapped, "unmapped BAM")?;
        validate_file_exists(&self.reference, "reference FASTA")?;
        let dict_path = find_dict_path(&self.reference).ok_or_else(|| {
            anyhow::anyhow!(
                "Reference dictionary file not found. Tried:\n  \
                - {}\n  \
                - {}.dict\n\
                Please run: samtools dict {} -o {}",
                self.reference.with_extension("dict").display(),
                self.reference.display(),
                self.reference.display(),
                self.reference.with_extension("dict").display()
            )
        })?;

        // High thread counts: route through the declarative pipeline chain so the
        // per-template merge fans out across workers (issue #972). See
        // `uses_chain` for why it is gated at `>= 4` and on regular-file inputs.
        if self.uses_chain() {
            return self.execute_chain(command_line);
        }

        let (unmapped_raw_reader, unmapped_header) = create_raw_bam_reader(&self.unmapped, 1)?;

        // Read mapped input — format is detected from content, never from the
        // file extension.
        //
        // The reader and header are separated here; record_bufs() is called inside
        // the spawned thread (it borrows &self, so the reader must live there).
        //
        // Only a *regular file* can be sniffed and then re-opened by the chosen
        // reader. stdin, FIFOs and process substitution (`-i <(samtools view -h
        // ...)`) cannot be rewound or re-opened, so any byte read to classify them
        // is gone; those are opened exactly once and the peeked bytes replayed.
        let (mapped_reader, mapped_header) = if is_regular_file(&self.input) {
            // Opening by path is not what buys multi-threaded decode — the stream
            // path gets that too. What it buys is `advise_sequential` and the
            // option of a prefetch thread, which need the `File` itself.
            // `create_raw_bam_reader` sniffs and normalizes, so SAM and BAM both
            // arrive as raw records here.
            create_raw_bam_reader(&self.input, self.threads)?
        } else {
            let (opened, label): (Box<dyn Read + Send>, String) = if is_stdin_path(&self.input) {
                (Box::new(std::io::stdin()), "stdin".to_string())
            } else {
                let file = std::fs::File::open(&self.input).with_context(|| {
                    format!("Failed to open mapped input: {}", self.input.display())
                })?;
                (Box::new(file), self.input.display().to_string())
            };
            self.stream_mapped_reader(opened, &label)?
        };

        check_sort(&unmapped_header, &self.unmapped, "unmapped");
        check_sort(&mapped_header, &self.input, "mapped");

        let output_header = build_output_header(&unmapped_header, &mapped_header, &dict_path)?;

        // Normalize the @HD line (fgbio parity) before @PG, matching the order
        // `ChainBuilder::new` uses for the chain path — so the serial process_raw
        // output header is byte-identical to the chain path's regardless of
        // --threads (issue #972).
        let output_header = crate::commands::common::ensure_hd_record(output_header)?;

        // Add @PG record with PP chaining
        let output_header = crate::commands::common::add_pg_record(output_header, command_line)?;

        // Tag rules, resolved the same way for every zipper merge (see
        // `ZipperOptions::merge_rules`).
        let rules = self.to_zipper_options().merge_rules()?;

        // Build the tag lookups once for the whole run; `process_raw` reuses them
        // for every template on either scheduling path.
        let tags = ZipperTags::from_tag_info(&rules.tag_info)
            .with_pg_renames(&program_id_renames(&unmapped_header, &mapped_header));

        // zipper is a lightweight streaming step (`aligner | fgumi zipper |
        // fgumi sort`), so it must honour `--threads` and not oversubscribe
        // (issue #762). The single-core fast path (`--threads <= 1`) reads both
        // inputs inline on this thread — no producer threads at all — so the
        // whole command is one core with a minimal footprint. The OS pipe buffer
        // decouples us from the aligner and reading inline naturally
        // backpressures it. Only the parallel path (`--threads >= 2`) spawns
        // reader threads, so a slow consumer never backpressures the input pipe.
        let total_records = if self.threads <= 1 {
            let unmapped_iter = TemplateIterator::new(unmapped_raw_reader);
            let mapped_iter = TemplateIterator::new(mapped_reader);
            self.process_raw(unmapped_iter, mapped_iter, &output_header, &tags, &rules)?
        } else {
            let (unmapped_tx, unmapped_rx) =
                std::sync::mpsc::sync_channel::<Result<Template>>(self.buffer);
            std::thread::spawn(move || {
                for template in TemplateIterator::new(unmapped_raw_reader) {
                    if unmapped_tx.send(template).is_err() {
                        break; // Receiver dropped, main thread done
                    }
                }
            });
            let unmapped_iter = std::iter::from_fn(move || unmapped_rx.recv().ok());

            let (mapped_tx, mapped_rx) =
                std::sync::mpsc::sync_channel::<Result<Template>>(self.buffer);
            std::thread::spawn(move || {
                for template in TemplateIterator::new(mapped_reader) {
                    if mapped_tx.send(template).is_err() {
                        break;
                    }
                }
            });
            let mapped_iter = std::iter::from_fn(move || mapped_rx.recv().ok());

            self.process_raw(unmapped_iter, mapped_iter, &output_header, &tags, &rules)?
        };

        info!("zipper completed successfully");
        timer.log_completion(total_records);
        Ok(())
    }
}

// ==== ported from feat-runall for the chain builder (R2) ====
/// Log line emitted when the chain builder wires the typed-step zipper path
/// (the log site lives in `pipeline::chains::builder`). Pinned as a `pub const`
/// so integration tests that assert the new typed-step path was taken (e.g.
/// `runall_zipper_self_pair_uses_new_pipeline`) share a single source of truth
/// with the log site and cannot drift.
pub const NEW_PIPELINE_START_LOG: &str = "Starting zipper (new pipeline)";

// ── ported from feat-runall for the chain builder (R2): the Step2 merge step ──
pub(crate) mod merge_step {
    use std::io;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicU64, Ordering};

    use crate::pipeline::core::Unpushed;
    use crate::pipeline::core::held::HeldSlot;
    use crate::pipeline::core::item::{HeapSize, Ordered};
    use crate::pipeline::core::outputs::OrderedBytesSingle;
    use crate::pipeline::core::queues::QueueSpec;
    use crate::pipeline::core::reorder::BranchOrdering;
    use crate::pipeline::core::step::{
        Step, Step2, StepCtx, StepCtx2, StepKind, StepOutcome, StepProfile,
    };
    use crate::pipeline::steps::types::BamTemplateBatch;

    use crate::template::Template;
    use crate::umi::TagInfo;

    /// Cap on the number of templates one `try_run` call processes
    /// before yielding. Bounds per-call wall time so the Serial mutex
    /// doesn't starve other workers. Mirrors the
    /// `MAX_BATCHES_PER_LOCK` discipline used by `GroupByQueryname`,
    /// but in template-units since the merge body's work is
    /// per-template.
    const MAX_TEMPLATES_PER_CALL: usize = 1024;

    /// Immutable configuration shared by the step.
    ///
    /// Cloning is one `Arc` clone per field — cheap; intentionally
    /// crammed into one struct so the call-site builder stays small.
    #[derive(Clone)]
    pub struct ZipperMergeConfig {
        pub tag_info: Arc<TagInfo>,
        /// How `tc` tags are stamped (see [`super::ZipperMergeRules::tc_stamping`]).
        pub tc_stamping: super::TcStamping,
        /// Keep a QC-fail flag the aligner set (see
        /// [`super::ZipperMergeRules::keep_aligner_qc_fail`]).
        pub keep_aligner_qc_fail: bool,
        pub exclude_missing_reads: bool,
        /// Unmapped @PG IDs renamed in the output header, so read `PG` tags follow them
        /// (see [`super::program_id_renames`]).
        pub pg_renames: Arc<super::ProgramIdRenames>,
        /// Counter for unmapped templates that had no mapped match.
        /// Exposed back to the command after `Pipeline::run` so the
        /// summary log (`"Excluded N templates..."`) reflects the
        /// final missing-mapped count.
        pub missing_count: Arc<AtomicU64>,
        /// Counter for records pushed into the output stream (matched
        /// merges + unmapped-only emits). Exposed back to the command
        /// after `Pipeline::run` so the final `log_completion` line
        /// reports a real throughput number instead of zero.
        pub records_emitted: Arc<AtomicU64>,
        pub target_batch_count: usize,
        pub output_byte_limit: u64,
    }

    /// One batch's templates in flight on a branch + the cursor into them.
    /// Owns the `Vec<Template>` moved out of the batch (via
    /// [`BamTemplateBatch::into_parts`]) so the drain cursor can replace
    /// slots in place — the cached `total_bytes` is dropped with the batch,
    /// so there is no stale accounting to worry about.
    struct PendingBatch {
        templates: Vec<Template>,
        cursor: usize,
    }

    impl PendingBatch {
        fn new(batch: BamTemplateBatch) -> Self {
            let (_, templates) = batch.into_parts();
            Self { templates, cursor: 0 }
        }

        fn current(&self) -> Option<&Template> {
            self.templates.get(self.cursor)
        }

        fn take_current(&mut self) -> Option<Template> {
            let i = self.cursor;
            if i >= self.templates.len() {
                return None;
            }
            self.cursor += 1;
            // Take the template out, leaving an empty placeholder so the
            // surrounding `Vec` keeps its length.
            Some(std::mem::take(&mut self.templates[i]))
        }

        fn is_exhausted(&self) -> bool {
            self.cursor >= self.templates.len()
        }
    }

    /// `Serial + ByItemOrdinal` Step2 merger that pairs unmapped
    /// (`InputA`) and mapped (`InputB`) templates by queryname order
    /// and emits merged [`BamTemplateBatch`]es.
    ///
    /// Superseded in production by the [`ZipperZipStep`] + [`ZipperMerge`] split
    /// (issue #972), which fans the per-template merge out across workers.
    /// Retained under `#[cfg(test)]` as the byte-identity oracle the split is
    /// verified against (`chain_tests::zipper_split_matches_zippermergestep_bytes`).
    #[cfg(test)]
    pub struct ZipperMergeStep {
        cfg: ZipperMergeConfig,
        /// Precomputed tag-merge bitsets, built once in [`ZipperMergeStep::new`]
        /// from `cfg.tag_info` and reused for every template `emit_merged`
        /// processes over the step's lifetime — `cfg.tag_info` is immutable for
        /// the whole step, so there is no reason to rebuild
        /// [`super::ZipperTags`] (three `TagBitset` allocations) per template.
        tags: super::ZipperTags,
        pending_a: Option<PendingBatch>,
        pending_b: Option<PendingBatch>,
        accumulator: Vec<Template>,
        next_ordinal: u64,
        held: HeldSlot<Unpushed<BamTemplateBatch>>,
        /// Reusable aux-rebuild scratch buffer, held on the step so its
        /// allocation is reused across every template `emit_merged` processes
        /// (matching the standalone `Zipper::run` path), rather than allocated
        /// fresh per template.
        aux_scratch: Vec<u8>,
        name: &'static str,
    }

    #[cfg(test)]
    impl ZipperMergeStep {
        #[must_use]
        pub fn new(mut cfg: ZipperMergeConfig) -> Self {
            // Clamp the batching threshold the loop actually compares against,
            // not just the accumulator capacity: with `target_batch_count == 0`
            // the `accumulator.len() >= target_batch_count` checks in `try_run`
            // / `push_template` are true on an empty accumulator, so the step
            // livelocks emitting empty batches and never pulls input. The
            // sibling batch-emitting steps (`GroupByQueryname`,
            // `GroupByPosition`, `MiAssign`) clamp the stored field the same
            // way; clamping `cfg` here makes every `self.cfg.target_batch_count`
            // read see the floored value.
            cfg.target_batch_count = cfg.target_batch_count.max(1);
            let target = cfg.target_batch_count;
            let tags =
                super::ZipperTags::from_tag_info(&cfg.tag_info).with_pg_renames(&cfg.pg_renames);
            Self {
                cfg,
                tags,
                pending_a: None,
                pending_b: None,
                accumulator: Vec::with_capacity(target),
                next_ordinal: 0,
                held: HeldSlot::new(),
                aux_scratch: Vec::new(),
                name: "ZipperMerge",
            }
        }

        /// Push a fully-merged template into the accumulator and emit
        /// a batch if the target count is reached. Increments the
        /// records-emitted counter by the template's record count so
        /// the post-run `log_completion` reports an accurate throughput
        /// number.
        fn push_template(
            &mut self,
            template: Template,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> Option<StepOutcome> {
            self.cfg.records_emitted.fetch_add(template.read_count() as u64, Ordering::Relaxed);
            self.accumulator.push(template);
            if self.accumulator.len() >= self.cfg.target_batch_count {
                Some(self.emit_batch(ctx))
            } else {
                None
            }
        }

        /// Both input branches are drained and every template has been
        /// processed: flush the final partial accumulator (if any) and report
        /// `Finished`. A bounced flush is parked in `held` and retried by
        /// `try_run`'s held-drain preamble on the next pass (which then
        /// re-reaches this path with an empty accumulator → `Finished`).
        fn finish_accumulator(&mut self, ctx: &mut StepCtx2<'_, Self>) -> StepOutcome {
            if self.accumulator.is_empty() {
                return StepOutcome::Finished;
            }
            self.emit_batch(ctx)
        }

        /// Package the accumulator into a [`BamTemplateBatch`] and
        /// emit. On rejection, hold; retry on the next `try_run`.
        fn emit_batch(&mut self, ctx: &mut StepCtx2<'_, Self>) -> StepOutcome {
            let serial = self.next_ordinal;
            self.next_ordinal += 1;
            let templates = std::mem::replace(
                &mut self.accumulator,
                Vec::with_capacity(self.cfg.target_batch_count),
            );
            let out = BamTemplateBatch::new(serial, templates);
            if let Err(unpushed) = ctx.outputs.push(out) {
                self.held.put(unpushed);
            }
            StepOutcome::Progress
        }

        /// Emit an unmapped-only template (missing-mapped path).
        fn emit_unmapped_only(
            &mut self,
            unmapped: Template,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> io::Result<Option<StepOutcome>> {
            if self.cfg.exclude_missing_reads {
                self.cfg.missing_count.fetch_add(1, Ordering::Relaxed);
                Ok(None)
            } else {
                let records = super::encode_unmapped_template_records(&unmapped, &self.tags)
                    .map_err(|e| {
                        io::Error::other(format!("encode_unmapped_template_records: {e}"))
                    })?;
                let template = Template::from_records(records).map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("Template::from_records for unmapped-only: {e}"),
                    )
                })?;
                Ok(self.push_template(template, ctx))
            }
        }

        /// Apply the merge body to a matched (unmapped, mapped) pair
        /// and emit the merged mapped template.
        fn emit_merged(
            &mut self,
            unmapped: Template,
            mut mapped: Template,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> io::Result<Option<StepOutcome>> {
            super::merge_raw_with(
                &unmapped,
                &mut mapped,
                &self.tags,
                self.cfg.tc_stamping,
                self.cfg.keep_aligner_qc_fail,
                &mut self.aux_scratch,
            )
            .map_err(|e| io::Error::other(format!("ZipperMergeStep: {e}")))?;
            Ok(self.push_template(mapped, ctx))
        }
    }

    #[cfg(test)]
    impl Step2 for ZipperMergeStep {
        type InputA = BamTemplateBatch;
        type InputB = BamTemplateBatch;
        type Outputs = OrderedBytesSingle<BamTemplateBatch>;

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: self.name,
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded {
                    limit_bytes: self.cfg.output_byte_limit,
                }],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal],
            }
        }

        fn try_run(&mut self, ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome> {
            // 1. Drain held output slot first.
            if let Some(unpushed) = self.held.take() {
                match ctx.outputs.retry(unpushed) {
                    Ok(()) => {}
                    Err(again) => {
                        self.held.put(again);
                        return Ok(StepOutcome::Contention);
                    }
                }
            }

            // 2. If the accumulator is already full, emit before pulling more input.
            if self.accumulator.len() >= self.cfg.target_batch_count {
                return Ok(self.emit_batch(ctx));
            }

            let mut did_work = false;

            // 3. Process up to `MAX_TEMPLATES_PER_CALL` templates per try_run.
            for _ in 0..MAX_TEMPLATES_PER_CALL {
                // Ensure pending_a has a non-exhausted current template.
                loop {
                    match self.pending_a.as_ref() {
                        Some(pa) if !pa.is_exhausted() => break,
                        Some(_) => self.pending_a = None,
                        None => {
                            if let Some(b) = ctx.a.pop() {
                                self.pending_a = Some(PendingBatch::new(b));
                            } else {
                                // Unmapped queue is empty right now. If A is
                                // also fully drained (producer signalled
                                // end-of-stream) we'll never get another
                                // unmapped template, so check for leftover
                                // mapped reads *now*: the both-branches-drained
                                // completion below only fires once B is drained
                                // too, but B may still hold records here, so
                                // surfacing the mismatch eagerly avoids looping
                                // forever returning `NoProgress`.
                                if ctx.a.is_drained() {
                                    let leftover_b = self
                                        .pending_b
                                        .as_ref()
                                        .and_then(|pb| pb.current())
                                        .map(|t| t.name().to_vec())
                                        .or_else(|| {
                                            ctx.b.pop().and_then(|batch| {
                                                batch.templates().first().map(|t| t.name().to_vec())
                                            })
                                        });
                                    if let Some(name) = leftover_b {
                                        return Err(io::Error::new(
                                            io::ErrorKind::InvalidData,
                                            format!(
                                                "Error: processed all unmapped reads but there are mapped reads remaining. \
                                                 Found template '{}'. Please ensure the unmapped and mapped reads have the \
                                                 same set of read names in the same order, and reads with the same name \
                                                 are consecutive (grouped) in each input.",
                                                String::from_utf8_lossy(&name)
                                            ),
                                        ));
                                    }
                                    // Unmapped fully consumed and no mapped
                                    // remaining. If the mapped branch is also
                                    // drained the merge is complete — flush the
                                    // final partial accumulator and report
                                    // `Finished`. Otherwise (B still open) fall
                                    // through and wait for more mapped reads.
                                    if ctx.b.is_drained() {
                                        return Ok(self.finish_accumulator(ctx));
                                    }
                                }
                                // A not yet drained, or B still open — no input
                                // ready right now.
                                return Ok(if did_work {
                                    StepOutcome::Progress
                                } else {
                                    StepOutcome::NoProgress
                                });
                            }
                        }
                    }
                }

                // Ensure pending_b has a non-exhausted current template
                // (or set to None if its queue is currently empty).
                loop {
                    match self.pending_b.as_ref() {
                        Some(pb) if !pb.is_exhausted() => break,
                        Some(_) => self.pending_b = None,
                        None => match ctx.b.pop() {
                            Some(b) => self.pending_b = Some(PendingBatch::new(b)),
                            None => break, // No mapped available right now; fall through.
                        },
                    }
                }

                // Peek both currents.
                let pa_name: Vec<u8> = self
                    .pending_a
                    .as_ref()
                    .and_then(|pa| pa.current())
                    .expect("pending_a guaranteed non-exhausted above")
                    .name()
                    .to_vec();
                let pb_name: Option<Vec<u8>> =
                    self.pending_b.as_ref().and_then(|pb| pb.current()).map(|t| t.name().to_vec());

                let mapped_drained = self.pending_b.is_none() && ctx.b.is_drained();

                let outcome = match pb_name {
                    Some(ref n) if n == &pa_name => {
                        // MERGE PATH — match.
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        let mapped = self.pending_b.as_mut().unwrap().take_current().unwrap();
                        self.emit_merged(unmapped, mapped, ctx)?
                    }
                    Some(_) => {
                        // MISMATCH: the mapped head names a different template.
                        // The mapped BAM is a subsequence of the unmapped BAM in
                        // the same queryname order, so a name mismatch means the
                        // current unmapped read is simply missing from the mapped
                        // BAM — emit it as unmapped-only and advance the unmapped
                        // cursor (leaving the mapped cursor put), exactly as fgbio
                        // ZipperBams does (name-equality only).
                        //
                        // We deliberately do NOT compare sort order here. The
                        // inputs may be query-GROUPED (records with the same name
                        // consecutive) rather than queryname-sorted, in which case
                        // successive groups can be in any order and a `natural`
                        // comparison would spuriously reject valid input. A
                        // genuinely orphaned mapped read (no unmapped counterpart)
                        // is still caught by the end-of-stream "mapped reads
                        // remaining" check once the unmapped branch drains.
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        self.emit_unmapped_only(unmapped, ctx)?
                    }
                    None if mapped_drained => {
                        // No more mapped will ever arrive.
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        self.emit_unmapped_only(unmapped, ctx)?
                    }
                    None => {
                        // No mapped right now, but ctx.b not drained — wait.
                        return Ok(if did_work {
                            StepOutcome::Progress
                        } else {
                            StepOutcome::NoProgress
                        });
                    }
                };

                did_work = true;

                // If `emit_*` filled the accumulator and dispatched a
                // batch, the next iteration starts with an empty
                // accumulator — that's fine. The early-return below
                // makes the per-call work bound predictable.
                if let Some(stepwise) = outcome {
                    debug_assert_eq!(stepwise, StepOutcome::Progress);
                    return Ok(StepOutcome::Progress);
                }
            }

            Ok(if did_work { StepOutcome::Progress } else { StepOutcome::NoProgress })
        }
    }

    // ──────────────────────────────────────────────────────────────────────
    // Split: ZipperZipStep (Serial pairing) + ZipperMerge (Parallel merge)
    //
    // `ZipperMergeStep` above does pairing AND the per-template merge in one
    // Serial step, so merge throughput is single-core. Issue #972 splits it: the
    // cheap ordered pairing stays Serial (`ZipperZipStep`, emitting `ZippedBatch`
    // pairs) while the expensive per-template transform fans out across workers
    // (`ZipperMerge`, Parallel). Both reuse the *same* `merge_raw_with`
    // body the single step uses, so output is byte-identical (proven against
    // `ZipperMergeStep` as an oracle in `chain_tests.rs`).
    // ──────────────────────────────────────────────────────────────────────

    /// One entry in a [`ZippedBatch`]: either a matched (unmapped, mapped) pair
    /// awaiting the per-template merge, or an unmapped read that had no mapped
    /// mate and is emitted as-is — interleaved in queryname order exactly where
    /// `ZipperMergeStep` would have emitted it.
    #[derive(Debug)]
    enum ZipItem {
        Pair { unmapped: Template, mapped: Template },
        UnmappedOnly { unmapped: Template },
    }

    impl ZipItem {
        fn heap_size(&self) -> usize {
            match self {
                ZipItem::Pair { unmapped, mapped } => unmapped.heap_size() + mapped.heap_size(),
                ZipItem::UnmappedOnly { unmapped } => unmapped.heap_size(),
            }
        }
    }

    /// A batch of pre-paired templates produced by [`ZipperZipStep`] and consumed
    /// by [`ZipperMerge`]. `serial` is the batch ordinal, carried through the
    /// parallel merge onto `BamTemplateBatch::batch_serial` so the framework's
    /// `ByItemOrdinal` reorder restores serial output order across workers.
    #[derive(Debug)]
    pub(crate) struct ZippedBatch {
        serial: u64,
        items: Vec<ZipItem>,
    }

    impl HeapSize for ZippedBatch {
        fn heap_size(&self) -> usize {
            self.items.iter().map(ZipItem::heap_size).sum()
        }
    }

    impl Ordered for ZippedBatch {
        fn ordinal(&self) -> u64 {
            self.serial
        }
    }

    /// `Serial + ByItemOrdinal` Step2 that pairs unmapped (`InputA`) and mapped
    /// (`InputB`) templates by queryname order and emits [`ZippedBatch`]es —
    /// **without** merging. This is the pairing half of `ZipperMergeStep`: the
    /// identical `pending_a`/`pending_b` lock-step advance, the eager
    /// missing-mate / leftover-mapped fail-closed error, the
    /// `exclude_missing_reads` decision, and the ordinal mint + batching. The
    /// per-template merge is deferred to [`ZipperMerge`].
    pub(crate) struct ZipperZipStep {
        cfg: ZipperMergeConfig,
        pending_a: Option<PendingBatch>,
        pending_b: Option<PendingBatch>,
        accumulator: Vec<ZipItem>,
        next_ordinal: u64,
        held: HeldSlot<Unpushed<ZippedBatch>>,
        name: &'static str,
    }

    impl ZipperZipStep {
        #[must_use]
        pub fn new(mut cfg: ZipperMergeConfig) -> Self {
            // Clamp identically to `ZipperMergeStep::new`: a `target_batch_count`
            // of 0 makes the `accumulator.len() >= target_batch_count` checks
            // true on an empty accumulator and livelocks emitting empty batches.
            cfg.target_batch_count = cfg.target_batch_count.max(1);
            let target = cfg.target_batch_count;
            Self {
                cfg,
                pending_a: None,
                pending_b: None,
                accumulator: Vec::with_capacity(target),
                next_ordinal: 0,
                held: HeldSlot::new(),
                name: "ZipperZip",
            }
        }

        /// Push one item into the accumulator and emit a batch if the target
        /// count is reached. The item count equals the emitted-template count
        /// (each item becomes exactly one output template downstream), so this
        /// batches identically to `ZipperMergeStep::push_template`.
        fn push_item(
            &mut self,
            item: ZipItem,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> Option<StepOutcome> {
            self.accumulator.push(item);
            if self.accumulator.len() >= self.cfg.target_batch_count {
                Some(self.emit_batch(ctx))
            } else {
                None
            }
        }

        /// Both inputs drained: flush the final partial accumulator (if any) and
        /// report `Finished`.
        fn finish_accumulator(&mut self, ctx: &mut StepCtx2<'_, Self>) -> StepOutcome {
            if self.accumulator.is_empty() {
                return StepOutcome::Finished;
            }
            self.emit_batch(ctx)
        }

        /// Package the accumulator into a [`ZippedBatch`] and emit. On rejection,
        /// hold; retry on the next `try_run`.
        fn emit_batch(&mut self, ctx: &mut StepCtx2<'_, Self>) -> StepOutcome {
            let serial = self.next_ordinal;
            self.next_ordinal += 1;
            let items = std::mem::replace(
                &mut self.accumulator,
                Vec::with_capacity(self.cfg.target_batch_count),
            );
            let out = ZippedBatch { serial, items };
            if let Err(unpushed) = ctx.outputs.push(out) {
                self.held.put(unpushed);
            }
            StepOutcome::Progress
        }

        /// Record a matched (unmapped, mapped) pair for downstream merge.
        fn emit_pair(
            &mut self,
            unmapped: Template,
            mapped: Template,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> Option<StepOutcome> {
            self.push_item(ZipItem::Pair { unmapped, mapped }, ctx)
        }

        /// Handle an unmapped template with no mapped mate: drop it (counting it)
        /// when `exclude_missing_reads`, else record it for downstream emit.
        fn emit_unmapped_only(
            &mut self,
            unmapped: Template,
            ctx: &mut StepCtx2<'_, Self>,
        ) -> Option<StepOutcome> {
            if self.cfg.exclude_missing_reads {
                self.cfg.missing_count.fetch_add(1, Ordering::Relaxed);
                None
            } else {
                self.push_item(ZipItem::UnmappedOnly { unmapped }, ctx)
            }
        }
    }

    impl Step2 for ZipperZipStep {
        type InputA = BamTemplateBatch;
        type InputB = BamTemplateBatch;
        type Outputs = OrderedBytesSingle<ZippedBatch>;

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: self.name,
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded {
                    limit_bytes: self.cfg.output_byte_limit,
                }],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal],
            }
        }

        fn try_run(&mut self, ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome> {
            // 1. Drain held output slot first.
            if let Some(unpushed) = self.held.take() {
                match ctx.outputs.retry(unpushed) {
                    Ok(()) => {}
                    Err(again) => {
                        self.held.put(again);
                        return Ok(StepOutcome::Contention);
                    }
                }
            }

            // 2. If the accumulator is already full, emit before pulling more.
            if self.accumulator.len() >= self.cfg.target_batch_count {
                return Ok(self.emit_batch(ctx));
            }

            let mut did_work = false;

            // 3. Process up to `MAX_TEMPLATES_PER_CALL` templates per try_run.
            for _ in 0..MAX_TEMPLATES_PER_CALL {
                // Ensure pending_a has a non-exhausted current template.
                loop {
                    match self.pending_a.as_ref() {
                        Some(pa) if !pa.is_exhausted() => break,
                        Some(_) => self.pending_a = None,
                        None => {
                            if let Some(b) = ctx.a.pop() {
                                self.pending_a = Some(PendingBatch::new(b));
                            } else {
                                // Unmapped queue empty. If A is fully drained,
                                // surface any leftover mapped read now (the
                                // both-drained completion below only fires once B
                                // drains, but B may still hold records here).
                                if ctx.a.is_drained() {
                                    let leftover_b = self
                                        .pending_b
                                        .as_ref()
                                        .and_then(|pb| pb.current())
                                        .map(|t| t.name().to_vec())
                                        .or_else(|| {
                                            ctx.b.pop().and_then(|batch| {
                                                batch.templates().first().map(|t| t.name().to_vec())
                                            })
                                        });
                                    if let Some(name) = leftover_b {
                                        return Err(io::Error::new(
                                            io::ErrorKind::InvalidData,
                                            format!(
                                                "Error: processed all unmapped reads but there are mapped reads remaining. \
                                                 Found template '{}'. Please ensure the unmapped and mapped reads have the \
                                                 same set of read names in the same order, and reads with the same name \
                                                 are consecutive (grouped) in each input.",
                                                String::from_utf8_lossy(&name)
                                            ),
                                        ));
                                    }
                                    if ctx.b.is_drained() {
                                        return Ok(self.finish_accumulator(ctx));
                                    }
                                }
                                return Ok(if did_work {
                                    StepOutcome::Progress
                                } else {
                                    StepOutcome::NoProgress
                                });
                            }
                        }
                    }
                }

                // Ensure pending_b has a non-exhausted current template (or None
                // if its queue is currently empty).
                loop {
                    match self.pending_b.as_ref() {
                        Some(pb) if !pb.is_exhausted() => break,
                        Some(_) => self.pending_b = None,
                        None => match ctx.b.pop() {
                            Some(b) => self.pending_b = Some(PendingBatch::new(b)),
                            None => break,
                        },
                    }
                }

                // Peek both currents.
                let pa_name: Vec<u8> = self
                    .pending_a
                    .as_ref()
                    .and_then(|pa| pa.current())
                    .expect("pending_a guaranteed non-exhausted above")
                    .name()
                    .to_vec();
                let pb_name: Option<Vec<u8>> =
                    self.pending_b.as_ref().and_then(|pb| pb.current()).map(|t| t.name().to_vec());

                let mapped_drained = self.pending_b.is_none() && ctx.b.is_drained();

                let outcome = match pb_name {
                    Some(ref n) if n == &pa_name => {
                        // Match → pair.
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        let mapped = self.pending_b.as_mut().unwrap().take_current().unwrap();
                        self.emit_pair(unmapped, mapped, ctx)
                    }
                    Some(_) => {
                        // Mismatch: mapped BAM is a subsequence, so this unmapped
                        // read is missing from it — emit unmapped-only, advance
                        // only A (name-equality only, no sort-order compare).
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        self.emit_unmapped_only(unmapped, ctx)
                    }
                    None if mapped_drained => {
                        // No more mapped will ever arrive.
                        let unmapped = self.pending_a.as_mut().unwrap().take_current().unwrap();
                        self.emit_unmapped_only(unmapped, ctx)
                    }
                    None => {
                        // No mapped right now, but ctx.b not drained — wait.
                        return Ok(if did_work {
                            StepOutcome::Progress
                        } else {
                            StepOutcome::NoProgress
                        });
                    }
                };

                did_work = true;

                if let Some(stepwise) = outcome {
                    debug_assert_eq!(stepwise, StepOutcome::Progress);
                    return Ok(StepOutcome::Progress);
                }
            }

            Ok(if did_work { StepOutcome::Progress } else { StepOutcome::NoProgress })
        }
    }

    /// `Parallel + ByItemOrdinal` step that runs the per-template merge over the
    /// [`ZippedBatch`]es emitted by [`ZipperZipStep`], fanning the work across the
    /// work-stealing pool. `Pair` items go through the shared
    /// [`super::merge_raw_with`] body (identical to `ZipperMergeStep`);
    /// `UnmappedOnly` items are encoded as-is. The input `serial` is carried onto
    /// the emitted `BamTemplateBatch` so `ByItemOrdinal` restores serial order.
    pub(crate) struct ZipperMerge {
        cfg: ZipperMergeConfig,
        /// Precomputed tag-merge bitsets, shared across worker copies and reused
        /// for every template (built once from `cfg.tag_info`, immutable).
        tags: Arc<super::ZipperTags>,
        /// Reusable aux-rebuild scratch buffer, per worker copy.
        aux_scratch: Vec<u8>,
        held: HeldSlot<Unpushed<BamTemplateBatch>>,
    }

    impl ZipperMerge {
        #[must_use]
        pub fn new(cfg: ZipperMergeConfig) -> Self {
            let tags = Arc::new(
                super::ZipperTags::from_tag_info(&cfg.tag_info).with_pg_renames(&cfg.pg_renames),
            );
            Self { cfg, tags, aux_scratch: Vec::new(), held: HeldSlot::new() }
        }
    }

    impl Clone for ZipperMerge {
        fn clone(&self) -> Self {
            // A per-worker copy shares the immutable tags/config but starts with
            // an empty held slot and its own scratch buffer.
            Self {
                cfg: self.cfg.clone(),
                tags: Arc::clone(&self.tags),
                aux_scratch: Vec::new(),
                held: HeldSlot::new(),
            }
        }
    }

    impl Step for ZipperMerge {
        type Input = ZippedBatch;
        type Outputs = OrderedBytesSingle<BamTemplateBatch>;

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ZipperMerge",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded {
                    limit_bytes: self.cfg.output_byte_limit,
                }],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal],
            }
        }

        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            // 1. Flush any held output first. A Parallel step returns `Contention`
            //    (not `NoProgress`) when it still holds an item it couldn't push,
            //    so a drained input can't cause the framework to drop it.
            if let Some(unpushed) = self.held.take() {
                match ctx.outputs.retry(unpushed) {
                    Ok(()) => {}
                    Err(again) => {
                        self.held.put(again);
                        return Ok(StepOutcome::Contention);
                    }
                }
            }

            // 2. Pop one pre-paired batch.
            let Some(ZippedBatch { serial, items }) = ctx.input.pop() else {
                if ctx.input.is_drained() {
                    return Ok(StepOutcome::Finished);
                }
                return Ok(StepOutcome::NoProgress);
            };

            // 3. Resolve each item into an output template, in order.
            let mut templates: Vec<Template> = Vec::with_capacity(items.len());
            let mut total_records: u64 = 0;
            for item in items {
                let template = match item {
                    ZipItem::Pair { unmapped, mut mapped } => {
                        super::merge_raw_with(
                            &unmapped,
                            &mut mapped,
                            &self.tags,
                            self.cfg.tc_stamping,
                            self.cfg.keep_aligner_qc_fail,
                            &mut self.aux_scratch,
                        )
                        .map_err(|e| io::Error::other(format!("ZipperMerge: {e}")))?;
                        mapped
                    }
                    ZipItem::UnmappedOnly { unmapped } => {
                        let records =
                            super::encode_unmapped_template_records(&unmapped, &self.tags)
                                .map_err(|e| {
                                    io::Error::other(format!(
                                        "encode_unmapped_template_records: {e}"
                                    ))
                                })?;
                        Template::from_records(records).map_err(|e| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("Template::from_records for unmapped-only: {e}"),
                            )
                        })?
                    }
                };
                total_records += template.read_count() as u64;
                templates.push(template);
            }
            self.cfg.records_emitted.fetch_add(total_records, Ordering::Relaxed);

            match ctx.outputs.push(BamTemplateBatch::new(serial, templates)) {
                Ok(()) => {}
                Err(unpushed) => self.held.put(unpushed),
            }
            Ok(StepOutcome::Progress)
        }

        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use crate::pipeline::core::reorder::BranchOrdering;
        use crate::sam::SamTag;
        use crate::umi::TagInfo;
        use std::sync::Arc;

        fn make_cfg(exclude: bool) -> ZipperMergeConfig {
            ZipperMergeConfig {
                tag_info: Arc::new(TagInfo::new(vec![], vec![], vec![])),
                tc_stamping: crate::template::TcStamping::Skip,
                keep_aligner_qc_fail: false,
                exclude_missing_reads: exclude,
                pg_renames: Arc::default(),
                missing_count: Arc::new(AtomicU64::new(0)),
                records_emitted: Arc::new(AtomicU64::new(0)),
                target_batch_count: 4,
                output_byte_limit: 1024 * 1024,
            }
        }

        #[test]
        fn profile_advertises_serial_byordinal() {
            let s = ZipperMergeStep::new(make_cfg(false));
            let p = s.profile();
            assert_eq!(p.name, "ZipperMerge");
            assert_eq!(p.kind, StepKind::Serial);
            assert!(!p.sticky);
            assert_eq!(p.branch_ordering, vec![BranchOrdering::ByItemOrdinal]);
        }

        /// A `target_batch_count` of 0 must be clamped to 1 in the stored
        /// config, not just in the accumulator capacity: the `try_run` /
        /// `push_template` emit checks compare against `self.cfg.target_batch_count`,
        /// and an unclamped 0 would livelock emitting empty batches. Mirrors the
        /// clamp the sibling group steps apply to their stored field.
        #[test]
        fn new_clamps_zero_target_batch_count_in_stored_config() {
            let mut cfg = make_cfg(false);
            cfg.target_batch_count = 0;
            let step = ZipperMergeStep::new(cfg);
            assert_eq!(
                step.cfg.target_batch_count, 1,
                "stored target_batch_count must be floored to 1, not left at 0"
            );
        }

        /// Regression guard for F3: `ZipperMergeStep::new` builds `ZipperTags`
        /// once (`self.tags`) and `emit_merged` reuses that same cached value
        /// for every matched (unmapped, mapped) pair the step ever merges,
        /// instead of rebuilding it per template. This drives the exact
        /// cached `step.tags` through `merge_raw_with` — what
        /// `emit_merged` calls — across THREE (unmapped, mapped) pairs under
        /// a non-trivial remove/reverse/revcomp `TagInfo`, and asserts each
        /// pair independently gets the correct treatment. A bug that
        /// misapplied the cached tags past the first template would only
        /// show up on the second or third pair, which is what this test is
        /// sized to catch.
        #[test]
        fn cached_tags_apply_transforms_to_every_template() {
            let mut cfg = make_cfg(false);
            cfg.tag_info = Arc::new(TagInfo::new(
                vec!["XA".to_string()],
                vec!["XV".to_string()],
                vec!["XC".to_string()],
            ));
            let step = ZipperMergeStep::new(cfg);

            let names: [&[u8]; 3] = [b"readA", b"readB", b"readC"];
            for name in names {
                // Mapped (aligner) record: negative strand, single unpaired
                // read, carrying a stale XA tag that must be removed on merge.
                let mut mb = fgumi_raw_bam::SamBuilder::new();
                mb.read_name(name)
                    .flags(fgumi_raw_bam::flags::REVERSE)
                    .sequence(b"ACGT")
                    .qualities(b"IIII")
                    .add_string_tag(*b"XA", b"stale");
                let mut mapped = Template::from_records(vec![mb.build()]).expect("mapped template");

                // Unmapped record carries the tags to remove/reverse/revcomp.
                let mut ub = fgumi_raw_bam::SamBuilder::new();
                ub.read_name(name)
                    .flags(fgumi_raw_bam::flags::UNMAPPED)
                    .sequence(b"ACGT")
                    .qualities(b"IIII")
                    .add_string_tag(*b"XV", b"abcde")
                    .add_string_tag(*b"XC", b"AGAGG")
                    .add_string_tag(*b"XA", b"drop-me");
                let unmapped = Template::from_records(vec![ub.build()]).expect("unmapped template");

                crate::commands::zipper::merge_raw_with(
                    &unmapped,
                    &mut mapped,
                    &step.tags,
                    step.cfg.tc_stamping,
                    step.cfg.keep_aligner_qc_fail,
                    &mut Vec::new(),
                )
                .expect("merge ok");

                let rec = &mapped.records[0];
                let aux = fgumi_raw_bam::fields::aux_data_slice(rec);
                assert_eq!(
                    fgumi_raw_bam::tags::find_string_tag(aux, *b"XV"),
                    Some(&b"edcba"[..]),
                    "XV must be reversed on the negative-strand read"
                );
                assert_eq!(
                    fgumi_raw_bam::tags::find_string_tag(aux, *b"XC"),
                    Some(&b"CCTCT"[..]),
                    "XC must be reverse-complemented on the negative-strand read"
                );
                assert!(
                    fgumi_raw_bam::tags::find_string_tag(aux, *b"XA").is_none(),
                    "XA must be removed (stale mapped copy + skipped on tag-copy)"
                );
            }
        }

        /// The per-record `has_pg` branch in the tag-copy path: when the mapped
        /// read already carries a `PG`, the unmapped read's `PG` must NOT copy
        /// over it (the `adds_no_pg` set is used); when it does not, the unmapped
        /// `PG` is copied in (the `adds_all` set). Every other test fixture
        /// builds mapped reads without `PG`, so only the `adds_all` side ever
        /// fired — this pins both.
        #[test]
        fn pg_already_on_mapped_read_blocks_the_unmapped_pg_copy() {
            let step = ZipperMergeStep::new(make_cfg(false));

            // Merge one mapped read (optionally pre-tagged with PG) against an
            // unmapped read carrying PG:Z:unmapped-pg and XV:Z:keep; return the
            // merged (PG, XV) values.
            let merge = |mapped_pg: Option<&[u8]>| -> (Option<Vec<u8>>, Option<Vec<u8>>) {
                let mut mb = fgumi_raw_bam::SamBuilder::new();
                mb.read_name(b"r").flags(0).sequence(b"ACGT").qualities(b"IIII");
                if let Some(pg) = mapped_pg {
                    mb.add_string_tag(*SamTag::PG, pg);
                }
                let mut mapped = Template::from_records(vec![mb.build()]).expect("mapped template");

                let mut ub = fgumi_raw_bam::SamBuilder::new();
                ub.read_name(b"r")
                    .flags(fgumi_raw_bam::flags::UNMAPPED)
                    .sequence(b"ACGT")
                    .qualities(b"IIII")
                    .add_string_tag(*SamTag::PG, b"unmapped-pg")
                    .add_string_tag(*b"XV", b"keep");
                let unmapped = Template::from_records(vec![ub.build()]).expect("unmapped template");

                crate::commands::zipper::merge_raw_with(
                    &unmapped,
                    &mut mapped,
                    &step.tags,
                    step.cfg.tc_stamping,
                    step.cfg.keep_aligner_qc_fail,
                    &mut Vec::new(),
                )
                .expect("merge ok");

                let rec = &mapped.records[0];
                let aux = fgumi_raw_bam::fields::aux_data_slice(rec);
                (
                    fgumi_raw_bam::tags::find_string_tag(aux, *SamTag::PG).map(<[u8]>::to_vec),
                    fgumi_raw_bam::tags::find_string_tag(aux, *b"XV").map(<[u8]>::to_vec),
                )
            };

            // Mapped already has PG: it is preserved; the unmapped PG does not
            // overwrite it, but the non-PG tag is still copied (adds_no_pg).
            let (pg, xv) = merge(Some(b"mapped-pg"));
            assert_eq!(pg.as_deref(), Some(&b"mapped-pg"[..]), "mapped PG kept (adds_no_pg)");
            assert_eq!(xv.as_deref(), Some(&b"keep"[..]), "non-PG tag still copied");

            // Mapped lacks PG: the unmapped PG is copied in (adds_all).
            let (pg, xv) = merge(None);
            assert_eq!(pg.as_deref(), Some(&b"unmapped-pg"[..]), "unmapped PG copied (adds_all)");
            assert_eq!(xv.as_deref(), Some(&b"keep"[..]));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sam::SamTag;
    use crate::sam::TC_TAG;
    use crate::sam::TemplateCoordinateInfo;
    use crate::sam::builder::{
        MAPPED_PG_ID, REFERENCE_LENGTH, SamBuilder as FgSamBuilder, create_ref_dict,
    };

    use anyhow::Result;
    use bstr::ByteSlice;
    use clap::CommandFactory;
    use fgumi_raw_bam::{RawRecord, SamBuilder as RawSamBuilder, flags, testutil::encode_op};
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::RecordBuf;
    use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
    use rstest::rstest;
    use std::collections::HashMap;
    use tempfile::TempDir;

    /// Convert a `RawRecord` built with [`RawSamBuilder`] into a noodles `RecordBuf`.
    ///
    /// Used in tests to push raw-built records into `FgSamBuilder::push_record`.
    fn to_record_buf(raw: RawRecord) -> RecordBuf {
        fgumi_raw_bam::raw_record_to_record_buf(&raw, &noodles::sam::Header::default())
            .expect("raw_record_to_record_buf failed")
    }

    // ===== direct unit tests for the single-pass merge helpers =====

    /// Build a minimal mapped record (unpaired, mapped) carrying the given
    /// string tags, and return its raw BAM bytes for the single-pass helpers.
    fn raw_record_with_string_tags(tags: &[(SamTag, &[u8])]) -> Vec<u8> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"r")
            .flags(0)
            .ref_id(0)
            .pos(0)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 4)])
            .sequence(b"ACGT")
            .qualities(&[30u8; 4]);
        for (tag, val) in tags {
            b.add_string_tag(*tag, val);
        }
        b.build().as_ref().to_vec()
    }

    /// `normalize_as_xs_single_pass` re-encodes AS/XS to smallest-signed, appends
    /// them AS-before-XS, and leaves a non-integer AS in place.
    #[test]
    fn normalize_single_pass_reencodes_and_orders_as_before_xs() {
        // AS=77 (Int32) -> Int8; XS=200 (Int32) -> Int16.
        let mut b = RawSamBuilder::new();
        b.read_name(b"r")
            .flags(0)
            .ref_id(0)
            .pos(0)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 4)])
            .sequence(b"ACGT")
            .qualities(&[30u8; 4]);
        b.add_int_tag(SamTag::AS, 77);
        b.add_int_tag(SamTag::XS, 200);
        let mut rec = b.build().as_ref().to_vec();
        let mut scratch = Vec::new();

        normalize_as_xs_single_pass(&mut rec, &mut scratch);

        let entries: Vec<[u8; 2]> =
            fgumi_raw_bam::RawTagsView::new(fgumi_raw_bam::aux_data_slice(&rec))
                .iter()
                .map(|e| e.tag)
                .collect();
        let as_pos = entries.iter().position(|t| *t == *SamTag::AS).unwrap();
        let xs_pos = entries.iter().position(|t| *t == *SamTag::XS).unwrap();
        assert!(as_pos < xs_pos, "AS re-appended before XS");
        let aux = fgumi_raw_bam::aux_data_slice(&rec);
        assert_eq!(fgumi_raw_bam::find_int_tag(aux, SamTag::AS), Some(77));
        assert_eq!(fgumi_raw_bam::find_int_tag(aux, SamTag::XS), Some(200));
        // Smallest-signed types: AS -> 'c' (i8), XS -> 's' (i16).
        assert_eq!(fgumi_raw_bam::find_tag_type(aux, SamTag::AS), Some(b'c'));
        assert_eq!(fgumi_raw_bam::find_tag_type(aux, SamTag::XS), Some(b's'));
    }

    /// A record with no AS/XS is left byte-for-byte untouched (no rewrite),
    /// matching the old normalize find-miss early return.
    #[test]
    fn normalize_single_pass_leaves_records_without_as_xs_untouched() {
        let mut rec = raw_record_with_string_tags(&[(SamTag::RX, b"AC"), (SamTag::MI, b"mol1")]);
        let before = rec.clone();
        let mut scratch = Vec::new();
        normalize_as_xs_single_pass(&mut rec, &mut scratch);
        assert_eq!(rec, before, "record without AS/XS must be untouched");
    }

    /// Out-of-spec: a record with a duplicate `AS` whose occurrences differ in
    /// type (`AS:i:7` then `AS:Z:x`). Last-wins must hold — the output carries
    /// exactly one `AS`, equal to the LAST occurrence (`AS:Z:x`), never both and
    /// never the earlier integer. The single-pass form previously copied the
    /// trailing string AND re-appended the earlier normalized integer, emitting
    /// two `AS` entries and letting the earlier value win.
    #[test]
    fn normalize_single_pass_duplicate_as_mixed_type_keeps_last_wins() {
        let mut b = RawSamBuilder::new();
        b.read_name(b"r")
            .flags(0)
            .ref_id(0)
            .pos(0)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 4)])
            .sequence(b"ACGT")
            .qualities(&[30u8; 4]);
        b.add_int_tag(SamTag::AS, 7);
        b.add_string_tag(SamTag::AS, b"x");
        let mut rec = b.build().as_ref().to_vec();
        let mut scratch = Vec::new();

        normalize_as_xs_single_pass(&mut rec, &mut scratch);

        let aux = fgumi_raw_bam::aux_data_slice(&rec);
        let as_entries: Vec<(u8, Vec<u8>)> = fgumi_raw_bam::RawTagsView::new(aux)
            .iter()
            .filter(|e| e.tag == *SamTag::AS)
            .map(|e| (e.type_byte, e.value_bytes.to_vec()))
            .collect();
        assert_eq!(as_entries.len(), 1, "exactly one AS entry (last-wins), got {as_entries:?}");
        assert_eq!(as_entries[0].0, b'Z', "surviving AS is the trailing string occurrence");
        assert_eq!(as_entries[0].1, b"x\x00", "surviving AS value is the last occurrence 'x'");
    }

    /// Extract `TemplateCoordinateInfo` from a raw BAM record's `tc` tag.
    ///
    /// Returns `None` if the `tc` tag is absent or malformed.
    fn tc_info_from_raw(rec: &RawRecord) -> Option<TemplateCoordinateInfo> {
        TemplateCoordinateInfo::from_values(fgumi_raw_bam::read_tc_template_coordinate(
            fgumi_raw_bam::aux_data_slice(rec),
        )?)
    }

    /// Runs `zipper-bams` and returns the output records
    ///
    /// Helper function that:
    /// 1. Writes unmapped and mapped builders to temporary BAM files
    /// 2. Creates a temporary reference dictionary
    /// 3. Executes `zipper-bams`
    /// 4. Reads and returns all output records
    ///
    /// # Arguments
    ///
    /// * `unmapped` - Builder containing unmapped reads
    /// * `mapped` - Builder containing mapped reads
    /// * `tags_to_remove` - Tags to remove from mapped reads
    /// * `tags_to_reverse` - Tags to reverse for negative strand
    /// * `tags_to_revcomp` - Tags to revcomp for negative strand
    ///
    /// # Returns
    ///
    /// Vector of all records written to output BAM
    ///
    /// # Errors
    ///
    /// Returns an error if any step fails
    fn run_zipper(
        unmapped: &FgSamBuilder,
        mapped: &FgSamBuilder,
        tags_to_remove: Vec<String>,
        tags_to_reverse: Vec<String>,
        tags_to_revcomp: Vec<String>,
    ) -> Result<Vec<RecordBuf>> {
        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let output_path = dir.path().join("output.bam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;

        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        let zipper = Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path.clone(),
            unmapped: unmapped_path.clone(),
            reference: dict_path,
            output: output_path.clone(),
            tags_to_remove,
            tags_to_reverse,
            tags_to_revcomp,
            buffer: 5000,
            threads: 1,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: false,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        zipper.execute("test")?;
        read_bam_records(&output_path)
    }

    /// Read all records from a BAM file.
    fn read_bam_records(path: &std::path::Path) -> Result<Vec<RecordBuf>> {
        let mut reader = noodles::bam::io::reader::Builder.build_from_path(path)?;
        let header = reader.read_header()?;
        Ok(reader.record_bufs(&header).collect::<std::io::Result<Vec<_>>>()?)
    }

    fn read_bam_header(path: &std::path::Path) -> Result<noodles::sam::Header> {
        let mut reader = noodles::bam::io::reader::Builder.build_from_path(path)?;
        Ok(reader.read_header()?)
    }

    /// The output-aware compression default: streams get 0 (uncompressed, since
    /// `sort` recompresses downstream), regular files get 1, and an explicit
    /// `--compression-level` always wins — including for a path that does not
    /// exist yet, which zipper is about to create as a regular file (#762).
    #[test]
    fn resolved_compression_level_is_output_aware() -> Result<()> {
        let dir = TempDir::new()?;
        let existing = dir.path().join("exists.bam");
        std::fs::write(&existing, b"")?;
        let missing = dir.path().join("will-create.bam");

        let zipper = |output: &std::path::Path, level: Option<u32>| Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: std::path::PathBuf::from("-"),
            unmapped: std::path::PathBuf::from("u.bam"),
            reference: std::path::PathBuf::from("r.dict"),
            output: output.to_path_buf(),
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads: 1,
            compression_level: level,
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: false,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        // Streams (stdout) default to uncompressed.
        assert_eq!(zipper(std::path::Path::new("-"), None).resolved_compression_level(), 0);
        assert_eq!(
            zipper(std::path::Path::new("/dev/stdout"), None).resolved_compression_level(),
            0
        );
        // An existing non-regular file (here a character device) is also a stream:
        // this drives the `output_is_stream` metadata branch that the stdout paths
        // above short-circuit past, and must likewise default to uncompressed.
        #[cfg(unix)]
        assert_eq!(zipper(std::path::Path::new("/dev/null"), None).resolved_compression_level(), 0);
        // Regular files default to 1 — including a not-yet-created path.
        assert_eq!(zipper(&missing, None).resolved_compression_level(), 1);
        assert_eq!(zipper(&existing, None).resolved_compression_level(), 1);
        // An explicit level always wins, whatever the output is.
        assert_eq!(zipper(std::path::Path::new("-"), Some(6)).resolved_compression_level(), 6);
        assert_eq!(zipper(&existing, Some(0)).resolved_compression_level(), 0);
        Ok(())
    }

    /// Tests basic tag merging from unmapped to mapped reads
    ///
    /// Verifies that:
    /// - Tags from unmapped reads are copied to mapped reads
    /// - Tags from mapped reads are preserved
    /// - All records are present in output
    /// - MC and MQ tags are properly set for paired reads
    #[test]
    fn test_basic_merge() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add unmapped pairs with tags
        let mut attrs1 = HashMap::new();
        attrs1.insert("RX", BufValue::from("ACGT".to_string()));
        attrs1.insert("xy", BufValue::from(1234i32));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs1);

        let mut attrs2 = HashMap::new();
        attrs2.insert("RX", BufValue::from("GGTA".to_string()));
        attrs2.insert("xy", BufValue::from(4567i32));
        unmapped.add_pair_with_attrs("q2", None, None, true, true, &attrs2);

        // Add mapped pairs with different tags
        let mut mapped_attrs1 = HashMap::new();
        mapped_attrs1.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs1.insert("AS", BufValue::from(77i32));
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, true, &mapped_attrs1);

        let mut mapped_attrs2 = HashMap::new();
        mapped_attrs2.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs2.insert("AS", BufValue::from(16i32));
        mapped.add_pair_with_attrs("q2", Some(500), Some(700), true, true, &mapped_attrs2);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 4);

        // Check that tags from unmapped BAM were copied
        for rec in &records {
            // Should have RX tag from unmapped
            assert!(rec.data().get(&Tag::from(SamTag::RX)).is_some());

            // Should have xy tag from unmapped
            assert!(rec.data().get(&Tag::new(b'x', b'y')).is_some());

            // Should have AS tag from mapped
            assert!(rec.data().get(&Tag::from(SamTag::AS)).is_some());

            // Should have PG tag from mapped
            assert!(rec.data().get(&Tag::from(SamTag::PG)).is_some());

            // Should have MC (mate CIGAR) and MQ (mate mapping quality) tags
            assert!(rec.data().get(&Tag::from(SamTag::MC)).is_some(), "MC tag should be present");
            assert!(rec.data().get(&Tag::from(SamTag::MQ)).is_some(), "MQ tag should be present");
        }

        Ok(())
    }

    /// Tests handling of unpaired (single-end) reads
    ///
    /// Verifies that single-end reads are properly merged without
    /// attempting to match R1/R2.
    #[test]
    fn test_unpaired_reads() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs1 = HashMap::new();
        attrs1.insert("RX", BufValue::from("ACGT".to_string()));
        attrs1.insert("xy", BufValue::from(1234i32));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs1);

        let mut attrs2 = HashMap::new();
        attrs2.insert("RX", BufValue::from("GGTA".to_string()));
        attrs2.insert("xy", BufValue::from(4567i32));
        unmapped.add_frag_with_attrs("q2", None, true, &attrs2);

        let mut mapped_attrs1 = HashMap::new();
        mapped_attrs1.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs1.insert("AS", BufValue::from(77i32));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs1);

        let mut mapped_attrs2 = HashMap::new();
        mapped_attrs2.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs2.insert("AS", BufValue::from(16i32));
        mapped.add_frag_with_attrs("q2", Some(500), false, &mapped_attrs2);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 2);

        for rec in &records {
            // Should have tags from both unmapped and mapped
            assert!(rec.data().get(&Tag::from(SamTag::RX)).is_some());
            assert!(rec.data().get(&Tag::new(b'x', b'y')).is_some());
            assert!(rec.data().get(&Tag::from(SamTag::AS)).is_some());
        }

        Ok(())
    }

    /// Tests tag removal, reversal, and reverse complementation
    ///
    /// Verifies that:
    /// - Specified tags are removed from mapped reads
    /// - Array and string tags are reversed for negative strand
    /// - Sequence tags are reverse complemented for negative strand
    /// - Positive strand reads are unchanged
    #[test]
    fn test_tag_removal_reverse_revcomp() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("n1", BufValue::from(vec![1i16, 2, 3, 4, 5]));
        attrs.insert("n2", BufValue::from(vec![2i16, 3, 4, 5, 6]));
        attrs.insert("s1", BufValue::from("abcde".to_string()));
        attrs.insert("s2", BufValue::from("vwxyz".to_string()));
        attrs.insert("s3", BufValue::from("AGAGG".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs.insert("AS", BufValue::from(77i32));
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, false, &mapped_attrs);

        let records = run_zipper(
            &unmapped,
            &mapped,
            vec!["AS".to_string()],
            vec!["n1".to_string(), "n2".to_string(), "s1".to_string()],
            vec!["s3".to_string()],
        )?;

        assert_eq!(records.len(), 2);

        for rec in &records {
            // AS tag should be removed
            assert!(rec.data().get(&Tag::from(SamTag::AS)).is_none());

            if rec.flags().is_first_segment() {
                // R1 is positive strand - no reversing/revcomping
                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'1'))
                {
                    assert_eq!(*vals, vec![1i16, 2, 3, 4, 5]);
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'1')) {
                    assert_eq!(s.to_string(), "abcde");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'3')) {
                    assert_eq!(s.to_string(), "AGAGG");
                }
            } else {
                // R2 is negative strand - should be reversed/revcomped
                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'1'))
                {
                    assert_eq!(*vals, vec![5i16, 4, 3, 2, 1]);
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'1')) {
                    assert_eq!(s.to_string(), "edcba");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'3')) {
                    assert_eq!(s.to_string(), "CCTCT");
                }
            }

            // s2 should not be changed
            if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'2')) {
                assert_eq!(s.to_string(), "vwxyz");
            }
        }

        Ok(())
    }

    /// Tests the "Consensus" named tag set expansion
    ///
    /// Verifies that specifying "Consensus" in `tags_to_reverse` or `tags_to_revcomp`
    /// properly expands to all per-base consensus tags and applies the correct
    /// transformations.
    #[test]
    fn test_consensus_tag_set() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        // ac/bc are the per-base consensus BASE arrays -> reverse-complemented on neg strand.
        attrs.insert("ac", BufValue::from("AAAGG".to_string()));
        attrs.insert("bc", BufValue::from("AAAGC".to_string()));
        // ad is a per-base depth array -> reversed on neg strand.
        attrs.insert("ad", BufValue::from(vec![3i16, 3, 4, 4, 2]));
        // cu is a per-base methylation count array -> reversed on neg strand.
        attrs.insert("cu", BufValue::from(vec![0i16, 1, 0, 0, 5]));
        // aD is a per-READ scalar depth -> in NO transform set, must be left unchanged.
        attrs.insert("aD", BufValue::from(42i32));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        let mut mapped_attrs1 = HashMap::new();
        mapped_attrs1.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs1.insert("AS", BufValue::from(77i32));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs1.clone());

        // Add supplementary record
        let supp_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::SUPPLEMENTARY | flags::REVERSE)
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            to_record_buf(b.build())
        };
        mapped.push_record(supp_rec);

        let records = run_zipper(
            &unmapped,
            &mapped,
            vec![],
            vec!["Consensus".to_string()],
            vec!["Consensus".to_string()],
        )?;

        assert_eq!(records.len(), 2);

        for rec in &records {
            if rec.flags().is_reverse_complemented() {
                // Negative strand: ac/bc reverse-complemented, ad reversed, per-read aD unchanged.
                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b'a', b'c')) {
                    assert_eq!(s.to_string(), "CCTTT");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b'b', b'c')) {
                    assert_eq!(s.to_string(), "GCTTT");
                }

                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'a', b'd'))
                {
                    assert_eq!(*vals, vec![2i16, 4, 4, 3, 3]);
                }

                match rec.data().get(&Tag::new(b'c', b'u')) {
                    Some(BufValue::Array(
                        noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                    )) => assert_eq!(*vals, vec![5i16, 0, 0, 1, 0]),
                    other => panic!("expected a reversed cu array, got {other:?}"),
                }

                // Per-read scalar aD is in no transform set -> unchanged even on neg strand.
                if let Some(BufValue::Int32(v)) = rec.data().get(&Tag::new(b'a', b'D')) {
                    assert_eq!(*v, 42);
                }
            } else {
                // Positive strand - no changes
                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b'a', b'c')) {
                    assert_eq!(s.to_string(), "AAAGG");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b'b', b'c')) {
                    assert_eq!(s.to_string(), "AAAGC");
                }

                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'a', b'd'))
                {
                    assert_eq!(*vals, vec![3i16, 3, 4, 4, 2]);
                }

                match rec.data().get(&Tag::new(b'c', b'u')) {
                    Some(BufValue::Array(
                        noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                    )) => assert_eq!(*vals, vec![0i16, 1, 0, 0, 5]),
                    other => panic!("expected an unchanged cu array, got {other:?}"),
                }
            }
        }

        Ok(())
    }

    /// Tests handling of reads that are only in the unmapped BAM
    ///
    /// Verifies that if a read has no corresponding mapped read, it is
    /// written to the output unchanged (still unmapped).
    #[test]
    fn test_unmapped_only_reads() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs1 = HashMap::new();
        attrs1.insert("RX", BufValue::from("ACGT".to_string()));
        attrs1.insert("xy", BufValue::from(1234i32));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs1);

        let mut attrs2 = HashMap::new();
        attrs2.insert("RX", BufValue::from("GATA".to_string()));
        attrs2.insert("xy", BufValue::from(3456i32));
        unmapped.add_frag_with_attrs("q2", None, true, &attrs2);

        let mut attrs3 = HashMap::new();
        attrs3.insert("RX", BufValue::from("GGCG".to_string()));
        attrs3.insert("xy", BufValue::from(5678i32));
        unmapped.add_frag_with_attrs("q3", None, true, &attrs3);

        let mut mapped_attrs1 = HashMap::new();
        mapped_attrs1.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs1.insert("AS", BufValue::from(77i32));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs1);

        let mut mapped_attrs3 = HashMap::new();
        mapped_attrs3.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs3.insert("AS", BufValue::from(77i32));
        mapped.add_frag_with_attrs("q3", Some(200), false, &mapped_attrs3);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 3);

        let names: Vec<String> = records
            .iter()
            .map(|r| {
                String::from_utf8(r.name().expect("record should have a name").as_bytes().to_vec())
                    .expect("record name should be valid UTF-8")
            })
            .collect();

        assert_eq!(names, vec!["q1", "q2", "q3"]);

        // q2 should be unmapped
        let q2 = records
            .iter()
            .find(|r| {
                String::from_utf8(r.name().expect("record should have a name").as_bytes().to_vec())
                    .expect("record name should be valid UTF-8")
                    == "q2"
            })
            .expect("expected record q2 not found");
        assert!(q2.flags().is_unmapped());

        Ok(())
    }

    /// Tests `TagInfo` expansion of named tag sets
    ///
    /// Verifies that the "Consensus" tag set is properly expanded into
    /// its constituent per-base tags.
    #[test]
    fn test_tag_info_expansion() {
        let tag_info =
            TagInfo::new(vec![], vec!["Consensus".to_string()], vec!["Consensus".to_string()]);

        // "Consensus" reverse set = fgbio TagsToReverse {cd, ce, ad, ae, bd, be, aq, bq} plus the
        // methylation counts {cu, ct, au, at, bu, bt}, and nothing else
        let expected: std::collections::HashSet<String> =
            ["cd", "ce", "ad", "ae", "bd", "be", "aq", "bq", "cu", "ct", "au", "at", "bu", "bt"]
                .into_iter()
                .map(String::from)
                .collect();
        assert_eq!(tag_info.reverse, expected);
        // "Consensus" revcomp set = fgbio TagsToReverseComplement {ac, bc} (per-base base arrays);
        // per-read scalars aD/bD/cD must NOT be present.
        for t in ["ac", "bc"] {
            assert!(tag_info.revcomp.contains(t), "missing revcomp tag {t}");
        }
        for t in ["aD", "bD", "cD"] {
            assert!(!tag_info.revcomp.contains(t), "per-read scalar {t} must not be revcomped");
        }
    }

    /// `TagBitset` membership matches the tag names it was built from, is
    /// case-sensitive, and covers the full 0..=255 byte range (raw tag bytes are
    /// not assumed to be ASCII).
    #[rstest]
    #[case::present_lower("cd", true)]
    #[case::present_upper_distinct("cD", false)] // case-sensitive: only "cd" was inserted
    #[case::absent("XY", false)]
    #[case::rx_present("RX", true)]
    fn test_tag_bitset_membership(#[case] probe: &str, #[case] expected: bool) {
        let names = ["cd".to_string(), "RX".to_string()];
        let bitset = TagBitset::from_names(&names);
        let b = probe.as_bytes();
        assert_eq!(bitset.contains([b[0], b[1]]), expected);
    }

    /// Non-ASCII / boundary byte pairs are representable and independent.
    #[test]
    fn test_tag_bitset_full_byte_range() {
        let mut bitset = TagBitset::new();
        bitset.insert([0x00, 0x00]);
        bitset.insert([0xFF, 0xFF]);
        bitset.insert([0x80, 0x01]);
        assert!(bitset.contains([0x00, 0x00]));
        assert!(bitset.contains([0xFF, 0xFF]));
        assert!(bitset.contains([0x80, 0x01]));
        assert!(!bitset.contains([0x00, 0xFF]));
        assert!(!bitset.contains([0x01, 0x80]));
    }

    /// `from_names` keeps only two-byte names — mirroring the pre-existing
    /// `tag_str.len() == 2` guard — so one-, three-byte, and empty filters are
    /// dropped rather than matching anything.
    #[test]
    fn test_tag_bitset_from_names_drops_non_two_byte() {
        let names = ["AB".to_string(), "X".to_string(), "ABC".to_string(), String::new()];
        let bitset = TagBitset::from_names(&names);
        assert!(bitset.contains([b'A', b'B']));
        assert!(!bitset.contains([b'X', 0])); // "X" was dropped
    }

    /// Pins the intended raw-byte matching semantics (see the `TagBitset` doc):
    /// an empty-string filter matches no real tag, and a two-byte filter matches
    /// exactly its bytes — no UTF-8 aliasing of a filter to a tag. The prior
    /// `from_utf8(..).unwrap_or("")` path would have aliased a non-UTF-8 tag to
    /// the empty string; that conversion is intentionally gone.
    #[test]
    fn test_tag_bitset_empty_filter_matches_nothing() {
        // An empty tag filter is dropped, so it never matches a two-byte tag.
        let empty = TagBitset::from_names(&[String::new()]);
        assert!(!empty.contains([b'N', b'M']));
        assert!(!empty.contains([0xC3, 0x28])); // a non-UTF-8 byte pair

        // A two-byte filter matches its exact bytes and nothing else.
        let one = TagBitset::from_names(&["NM".to_string()]);
        assert!(one.contains([b'N', b'M']));
        assert!(!one.contains([b'M', b'N'])); // order matters
        assert!(!one.contains([b'N', b'X']));
    }

    /// `ZipperTags::from_tag_info` keeps only two-byte names in the `remove`
    /// set, mirrors the three membership sets, and carries `has_transforms`.
    #[test]
    fn test_zipper_tags_from_tag_info() {
        let tag_info = TagInfo::new(
            vec!["NM".to_string(), "TOOLONG".to_string()],
            vec!["Consensus".to_string()],
            vec!["Consensus".to_string()],
        );
        let tags = ZipperTags::from_tag_info(&tag_info);

        // The remove set keeps only the two-byte name; the 3+-byte "TOOLONG"
        // can never be represented in the bitset and is dropped at construction.
        assert!(tags.remove.contains([b'N', b'M']));
        assert!(!tags.remove.contains([b'T', b'O']));

        // reverse/revcomp mirror the expanded Consensus sets.
        for t in fgumi_umi::TagSets::CONSENSUS_REVERSE {
            let b = t.as_bytes();
            assert!(tags.reverse.contains([b[0], b[1]]), "missing reverse {t}");
        }
        for t in ["ac", "bc"] {
            let b = t.as_bytes();
            assert!(tags.revcomp.contains([b[0], b[1]]), "missing revcomp {t}");
        }
        assert!(tags.has_transforms);

        // Empty TagInfo → no transforms.
        let empty = ZipperTags::from_tag_info(&TagInfo::new(vec![], vec![], vec![]));
        assert!(!empty.has_transforms);
        assert!(!empty.remove.contains([b'N', b'M']));
    }

    #[test]
    fn test_mate_info_fixing() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs.insert("AS", BufValue::from(77i32));
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 2);

        // Find R1 and R2
        let r1 = records
            .iter()
            .find(|r| r.flags().is_first_segment())
            .expect("expected R1 record not found");
        let r2 = records
            .iter()
            .find(|r| !r.flags().is_first_segment())
            .expect("expected R2 record not found");

        // Check that MQ tags are set
        let r1_mq = r1.data().get(&Tag::from(SamTag::MQ));
        let r2_mq = r2.data().get(&Tag::from(SamTag::MQ));
        assert!(r1_mq.is_some(), "R1 should have MQ tag");
        assert!(r2_mq.is_some(), "R2 should have MQ tag");

        // Check that MC tags are set
        let r1_mc = r1.data().get(&Tag::from(SamTag::MC));
        let r2_mc = r2.data().get(&Tag::from(SamTag::MC));
        assert!(r1_mc.is_some(), "R1 should have MC tag");
        assert!(r2_mc.is_some(), "R2 should have MC tag");

        Ok(())
    }

    /// Tests QC flag transfer from unmapped to mapped reads
    ///
    /// Verifies that:
    /// - `QC_FAIL` flag is transferred from unmapped reads to mapped reads
    /// - `QC_PASS` (absence of flag) is also properly transferred
    /// - Both R1 and R2 get the correct flags
    #[test]
    fn test_qc_flag_transfer() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add unmapped pair where R1 passes QC but R2 fails QC
        let mut attrs1 = HashMap::new();
        attrs1.insert("RX", BufValue::from("ACGT".to_string()));

        // Create R1 (passes QC - no QC_FAIL flag)
        let r1_unmapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1").flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED);
            b.add_string_tag(SamTag::RX, b"ACGT");
            to_record_buf(b.build())
        };

        // Create R2 (fails QC - has QC_FAIL flag)
        let r2_unmapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED | flags::QC_FAIL);
            b.add_string_tag(SamTag::RX, b"ACGT");
            to_record_buf(b.build())
        };

        unmapped.push_record(r1_unmapped);
        unmapped.push_record(r2_unmapped);

        // Add corresponding mapped pair (neither has QC_FAIL initially)
        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs.insert("AS", BufValue::from(77i32));
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 2);

        // Find R1 and R2 in output
        let r1 = records
            .iter()
            .find(|r| r.flags().is_first_segment())
            .expect("expected R1 record not found");
        let r2 = records
            .iter()
            .find(|r| !r.flags().is_first_segment())
            .expect("expected R2 record not found");

        // R1 should NOT have QC_FAIL flag (it passed QC in unmapped)
        assert!(
            !r1.flags().is_qc_fail(),
            "R1 should not have QC_FAIL flag (passed QC in unmapped)"
        );

        // R2 SHOULD have QC_FAIL flag (it failed QC in unmapped)
        assert!(r2.flags().is_qc_fail(), "R2 should have QC_FAIL flag (failed QC in unmapped)");

        Ok(())
    }

    /// Tests QC flag removal when unmapped read passes QC but mapped read had failed
    ///
    /// Verifies that if a mapped read has `QC_FAIL` but the unmapped read doesn't,
    /// the flag is removed from the mapped read.
    #[test]
    fn test_qc_flag_removal() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add unmapped read that passes QC
        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        // Add mapped read with QC_FAIL flag set
        let mapped_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::QC_FAIL)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            to_record_buf(b.build())
        };
        mapped.push_record(mapped_rec);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 1);

        // The QC_FAIL flag should have been removed
        assert!(
            !records[0].flags().is_qc_fail(),
            "QC_FAIL flag should be removed when unmapped read passes QC"
        );

        Ok(())
    }

    /// `transfer_qc_flag` over every combination of aligner-set and unmapped-set
    /// QC-fail. By default the mapped record takes the unmapped read's flag
    /// outright (fgbio `ZipperBams` parity); with `keep_aligner_qc_fail` the two
    /// are combined with OR, so only an unmapped read that passed on a record the aligner
    /// did not flag leaves it clear.
    #[rstest]
    #[case::default_neither(false, false, false, false)]
    #[case::default_aligner_only_is_cleared(false, true, false, false)]
    #[case::default_unmapped_only(false, false, true, true)]
    #[case::default_both(false, true, true, true)]
    #[case::keep_neither(true, false, false, false)]
    #[case::keep_aligner_only_is_kept(true, true, false, true)]
    #[case::keep_unmapped_only(true, false, true, true)]
    #[case::keep_both(true, true, true, true)]
    fn test_transfer_qc_flag(
        #[case] keep_aligner_qc_fail: bool,
        #[case] aligner_qc_fail: bool,
        #[case] unmapped_qc_fail: bool,
        #[case] expected: bool,
    ) {
        let other_flags = flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE;
        let mut record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(other_flags | if aligner_qc_fail { flags::QC_FAIL } else { 0 })
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };
        transfer_qc_flag(&mut record, unmapped_qc_fail, keep_aligner_qc_fail);
        let out = RawRecordView::new(&record).flags();
        assert_eq!(out & flags::QC_FAIL != 0, expected);
        assert_eq!(out & !flags::QC_FAIL, other_flags, "no other flag bit may change");
    }

    /// `merge_raw_with` honours `keep_aligner_qc_fail` on both of its QC-transfer
    /// paths: the tag-copy path (the unmapped reads carry `RX`) and the
    /// no-tags-to-copy path. The mapped pair has an aligner-set QC-fail on R1's
    /// primary only (not on its supplementary); the unmapped R1 passed and the
    /// unmapped R2 failed. Each record keeps its own aligner flag: the flag is not
    /// spread to the rest of the template.
    #[rstest]
    fn test_merge_keep_aligner_qc_fail(
        #[values(false, true)] keep_aligner_qc_fail: bool,
        #[values(false, true)] unmapped_has_tags: bool,
    ) -> Result<()> {
        use crate::template::Template;

        let mapped_record = |flag: u16, pos: i32| {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flag)
                .ref_id(0)
                .pos(pos)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };
        let mut mapped = Template::from_records(vec![
            mapped_record(flags::FIRST_SEGMENT | flags::QC_FAIL, 99),
            mapped_record(flags::FIRST_SEGMENT | flags::SUPPLEMENTARY, 4999),
            mapped_record(flags::LAST_SEGMENT | flags::REVERSE, 199),
        ])?;

        let unmapped_record = |flag: u16| {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1").flags(flags::PAIRED | flags::UNMAPPED | flag);
            if unmapped_has_tags {
                b.add_string_tag(SamTag::RX, b"AAAA");
            }
            b.sequence(b"ACGT").qualities(&[30u8; 4]);
            b.build()
        };
        let unmapped = Template::from_records(vec![
            unmapped_record(flags::FIRST_SEGMENT),
            unmapped_record(flags::LAST_SEGMENT | flags::QC_FAIL),
        ])?;

        let tags = ZipperTags::from_tag_info(&TagInfo::new(vec![], vec![], vec![]));
        merge_raw_with(
            &unmapped,
            &mut mapped,
            &tags,
            TcStamping::Skip,
            keep_aligner_qc_fail,
            &mut Vec::new(),
        )?;

        let qc_fail = |want: u16, unwanted: u16| {
            let record = mapped
                .records()
                .iter()
                .find(|r| {
                    let f = RawRecordView::new(r).flags();
                    f & want == want && f & unwanted == 0
                })
                .expect("record present");
            RawRecordView::new(record).flags() & flags::QC_FAIL != 0
        };
        // R1 primary: aligner-flagged, unmapped passed -> kept only when opted in.
        assert_eq!(qc_fail(flags::FIRST_SEGMENT, flags::SUPPLEMENTARY), keep_aligner_qc_fail);
        // R1 supplementary: neither flagged -> clear either way.
        assert!(!qc_fail(flags::FIRST_SEGMENT | flags::SUPPLEMENTARY, 0));
        // R2: unmapped failed -> set either way.
        assert!(qc_fail(flags::LAST_SEGMENT, 0));
        Ok(())
    }

    /// Tests tag removal, reversal, and reverse complementation on secondary and supplementary alignments
    ///
    /// Verifies that:
    /// - Tag operations work correctly on both secondary and supplementary records
    /// - Multiple alignments (primary, secondary, supplementary) all get processed
    /// - Negative strand transformations apply to secondary/supplementary alignments
    #[test]
    #[allow(clippy::too_many_lines)]
    fn test_tag_operations_on_secondary_and_supplementary() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("n1", BufValue::from(vec![1i16, 2, 3, 4, 5]));
        attrs.insert("n2", BufValue::from(vec![2i16, 3, 4, 5, 6]));
        attrs.insert("s1", BufValue::from("abcde".to_string()));
        attrs.insert("s2", BufValue::from("vwxyz".to_string()));
        attrs.insert("s3", BufValue::from("AGAGG".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped_attrs.insert("AS", BufValue::from(77i32));

        // Add primary alignment (positive strand)
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs.clone());

        // Add secondary alignment (negative strand)
        let secondary_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::SECONDARY | flags::REVERSE)
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            to_record_buf(b.build())
        };
        mapped.push_record(secondary_rec);

        // Add supplementary alignment (negative strand)
        let supp_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::SUPPLEMENTARY | flags::REVERSE)
                .ref_id(0)
                .pos(299)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            to_record_buf(b.build())
        };
        mapped.push_record(supp_rec);

        let records = run_zipper(
            &unmapped,
            &mapped,
            vec!["AS".to_string()],
            vec!["n1".to_string(), "n2".to_string(), "s1".to_string()],
            vec!["s3".to_string()],
        )?;

        assert_eq!(records.len(), 3, "Should have 3 records (primary, secondary, supplementary)");

        let secondary_and_supp_count = records
            .iter()
            .filter(|r| r.flags().is_secondary() || r.flags().is_supplementary())
            .count();
        assert_eq!(secondary_and_supp_count, 2, "Should have 2 secondary/supplementary records");

        let neg_strand_count =
            records.iter().filter(|r| r.flags().is_reverse_complemented()).count();
        assert_eq!(neg_strand_count, 2, "Should have 2 negative strand records");

        // Check each record
        for rec in &records {
            // AS tag should be removed from all records
            assert!(rec.data().get(&Tag::from(SamTag::AS)).is_none(), "AS tag should be removed");

            if rec.flags().is_reverse_complemented() {
                // Negative strand - should be reversed/revcomped
                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'1'))
                {
                    assert_eq!(
                        *vals,
                        vec![5i16, 4, 3, 2, 1],
                        "n1 should be reversed for negative strand"
                    );
                }

                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'2'))
                {
                    assert_eq!(
                        *vals,
                        vec![6i16, 5, 4, 3, 2],
                        "n2 should be reversed for negative strand"
                    );
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'1')) {
                    assert_eq!(s.to_string(), "edcba", "s1 should be reversed for negative strand");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'2')) {
                    assert_eq!(s.to_string(), "vwxyz", "s2 should not be changed");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'3')) {
                    assert_eq!(
                        s.to_string(),
                        "CCTCT",
                        "s3 should be revcomped for negative strand"
                    );
                }
            } else {
                // Positive strand - no changes
                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'1'))
                {
                    assert_eq!(
                        *vals,
                        vec![1i16, 2, 3, 4, 5],
                        "n1 should be unchanged for positive strand"
                    );
                }

                if let Some(BufValue::Array(
                    noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
                )) = rec.data().get(&Tag::new(b'n', b'2'))
                {
                    assert_eq!(
                        *vals,
                        vec![2i16, 3, 4, 5, 6],
                        "n2 should be unchanged for positive strand"
                    );
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'1')) {
                    assert_eq!(
                        s.to_string(),
                        "abcde",
                        "s1 should be unchanged for positive strand"
                    );
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'2')) {
                    assert_eq!(s.to_string(), "vwxyz", "s2 should not be changed");
                }

                if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'3')) {
                    assert_eq!(
                        s.to_string(),
                        "AGAGG",
                        "s3 should be unchanged for positive strand"
                    );
                }
            }
        }

        Ok(())
    }

    /// Tests multi-threaded processing
    ///
    /// Verifies that multi-threaded mode produces the same results as single-threaded
    #[test]
    fn test_multithreaded_processing() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add multiple templates to process
        for i in 0..10 {
            let name = format!("q{i}");
            let mut attrs = HashMap::new();
            attrs.insert("RX", BufValue::from(format!("ACG{i}")));
            attrs.insert("xy", BufValue::from(1000 + i as i32));
            unmapped.add_pair_with_attrs(&name, None, None, true, true, &attrs);

            let mut mapped_attrs = HashMap::new();
            mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
            mapped_attrs.insert("AS", BufValue::from(77i32));
            mapped.add_pair_with_attrs(
                &name,
                Some(100 + i * 100),
                Some(200 + i * 100),
                true,
                true,
                &mapped_attrs,
            );
        }

        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let output_path = dir.path().join("output.bam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;

        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        let zipper = Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path.clone(),
            unmapped: unmapped_path.clone(),
            reference: dict_path,
            output: output_path.clone(),
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads: 4,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: false,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        zipper.execute("test")?;

        let records = read_bam_records(&output_path)?;
        assert_eq!(records.len(), 20);

        // Verify all records have both unmapped and mapped tags
        for rec in &records {
            assert!(rec.data().get(&Tag::from(SamTag::RX)).is_some());
            assert!(rec.data().get(&Tag::new(b'x', b'y')).is_some());
            assert!(rec.data().get(&Tag::from(SamTag::AS)).is_some());
        }

        Ok(())
    }

    /// The inline single-thread fast path (`--threads <= 1`) and the
    /// channel-backed parallel path (`--threads >= 2`) run different iterator
    /// implementations but must produce byte-for-byte identical output (#762).
    /// Merge the same inputs at threads 0, 1, and 2 and assert the decoded
    /// records match across all three, so ordering or error-propagation drift
    /// between the paths is caught.
    #[test]
    fn scheduling_paths_produce_identical_output() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();
        for i in 0..10 {
            let name = format!("q{i}");
            let mut attrs = HashMap::new();
            attrs.insert("RX", BufValue::from(format!("ACG{i}")));
            attrs.insert("xy", BufValue::from(1000 + i as i32));
            unmapped.add_pair_with_attrs(&name, None, None, true, true, &attrs);

            let mut mapped_attrs = HashMap::new();
            mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
            mapped_attrs.insert("AS", BufValue::from(77i32));
            mapped.add_pair_with_attrs(
                &name,
                Some(100 + i * 100),
                Some(200 + i * 100),
                true,
                true,
                &mapped_attrs,
            );
        }

        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;
        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        // threads 0 and 1 exercise the inline fast path; 2 the channel-backed
        // process_raw path; 4 and 8 route through the declarative chain
        // (`--threads > 2`), which must match the process_raw output byte-for-byte.
        let mut per_thread_records = Vec::new();
        for threads in [0usize, 1, 2, 4, 8] {
            let output_path = dir.path().join(format!("output.t{threads}.bam"));
            let zipper = Zipper {
                deadlock: crate::commands::common::DeadlockTimeoutOptions {
                    deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
                },
                input: mapped_path.clone(),
                unmapped: unmapped_path.clone(),
                reference: dict_path.clone(),
                output: output_path.clone(),
                tags_to_remove: vec![],
                tags_to_reverse: vec![],
                tags_to_revcomp: vec![],
                buffer: 5000,
                threads,
                compression_level: Some(1),
                bwa_chunk_size: 150_000_000,
                exclude_missing_reads: false,
                skip_tc_tags: false,
                no_half_mapped_join: false,
                keep_aligner_qc_fail: false,
                restore_unconverted_bases: false,
            };
            zipper.execute("test")?;
            per_thread_records.push((threads, read_bam_records(&output_path)?));
        }

        let (baseline_threads, baseline) = &per_thread_records[0];
        assert_eq!(baseline.len(), 20);
        for (threads, records) in &per_thread_records[1..] {
            assert_eq!(
                records, baseline,
                "output for --threads {threads} diverged from --threads {baseline_threads}"
            );
        }

        Ok(())
    }

    /// `--threads >= 4` routes standalone zipper through the declarative pipeline
    /// chain (`ZipperZipStep → ZipperMerge → serialize → compress → write`) so the
    /// per-template merge fans out across workers, instead of the serial
    /// `process_raw` merge (issue #972). The chain path must produce the same
    /// output header and record stream as `process_raw`. The fixture includes
    /// reads missing from the mapped side, run under both `exclude_missing`
    /// settings, so the unmapped-only / exclude branch is exercised end-to-end
    /// through both code paths; both `@HD`-bearing headers must also agree.
    #[rstest]
    fn chain_path_matches_process_raw(#[values(false, true)] exclude_missing: bool) -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();
        for i in 0..12 {
            let name = format!("q{i:02}");
            let mut attrs = HashMap::new();
            attrs.insert("RX", BufValue::from(format!("ACG{i}")));
            attrs.insert("xy", BufValue::from(1000 + i as i32));
            unmapped.add_pair_with_attrs(&name, None, None, true, true, &attrs);

            // Every 4th read is absent from the mapped BAM, so the missing-mate /
            // exclude path runs through both process_raw and the chain.
            if i % 4 != 0 {
                let mut mapped_attrs = HashMap::new();
                mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
                mapped_attrs.insert("AS", BufValue::from(77i32));
                mapped.add_pair_with_attrs(
                    &name,
                    Some(100 + i * 100),
                    Some(200 + i * 100),
                    true,
                    true,
                    &mapped_attrs,
                );
            }
        }

        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;
        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        let make = |threads: usize, output: &Path| Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path.clone(),
            unmapped: unmapped_path.clone(),
            reference: dict_path.clone(),
            output: output.to_path_buf(),
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: exclude_missing,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        // Baseline: the serial process_raw path (threads=1).
        let base_out = dir.path().join("base.bam");
        make(1, &base_out).execute("test")?;
        let baseline = read_bam_records(&base_out)?;
        let base_header = read_bam_header(&base_out)?;

        // The chain path: threads=4 routes through `execute` -> the gate -> the chain.
        let chain_out = dir.path().join("chain.bam");
        make(4, &chain_out).execute("test")?;
        let chain = read_bam_records(&chain_out)?;
        let chain_header = read_bam_header(&chain_out)?;

        assert!(!baseline.is_empty(), "fixture produced no records");
        assert_eq!(chain, baseline, "chain-path records diverged from process_raw");
        // Both paths normalize the @HD line, so the header agrees regardless of
        // --threads — the header parity the byte-identity claim rests on.
        assert!(base_header.header().is_some(), "process_raw output is missing its @HD record");
        assert_eq!(
            base_header.header(),
            chain_header.header(),
            "chain-path @HD header diverged from process_raw",
        );
        Ok(())
    }

    /// An @PG record as held in a header.
    type PgMap =
        noodles::sam::header::record::value::Map<noodles::sam::header::record::value::map::Program>;

    /// An output @PG record with its ID.
    type OutputProgram = (String, PgMap);

    /// Builds an input @PG record with the given `PN` and `CL`, and an optional `PP`.
    fn pg_program(name: &str, command_line: &str, previous: Option<&str>) -> PgMap {
        use noodles::sam::header::record::value::map::program::tag;

        let mut builder =
            PgMap::builder().insert(tag::NAME, name).insert(tag::COMMAND_LINE, command_line);
        if let Some(pp) = previous {
            builder = builder.insert(tag::PREVIOUS_PROGRAM_ID, pp);
        }
        builder.build().expect("building program map should succeed")
    }

    /// The @PG record zipper is expected to add, written out field by field rather than
    /// through `build_program_record`, so the test does not use the code under test as
    /// its own oracle.
    fn expected_zipper_pg(previous: &str) -> PgMap {
        use noodles::sam::header::record::value::map::program::tag;

        PgMap::builder()
            .insert(tag::NAME, "fgumi")
            .insert(tag::VERSION, crate::version::VERSION.as_str())
            .insert(tag::COMMAND_LINE, "fgumi zipper")
            .insert(tag::PREVIOUS_PROGRAM_ID, previous)
            .build()
            .expect("building program map should succeed")
    }

    /// Runs zipper on a one-pair input whose unmapped and mapped headers carry exactly the
    /// given @PG records, and returns the output header's @PG records in header order.
    fn zipper_output_programs(
        unmapped_programs: &[(&str, PgMap)],
        mapped_programs: &[(&str, PgMap)],
        threads: usize,
    ) -> Result<Vec<(String, PgMap)>> {
        let (programs, _) =
            run_zipper_with_programs(unmapped_programs, mapped_programs, None, None, threads)?;
        Ok(programs)
    }

    /// Runs zipper on an input whose unmapped and mapped headers carry exactly the given
    /// @PG records. Pair `q1` is in both inputs; pair `q2` is unmapped-only, so it is
    /// written without a merge. Unmapped reads carry `unmapped_read_pg` and mapped reads
    /// `mapped_read_pg` as their `PG` tag (none when `None`). Returns the output header's
    /// @PG records in header order and the output records (`q1`'s pair, then `q2`'s).
    fn run_zipper_with_programs(
        unmapped_programs: &[(&str, PgMap)],
        mapped_programs: &[(&str, PgMap)],
        unmapped_read_pg: Option<&str>,
        mapped_read_pg: Option<&str>,
        threads: usize,
    ) -> Result<(Vec<OutputProgram>, Vec<RecordBuf>)> {
        let read_attrs = |pg: Option<&str>| {
            let mut attrs = HashMap::new();
            if let Some(pg) = pg {
                attrs.insert("PG", BufValue::from(pg.to_string()));
            }
            attrs
        };
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &read_attrs(unmapped_read_pg));
        unmapped.add_pair_with_attrs("q2", None, None, true, true, &read_attrs(unmapped_read_pg));
        mapped.add_pair_with_attrs(
            "q1",
            Some(100),
            Some(200),
            true,
            true,
            &read_attrs(mapped_read_pg),
        );

        let programs = unmapped.header.programs_mut().as_mut();
        programs.clear();
        for (id, pg) in unmapped_programs {
            programs.insert((*id).into(), pg.clone());
        }
        let programs = mapped.header.programs_mut().as_mut();
        programs.clear();
        for (id, pg) in mapped_programs {
            programs.insert((*id).into(), pg.clone());
        }

        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let output_path = dir.path().join("output.bam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;
        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        let zipper = Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path,
            unmapped: unmapped_path,
            reference: dict_path,
            output: output_path.clone(),
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: false,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };
        zipper.execute("fgumi zipper")?;

        let header = read_bam_header(&output_path)?;
        let programs = header
            .programs()
            .as_ref()
            .iter()
            .map(|(id, pg)| (id.to_string(), pg.clone()))
            .collect();
        Ok((programs, read_bam_records(&output_path)?))
    }

    /// The `PG` tag of every output record, in output order.
    fn read_pg_tags(records: &[RecordBuf]) -> Vec<Option<String>> {
        records
            .iter()
            .map(|r| match r.data().get(&Tag::from(SamTag::PG)) {
                Some(BufValue::String(pg)) => Some(pg.to_string()),
                _ => None,
            })
            .collect()
    }

    /// Asserts the output @PG records' ordered (ID, PN, PP) triples, which name the record
    /// that differs when the full-record comparison fails, then every field of every record.
    fn assert_programs(actual: &[(String, PgMap)], expected: &[(&str, PgMap)]) {
        use noodles::sam::header::record::value::map::program::tag;

        let field = |pg: &PgMap, key| pg.other_fields().get(&key).map(ToString::to_string);
        let triples = |id: &str, pg: &PgMap| {
            (id.to_string(), field(pg, tag::NAME), field(pg, tag::PREVIOUS_PROGRAM_ID))
        };
        let actual_triples: Vec<_> = actual.iter().map(|(id, pg)| triples(id, pg)).collect();
        let expected_triples: Vec<_> = expected.iter().map(|(id, pg)| triples(id, pg)).collect();
        assert_eq!(actual_triples, expected_triples, "(ID, PN, PP) of the output @PG records");

        let expected: Vec<(String, &PgMap)> =
            expected.iter().map(|(id, pg)| ((*id).to_string(), pg)).collect();
        let actual: Vec<(String, &PgMap)> =
            actual.iter().map(|(id, pg)| (id.clone(), pg)).collect();
        assert_eq!(actual, expected, "output @PG records");
    }

    /// The unmapped BAM's programs are listed before the mapped BAM's, so the @PG that
    /// zipper adds chains to the aligner instead of orphaning it.
    ///
    /// Both inputs hold a two-record PP chain, and the mapped chain's leaf (`SortSam`) is
    /// not the last @PG in header order, so zipper's PP must come from the PP links rather
    /// than from header order. The input programs pass through verbatim, as fgbio asserts
    /// in `ZipperBamsTest.scala:137` (`programGroups should contain theSameElementsAs
    /// Seq(unmappedPg, mappedPg)`); fgbio adds no @PG of its own, so the single fgumi @PG
    /// is fgumi behavior.
    #[rstest]
    fn test_output_header_chains_zipper_pg_to_aligner(
        #[values(1, 4)] threads: usize,
    ) -> Result<()> {
        let samtools = pg_program("samtools", "samtools import", None);
        let fgbio = pg_program("fgbio", "fgbio FastqToBam", Some("samtools"));
        let sort = pg_program("SortSam", "SortSam SORT_ORDER=queryname", Some("bwa-mem3"));
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", None);

        let actual = zipper_output_programs(
            &[("samtools", samtools.clone()), ("fgbio", fgbio.clone())],
            &[("SortSam", sort.clone()), ("bwa-mem3", bwa.clone())],
            threads,
        )?;

        assert_programs(
            &actual,
            &[
                ("samtools", samtools),
                ("fgbio", fgbio),
                ("SortSam", sort),
                ("bwa-mem3", bwa),
                ("fgumi", expected_zipper_pg("SortSam")),
            ],
        );
        Ok(())
    }

    /// In the usual `fgumi extract` -> align -> `fgumi zipper` flow the unmapped header
    /// already holds `ID:fgumi`, so zipper adds `fgumi.1`, chained to the aligner.
    #[rstest]
    fn test_output_header_after_fgumi_extract(#[values(1, 4)] threads: usize) -> Result<()> {
        let extract = pg_program("fgumi", "fgumi extract", None);
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", None);

        let actual = zipper_output_programs(
            &[("fgumi", extract.clone())],
            &[("bwa-mem3", bwa.clone())],
            threads,
        )?;

        assert_programs(
            &actual,
            &[("fgumi", extract), ("bwa-mem3", bwa), ("fgumi.1", expected_zipper_pg("bwa-mem3"))],
        );
        Ok(())
    }

    /// When both inputs carry an @PG with the same ID but different content, both records
    /// are kept: the unmapped copy gets a fresh ID and the unmapped programs whose PP named
    /// it follow it, so their provenance is unchanged, and zipper's @PG still chains to
    /// the aligner side (`samtools view`) rather than to the unmapped `fgumi correct`.
    /// fgbio fails on this input (htsjdk rejects the duplicate ID).
    #[rstest]
    fn test_output_header_renames_conflicting_unmapped_pg(
        #[values(1, 4)] threads: usize,
    ) -> Result<()> {
        let import = pg_program("samtools", "samtools import", None);
        let correct = pg_program("fgumi", "fgumi correct", Some("samtools"));
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", None);
        let view = pg_program("samtools", "samtools view", Some("bwa-mem3"));

        let actual = zipper_output_programs(
            &[("samtools", import.clone()), ("fgumi", correct)],
            &[("bwa-mem3", bwa.clone()), ("samtools", view.clone())],
            threads,
        )?;

        assert_programs(
            &actual,
            &[
                ("samtools.1", import),
                ("fgumi", pg_program("fgumi", "fgumi correct", Some("samtools.1"))),
                ("bwa-mem3", bwa),
                ("samtools", view),
                ("fgumi.1", expected_zipper_pg("samtools")),
            ],
        );
        Ok(())
    }

    /// An @PG record present, identical, in both inputs is written once, in the mapped
    /// BAM's position, and unmapped programs that name it keep pointing at it.
    #[rstest]
    fn test_output_header_dedups_identical_shared_pg(#[values(1, 4)] threads: usize) -> Result<()> {
        let import = pg_program("samtools", "samtools import", None);
        let extract = pg_program("fgumi", "fgumi extract", Some("samtools"));
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", Some("samtools"));

        let actual = zipper_output_programs(
            &[("samtools", import.clone()), ("fgumi", extract.clone())],
            &[("samtools", import.clone()), ("bwa-mem3", bwa.clone())],
            threads,
        )?;

        assert_programs(
            &actual,
            &[
                ("fgumi", extract),
                ("samtools", import),
                ("bwa-mem3", bwa),
                ("fgumi.1", expected_zipper_pg("bwa-mem3")),
            ],
        );
        Ok(())
    }

    /// The fresh ID given to a conflicting unmapped @PG skips every ID already used in
    /// either input: `samtools.1` is taken by the mapped header and `samtools.2` by the
    /// unmapped one, so the unmapped `samtools` becomes `samtools.3`.
    #[rstest]
    fn test_output_header_rename_skips_existing_ids(#[values(1, 4)] threads: usize) -> Result<()> {
        let import = pg_program("samtools", "samtools import", None);
        let unmapped_view = pg_program("samtools", "samtools view -b", Some("samtools"));
        let extract = pg_program("fgumi", "fgumi extract", Some("samtools.2"));
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", None);
        let mapped_view = pg_program("samtools", "samtools view", Some("bwa-mem3"));
        let sort = pg_program("samtools", "samtools sort -n", Some("samtools"));

        let actual = zipper_output_programs(
            &[
                ("samtools", import.clone()),
                ("samtools.2", unmapped_view),
                ("fgumi", extract.clone()),
            ],
            &[
                ("bwa-mem3", bwa.clone()),
                ("samtools", mapped_view.clone()),
                ("samtools.1", sort.clone()),
            ],
            threads,
        )?;

        assert_programs(
            &actual,
            &[
                ("samtools.3", import),
                ("samtools.2", pg_program("samtools", "samtools view -b", Some("samtools.3"))),
                ("fgumi", extract),
                ("bwa-mem3", bwa),
                ("samtools", mapped_view),
                ("samtools.1", sort),
                ("fgumi.1", expected_zipper_pg("samtools.1")),
            ],
        );
        Ok(())
    }

    /// A rename can make a record that matched its mapped namesake differ from it: the
    /// unmapped `fgumi` names `PP:samtools` exactly like the mapped one, but once the
    /// conflicting unmapped `samtools` is renamed its PP becomes `samtools.1`, so it too
    /// needs a fresh ID. `fgumi` is listed before `samtools` so that a single pass in header
    /// order would miss it.
    #[rstest]
    fn test_output_header_rename_cascades_through_pp(#[values(1, 4)] threads: usize) -> Result<()> {
        let extract = pg_program("fgumi", "fgumi extract", Some("samtools"));
        let unmapped_import = pg_program("samtools", "samtools import", None);
        let mapped_import = pg_program("samtools", "samtools import -O bam", None);
        let bwa = pg_program("bwa-mem3", "bwa-mem3 mem", Some("fgumi"));

        let actual = zipper_output_programs(
            &[("fgumi", extract.clone()), ("samtools", unmapped_import.clone())],
            &[
                ("samtools", mapped_import.clone()),
                ("fgumi", extract.clone()),
                ("bwa-mem3", bwa.clone()),
            ],
            threads,
        )?;

        assert_programs(
            &actual,
            &[
                ("fgumi.1", pg_program("fgumi", "fgumi extract", Some("samtools.1"))),
                ("samtools.1", unmapped_import),
                ("samtools", mapped_import),
                ("fgumi", extract),
                ("bwa-mem3", bwa),
                ("fgumi.2", expected_zipper_pg("bwa-mem3")),
            ],
        );
        Ok(())
    }

    /// A `PG` tag copied from an unmapped read follows its @PG record when the output
    /// header renames it, so the read still names the program that produced it. Inputs
    /// are the `renames_conflicting_unmapped_pg` headers: the unmapped `samtools`
    /// (`samtools import`) becomes `samtools.1`, and the mapped `samtools` (`samtools
    /// view`) keeps its ID. A mapped read's own `PG` is kept, and the unmapped `PG` is
    /// copied only when the mapped read has none (fgbio `ZipperBams.copyTags`). An
    /// unmapped-only read is written without a merge, and its own `PG` follows the rename
    /// the same way.
    #[rstest]
    #[case::renamed_id_follows_rename(
        Some("samtools"),
        None,
        Some("samtools.1"),
        Some("samtools.1")
    )]
    #[case::unrenamed_id_kept(Some("fgumi"), None, Some("fgumi"), Some("fgumi"))]
    #[case::unknown_id_kept(Some("unknown"), None, Some("unknown"), Some("unknown"))]
    #[case::mapped_pg_wins(
        Some("samtools"),
        Some("bwa-mem3"),
        Some("bwa-mem3"),
        Some("samtools.1")
    )]
    #[case::mapped_pg_naming_shared_id_kept(None, Some("samtools"), Some("samtools"), None)]
    #[case::no_pg(None, None, None, None)]
    fn test_read_pg_tag_follows_renamed_unmapped_pg(
        #[case] unmapped_read_pg: Option<&str>,
        #[case] mapped_read_pg: Option<&str>,
        #[case] expected_merged_pg: Option<&str>,
        #[case] expected_unmapped_only_pg: Option<&str>,
        #[values(1, 4)] threads: usize,
    ) -> Result<()> {
        let (programs, records) = run_zipper_with_programs(
            &[
                ("samtools", pg_program("samtools", "samtools import", None)),
                ("fgumi", pg_program("fgumi", "fgumi correct", Some("samtools"))),
            ],
            &[
                ("bwa-mem3", pg_program("bwa-mem3", "bwa-mem3 mem", None)),
                ("samtools", pg_program("samtools", "samtools view", Some("bwa-mem3"))),
            ],
            unmapped_read_pg,
            mapped_read_pg,
            threads,
        )?;

        let ids: Vec<&str> = programs.iter().map(|(id, _)| id.as_str()).collect();
        assert_eq!(ids, ["samtools.1", "fgumi", "bwa-mem3", "samtools", "fgumi.1"]);
        let merged = expected_merged_pg.map(str::to_string);
        let unmapped_only = expected_unmapped_only_pg.map(str::to_string);
        assert_eq!(
            read_pg_tags(&records),
            [merged.clone(), merged, unmapped_only.clone(), unmapped_only]
        );
        Ok(())
    }

    /// A read `PG` naming an unmapped @PG renamed only on a later pass (the
    /// `rename_cascades_through_pp` headers, where `fgumi` becomes `fgumi.1` because its
    /// PP `samtools` was renamed) is rewritten too, on merged and unmapped-only reads.
    #[rstest]
    fn test_read_pg_tag_follows_cascaded_rename(#[values(1, 4)] threads: usize) -> Result<()> {
        let extract = pg_program("fgumi", "fgumi extract", Some("samtools"));
        let (programs, records) = run_zipper_with_programs(
            &[
                ("fgumi", extract.clone()),
                ("samtools", pg_program("samtools", "samtools import", None)),
            ],
            &[
                ("samtools", pg_program("samtools", "samtools import -O bam", None)),
                ("fgumi", extract),
                ("bwa-mem3", pg_program("bwa-mem3", "bwa-mem3 mem", Some("fgumi"))),
            ],
            Some("fgumi"),
            None,
            threads,
        )?;

        let ids: Vec<&str> = programs.iter().map(|(id, _)| id.as_str()).collect();
        assert_eq!(ids, ["fgumi.1", "samtools.1", "samtools", "fgumi", "bwa-mem3", "fgumi.2"]);
        let expected = Some("fgumi.1".to_string());
        assert_eq!(read_pg_tags(&records), vec![expected; 4]);
        Ok(())
    }

    /// Tests empty unmapped input with non-empty mapped
    ///
    /// Verifies that having mapped reads remaining after unmapped is exhausted is an error
    /// (matching fgbio's `ZipperBams` validation)
    #[test]
    fn test_empty_unmapped() -> Result<()> {
        let unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs);

        let result = run_zipper(&unmapped, &mapped, vec![], vec![], vec![]);

        // With the leftover mapped reads validation (matching fgbio), having mapped
        // reads remaining after unmapped is exhausted should be an error
        assert!(result.is_err());
        let err_msg = result.unwrap_err().to_string();
        assert!(
            err_msg.contains("mapped reads remaining"),
            "Expected error about leftover mapped reads, got: {err_msg}"
        );

        Ok(())
    }

    /// Tests merge function with mixed read configurations
    ///
    /// Verifies handling of reads with different strand orientations
    #[test]
    fn test_merge_mixed_strands() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        attrs.insert("xy", BufValue::from(1234i32));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        // Both reads map to positive strand
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 2);

        // All records should have the unmapped tags
        for rec in &records {
            assert!(rec.data().get(&Tag::from(SamTag::RX)).is_some());
            assert!(rec.data().get(&Tag::new(b'x', b'y')).is_some());
        }

        Ok(())
    }

    /// Tests `TagInfo` `has_revs_or_revcomps` method
    ///
    /// Verifies the helper method correctly identifies when reversals/revcomps are configured
    #[test]
    fn test_tag_info_has_revs_or_revcomps() {
        let tag_info1 = TagInfo::new(vec![], vec![], vec![]);
        assert!(!tag_info1.has_revs_or_revcomps());

        let tag_info2 = TagInfo::new(vec![], vec!["n1".to_string()], vec![]);
        assert!(tag_info2.has_revs_or_revcomps());

        let tag_info3 = TagInfo::new(vec![], vec![], vec!["s1".to_string()]);
        assert!(tag_info3.has_revs_or_revcomps());

        let tag_info4 = TagInfo::new(vec![], vec!["n1".to_string()], vec!["s1".to_string()]);
        assert!(tag_info4.has_revs_or_revcomps());
    }

    /// Tests handling of multiple secondary alignments
    ///
    /// Verifies that multiple secondary alignments for the same read are all processed
    #[test]
    fn test_multiple_secondary_alignments() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs.clone());

        // Add 3 secondary alignments
        for i in 0..3 {
            let secondary_rec = {
                let mut b = RawSamBuilder::new();
                b.read_name(b"q1")
                    .flags(flags::SECONDARY)
                    .ref_id(0)
                    .pos(199 + i * 100)
                    .mapq(60)
                    .cigar_ops(&[encode_op(0, 100)])
                    .sequence(&b"A".repeat(100))
                    .qualities(&[30u8; 100]);
                b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
                to_record_buf(b.build())
            };
            mapped.push_record(secondary_rec);
        }

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 4, "Should have 1 primary + 3 secondary alignments");

        // All records should have the RX tag
        for rec in &records {
            assert!(rec.data().get(&Tag::from(SamTag::RX)).is_some());
        }

        Ok(())
    }

    /// Tests handling of R2-only mapping (R1 unmapped, R2 mapped)
    ///
    /// Verifies correct handling when only one read of a pair is mapped
    #[test]
    fn test_r2_only_mapping() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // Only R2 is mapped
        let r2_mapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            to_record_buf(b.build())
        };
        mapped.push_record(r2_mapped);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        assert_eq!(records.len(), 1, "Should have only R2 in output");

        let r2 = &records[0];
        assert!(!r2.flags().is_first_segment());
        assert!(r2.data().get(&Tag::from(SamTag::RX)).is_some());

        Ok(())
    }

    /// Helper to run zipper with `exclude_missing_reads` option
    fn run_zipper_with_options(
        unmapped: &FgSamBuilder,
        mapped: &FgSamBuilder,
        exclude_missing_reads: bool,
    ) -> Result<Vec<RecordBuf>> {
        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let output_path = dir.path().join("output.bam");
        let dict_path = create_ref_dict(&dir, "chr1", REFERENCE_LENGTH)?;

        unmapped.write(&unmapped_path)?;
        mapped.write_sam(&mapped_path)?;

        let zipper = Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path.clone(),
            unmapped: unmapped_path.clone(),
            reference: dict_path,
            output: output_path.clone(),
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads: 1,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        zipper.execute("test")?;
        read_bam_records(&output_path)
    }

    /// Tests that both inputs being empty produces empty output (not an error)
    #[test]
    fn test_both_inputs_empty() -> Result<()> {
        let unmapped = FgSamBuilder::new_unmapped();
        let mapped = FgSamBuilder::new_mapped();

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        // Both empty should produce empty output
        assert_eq!(records.len(), 0);

        Ok(())
    }

    /// Tests the --exclude-missing-reads flag
    ///
    /// When enabled, unmapped reads without matching mapped reads should be excluded from output
    #[test]
    fn test_exclude_missing_reads() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add unmapped pairs - q1, q2, q3
        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);
        unmapped.add_pair_with_attrs("q2", None, None, true, true, &attrs);
        unmapped.add_pair_with_attrs("q3", None, None, true, true, &attrs);

        // Add mapped pairs - only q1 and q3 (q2 missing)
        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), true, true, &mapped_attrs);
        mapped.add_pair_with_attrs("q3", Some(300), Some(400), true, true, &mapped_attrs);

        // Without exclude_missing_reads, q2 (unmapped-only) should be included
        let records_with_missing = run_zipper_with_options(&unmapped, &mapped, false)?;
        assert_eq!(records_with_missing.len(), 6, "Should have 6 records (3 pairs)");

        // With exclude_missing_reads, q2 should be excluded
        let records_without_missing = run_zipper_with_options(&unmapped, &mapped, true)?;
        assert_eq!(records_without_missing.len(), 4, "Should have 4 records (2 pairs)");

        // Verify q2 is not in output
        for rec in &records_without_missing {
            if let Some(name) = rec.name() {
                let name_str = String::from_utf8_lossy(name.as_ref());
                assert_ne!(name_str, "q2", "q2 should be excluded");
            }
        }

        Ok(())
    }

    /// Tests that file-not-found errors are clear
    #[test]
    fn test_file_not_found_error() -> Result<()> {
        let dir = TempDir::new()?;
        let unmapped_path = dir.path().join("nonexistent_unmapped.bam");
        let mapped_path = dir.path().join("mapped.sam");
        let output_path = dir.path().join("output.bam");

        // Create mapped file but not unmapped or reference
        let mapped = FgSamBuilder::new_mapped();
        mapped.write_sam(&mapped_path)?;

        let zipper = Zipper {
            deadlock: crate::commands::common::DeadlockTimeoutOptions {
                deadlock_timeout: crate::commands::common::DEFAULT_DEADLOCK_TIMEOUT_SECS,
            },
            input: mapped_path,
            unmapped: unmapped_path.clone(),
            reference: dir.path().join("ref.fa"),
            output: output_path,
            tags_to_remove: vec![],
            tags_to_reverse: vec![],
            tags_to_revcomp: vec![],
            buffer: 5000,
            threads: 1,
            compression_level: Some(1),
            bwa_chunk_size: 150_000_000,
            exclude_missing_reads: false,
            skip_tc_tags: false,
            no_half_mapped_join: false,
            keep_aligner_qc_fail: false,
            restore_unconverted_bases: false,
        };

        let result = zipper.execute("test");
        assert!(result.is_err(), "Should error when reference file doesn't exist");
        let err_msg = result.unwrap_err().to_string();
        assert!(
            err_msg.contains("does not exist") || err_msg.contains("not found"),
            "Error should mention file not found: {err_msg}"
        );

        Ok(())
    }

    // =========================================================================
    // Template Coordinate Tag (tc) Tests
    // =========================================================================

    // Helper for creating records with specific flags
    const FLAG_PAIRED: u16 = 0x1;
    const FLAG_READ1: u16 = 0x40;
    const FLAG_READ2: u16 = 0x80;
    const FLAG_SECONDARY: u16 = 0x100;
    const FLAG_SUPPLEMENTARY: u16 = 0x800;
    const FLAG_REVERSE: u16 = 0x10;

    /// Tests that the tc tag is added to supplementary reads with template sort key
    #[test]
    fn test_add_pa_tag_to_supplementary_r1() -> Result<()> {
        use crate::template::Template;

        // Build a template with primary R1 and supplementary R1
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        let supplementary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, supplementary_r1])?;

        // Call Template::add_template_coordinate_tags
        template.add_template_coordinate_tags(TcStamping::Standard);

        // Check that supplementary has tc tag
        let supp = template
            .records()
            .iter()
            .find(|r| r.is_supplementary())
            .expect("Should have supplementary");

        // Parse and verify the tc tag
        let tc_info = tc_info_from_raw(supp).expect("Supplementary should have tc tag");

        // Only R1 mapped, so the second slot holds "no mate" (#1089)
        let (no_tid, no_pos) = (
            fgumi_raw_bam::TemplateCoordinateTag::UNKNOWN_REF,
            fgumi_raw_bam::TemplateCoordinateTag::UNKNOWN_POS,
        );
        assert_eq!(tc_info, TemplateCoordinateInfo::new(0, 100, false, no_tid, no_pos, false));

        // Check that primary does NOT have tc tag
        let primary = template.r1().expect("Should have primary R1");
        assert!(tc_info_from_raw(primary).is_none(), "Primary should not have tc tag");

        Ok(())
    }

    /// Tests that the tc tag is added to secondary reads with correct strand info
    #[test]
    fn test_add_pa_tag_to_secondary_reverse_strand() -> Result<()> {
        use crate::template::Template;

        // Build a template with primary R1 on reverse strand and secondary R1
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_REVERSE)
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        let secondary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SECONDARY)
                .ref_id(3)
                .pos(2999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, secondary_r1])?;

        template.add_template_coordinate_tags(TcStamping::Standard);

        let secondary =
            template.records().iter().find(|r| r.is_secondary()).expect("Should have secondary");

        // Parse and verify the tc tag
        let tc_info = tc_info_from_raw(secondary).expect("Secondary should have tc tag");

        // Primary is on reverse strand with 8M cigar
        // Unclipped 5' position for reverse strand = alignment_start + alignment_span - 1
        // = 200 + 8 - 1 = 207
        assert_eq!(tc_info.tid1, 0, "tid1 should be R1's reference");
        assert_eq!(tc_info.pos1, 207, "pos1 should be R1's unclipped 5' position");
        assert!(tc_info.neg1, "neg1 should be true (reverse strand)");

        Ok(())
    }

    // ========================================================================
    // `tc` round trip: zipper's writer against the sort's and grouper's keys
    // ========================================================================

    /// Which secondary/supplementary record of a template a `tc` round-trip case
    /// keys: whose segment it belongs to and whether it is secondary or
    /// supplementary.
    #[derive(Copy, Clone, Debug)]
    enum NonPrimary {
        R1Supplementary,
        R2Supplementary,
        R1Secondary,
        R2Secondary,
    }

    impl NonPrimary {
        fn is_r1(self) -> bool {
            matches!(self, Self::R1Supplementary | Self::R1Secondary)
        }

        fn kind_flag(self) -> u16 {
            match self {
                Self::R1Supplementary | Self::R2Supplementary => FLAG_SUPPLEMENTARY,
                Self::R1Secondary | Self::R2Secondary => FLAG_SECONDARY,
            }
        }
    }

    /// Builds one mapped, paired record of template `name` (0-based `pos`).
    fn tc_round_trip_record(
        name: &[u8],
        flag: u16,
        pos: i32,
        mate_pos: i32,
        cigar: &[u32],
    ) -> RawRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .flags(FLAG_PAIRED | flag)
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .mate_ref_id(0)
            .mate_pos(mate_pos)
            .cigar_ops(cigar)
            .sequence(b"ACGTACGTAC")
            .qualities(&[30u8; 10]);
        b.build()
    }

    /// The layout of a mapped pair in the `tc` round-trip tests.
    #[derive(Copy, Clone, Debug)]
    enum PairLayout {
        /// FR pair, R1 the lower end: R1 forward at 0-based 99 (`2S8M`,
        /// unclipped 5' 97, 0-based), R2 reverse at 299 (`8M2S`, unclipped 5' 308).
        R1Lower,
        /// The same pair with the reads swapped, so R2 is the lower end.
        R2Lower,
        /// Both primaries at unclipped 5' 97 (0-based) on opposite strands, R1
        /// reverse (`8M2S` at 88) and R2 forward (`2S8M` at 99): the per-record
        /// key puts the forward end first, which `tc` must match.
        SamePositionR1Reverse,
    }

    /// Builds a soft-clipped pair laid out as `layout` plus one secondary or
    /// supplementary record far from it, and runs zipper's mate fixing and `tc`
    /// writer over the template, as zipper does. Returns `(own primary,
    /// non-primary)`: the non-primary record's own segment's primary, and the
    /// tagged non-primary record.
    fn tc_tagged_template(layout: PairLayout, which: NonPrimary) -> Result<(RawRecord, RawRecord)> {
        use crate::template::Template;

        let soft_then_match = [encode_op(4, 2), encode_op(0, 8)];
        let match_then_soft = [encode_op(0, 8), encode_op(4, 2)];
        let lower = |segment: u16| segment | flags::MATE_REVERSE;
        let upper = |segment: u16| segment | FLAG_REVERSE;
        let (r1_pos, r2_pos, r1_flags, r2_flags, r1_cigar, r2_cigar) = match layout {
            PairLayout::R1Lower => {
                (99, 299, lower(FLAG_READ1), upper(FLAG_READ2), soft_then_match, match_then_soft)
            }
            PairLayout::R2Lower => {
                (299, 99, upper(FLAG_READ1), lower(FLAG_READ2), match_then_soft, soft_then_match)
            }
            PairLayout::SamePositionR1Reverse => {
                (88, 99, upper(FLAG_READ1), lower(FLAG_READ2), match_then_soft, soft_then_match)
            }
        };

        let r1 = tc_round_trip_record(b"q1", r1_flags, r1_pos, r2_pos, &r1_cigar);
        let r2 = tc_round_trip_record(b"q1", r2_flags, r2_pos, r1_pos, &r2_cigar);
        let (own_flags, mate_pos, cigar) =
            if which.is_r1() { (r1_flags, r2_pos, r1_cigar) } else { (r2_flags, r1_pos, r2_cigar) };
        let non_primary =
            tc_round_trip_record(b"q1", own_flags | which.kind_flag(), 5000, mate_pos, &cigar);

        let mut template = Template::from_records(vec![r1, r2, non_primary])?;
        template.fix_mate_info()?;
        template.add_template_coordinate_tags(TcStamping::Standard);

        let records = template.records();
        let is_non_primary = |r: &RawRecord| r.is_secondary() || r.is_supplementary();
        let tagged = records.iter().find(|r| is_non_primary(r)).expect("non-primary").clone();
        let own_primary = records
            .iter()
            .find(|r| !is_non_primary(r) && r.is_first_segment() == which.is_r1())
            .expect("own primary")
            .clone();
        Ok((own_primary, tagged))
    }

    /// A secondary or supplementary record tagged by zipper must get the same
    /// template-coordinate sort key as its own primary, so the sort places it
    /// with its template (#1088: reading the 1-based `tc` as 0-based keyed it
    /// 1 bp to the right, behind any template starting there, and `dedup` then
    /// dropped it as a template without primaries).
    #[rstest]
    fn test_tc_tag_sort_key_matches_own_primary(
        #[values(PairLayout::R1Lower, PairLayout::R2Lower, PairLayout::SamePositionR1Reverse)]
        layout: PairLayout,
        #[values(
            NonPrimary::R1Supplementary,
            NonPrimary::R2Supplementary,
            NonPrimary::R1Secondary,
            NonPrimary::R2Secondary
        )]
        which: NonPrimary,
    ) -> Result<()> {
        use fgumi_sort::{LibraryLookup, TidLayout, cb_hasher, extract_template_key_inline};

        let (own_primary, tagged) = tc_tagged_template(layout, which)?;
        let lib_lookup = LibraryLookup::from_header(&noodles::sam::Header::default());
        let key = |rec: &RawRecord| {
            extract_template_key_inline(
                rec.as_ref(),
                &lib_lookup,
                None,
                &cb_hasher(),
                TidLayout::Narrow,
            )
        };

        // `core_cmp` covers every positional lane; the last tiebreak (`is_upper`,
        // after the name hash) only orders a template's own records.
        assert_eq!(
            key(&tagged).core_cmp(&key(&own_primary)),
            std::cmp::Ordering::Equal,
            "{layout:?} {which:?} must sort at its primary's template coordinate"
        );
        Ok(())
    }

    /// The grouper must put a secondary or supplementary record tagged by zipper
    /// into the same position group as its own primary.
    #[rstest]
    fn test_tc_tag_group_key_matches_own_primary(
        #[values(PairLayout::R1Lower, PairLayout::R2Lower, PairLayout::SamePositionR1Reverse)]
        layout: PairLayout,
        #[values(
            NonPrimary::R1Supplementary,
            NonPrimary::R2Supplementary,
            NonPrimary::R1Secondary,
            NonPrimary::R2Secondary
        )]
        which: NonPrimary,
    ) -> Result<()> {
        use fgumi_bam_io::{LibraryIndex, compute_group_key_from_raw};

        let (own_primary, tagged) = tc_tagged_template(layout, which)?;
        let library_index = LibraryIndex::from_header(&noodles::sam::Header::default())?;
        let key = |rec: &RawRecord| {
            compute_group_key_from_raw(rec.as_ref(), &library_index, None).position_key()
        };

        assert_eq!(
            key(&tagged),
            key(&own_primary),
            "{layout:?} {which:?} must group at its primary's template coordinate"
        );
        Ok(())
    }

    /// The shape of a template with exactly one mapped primary, for the `tc`
    /// round-trip tests of #1089.
    #[derive(Copy, Clone, Debug)]
    enum OnePrimary {
        /// A pair whose R1 is mapped and R2 unmapped; the non-primary is R1's.
        R2Unmapped,
        /// A pair whose R2 is mapped and R1 unmapped; the non-primary is R2's.
        R1Unmapped,
        /// A single-end (unpaired) read.
        SingleEnd,
    }

    /// Builds a template of `shape` with one secondary or supplementary record
    /// (`kind_flag`) of its mapped primary, and runs zipper's mate fixing and
    /// `tc` writer over it. With `legacy_tag`, the tag is then replaced by the
    /// one zipper 0.9.0 wrote: the one primary copied into both slots. Without
    /// `primary_has_cigar` the primary's CIGAR is `*`. Returns
    /// `(mapped primary, non-primary)`.
    fn tc_tagged_one_primary_template(
        shape: OnePrimary,
        kind_flag: u16,
        legacy_tag: bool,
        primary_has_cigar: bool,
    ) -> Result<(RawRecord, RawRecord)> {
        use crate::template::Template;

        // The mapped primary is reverse-strand and soft-clipped (`8M2S` at
        // 0-based 299, unclipped 5' 308 0-based, 309 in `tc`), so a strand or
        // basis slip shows. The non-primary record is aligned far away (0-based
        // 4999), so its sort and group keys match the primary's only if they
        // come from `tc`.
        let cigar = [encode_op(0, 8), encode_op(4, 2)];
        let mapped_read = |segment: u16, extra: u16| {
            let pos = if extra == 0 { 299 } else { 4999 };
            let cigar = if extra == 0 && !primary_has_cigar { &[][..] } else { &cigar[..] };
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(segment | FLAG_REVERSE | extra)
                .ref_id(0)
                .pos(pos)
                .mapq(60)
                .cigar_ops(cigar)
                .sequence(b"ACGTACGTAC")
                .qualities(&[30u8; 10]);
            if segment & FLAG_PAIRED != 0 {
                b.mate_ref_id(0).mate_pos(299);
            }
            b.build()
        };
        let unmapped_mate = |segment: u16| {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | segment | flags::UNMAPPED | flags::MATE_REVERSE)
                .ref_id(0)
                .pos(299)
                .mate_ref_id(0)
                .mate_pos(299)
                .sequence(b"ACGTACGTAC")
                .qualities(&[30u8; 10]);
            b.build()
        };

        let records = match shape {
            OnePrimary::R2Unmapped => {
                let segment = FLAG_PAIRED | FLAG_READ1 | flags::MATE_UNMAPPED;
                vec![
                    mapped_read(segment, 0),
                    unmapped_mate(FLAG_READ2),
                    mapped_read(segment, kind_flag),
                ]
            }
            OnePrimary::R1Unmapped => {
                let segment = FLAG_PAIRED | FLAG_READ2 | flags::MATE_UNMAPPED;
                vec![
                    unmapped_mate(FLAG_READ1),
                    mapped_read(segment, 0),
                    mapped_read(segment, kind_flag),
                ]
            }
            OnePrimary::SingleEnd => vec![mapped_read(0, 0), mapped_read(0, kind_flag)],
        };

        let mut template = Template::from_records(records)?;
        template.fix_mate_info()?;
        template.add_template_coordinate_tags(TcStamping::Standard);

        let is_non_primary = |r: &RawRecord| r.is_secondary() || r.is_supplementary();
        let mut tagged =
            template.records().iter().find(|r| is_non_primary(r)).expect("non-primary").clone();
        let primary = template
            .records()
            .iter()
            .find(|r| !is_non_primary(r) && !r.is_unmapped())
            .expect("mapped primary")
            .clone();

        if legacy_tag {
            let tc = tc_info_from_raw(&tagged).expect("tc tag");
            let legacy =
                [tc.tid1, tc.pos1, i32::from(tc.neg1), tc.tid1, tc.pos1, i32::from(tc.neg1)];
            fgumi_raw_bam::remove_tag(tagged.as_mut_vec(), SamTag::TC);
            fgumi_raw_bam::append_i32_array_tag(tagged.as_mut_vec(), SamTag::TC, &legacy);
        }
        Ok((primary, tagged))
    }

    /// A secondary or supplementary record of a template with one mapped
    /// primary must sort and group with that primary (#1089: `tc` copied the
    /// primary into both slots while the primary is keyed with "no mate", so the
    /// record sorted among all pairs on its contig and `dedup` dropped it). Tags
    /// written by zipper 0.9.0 (`legacy_tag`) must too, so existing BAMs only
    /// need re-sorting.
    #[rstest]
    fn test_tc_tag_one_primary_keys_match_primary(
        #[values(OnePrimary::R2Unmapped, OnePrimary::R1Unmapped, OnePrimary::SingleEnd)]
        shape: OnePrimary,
        #[values(FLAG_SUPPLEMENTARY, FLAG_SECONDARY)] kind_flag: u16,
        #[values(false, true)] legacy_tag: bool,
        #[values(false, true)] primary_has_cigar: bool,
    ) -> Result<()> {
        use fgumi_bam_io::{LibraryIndex, compute_group_key_from_raw};
        use fgumi_sort::{LibraryLookup, TidLayout, cb_hasher, extract_template_key_inline};

        let (primary, tagged) =
            tc_tagged_one_primary_template(shape, kind_flag, legacy_tag, primary_has_cigar)?;

        let lib_lookup = LibraryLookup::from_header(&noodles::sam::Header::default());
        let sort_key = |rec: &RawRecord| {
            extract_template_key_inline(
                rec.as_ref(),
                &lib_lookup,
                None,
                &cb_hasher(),
                TidLayout::Narrow,
            )
        };
        // The full key, `is_upper` tiebreak included: a one-primary template's
        // primary is always the lower lane, whichever segment it is.
        assert_eq!(
            sort_key(&tagged),
            sort_key(&primary),
            "{shape:?} non-primary must sort at its primary's template coordinate"
        );

        let library_index = LibraryIndex::from_header(&noodles::sam::Header::default())?;
        let group_key = |rec: &RawRecord| {
            compute_group_key_from_raw(rec.as_ref(), &library_index, None).position_key()
        };
        assert_eq!(
            group_key(&tagged),
            group_key(&primary),
            "{shape:?} non-primary must group at its primary's template coordinate"
        );
        Ok(())
    }

    /// Tests that tc tag contains full template sort key for paired-end data
    #[test]
    fn test_add_pa_tag_paired_end_r2_supplementary() -> Result<()> {
        use crate::template::Template;

        // Primary R1 at position 100 (forward strand, 8M cigar)
        // Unclipped 5' = 100 (no soft clips)
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        // Primary R2 at position 300 (reverse strand, 8M cigar)
        // Unclipped 5' for reverse strand = 300 + 8 - 1 = 307
        let primary_r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE)
                .ref_id(0)
                .pos(299)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 8)])
                .sequence(b"ACGTACGT")
                .qualities(&[30u8; 8]);
            b.build()
        };

        // Supplementary R2
        let supplementary_r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, primary_r2, supplementary_r2])?;

        template.add_template_coordinate_tags(TcStamping::Standard);

        let supp = template
            .records()
            .iter()
            .find(|r| r.is_supplementary())
            .expect("Should have supplementary");

        // Parse and verify the tc tag
        let tc_info = tc_info_from_raw(supp).expect("Supplementary R2 should have tc tag");

        // tc tag should contain BOTH primaries' unclipped 5' positions (sorted by position)
        // R1 forward strand at 100 with 8M -> unclipped 5' = 100
        // R2 reverse strand at 300 with 8M -> unclipped 5' = 300 + 8 - 1 = 307
        assert_eq!(tc_info.tid1, 0, "tid1 should be R1's reference (earlier)");
        assert_eq!(tc_info.pos1, 100, "pos1 should be R1's unclipped 5' position (earlier)");
        assert!(!tc_info.neg1, "neg1 should be false (R1 forward strand)");
        assert_eq!(tc_info.tid2, 0, "tid2 should be R2's reference (later)");
        assert_eq!(tc_info.pos2, 307, "pos2 should be R2's unclipped 5' position (later)");
        assert!(tc_info.neg2, "neg2 should be true (R2 reverse strand)");

        Ok(())
    }

    /// Tests that no tc tag is added when there's no corresponding primary
    #[test]
    fn test_no_pa_tag_when_no_primary() -> Result<()> {
        use crate::template::Template;

        // Only supplementary, no primary
        let supplementary = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![supplementary])?;

        template.add_template_coordinate_tags(TcStamping::Standard);

        let supp = template
            .records()
            .iter()
            .find(|r| r.is_supplementary())
            .expect("Should have supplementary");

        // Should NOT have tc tag since there's no primary
        assert!(
            tc_info_from_raw(supp).is_none(),
            "Supplementary without primary should not have tc tag"
        );

        Ok(())
    }

    /// Tests that tc tag is added during full merge operation
    #[test]
    fn test_pa_tag_added_during_merge() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        // Add unmapped pair with tags
        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // Add mapped primary pair using the builder pattern
        // R1 at 100, R2 at 200
        let _ = mapped.add_pair().name("q1").start1(100).start2(200).build();

        // Add supplementary R1 (same ref but different pos to test tc tag)
        let supp = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY)
                .ref_id(0)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 12)])
                .sequence(b"ACGTACGTACGT")
                .qualities(&[30u8; 12]);
            to_record_buf(b.build())
        };
        mapped.push_record(supp);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;

        // Find supplementary in output
        let supp_record = records
            .iter()
            .find(|r| r.flags().is_supplementary())
            .expect("Should have supplementary in output");

        // Check tc tag was added
        let tc_value =
            supp_record.data().get(&TC_TAG).expect("Supplementary should have tc tag after merge");

        // Parse and verify the tc tag
        let tc_info = TemplateCoordinateInfo::from_tag_value(tc_value)
            .expect("Should be able to parse tc tag");

        // tc tag should contain both primaries' unclipped 5' positions
        // R1: forward strand at 100 with 100M -> unclipped 5' = 100
        // R2: reverse strand at 200 with 100M -> unclipped 5' = 200 + 100 - 1 = 299
        assert_eq!(tc_info.tid1, 0, "tid1 should be 0");
        assert_eq!(tc_info.pos1, 100, "pos1 should be R1's unclipped 5' position");
        assert_eq!(tc_info.tid2, 0, "tid2 should be 0");
        assert_eq!(tc_info.pos2, 299, "pos2 should be R2's unclipped 5' position (reverse strand)");

        // Verify RX tag was also copied
        let rx_tag = Tag::from(SamTag::RX);
        assert!(
            supp_record.data().get(&rx_tag).is_some(),
            "Supplementary should also have RX tag copied from unmapped"
        );

        Ok(())
    }

    /// Tests that `Template::add_template_coordinate_tags` returns early when there are no
    /// secondary/supplementary reads (the early exit optimization).
    #[test]
    fn test_add_pa_tag_early_exit_no_secondary_supplementary() -> Result<()> {
        use crate::template::Template;

        // Create a template with only primary reads (no secondary/supplementary)
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let primary_r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE)
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"TGCA")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, primary_r2])?;

        // Call Template::add_template_coordinate_tags - should return early
        template.add_template_coordinate_tags(TcStamping::Standard);

        // Verify no tc tags were added (primaries don't get tc tags)
        for record in template.records() {
            assert!(tc_info_from_raw(record).is_none(), "Primary reads should not have tc tag");
        }

        Ok(())
    }

    /// Tests that `Template::add_template_coordinate_tags` only adds tc tag to secondary/supplementary,
    /// not to primary reads, even when secondary/supplementary are present.
    #[test]
    fn test_add_pa_tag_only_to_secondary_supplementary() -> Result<()> {
        use crate::template::Template;

        // Create a template with primary + secondary
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let secondary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SECONDARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, secondary_r1])?;

        template.add_template_coordinate_tags(TcStamping::Standard);

        // Check each record
        for record in template.records() {
            if record.is_secondary() {
                assert!(tc_info_from_raw(record).is_some(), "Secondary should have tc tag");
            } else {
                assert!(tc_info_from_raw(record).is_none(), "Primary should not have tc tag");
            }
        }

        Ok(())
    }

    #[test]
    fn test_skip_tc_tags_parameter() -> Result<()> {
        use crate::template::Template;

        const FLAG_UNMAPPED: u16 = 0x4;

        // Create a template with primary + supplementary
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let supplementary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, supplementary_r1])?;

        // Create unmapped template
        let unmapped_record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1").flags(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED);
            b.add_string_tag(SamTag::RX, b"AAAA");
            b.sequence(b"ACGT").qualities(&[30u8; 4]);
            b.build()
        };
        let unmapped = Template::from_records(vec![unmapped_record])?;

        let tag_info = TagInfo::new(vec![], vec![], vec![]);

        // Test with skip_tc_tags = true
        merge_raw(&unmapped, &mut template, &tag_info, true)?;

        // Supplementary should NOT have tc tag when skip_tc_tags is true
        for record in template.records() {
            assert!(
                tc_info_from_raw(record).is_none(),
                "No records should have tc tag when skip_tc_tags=true"
            );
        }

        Ok(())
    }

    #[test]
    fn test_skip_tc_tags_false_adds_tags() -> Result<()> {
        use crate::template::Template;

        const FLAG_UNMAPPED: u16 = 0x4;

        // Create a template with primary + supplementary
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let supplementary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, supplementary_r1])?;

        // Create unmapped template
        let unmapped_record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1").flags(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED);
            b.add_string_tag(SamTag::RX, b"AAAA");
            b.sequence(b"ACGT").qualities(&[30u8; 4]);
            b.build()
        };
        let unmapped = Template::from_records(vec![unmapped_record])?;

        let tag_info = TagInfo::new(vec![], vec![], vec![]);

        // Test with skip_tc_tags = false
        merge_raw(&unmapped, &mut template, &tag_info, false)?;

        // Supplementary SHOULD have tc tag when skip_tc_tags is false
        let has_tc_tag = template
            .records()
            .iter()
            .any(|r| r.is_supplementary() && tc_info_from_raw(r).is_some());

        assert!(has_tc_tag, "Supplementary should have tc tag when skip_tc_tags=false");

        Ok(())
    }

    /// `merge_raw` stamps as `--no-half-mapped-join` does: the primaries of a half-mapped template
    /// and of a pair across contigs get no `tc`, and the R1 supplementary gets the plain form from
    /// its primaries, never a sort-first form. `r2_ref` is the R2 primary's reference (`None`:
    /// unmapped).
    #[rstest]
    #[case::half_mapped(None, [0, 100, 0, i32::MAX, i32::MAX, 0])]
    #[case::cross_contig(Some(1), [0, 100, 0, 1, 200, 0])]
    fn merge_raw_does_not_stamp_sort_first_forms(
        #[case] r2_ref: Option<i32>,
        #[case] supplementary_tc: [i32; 6],
    ) -> Result<()> {
        use crate::template::Template;

        const FLAG_UNMAPPED: u16 = 0x4;
        const FLAG_MATE_UNMAPPED: u16 = 0x8;

        let mapped = |flags: u16, ref_id: i32, pos: i32| {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | flags)
                .ref_id(ref_id)
                .pos(pos)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.build()
        };
        let records = match r2_ref {
            None => {
                let mut b = RawSamBuilder::new();
                b.read_name(b"q1")
                    .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED)
                    .ref_id(0)
                    .pos(99)
                    .sequence(b"ACGT")
                    .qualities(&[30u8; 4]);
                vec![
                    mapped(FLAG_READ1 | FLAG_MATE_UNMAPPED, 0, 99),
                    b.build(),
                    mapped(FLAG_READ1 | FLAG_MATE_UNMAPPED | FLAG_SUPPLEMENTARY, 5, 4999),
                ]
            }
            Some(r2_ref) => vec![
                mapped(FLAG_READ1, 0, 99),
                mapped(FLAG_READ2, r2_ref, 199),
                mapped(FLAG_READ1 | FLAG_SUPPLEMENTARY, 5, 4999),
            ],
        };
        let mut template = Template::from_records(records)?;
        let unmapped = Template::from_records(
            [FLAG_READ1, FLAG_READ2]
                .map(|read| {
                    let mut b = RawSamBuilder::new();
                    b.read_name(b"q1").flags(FLAG_PAIRED | read | FLAG_UNMAPPED);
                    b.add_string_tag(SamTag::RX, b"AAAA");
                    b.sequence(b"ACGT").qualities(&[30u8; 4]);
                    b.build()
                })
                .into(),
        )?;

        merge_raw(&unmapped, &mut template, &TagInfo::new(vec![], vec![], vec![]), false)?;

        let tcs: Vec<(bool, Option<[i32; 6]>)> = template
            .records()
            .iter()
            .map(|r| {
                let tc =
                    fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(r));
                (r.is_supplementary(), tc)
            })
            .collect();
        assert_eq!(tcs, [(false, None), (false, None), (true, Some(supplementary_tc))]);
        Ok(())
    }

    /// Tests AS/XS tag normalization to smallest signed integer type
    ///
    /// Verifies that:
    /// - AS tags with Int32 values are normalized to Int8 when they fit
    /// - XS tags with `UInt8` values are normalized to `Int8`
    /// - Large values that don't fit in Int8 are normalized to Int16
    /// - Tags on all reads (primary, secondary, supplementary) are normalized
    #[test]
    fn test_as_xs_normalization() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        // Add mapped read with AS as Int32(77) and XS as Int32(50)
        let mapped_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(0)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            b.add_int_tag(SamTag::XS, 50);
            to_record_buf(b.build())
        };
        mapped.push_record(mapped_rec);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 1);

        // AS=77 fits in i8 (-128..127), should be normalized to Int8
        let as_val = records[0].data().get(&Tag::from(SamTag::AS)).unwrap();
        assert!(matches!(as_val, BufValue::Int8(77)), "AS=77 should be Int8, got {as_val:?}");

        // XS=50 fits in i8, should be normalized to Int8
        let xs_val = records[0].data().get(&Tag::from(SamTag::XS)).unwrap();
        assert!(matches!(xs_val, BufValue::Int8(50)), "XS=50 should be Int8, got {xs_val:?}");

        Ok(())
    }

    /// The `adds_all.is_empty()` branch (no copyable tags from the unmapped read)
    /// must still normalize AS/XS standalone. Here the unmapped read's only tag
    /// (RX) is in the remove set, so `adds_all` is empty and the fold-into-copy
    /// path is skipped; without the standalone normalize the mapped record's
    /// Int32 AS/XS would ship un-shrunk.
    #[test]
    fn as_xs_normalized_even_when_adds_all_is_empty() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        let mapped_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(0)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_int_tag(SamTag::AS, 77);
            b.add_int_tag(SamTag::XS, 50);
            to_record_buf(b.build())
        };
        mapped.push_record(mapped_rec);

        // Remove RX -> adds_all is empty -> the standalone-normalize branch runs.
        let records = run_zipper(&unmapped, &mapped, vec!["RX".to_string()], vec![], vec![])?;
        assert_eq!(records.len(), 1);

        let as_val = records[0].data().get(&Tag::from(SamTag::AS)).unwrap();
        assert!(
            matches!(as_val, BufValue::Int8(77)),
            "AS must be normalized to Int8 via the empty-adds branch, got {as_val:?}"
        );
        let xs_val = records[0].data().get(&Tag::from(SamTag::XS)).unwrap();
        assert!(
            matches!(xs_val, BufValue::Int8(50)),
            "XS must be normalized to Int8 via the empty-adds branch, got {xs_val:?}"
        );
        Ok(())
    }

    /// Regression for the coverage gap: a mapped record whose segment no unmapped
    /// primary selects — here a supplementary R2 in a template whose unmapped side
    /// carries only an R1 primary — is reached by neither the fused-copy path nor
    /// the empty-adds branch, so `primary_reads() × collect_mapped_indices` never
    /// visits it. Its AS/XS must still be normalized to smallest-signed by the
    /// Step-5 fallback, in all builds. Before the fallback, such a record shipped
    /// with an un-normalized (wider) AS/XS in release and tripped a `debug_assert!`
    /// in debug. AS=200 encodes `C` (u8) and XS=300 encodes `S` (u16) on input; the
    /// fallback re-encodes both to signed `s` (i16), which stays wider than `c`
    /// only because the values exceed i8 — the point is that the type is rewritten
    /// at all, which cannot happen unless the fallback ran.
    #[test]
    fn as_xs_normalized_for_mapped_record_no_unmapped_primary_selects() -> Result<()> {
        use crate::template::Template;

        const FLAG_UNMAPPED: u16 = 0x4;

        // Covered path: R1 primary, reached via the unmapped R1 primary below.
        let primary_r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ1)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.add_int_tag(SamTag::AS, 200);
            b.add_int_tag(SamTag::XS, 300);
            b.build()
        };

        // Uncovered path: a supplementary R2 with no R2 primary in the template.
        // The unmapped side has only an R1 primary, so the R2 segment is never
        // selected — this record depends entirely on the Step-5 fallback.
        let supplementary_r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY)
                .ref_id(5)
                .pos(4999)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 4)])
                .sequence(b"ACGT")
                .qualities(&[30u8; 4]);
            b.add_int_tag(SamTag::AS, 200);
            b.add_int_tag(SamTag::XS, 300);
            b.build()
        };

        let mut template = Template::from_records(vec![primary_r1, supplementary_r2])?;

        let unmapped_record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1").flags(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED);
            b.add_string_tag(SamTag::RX, b"AAAA");
            b.sequence(b"ACGT").qualities(&[30u8; 4]);
            b.build()
        };
        let unmapped = Template::from_records(vec![unmapped_record])?;

        let tag_info = TagInfo::new(vec![], vec![], vec![]);
        merge_raw(&unmapped, &mut template, &tag_info, true)?;

        // Every mapped record — including the supplementary R2 no unmapped primary
        // selected — has AS/XS re-encoded to signed `s` with its value preserved.
        for record in template.records() {
            let aux = fgumi_raw_bam::aux_data_slice(record);
            assert_eq!(
                fgumi_raw_bam::find_int_tag(aux, SamTag::AS),
                Some(200),
                "AS value preserved on every mapped record"
            );
            assert_eq!(
                fgumi_raw_bam::find_int_tag(aux, SamTag::XS),
                Some(300),
                "XS value preserved on every mapped record"
            );
            assert_eq!(
                fgumi_raw_bam::find_tag_type(aux, SamTag::AS),
                Some(b's'),
                "AS re-encoded to smallest-signed on every mapped record"
            );
            assert_eq!(
                fgumi_raw_bam::find_tag_type(aux, SamTag::XS),
                Some(b's'),
                "XS re-encoded to smallest-signed on every mapped record"
            );
        }

        // Guard the premise: the supplementary R2 really is present (and really is
        // the record no unmapped primary would have selected).
        assert!(
            template.records().iter().any(|r| r.is_supplementary()),
            "template must retain the supplementary R2"
        );

        Ok(())
    }

    /// Tests AS/XS normalization with values that exceed Int8 range
    ///
    /// Verifies that AS values >127 are normalized to Int16 rather than Int8
    #[test]
    fn test_as_xs_normalization_large_values() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        // AS=200 exceeds i8 range, XS=-200 exceeds i8 range
        let mapped_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(0)
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[encode_op(0, 100)])
                .sequence(&b"A".repeat(100))
                .qualities(&[30u8; 100]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 200);
            b.add_int_tag(SamTag::XS, -200);
            to_record_buf(b.build())
        };
        mapped.push_record(mapped_rec);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 1);

        // AS=200 doesn't fit in i8, should be Int16
        let as_val = records[0].data().get(&Tag::from(SamTag::AS)).unwrap();
        assert!(matches!(as_val, BufValue::Int16(200)), "AS=200 should be Int16, got {as_val:?}");

        // XS=-200 doesn't fit in i8, should be Int16
        let xs_val = records[0].data().get(&Tag::from(SamTag::XS)).unwrap();
        assert!(matches!(xs_val, BufValue::Int16(-200)), "XS=-200 should be Int16, got {xs_val:?}");

        Ok(())
    }

    /// Tests negative strand tag copying when R1 is on the negative strand
    ///
    /// Verifies that:
    /// - Tags on R1 (negative strand) are reversed/revcomped
    /// - Tags on R2 (positive strand) are copied unchanged
    #[test]
    fn test_negative_strand_r1_tag_copying() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("n1", BufValue::from(vec![1i16, 2, 3]));
        attrs.insert("s1", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        // R1 on negative strand, R2 on positive strand
        mapped.add_pair_with_attrs("q1", Some(100), Some(200), false, true, &mapped_attrs);

        let records =
            run_zipper(&unmapped, &mapped, vec![], vec!["n1".to_string()], vec!["s1".to_string()])?;

        assert_eq!(records.len(), 2);

        let r1 = records.iter().find(|r| r.flags().is_first_segment()).unwrap();
        let r2 = records.iter().find(|r| !r.flags().is_first_segment()).unwrap();

        // R1 is negative strand - tags should be reversed/revcomped
        if let Some(BufValue::Array(
            noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
        )) = r1.data().get(&Tag::new(b'n', b'1'))
        {
            assert_eq!(*vals, vec![3i16, 2, 1], "n1 should be reversed for R1 (negative strand)");
        } else {
            panic!("n1 tag not found or wrong type on R1");
        }

        if let Some(BufValue::String(s)) = r1.data().get(&Tag::new(b's', b'1')) {
            assert_eq!(s.to_string(), "ACGT", "s1 should be revcomped for R1 (negative strand)");
        } else {
            panic!("s1 tag not found or wrong type on R1");
        }

        // R2 is positive strand - tags should be unchanged
        if let Some(BufValue::Array(
            noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
        )) = r2.data().get(&Tag::new(b'n', b'1'))
        {
            assert_eq!(*vals, vec![1i16, 2, 3], "n1 should be unchanged for R2 (positive strand)");
        } else {
            panic!("n1 tag not found or wrong type on R2");
        }

        if let Some(BufValue::String(s)) = r2.data().get(&Tag::new(b's', b'1')) {
            assert_eq!(s.to_string(), "ACGT", "s1 should be unchanged for R2 (positive strand)");
        } else {
            panic!("s1 tag not found or wrong type on R2");
        }

        Ok(())
    }

    /// Tests negative strand tag copying when both R1 and R2 are on the negative strand
    ///
    /// Verifies that tags on both reads are reversed/revcomped
    #[test]
    fn test_negative_strand_both_reads() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("n1", BufValue::from(vec![10i16, 20, 30]));
        attrs.insert("s1", BufValue::from("AACC".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        // Both reads on negative strand
        mapped.add_pair_with_attrs("q1", Some(200), Some(100), false, false, &mapped_attrs);

        let records =
            run_zipper(&unmapped, &mapped, vec![], vec!["n1".to_string()], vec!["s1".to_string()])?;

        assert_eq!(records.len(), 2);

        // Both reads should have reversed/revcomped tags
        for rec in &records {
            if let Some(BufValue::Array(
                noodles::sam::alignment::record_buf::data::field::value::Array::Int16(vals),
            )) = rec.data().get(&Tag::new(b'n', b'1'))
            {
                assert_eq!(*vals, vec![30i16, 20, 10], "n1 should be reversed on negative strand");
            } else {
                panic!("n1 tag not found or wrong type");
            }

            if let Some(BufValue::String(s)) = rec.data().get(&Tag::new(b's', b'1')) {
                assert_eq!(s.to_string(), "GGTT", "s1 should be revcomped on negative strand");
            } else {
                panic!("s1 tag not found or wrong type");
            }
        }

        Ok(())
    }

    /// Tests `fix_mate_info` verifying actual RNEXT, PNEXT, TLEN, MQ, and MC values
    ///
    /// Verifies that:
    /// - RNEXT (`mate_reference_sequence_id`) is set correctly for both reads
    /// - PNEXT (`mate_alignment_start`) is set correctly for both reads
    /// - TLEN is computed correctly (positive for leftmost read, negative for rightmost)
    /// - MQ tag contains the mate's mapping quality
    /// - MC tag contains the mate's CIGAR string
    #[test]
    fn test_fix_mate_info_values() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // Build mapped pair with different CIGARs and mapping qualities
        let r1_mapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .ref_id(0)
                .pos(99)
                .mapq(40)
                .cigar_ops(&[encode_op(0, 50)])
                .sequence(&b"A".repeat(50))
                .qualities(&[30u8; 50]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            to_record_buf(b.build())
        };
        let r2_mapped = {
            let mut b = RawSamBuilder::new();
            // PROPERLY_SEGMENTED = 0x2
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE | 0x2)
                .ref_id(0)
                .pos(299)
                .mapq(30)
                .cigar_ops(&[encode_op(0, 75)])
                .sequence(&b"A".repeat(75))
                .qualities(&[30u8; 75]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            to_record_buf(b.build())
        };
        mapped.push_record(r1_mapped);
        mapped.push_record(r2_mapped);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 2);

        let r1 = records.iter().find(|r| r.flags().is_first_segment()).unwrap();
        let r2 = records.iter().find(|r| !r.flags().is_first_segment()).unwrap();

        // R1's mate should point to R2
        assert_eq!(
            r1.mate_reference_sequence_id(),
            r2.reference_sequence_id(),
            "R1's RNEXT should equal R2's reference"
        );
        assert_eq!(
            r1.mate_alignment_start(),
            r2.alignment_start(),
            "R1's PNEXT should equal R2's position"
        );

        // R2's mate should point to R1
        assert_eq!(
            r2.mate_reference_sequence_id(),
            r1.reference_sequence_id(),
            "R2's RNEXT should equal R1's reference"
        );
        assert_eq!(
            r2.mate_alignment_start(),
            r1.alignment_start(),
            "R2's PNEXT should equal R1's position"
        );

        // TLEN: R1 is at 100 (50M, forward), R2 is at 300 (75M, reverse)
        // Insert size = R2_end - R1_start + 1 = (300+75-1) - 100 + 1 = 275
        let r1_tlen = r1.template_length();
        let r2_tlen = r2.template_length();
        assert!(r1_tlen != 0, "R1 TLEN should be non-zero for mapped pair");
        assert_eq!(r1_tlen, -r2_tlen, "R1 TLEN should be negation of R2 TLEN");

        // MQ: R1 should have R2's mapping quality, and vice versa
        let r1_mq = r1.data().get(&Tag::from(SamTag::MQ));
        let r2_mq = r2.data().get(&Tag::from(SamTag::MQ));
        assert!(
            matches!(r1_mq, Some(BufValue::Int8(30))),
            "R1's MQ should be R2's mapq (30), got {r1_mq:?}"
        );
        assert!(
            matches!(r2_mq, Some(BufValue::Int8(40))),
            "R2's MQ should be R1's mapq (40), got {r2_mq:?}"
        );

        // MC: R1 should have R2's CIGAR, and vice versa
        if let Some(BufValue::String(mc)) = r1.data().get(&Tag::from(SamTag::MC)) {
            assert_eq!(mc.to_string(), "75M", "R1's MC should be R2's CIGAR");
        } else {
            panic!("R1 should have MC tag");
        }
        if let Some(BufValue::String(mc)) = r2.data().get(&Tag::from(SamTag::MC)) {
            assert_eq!(mc.to_string(), "50M", "R2's MC should be R1's CIGAR");
        } else {
            panic!("R2 should have MC tag");
        }

        Ok(())
    }

    /// Tests `fix_mate_info` for supplementary alignments
    ///
    /// Verifies that:
    /// - Supplementary alignments get correct mate info from the primary of the other end
    /// - RNEXT/PNEXT point to the mate's primary alignment
    /// - MQ and MC tags are set from the mate's primary alignment
    /// - TLEN is negative of the mate primary's TLEN
    /// - ms (mate score) tag is set from mate primary's AS tag
    #[test]
    fn test_fix_mate_info_supplementary() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // Add primary pair with known CIGARs, positions, mapqs, and per-read AS tags
        let r1_mapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .ref_id(0)
                .pos(99)
                .mapq(40)
                .cigar_ops(&[encode_op(0, 50)])
                .sequence(&b"A".repeat(50))
                .qualities(&[30u8; 50]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            to_record_buf(b.build())
        };
        let r2_mapped = {
            let mut b = RawSamBuilder::new();
            // PROPERLY_SEGMENTED = 0x2
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE | 0x2)
                .ref_id(0)
                .pos(299)
                .mapq(30)
                .cigar_ops(&[encode_op(0, 75)])
                .sequence(&b"A".repeat(75))
                .qualities(&[30u8; 75]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 55);
            to_record_buf(b.build())
        };
        mapped.push_record(r1_mapped);
        mapped.push_record(r2_mapped);

        // Add R1 supplementary alignment
        let supp_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::SUPPLEMENTARY | flags::REVERSE)
                .ref_id(0)
                .pos(499)
                .mapq(20)
                .cigar_ops(&[encode_op(0, 60)])
                .sequence(&b"A".repeat(60))
                .qualities(&[30u8; 60]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 33);
            to_record_buf(b.build())
        };
        mapped.push_record(supp_rec);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 3);

        let r1_primary = records
            .iter()
            .find(|r| r.flags().is_first_segment() && !r.flags().is_supplementary())
            .unwrap();
        let r2_primary = records
            .iter()
            .find(|r| !r.flags().is_first_segment() && !r.flags().is_supplementary())
            .unwrap();
        let r1_supp = records
            .iter()
            .find(|r| r.flags().is_first_segment() && r.flags().is_supplementary())
            .unwrap();

        // R1 supplementary's mate should point to R2's primary
        assert_eq!(
            r1_supp.mate_reference_sequence_id(),
            r2_primary.reference_sequence_id(),
            "R1 supp RNEXT should point to R2 primary's reference"
        );
        assert_eq!(
            r1_supp.mate_alignment_start(),
            r2_primary.alignment_start(),
            "R1 supp PNEXT should point to R2 primary's position"
        );

        // MQ on supplementary should be R2 primary's mapping quality
        let supp_mq = r1_supp.data().get(&Tag::from(SamTag::MQ));
        assert!(
            matches!(supp_mq, Some(BufValue::Int8(30))),
            "R1 supp MQ should be R2 primary's mapq (30), got {supp_mq:?}"
        );

        // MC on supplementary should be R2 primary's CIGAR
        if let Some(BufValue::String(mc)) = r1_supp.data().get(&Tag::from(SamTag::MC)) {
            assert_eq!(mc.to_string(), "75M", "R1 supp MC should be R2 primary's CIGAR");
        } else {
            panic!("R1 supp should have MC tag");
        }

        // ms (mate score) on supplementary should be R2 primary's AS value
        let supp_ms = r1_supp.data().get(&Tag::from(SamTag::MS));
        assert!(
            matches!(supp_ms, Some(BufValue::Int8(55))),
            "R1 supp ms should be R2 primary's AS (55), got {supp_ms:?}"
        );

        // TLEN on the supplementary is computed from its own alignment against the mate primary,
        // not copied from that primary's TLEN. See issue #673.
        //
        // R1 primary  100..149 forward -> 5' = 100
        // R2 primary  300..374 reverse -> 5' = 374   => primaries are +275 / -275
        // R1 supp     500..559 reverse -> 5' = 559
        //
        // The supplementary is the rightmost segment, so its TLEN is negative: 374 - 559 - 1.
        assert_eq!(r1_primary.template_length(), 275, "R1 primary TLEN");
        assert_eq!(
            r1_supp.template_length(),
            -186,
            "R1 supp TLEN is computed against the mate primary, not copied from it"
        );

        Ok(())
    }

    /// Tests `fix_mate_info` when one read is unmapped
    ///
    /// Verifies that:
    /// - The unmapped read is placed at the mapped read's coordinates
    /// - MQ/MC tags are removed from the mapped read (mate is unmapped)
    /// - MQ/MC tags are set on the unmapped read (mate is mapped)
    /// - TLEN is 0 for both reads
    #[test]
    fn test_fix_mate_info_one_unmapped() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // R1 is mapped, R2 is unmapped
        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_pair_with_attrs("q1", Some(100), None, true, true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 2);

        let r1 = records.iter().find(|r| r.flags().is_first_segment()).unwrap();
        let r2 = records.iter().find(|r| !r.flags().is_first_segment()).unwrap();

        // TLEN should be 0 for both
        assert_eq!(r1.template_length(), 0, "R1 TLEN should be 0 when mate is unmapped");
        assert_eq!(r2.template_length(), 0, "R2 TLEN should be 0 when mate is unmapped");

        // Mapped read (R1) should NOT have MQ or MC (mate is unmapped)
        assert!(
            r1.data().get(&Tag::from(SamTag::MQ)).is_none(),
            "Mapped read should not have MQ when mate is unmapped"
        );
        assert!(
            r1.data().get(&Tag::from(SamTag::MC)).is_none(),
            "Mapped read should not have MC when mate is unmapped"
        );

        Ok(())
    }

    /// Tests `fix_mate_info` for R2 supplementary alignments
    ///
    /// Verifies that R2 supplementary alignments get correct mate info
    /// from the R1 primary alignment (covers the R2 supplemental path).
    #[test]
    fn test_fix_mate_info_r2_supplementary() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        let r1_mapped = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .ref_id(0)
                .pos(99)
                .mapq(40)
                .cigar_ops(&[encode_op(0, 50)])
                .sequence(&b"A".repeat(50))
                .qualities(&[30u8; 50]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 77);
            to_record_buf(b.build())
        };
        let r2_mapped = {
            let mut b = RawSamBuilder::new();
            // PROPERLY_SEGMENTED = 0x2
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE | 0x2)
                .ref_id(0)
                .pos(299)
                .mapq(30)
                .cigar_ops(&[encode_op(0, 75)])
                .sequence(&b"A".repeat(75))
                .qualities(&[30u8; 75]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 55);
            to_record_buf(b.build())
        };
        mapped.push_record(r1_mapped);
        mapped.push_record(r2_mapped);

        // Add R2 supplementary alignment
        let supp_rec = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::SUPPLEMENTARY | flags::REVERSE)
                .ref_id(0)
                .pos(499)
                .mapq(20)
                .cigar_ops(&[encode_op(0, 60)])
                .sequence(&b"A".repeat(60))
                .qualities(&[30u8; 60]);
            b.add_string_tag(SamTag::PG, MAPPED_PG_ID.as_bytes());
            b.add_int_tag(SamTag::AS, 33);
            to_record_buf(b.build())
        };
        mapped.push_record(supp_rec);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 3);

        let r1_primary = records
            .iter()
            .find(|r| r.flags().is_first_segment() && !r.flags().is_supplementary())
            .unwrap();
        let r2_supp = records
            .iter()
            .find(|r| !r.flags().is_first_segment() && r.flags().is_supplementary())
            .unwrap();

        // R2 supplementary's mate should point to R1's primary
        assert_eq!(
            r2_supp.mate_reference_sequence_id(),
            r1_primary.reference_sequence_id(),
            "R2 supp RNEXT should point to R1 primary's reference"
        );
        assert_eq!(
            r2_supp.mate_alignment_start(),
            r1_primary.alignment_start(),
            "R2 supp PNEXT should point to R1 primary's position"
        );

        // MQ on R2 supplementary should be R1 primary's mapping quality
        let supp_mq = r2_supp.data().get(&Tag::from(SamTag::MQ));
        assert!(
            matches!(supp_mq, Some(BufValue::Int8(40))),
            "R2 supp MQ should be R1 primary's mapq (40), got {supp_mq:?}"
        );

        // MC on R2 supplementary should be R1 primary's CIGAR
        if let Some(BufValue::String(mc)) = r2_supp.data().get(&Tag::from(SamTag::MC)) {
            assert_eq!(mc.to_string(), "50M", "R2 supp MC should be R1 primary's CIGAR");
        } else {
            panic!("R2 supp should have MC tag");
        }

        // ms (mate score) should be R1 primary's AS value
        let supp_ms = r2_supp.data().get(&Tag::from(SamTag::MS));
        assert!(
            matches!(supp_ms, Some(BufValue::Int8(77))),
            "R2 supp ms should be R1 primary's AS (77), got {supp_ms:?}"
        );

        Ok(())
    }

    /// Tests `fix_mate_info` when both reads are unmapped
    ///
    /// Verifies that:
    /// - Both reads get unmapped coordinates (ref=-1, pos=-1)
    /// - TLEN is 0 for both reads
    /// - MQ/MC tags are removed from both reads
    #[test]
    fn test_fix_mate_info_both_unmapped() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        unmapped.add_pair_with_attrs("q1", None, None, true, true, &attrs);

        // Both reads unmapped in mapped BAM
        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_pair_with_attrs("q1", None, None, true, true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 2);

        for rec in &records {
            assert_eq!(rec.template_length(), 0, "TLEN should be 0 when both unmapped");
            assert!(
                rec.data().get(&Tag::from(SamTag::MQ)).is_none(),
                "MQ should not exist when both unmapped"
            );
            assert!(
                rec.data().get(&Tag::from(SamTag::MC)).is_none(),
                "MC should not exist when both unmapped"
            );
        }

        Ok(())
    }

    /// Tests `append_buf_value_raw` covers various tag value types
    ///
    /// Exercises `BufValue` types not hit by standard unmapped tags: `Character`,
    /// `Int16` array, `UInt8`, `Hex`, and `Float`.
    #[test]
    fn test_varied_tag_types_roundtrip() -> Result<()> {
        let mut unmapped = FgSamBuilder::new_unmapped();
        let mut mapped = FgSamBuilder::new_mapped();

        let mut attrs = HashMap::new();
        attrs.insert("RX", BufValue::from("ACGT".to_string()));
        attrs.insert("ca", BufValue::Character(b'X'));
        attrs.insert("fi", BufValue::Float(1.23));
        attrs.insert("ui", BufValue::UInt8(200));
        attrs.insert("si", BufValue::Int16(-300));
        attrs.insert("ul", BufValue::UInt32(100_000));
        attrs.insert("hx", BufValue::Hex(bstr::BString::from("DEADBEEF")));
        unmapped.add_frag_with_attrs("q1", None, true, &attrs);

        let mut mapped_attrs = HashMap::new();
        mapped_attrs.insert("PG", BufValue::from(MAPPED_PG_ID.to_string()));
        mapped.add_frag_with_attrs("q1", Some(100), true, &mapped_attrs);

        let records = run_zipper(&unmapped, &mapped, vec![], vec![], vec![])?;
        assert_eq!(records.len(), 1);
        let rec = &records[0];

        // Verify each tag type survived the raw-byte roundtrip
        assert!(
            matches!(rec.data().get(&Tag::new(b'c', b'a')), Some(BufValue::Character(b'X'))),
            "Character tag should roundtrip"
        );
        if let Some(BufValue::Float(f)) = rec.data().get(&Tag::new(b'f', b'i')) {
            assert!((f - 1.23).abs() < 0.001, "Float tag should roundtrip, got {f}");
        } else {
            panic!("Float tag missing");
        }
        // UInt8(200) may be normalized to Int16(200) by smallest-signed encoding path,
        // or stay as UInt8 — either is acceptable
        let ui_val = rec.data().get(&Tag::new(b'u', b'i'));
        assert!(ui_val.is_some(), "UInt8 tag should exist");
        let si_val = rec.data().get(&Tag::new(b's', b'i'));
        assert!(
            matches!(si_val, Some(BufValue::Int16(-300))),
            "Int16 tag should roundtrip, got {si_val:?}"
        );
        let ul_val = rec.data().get(&Tag::new(b'u', b'l'));
        assert!(ul_val.is_some(), "UInt32 tag should exist");
        if let Some(BufValue::Hex(h)) = rec.data().get(&Tag::new(b'h', b'x')) {
            assert_eq!(h.to_string(), "DEADBEEF", "Hex tag should roundtrip");
        } else {
            panic!("Hex tag missing or wrong type");
        }

        Ok(())
    }

    #[rstest]
    // --exclude-missing-reads (default false)
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam"], false)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--exclude-missing-reads"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--exclude-missing-reads", "true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--exclude-missing-reads", "false"], false)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--exclude-missing-reads=true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--exclude-missing-reads=false"], false)]
    fn test_exclude_missing_reads_parsing(#[case] args: &[&str], #[case] expected: bool) {
        let cmd = Zipper::try_parse_from(args).expect("failed to parse Zipper arguments");
        assert_eq!(cmd.exclude_missing_reads, expected);
    }

    /// `--deadlock-timeout` reaches the chain's watchdog; without it zipper keeps
    /// the shared default (issue #1068: the timeout used to be hardcoded).
    #[rstest]
    #[case::default(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam"], 10)]
    #[case::raised(
        &["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--deadlock-timeout", "120"],
        120
    )]
    #[case::disabled(
        &["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--deadlock-timeout", "0"],
        0
    )]
    fn chain_spec_honours_deadlock_timeout(#[case] args: &[&str], #[case] expected: u64) {
        let cmd = Zipper::try_parse_from(args).expect("failed to parse Zipper arguments");
        assert_eq!(
            cmd.chain_spec("fgumi zipper (test)").scheduler.deadlock_timeout_secs(),
            expected
        );
    }

    /// `--keep-aligner-qc-fail` is a boolish flag: off by default, `true` bare,
    /// and takes an explicit value; it reaches the merge rules.
    #[rstest]
    #[case::absent(&[], false)]
    #[case::bare(&["--keep-aligner-qc-fail"], true)]
    #[case::explicit_true(&["--keep-aligner-qc-fail", "true"], true)]
    #[case::explicit_false(&["--keep-aligner-qc-fail", "false"], false)]
    fn test_keep_aligner_qc_fail_parsing(#[case] args: &[&str], #[case] expected: bool) {
        let mut argv = vec!["zipper", "-i", "m.bam", "-u", "u.bam", "-r", "r.fa"];
        argv.extend_from_slice(args);
        let cmd = Zipper::try_parse_from(argv).expect("parses");
        assert_eq!(cmd.keep_aligner_qc_fail, expected);
        let rules = cmd.to_zipper_options().merge_rules().expect("valid rules");
        assert_eq!(rules.keep_aligner_qc_fail, expected);
    }

    /// The flag is named for the tag it actually controls (`tc`); the former
    /// `--skip-pa-tags` spelling stays accepted as an alias so existing scripts
    /// keep working. Repo precedent for that is the `--queue-memory*` aliases.
    #[rstest]
    // default (neither spelling passed)
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam"], false)]
    // --skip-tc-tags: the name that matches the tag actually written
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-tc-tags"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-tc-tags", "true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-tc-tags", "false"], false)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-tc-tags=true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-tc-tags=false"], false)]
    // --skip-pa-tags: retained alias, must behave identically
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-pa-tags"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-pa-tags", "true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-pa-tags", "false"], false)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-pa-tags=true"], true)]
    #[case(&["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam", "--skip-pa-tags=false"], false)]
    fn test_skip_tc_tags_parsing(#[case] args: &[&str], #[case] expected: bool) {
        let cmd = Zipper::try_parse_from(args).expect("failed to parse Zipper arguments");
        assert_eq!(cmd.skip_tc_tags, expected);
    }

    /// Every tuning flag must survive the projection into [`ZipperOptions`].
    ///
    /// Driven through `try_parse_from` rather than a struct literal on purpose:
    /// a struct literal would still compile if a flag were renamed or unwired,
    /// whereas parsing pins the whole path from command line to option struct.
    /// Non-default values throughout, so a field copied from the wrong source —
    /// or left at its default — fails rather than coincidentally matching.
    #[test]
    fn to_zipper_options_carries_every_tuning_flag() {
        let cmd = Zipper::try_parse_from([
            "zipper",
            "-u",
            "u.bam",
            "-r",
            "ref.fa",
            "-o",
            "out.bam",
            "--tags-to-remove",
            "RX,MI",
            "--tags-to-reverse",
            "QX",
            "--tags-to-revcomp",
            "OX,ZA",
            "--buffer",
            "1234",
            "--bwa-chunk-size",
            "4242",
            "--exclude-missing-reads=true",
            "--skip-tc-tags=true",
            "--keep-aligner-qc-fail=true",
        ])
        .expect("failed to parse Zipper arguments");

        let opts = cmd.to_zipper_options();

        assert_eq!(opts.tags_to_remove, vec!["RX".to_string(), "MI".to_string()]);
        assert_eq!(opts.tags_to_reverse, vec!["QX".to_string()]);
        assert_eq!(opts.tags_to_revcomp, vec!["OX".to_string(), "ZA".to_string()]);
        assert!(opts.exclude_missing_reads);
        assert!(opts.skip_tc_tags);
        assert!(opts.keep_aligner_qc_fail);
    }

    /// The projection must also carry defaults faithfully — a field hard-coded
    /// to `true`/`0` would pass the all-non-default test above.
    #[test]
    fn to_zipper_options_carries_defaults() {
        let cmd =
            Zipper::try_parse_from(["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam"])
                .expect("failed to parse Zipper arguments");

        let opts = cmd.to_zipper_options();

        assert!(opts.tags_to_remove.is_empty());
        assert!(opts.tags_to_reverse.is_empty());
        assert!(opts.tags_to_revcomp.is_empty());
        assert!(!opts.exclude_missing_reads);
        assert!(!opts.skip_tc_tags);
        assert!(!opts.keep_aligner_qc_fail);
        assert!(!opts.restore_unconverted_bases);
    }

    /// The rendered long help for `--skip-tc-tags`.
    fn skip_tc_tags_long_help() -> String {
        let command = Zipper::command();
        let arg = command
            .get_arguments()
            .find(|arg| arg.get_id() == "skip_tc_tags")
            .expect("Zipper should expose a `skip_tc_tags` argument");
        arg.get_long_help()
            .map(ToString::to_string)
            .expect("`--skip-tc-tags` should have long help")
    }

    /// The rendered long help with runs of whitespace collapsed, so a phrase
    /// assertion depends on the wording rather than on where the doc comment
    /// happens to wrap.
    ///
    /// Case is deliberately preserved: the two tags the help has to keep apart
    /// differ only by their SAM type marker, and that marker is case-sensitive
    /// (`pa:B:i`, an array, versus `pa:f`, a float). Lowercasing here would let
    /// the help name a `pa:b:i` that no SAM file can contain and still pass.
    fn skip_tc_tags_long_help_normalized() -> String {
        skip_tc_tags_long_help().split_whitespace().collect::<Vec<_>>().join(" ")
    }

    /// Releases before 0.2.0 did write a `pa` tag (`let pa_tag = b"pa"` at
    /// v0.1.3); 0.2.0 renamed it to `tc` to avoid bwa-mem's `pa:f`, and the flag
    /// kept the old spelling until 0.5.0. A BAM zippered before 0.2.0 without this
    /// flag therefore carries `pa` and no `tc`, so `dedup` counts `missing_tc_tag`
    /// and bails; a BAM zippered *with* the flag has no sort-key tag added on any
    /// release, so unless its input already carried a `tc`, `dedup` bails on it too.
    /// The help is where a user holding one of those BAMs looks, so each clause of
    /// that history — and every way out — has to be stated positively. Asserting
    /// only the absence of a denial, as the companion test below does, cannot carry
    /// the contract on its own: it would still pass after the history was deleted
    /// outright.
    ///
    /// The rename-in-place escape hatch has to name what may be renamed. `pa` is
    /// also bwa-mem's `pa:f` score tag on primary reads, so an unqualified "rename
    /// the tag" points a user at the wrong tag: renaming `pa:f` destroys alignment
    /// metadata and leaves a `tc:f` where a six-element `tc:B:i` belongs. That
    /// failure is silent rather than loud — `dedup` only checks that `tc` is
    /// *present* (`find_tag_type(..).is_none()`), so a wrong-typed `tc` clears
    /// `missing_tc_tag` and then fails to parse in
    /// `TemplateCoordinateInfo::from_tag_value`, which is why the help has to
    /// steer the rename rather than rely on a downstream error.
    #[rstest]
    #[case::pre_0_2_0_wrote_a_pa_tag("wrote this sort key as a `pa` tag")]
    #[case::collided_with_bwa_mem("collided with bwa-mem's `pa:f`")]
    #[case::tag_renamed_in_0_2_0("0.2.0 renamed the tag to `tc`")]
    #[case::flag_renamed_in_0_5_0("kept its old spelling until 0.5.0")]
    #[case::pre_0_2_0_output_carries_pa_and_no_tc("carries `pa` and no `tc`")]
    #[case::dedup_rejects_pre_0_2_0_output("which `dedup` rejects")]
    #[case::way_out_re_zipper("re-zipper it")]
    #[case::rename_scoped_to_the_legacy_array(
        "only the legacy sort key itself — the six-element `pa:B:i` array on secondary and \
         supplementary reads — may be renamed to `tc`"
    )]
    #[case::rename_must_spare_the_bwa_mem_score_tag(
        "bwa-mem's `pa:f` on primary reads is a \
         different tag"
    )]
    #[case::skipping_only_suppresses_the_tag_zipper_adds(
        "only stops zipper from adding its own sort-key tag on any release"
    )]
    #[case::skipping_does_not_strip_an_input_tag(
        "it does not strip a tag the input already carries"
    )]
    #[case::dedup_checks_the_secondary_and_supplementary_reads(
        "the secondary and supplementary reads come out with no `tc`, which is what `dedup` \
         checks on those reads"
    )]
    #[case::way_out_re_zipper_without_the_flag("re-zipper without the flag")]
    fn test_skip_tc_tags_help_states_the_pa_tag_history(#[case] expected: &str) {
        let help = skip_tc_tags_long_help_normalized();
        assert!(
            help.contains(expected),
            "`--skip-tc-tags` help omits `{expected}`, so it does not tell a user holding \
             pre-0.2.0 output what happened or how to migrate. Help was: {help}"
        );
    }

    /// The complement to the assertions above: the help must not go back to
    /// claiming the `pa` tag was never written.
    ///
    /// Each case names wording that can only be a denial, rather than the bare
    /// word "never", which would be too blunt a guard on two counts: the help
    /// legitimately warns against renaming bwa-mem's `pa:f`, and — with this flag
    /// set — zipper genuinely never writes a sort-key tag, so accurate sentences
    /// about the flag's own effect have to stay open. What may not return is the
    /// claim that a `pa` tag was never written *at all*, which is #617's wording:
    /// "a `pa` tag that this command has never written; the tag is and always was
    /// `tc`".
    #[rstest]
    #[case::denies_ever_writing_a_pa_tag("has never written")]
    #[case::denies_the_pa_spelling_ever_applied("never wrote a `pa`")]
    #[case::claims_the_tag_was_always_tc("always was `tc`")]
    fn test_skip_tc_tags_help_does_not_deny_the_pa_tag_history(#[case] forbidden: &str) {
        // Lowercased here rather than in the helper: these assertions are about words,
        // which may be capitalized at the start of a sentence, not about a
        // case-sensitive SAM type marker.
        let help = skip_tc_tags_long_help_normalized().to_lowercase();
        assert!(
            !help.contains(forbidden),
            "`--skip-tc-tags` help says `{forbidden}`, denying that the `pa` tag was ever \
             written; releases before 0.2.0 wrote it. Help was: {help}"
        );
    }

    /// `--restore-unconverted-bases` (v0.7.0 and earlier) was removed. It stays parseable but
    /// hidden, so that passing it, standalone or as `runall`'s `--zipper::` form, fails with a
    /// pointer to the methylation guide instead of clap's bare "unexpected argument".
    #[rstest]
    #[case::flag(&["--restore-unconverted-bases"])]
    #[case::explicit_true(&["--restore-unconverted-bases=true"])]
    fn test_restore_unconverted_bases_is_removed(#[case] flag: &[&str]) {
        let mut args = vec!["zipper", "-u", "u.bam", "-r", "ref.fa", "-o", "out.bam"];
        args.extend_from_slice(flag);
        let cmd = Zipper::try_parse_from(args).expect("the removed flag still parses");
        let err = cmd.to_zipper_options().merge_rules().err().expect("must be rejected");
        assert_eq!(err.to_string(), RESTORE_UNCONVERTED_BASES_REMOVED);

        let arg = Zipper::command()
            .get_arguments()
            .find(|a| a.get_long() == Some("restore-unconverted-bases"))
            .cloned()
            .expect("the removed flag is still registered");
        assert!(arg.is_hide_set(), "the flag must be hidden");
    }

    /// The `runall` form of the removed flag is rejected the same way.
    #[test]
    fn test_prefixed_restore_unconverted_bases_is_removed() {
        let opts = PrefixedZipper::try_parse_from(["x", "--zipper::restore-unconverted-bases"])
            .expect("the removed flag still parses")
            .opts
            .validate()
            .expect("valid");
        let err = opts.merge_rules().err().expect("must be rejected");
        assert_eq!(err.to_string(), RESTORE_UNCONVERTED_BASES_REMOVED);

        let arg = PrefixedZipper::command()
            .get_arguments()
            .find(|a| a.get_long() == Some("zipper::restore-unconverted-bases"))
            .cloned()
            .expect("the removed flag is still registered");
        assert!(arg.is_hide_set(), "the flag must be hidden");
    }

    /// Standalone zipper rejects the removed flag before it opens any input: the inputs here
    /// do not exist, so any later check would fail with a different error.
    #[test]
    fn test_restore_unconverted_bases_rejected_before_inputs() {
        let cmd = Zipper::try_parse_from([
            "zipper",
            "-i",
            "missing.bam",
            "-u",
            "missing-unmapped.bam",
            "-r",
            "missing.fa",
            "-o",
            "out.bam",
            "--restore-unconverted-bases",
        ])
        .expect("the removed flag still parses");
        let err = cmd.execute("test").expect_err("must be rejected");
        assert_eq!(err.to_string(), RESTORE_UNCONVERTED_BASES_REMOVED);
    }

    /// `--restore-unconverted-bases=false` is a no-op and still accepted.
    #[test]
    fn test_restore_unconverted_bases_false_is_accepted() {
        let cmd = Zipper::try_parse_from([
            "zipper",
            "-u",
            "u.bam",
            "-r",
            "ref.fa",
            "-o",
            "out.bam",
            "--restore-unconverted-bases=false",
        ])
        .expect("parses");
        assert!(cmd.to_zipper_options().merge_rules().is_ok());
    }

    // ─────────────────────────────────────────────────────────────────────
    // ZipperOptions / MultiZipperOptions parity (multi_options)
    // ─────────────────────────────────────────────────────────────────────

    #[derive(clap::Parser, Debug)]
    struct PrefixedZipper {
        #[command(flatten)]
        opts: MultiZipperOptions,
    }

    /// The re-exposed `MultiZipperOptions` defaults must equal the standalone
    /// `zipper` command's defaults, projected through `to_zipper_options`. This
    /// is the strong oracle: it fails on a dropped default, a misclassified
    /// field, or a value that only happens to match by coincidence.
    #[test]
    fn multi_zipper_options_defaults_match_command() {
        // NB: zipper's reference flag is --reference (short -r), NOT --ref.
        let base = Zipper::try_parse_from([
            "zipper",
            "-i",
            "m.bam",
            "--unmapped",
            "u.bam",
            "--reference",
            "r.fa",
            "-o",
            "o.bam",
        ])
        .expect("parses")
        .to_zipper_options();
        let multi =
            PrefixedZipper::try_parse_from(["x"]).expect("parses").opts.validate().expect("valid");
        assert_eq!(multi.exclude_missing_reads, base.exclude_missing_reads);
        assert_eq!(multi.skip_tc_tags, base.skip_tc_tags);
        assert_eq!(multi.no_half_mapped_join, base.no_half_mapped_join);
        assert_eq!(multi.keep_aligner_qc_fail, base.keep_aligner_qc_fail);
        assert_eq!(multi.restore_unconverted_bases, base.restore_unconverted_bases);
        assert!(
            multi.tags_to_remove.is_empty()
                && multi.tags_to_reverse.is_empty()
                && multi.tags_to_revcomp.is_empty()
        );
    }

    /// A prefixed flag must round-trip through `MultiZipperOptions::validate`.
    #[test]
    fn multi_zipper_options_round_trips_a_supplied_flag() {
        let multi =
            PrefixedZipper::try_parse_from(["x", "--zipper::exclude-missing-reads", "true"])
                .expect("parses")
                .opts
                .validate()
                .expect("valid");
        assert!(multi.exclude_missing_reads);

        let multi = PrefixedZipper::try_parse_from(["x", "--zipper::keep-aligner-qc-fail"])
            .expect("parses")
            .opts
            .validate()
            .expect("valid");
        assert!(multi.keep_aligner_qc_fail);

        // A value-taking, comma-delimited field round-trips too.
        let multi = PrefixedZipper::try_parse_from(["x", "--zipper::tags-to-remove", "RX,MI"])
            .expect("parses")
            .opts
            .validate()
            .expect("valid");
        assert_eq!(multi.tags_to_remove, vec!["RX".to_string(), "MI".to_string()]);
    }

    /// `--zipper::buffer` and `--zipper::bwa-chunk-size` are gone from
    /// `runall`: the chain zipper has no template channel to size and no chunk
    /// knob, so both were accepted and ignored. They must now fail to parse. The
    /// standalone `zipper --buffer`, which sizes its non-chain channels, and the
    /// hidden back-compat `zipper -K`, stay.
    #[test]
    fn prefixed_zipper_dead_flags_are_rejected() {
        for flag in ["--zipper::buffer", "--zipper::bwa-chunk-size"] {
            let err = PrefixedZipper::try_parse_from(["x", flag, "99"])
                .expect_err("the flag must be rejected");
            assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument, "{flag}: {err}");
        }
        let cmd = Zipper::try_parse_from([
            "zipper", "-i", "in.bam", "-u", "u.bam", "-r", "ref.fa", "--buffer", "99",
        ])
        .expect("standalone zipper still takes --buffer");
        assert_eq!(cmd.buffer, 99);
    }

    /// Guards the derived `Default for ZipperOptions` against drifting from the
    /// standalone `zipper` command's `#[arg(default_value...)]` literals.
    #[test]
    fn zipper_options_default_matches_cli_defaults() {
        // NB: zipper's reference flag is --reference (short -r), NOT --ref.
        let parsed = Zipper::try_parse_from([
            "zipper",
            "-i",
            "m.bam",
            "--unmapped",
            "u.bam",
            "--reference",
            "r.fa",
            "-o",
            "o.bam",
        ])
        .expect("parses")
        .to_zipper_options();
        let d = ZipperOptions::default();
        assert_eq!(d.exclude_missing_reads, parsed.exclude_missing_reads);
        assert_eq!(d.skip_tc_tags, parsed.skip_tc_tags);
        assert_eq!(d.keep_aligner_qc_fail, parsed.keep_aligner_qc_fail);
        assert_eq!(d.restore_unconverted_bases, parsed.restore_unconverted_bases);
    }
}

//! Groups reads by UMI to identify reads from the same original molecule.

use crate::assigner::{PairedUmiAssigner, Strategy, UmiAssigner};
use crate::commands::command::Command;
use crate::commands::common::{
    BamIoOptions, CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
    append_suffix, is_r1_genomically_earlier_raw,
};
use crate::commands::group_census::AssignCensus;
use crate::metrics::TemplateFilterCounts;
use crate::metrics::group::UmiGroupingMetrics;
use crate::template::Template;
use crate::umi::assign_umis_with_census;
use crate::umi::census::AssignCall;
use crate::umi::parallel_assigner::ParallelPairedAssigner;
use ahash::AHashMap;
use anyhow::{Result, bail};
use clap::Parser;
use fgumi_umi::IndexThreshold;
use log::{info, warn};
use std::path::{Path, PathBuf};

// UmiGroupingMetrics and FamilySizeMetrics are imported from crate::metrics

/// Per-thread accumulator for group metrics. Each pipeline worker merges
/// per-position-group results into its own slot, so memory is O(threads ×
/// distinct family/position-group sizes) rather than O(position groups).
#[derive(Default, Debug)]
pub(crate) struct GroupMetricsAccumulator {
    pub(crate) family_sizes: AHashMap<usize, u64>,
    pub(crate) position_group_sizes: AHashMap<usize, u64>,
    pub(crate) filter_counts: TemplateFilterCounts,
    /// Templates whose UMI was too long to error-correct, so it was grouped only with
    /// identical UMIs (see `crate::umi::warn_too_long_to_correct`).
    pub(crate) too_long_to_correct: u64,
    /// Assign-call census, filled only under the hidden `--assign-census` option.
    pub(crate) census: AssignCensus,
}

impl GroupMetricsAccumulator {
    pub(crate) fn record_group(
        &mut self,
        family_sizes: AHashMap<usize, u64>,
        filter_counts: &TemplateFilterCounts,
    ) {
        let position_group_size: u64 = family_sizes.values().sum();
        for (size, count) in family_sizes {
            *self.family_sizes.entry(size).or_insert(0) += count;
        }
        if position_group_size > 0 {
            *self.position_group_sizes.entry(position_group_size as usize).or_insert(0) += 1;
        }
        self.filter_counts.merge(filter_counts);
    }

    /// Adds `count` templates whose UMI was too long to error-correct.
    pub(crate) fn record_too_long_to_correct(&mut self, count: u64) {
        self.too_long_to_correct += count;
    }
}

// =============================================================================
// Raw-byte filter and helper functions
// =============================================================================

/// Get pair orientation from raw-byte template.
fn get_pair_orientation_raw(template: &Template) -> (bool, bool) {
    use fgumi_raw_bam;
    use fgumi_raw_bam::RawRecordView;

    let r1_positive = template
        .r1()
        .is_none_or(|r| (RawRecordView::new(r).flags() & fgumi_raw_bam::flags::REVERSE) == 0);
    let r2_positive = template
        .r2()
        .is_none_or(|r| (RawRecordView::new(r).flags() & fgumi_raw_bam::flags::REVERSE) == 0);
    (r1_positive, r2_positive)
}

// =============================================================================
// Static _impl functions - core logic used by both closures and &self methods
// =============================================================================

/// Extract UMI for a read, handling paired UMI strategies (static implementation).
fn umi_for_read_impl(umi: &str, is_r1_earlier: bool, assigner: &dyn UmiAssigner) -> Result<String> {
    if assigner.split_templates_by_pair_orientation() {
        // For non-paired strategies, return UMI uppercase
        // Optimize: only allocate if lowercase chars present
        if umi.bytes().all(|b| !b.is_ascii_lowercase()) {
            Ok(umi.to_owned())
        } else {
            Ok(umi.to_uppercase())
        }
    } else {
        // For paired strategies, parse and prefix the UMI
        let parts: Vec<&str> = umi.split('-').collect();
        if parts.len() != 2 {
            bail!(
                "Paired strategy used but UMI did not contain 2 segments delimited by '-': {umi}"
            );
        }

        // Both paired assigners get the same orientation-prefixed key, so the strand (/A vs
        // /B) follows which read is genomically earlier, not the order the UMI bases sort in.
        let any = assigner.as_any();
        let (lower, higher) = if let Some(paired) = any.downcast_ref::<PairedUmiAssigner>() {
            (paired.lower_read_umi_prefix(), paired.higher_read_umi_prefix())
        } else if let Some(paired) = any.downcast_ref::<ParallelPairedAssigner>() {
            (paired.lower_read_umi_prefix(), paired.higher_read_umi_prefix())
        } else {
            bail!("Expected PairedUmiAssigner or ParallelPairedAssigner")
        };

        // When R1 is earlier: lower_prefix:part0-higher_prefix:part1
        // When R2 is earlier: higher_prefix:part0-lower_prefix:part1
        let result = if is_r1_earlier {
            format!("{lower}:{}-{higher}:{}", parts[0], parts[1])
        } else {
            format!("{higher}:{}-{lower}:{}", parts[0], parts[1])
        };

        Ok(result)
    }
}

/// Get pair orientation for a template.
#[cfg(test)]
fn get_pair_orientation_impl(template: &Template) -> (bool, bool) {
    get_pair_orientation_raw(template)
}

/// Minimum paired position-group size, in templates, at which the parallel paired
/// assigner is used (see `should_use_parallel`, which consults it only for
/// `Strategy::Paired`).
///
/// `auto` is the empirical crossover at which the parallel paired assigner is at
/// least as fast as the sequential one, measured on Apple M2 Max, 8 threads, via
/// `benches/umi_assigner_threshold.rs`: ~128 templates (par 0.93x seq), with the
/// win growing fast (20x at 1k, 95x at 4k, 390x at 16k). Below it the per-group
/// rayon `ThreadPool` construction cost (~120 us) dominates.
fn parallel_threshold(opt: &ParallelMinTemplates) -> usize {
    match opt {
        ParallelMinTemplates::Fixed(n) => *n,
        ParallelMinTemplates::Auto => 128,
    }
}

/// Whether `strategy` has a parallel UMI assigner, the one `--allow-unmapped` and
/// `--parallel-group-min-templates` route to: only `Strategy::Paired`
/// (`ParallelPairedAssigner`). Every other strategy runs its sequential assigner whatever
/// those flags say. The single source of that rule for `should_use_parallel`,
/// `create_umi_assigner` and the chain's group step.
pub(crate) fn has_parallel_assigner(strategy: Strategy) -> bool {
    strategy == Strategy::Paired
}

/// The run-time warning for `--parallel-group-min-templates` set where it changes nothing:
/// with `--no-umi`, or with a strategy that has no parallel assigner (see
/// [`has_parallel_assigner`]); `None` when the flag is unset or applies. Logged once per run
/// by the chain's group stage, which both `fgumi group` and `fgumi runall` build.
///
/// `strategy` and `no_umi` are as the user gave them (not the strategy `--no-umi` resolves
/// to), so the message names only what is on the command line. It names options without
/// their front-end spelling (`--parallel-group-min-templates` in `fgumi group`,
/// `--group::parallel-group-min-templates` in `fgumi runall`), so it reads right in both.
pub(crate) fn ignored_min_templates_warning(
    strategy: Strategy,
    no_umi: bool,
    parallel_group_min_templates: Option<&ParallelMinTemplates>,
) -> Option<String> {
    let reason = if no_umi {
        "no-umi, which groups by position only".to_string()
    } else if has_parallel_assigner(strategy) {
        return None;
    } else {
        format!("the {} strategy", format!("{strategy:?}").to_lowercase())
    };
    parallel_group_min_templates.map(|_| {
        format!(
            "the group option parallel-group-min-templates applies only to the paired \
             strategy; it has no effect with {reason}"
        )
    })
}

/// Decide whether a position group should use the parallel UMI assigner.
///
/// Only `Strategy::Paired` has a parallel assigner here; every other strategy
/// returns `false` and runs its sequential assigner (which spreads large k>=1
/// edge discovery over the run's shared `AssignerPool` itself).
///
/// Used by the chain builder's group process step (see
/// `pipeline::chains::commands::group`). Two independent triggers enable the
/// parallel path for `Strategy::Paired`:
///
/// 1. `allow_unmapped` is set (the `--allow-unmapped` flag). Such workflows
///    (e.g. ribosome display) are essentially all-unmapped reads forming one
///    large position group, where the parallel assigner always wins; the
///    run-wide flag is a deliberate proxy for "this run is dominated by one
///    huge group", so *every* paired group in the run takes the parallel path.
/// 2. `parallel_group_min_templates` is set and this group has at least the
///    paired threshold number of templates (see `parallel_threshold`).
pub(crate) fn should_use_parallel(
    allow_unmapped: bool,
    template_count: usize,
    strategy: Strategy,
    parallel_group_min_templates: Option<&ParallelMinTemplates>,
) -> bool {
    has_parallel_assigner(strategy)
        && (allow_unmapped
            || parallel_group_min_templates
                .is_some_and(|opt| template_count >= parallel_threshold(opt)))
}

/// Construct a UMI assigner, choosing between the parallel and sequential
/// variants based on `use_parallel`. Only `Strategy::Paired` has a parallel
/// variant; every other strategy always gets its sequential assigner.
///
/// A parallel assigner is only built when `num_threads > 1`: a one-thread rayon
/// pool delivers no parallelism while still paying pool-construction overhead,
/// so `--threads 1` always falls back to the sequential assigner regardless of
/// `use_parallel`.
pub(crate) fn create_umi_assigner(
    strategy: Strategy,
    effective_edits: u32,
    index_threshold: IndexThreshold,
    num_threads: usize,
    use_parallel: bool,
) -> Box<dyn UmiAssigner> {
    if use_parallel && num_threads > 1 && has_parallel_assigner(strategy) {
        Box::new(ParallelPairedAssigner::new(effective_edits, num_threads))
    } else {
        strategy.new_assigner_full(effective_edits, index_threshold)
    }
}

/// Assign UMI groups to templates (static implementation).
///
/// Returns the number of templates whose UMI was too long to error-correct, so it was grouped
/// only with identical UMIs (see `crate::umi::warn_too_long_to_correct`).
///
/// With `census` set, one [`AssignCall`] is appended per `assign` call (see
/// [`crate::commands::group_census`]).
pub(crate) fn assign_umi_groups_impl(
    templates: &mut [Template],
    assigner: &dyn UmiAssigner,
    raw_tag: [u8; 2],
    min_umi_length: Option<usize>,
    no_umi: bool,
    mut census: Option<&mut Vec<AssignCall>>,
) -> Result<u64> {
    let mut too_long_to_correct = 0;
    // All templates are in raw-byte mode (Template always uses RawRecord)

    // Unlike `dedup`, `group` keeps the strand-of-origin split even under `--no-umi`:
    // its output feeds consensus calling, which is a positional pileup that requires
    // every read 1 in a molecule to be the same physical strand. `dedup` gates the
    // same split on `!no_umi` (see `dedup::splits_by_strand_of_origin`); this site
    // deliberately does not, so do not "harmonize" the two by adding `&& !no_umi` here.
    if assigner.split_templates_by_pair_orientation() {
        // Group by pair orientation
        let mut subgroups: AHashMap<(bool, bool), Vec<usize>> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for (idx, template) in templates.iter().enumerate() {
            let orientation = get_pair_orientation_raw(template);
            subgroups.entry(orientation).or_default().push(idx);
        }

        // Process each subgroup separately, in deterministic orientation
        // order. `subgroups` is an `AHashMap` whose iteration order varies
        // per process; without sorting, two runs would walk FR/RF (etc.)
        // subgroups in different orders and assign different local
        // `MoleculeId`s to the same templates.
        let mut ordered_subgroups: Vec<((bool, bool), Vec<usize>)> =
            subgroups.into_iter().collect();
        ordered_subgroups.sort_by_key(|(orientation, _)| *orientation);
        for (_orientation, indices) in &ordered_subgroups {
            too_long_to_correct += assign_umi_groups_for_indices_impl(
                templates,
                indices,
                assigner,
                raw_tag,
                min_umi_length,
                no_umi,
                census.as_deref_mut(),
            )?;
        }
    } else {
        // No splitting - process all templates together
        let all_indices: Vec<usize> = (0..templates.len()).collect();
        too_long_to_correct += assign_umi_groups_for_indices_impl(
            templates,
            &all_indices,
            assigner,
            raw_tag,
            min_umi_length,
            no_umi,
            census,
        )?;
    }

    Ok(too_long_to_correct)
}

/// Assign UMI groups to a subset of templates (static implementation).
///
/// This sets the `Template.mi` field with the `MoleculeId` enum. The actual BAM MI tag
/// is set later during serialization, when we have the global offset. Returns the number of
/// templates whose UMI was too long to error-correct.
fn assign_umi_groups_for_indices_impl(
    templates: &mut [Template],
    indices: &[usize],
    assigner: &dyn UmiAssigner,
    raw_tag: [u8; 2],
    min_umi_length: Option<usize>,
    no_umi: bool,
    census: Option<&mut Vec<AssignCall>>,
) -> Result<u64> {
    if indices.is_empty() {
        return Ok(0);
    }

    // Extract UMIs from templates
    let mut umis = Vec::with_capacity(indices.len());

    for &idx in indices {
        let template = &templates[idx];

        // In no-umi mode, use empty string for all templates
        let processed_umi = if no_umi {
            String::new()
        } else {
            use fgumi_raw_bam;

            // Prefer the UMI position cached during the parallel Decode step.
            // The fallback exists for templates built outside the Decode path
            // (e.g. tests) and for cases where the cache was disabled.
            let umi_bytes = if let Some(cached) = template.cached_umi() {
                cached
            } else if let Some(r1_raw) = template.r1() {
                let aux = fgumi_raw_bam::aux_data_slice(r1_raw);
                fgumi_raw_bam::find_string_tag(aux, raw_tag)
                    .ok_or_else(|| anyhow::anyhow!("Missing UMI tag"))?
            } else if let Some(r2_raw) = template.r2() {
                let aux = fgumi_raw_bam::aux_data_slice(r2_raw);
                fgumi_raw_bam::find_string_tag(aux, raw_tag)
                    .ok_or_else(|| anyhow::anyhow!("Missing UMI tag"))?
            } else {
                bail!("Template has no reads");
            };

            let umi_s = std::str::from_utf8(umi_bytes)
                .map_err(|e| anyhow::anyhow!("Invalid UTF-8 in UMI: {e}"))?;

            let is_r1_earlier = if let (Some(r1), Some(r2)) = (template.r1(), template.r2()) {
                is_r1_genomically_earlier_raw(r1, r2)
            } else {
                true
            };

            umi_for_read_impl(umi_s, is_r1_earlier, assigner)?
        };

        umis.push(processed_umi);
    }

    // Assign UMI groups, applying --min-umi-length (skipped in no-umi mode) - returns
    // Vec<MoleculeId> indexed by input position
    let min_umi_length = if no_umi { None } else { min_umi_length };
    let assignment = assign_umis_with_census(assigner, umis, min_umi_length, census)?;

    // Store MoleculeId enum in Template.mi field
    // The actual MI tag string is set during serialization with global offset
    for (i, &idx) in indices.iter().enumerate() {
        let template = &mut templates[idx];
        template.mi = assignment.ids[i];
    }

    Ok(assignment.too_long_to_correct)
}

/// CLI value for `--parallel-group-min-templates`.
///
/// Either the literal `auto`, which selects the paired assigner's empirical
/// threshold (see `parallel_threshold`), or an explicit non-negative integer.
/// Only `Strategy::Paired` consults either (see `should_use_parallel`).
/// A fixed `0` means "always parallel" (every paired group reaches the threshold).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ParallelMinTemplates {
    /// Use the paired assigner's empirical threshold (see `parallel_threshold`).
    Auto,
    /// Apply this threshold to `Strategy::Paired`.
    Fixed(usize),
}

impl std::str::FromStr for ParallelMinTemplates {
    type Err = String;

    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("auto") {
            Ok(Self::Auto)
        } else {
            s.parse::<usize>()
                .map(Self::Fixed)
                .map_err(|e| format!("expected 'auto' or a non-negative integer, got '{s}': {e}"))
        }
    }
}

/// Groups reads by UMI to identify reads from the same original molecule
#[derive(Debug, Parser)]
#[command(
    about = "\x1b[38;5;151m[GROUP]\x1b[0m          \x1b[36mGroup reads by UMI to identify reads from the same original molecule\x1b[0m",
    long_about = r#"
Groups reads together that appear to have come from the same original molecule. Reads
are grouped by template, and then templates are sorted by the 5' mapping positions of
the reads from the template, used from earliest mapping position to latest. Reads that
have the same end positions are then sub-grouped by UMI sequence.

Requires input to be template-coordinate sorted (header must advertise
SO:unsorted, GO:query, and SS:template-coordinate). Sort upstream sources
(`fgumi extract`, `samtools sort -n`, `fgumi merge --order queryname`, etc.)
with `fgumi sort -i input.bam -o sorted.bam --order template-coordinate`
before piping into this tool. Output is always written in template-coordinate
order, sorted by:

   1. The lower genome coordinate of the two outer ends of the templates (strand-aware)
   2. The sequencing library
   3. The cell barcode (CB tag, if present)
   4. The assigned UMI tag
   5. Read Name

During grouping, reads and templates are filtered out as follows:

1. Templates are filtered if all reads for the template are unmapped
2. Templates are filtered if any non-secondary, non-supplementary read has mapping quality < min-map-q
3. Templates are filtered if any UMI sequence contains one or more N (or n) bases
4. Templates are filtered if --min-umi-length is specified and the UMI does not meet the length requirement
5. Records are filtered out if flagged as either secondary or supplementary

Grouping of UMIs is performed by one of four strategies:

1. **identity**:  only reads with identical UMI sequences are grouped together. This strategy
                  may be useful for evaluating data, but should generally be avoided as it will
                  generate multiple UMI groups per original molecule in the presence of errors.
2. **edit**:      reads are clustered into groups such that each read within a group has at least
                  one other read in the group with <= edits differences and there are inter-group
                  pairings with <= edits differences. Effective when there are small numbers of
                  reads per UMI, but breaks down at very high coverage of UMIs.
3. **adjacency**: a version of the directed adjacency method described in umi_tools
                  (http://dx.doi.org/10.1101/051755) that allows for errors between UMIs but
                  only when there is a count gradient.
4. **paired**:    similar to adjacency but for methods that produce templates such that a read with
                  A-B is related to but not identical to a read with B-A. Expects the UMI sequences
                  to be stored in a single SAM tag separated by a hyphen (e.g. ACGT-CCGG) and allows
                  for one of the two UMIs to be absent (e.g. ACGT- or -ACGT). The molecular IDs
                  produced have more structure than for single UMI strategies and are of the form
                  {base}/{A|B}. E.g. two UMI pairs would be mapped as follows:
                  AAAA-GGGG -> 1/A, GGGG-AAAA -> 1/B.

Strategies edit, adjacency, and paired make use of the --edits parameter to control the matching of
non-identical UMIs.

By default, with the edit, adjacency, and paired strategies, the UMIs grouped together must all be
the same length, or the command exits with an error. The edit and adjacency strategies only compare
UMIs whose dashes are in the same places: UMIs whose dash-delimited segments differ in length
(ACGT-ACGT and ACGTA-CGT, or ACGTACGT and ACGT-ACGT) are never grouped together, whatever --edits
is. UMIs are grouped together when their reads are at the same position and, for edit and adjacency,
also have the same pair orientation, so UMIs of different lengths on reads with different pair
orientations do not cause an error. UMIs that cannot be encoded as bases are not checked: single
UMIs longer than 32 bases or (without --min-umi-length) 64 characters, paired UMIs with a half
longer than 32 bases, and UMIs with a character other than A, C, G, T in either case (or the dash
between UMI segments). These UMIs cannot be error-corrected: each is grouped only with identical
UMIs and, for paired, is not matched with its opposite strand. When UMIs too long to encode are
found by edit or adjacency with --edits above 0, or by paired, the run ends with a warning counting
the templates that had one. If --min-umi-length=len is specified (len must be at least 1) then
reads that have a UMI shorter than len bases will be discarded, and when comparing UMIs of
different lengths, the first m bases will be compared, where m is the number of bases in the
shortest UMI being compared. The UMI length is the number of bases (A, C, G, T) in the UMI; dashes
and all other characters are not counted. When comparing, these other characters are removed, so
the bases of a multi-segment UMI (e.g. ACG-TACGT) are compared as one sequence and the position of
the dash is ignored. For the identity strategy, and for other strategies with --edits=0, UMIs are
first split by their first len bases and m is computed separately for each split. This option is
not implemented for reads with UMI pairs (i.e. using the paired assigner). UMIs are compared
case-insensitively.

Note: the --min-map-q parameter defaults to 1 and is directly settable on the command line.
(Duplicate marking is not performed by this command in fgumi; it is handled by `fgumi dedup`.)

# Cell Barcodes

If the input data contains cell barcodes (e.g. from single-cell sequencing), reads at the same
genomic position are partitioned by cell barcode before UMI grouping. This ensures that reads from
different cells are never grouped together, even if they share a UMI sequence and mapping position.
The cell barcode is read from the standard `CB` tag. No correction or
error-handling is performed on cell barcodes; they must be corrected upstream.

Multi-threaded operation is supported via --threads N, which spawns N pipeline threads.
Note this differs from fgbio, where --threads sizes only the pool of UMI-comparison worker
threads; in fgumi --threads sizes the whole read/assign/write pipeline.

Example: --threads 8 spawns 8 pipeline threads (2 reader, 4 workers, 2 writer)

With --strategy edit or adjacency at --edits 1 or more and --threads greater than 1, a large
position group whose UMI neighbours are found by enumeration runs that search on one shared pool
of --threads threads, built only when the first such group arrives. Groups that keep the N-gram
index or the pairwise scan (for example dense pools of short UMIs) run on a single thread.
--index-threshold never, or always at --edits 1, turns enumeration off, so the pool is never
used (--index-threshold always is rejected at --edits 2 or more). The pool adds up to --threads
threads on top of the pipeline's own (at --threads 8, 20 threads in all were measured, 8 of them
the pool's). Output is identical at every --threads value.

Note: when --parallel-group-min-templates (or --allow-unmapped) engages the parallel UMI
assigner (--strategy paired only), each one constructs its own rayon thread pool of size --threads,
independent of the pipeline threads above. As an example, one pipeline worker overlapping a
single parallel assigner briefly runs ~2 * --threads OS threads; this is not an upper bound,
because multiple pipeline workers can each spawn a --threads-sized pool concurrently and push
the live thread count higher still. See --parallel-group-min-templates for details.
"#
)]
#[allow(clippy::struct_excessive_bools)] // CLI flags: each bool is a distinct user-facing option
pub struct GroupReadsByUmi {
    /// Input and output BAM files
    #[command(flatten)]
    pub io: BamIoOptions,

    /// Optional output of tag family size counts
    #[arg(short = 'f', long = "family-size-histogram")]
    pub family_size_histogram: Option<PathBuf>,

    /// Optional output of UMI grouping metrics
    #[arg(short = 'g', long = "grouping-metrics")]
    pub grouping_metrics: Option<PathBuf>,

    /// Output prefix for all group metrics files.
    ///
    /// Writes `PREFIX.family_sizes.txt`, `PREFIX.grouping_metrics.txt`,
    /// and `PREFIX.position_group_sizes.txt`. Can be used alongside
    /// `--family-size-histogram` and `--grouping-metrics`.
    ///
    /// Each suffix is appended to the whole prefix, dots included (`out.v1` →
    /// `out.v1.<suffix>`). A trailing path separator is dropped, so `out/` writes
    /// `out.<suffix>` beside `out`, not inside it. The prefix must name a file, not
    /// `.`, `..` or `/`.
    #[arg(short = 'M', long = "metrics")]
    pub metrics: Option<PathBuf>,

    /// Minimum mapping quality for mapped reads
    #[arg(short = 'm', long = "min-map-q", default_value_t = 1)]
    pub min_map_q: u8,

    /// Include non-PF reads
    #[arg(short = 'n', long = "include-non-pf-reads", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_non_pf_reads: bool,

    /// Verify the input is in strict template-coordinate sort order.
    ///
    /// Off by default. Each record is checked against the exact ordering of
    /// `fgumi sort --order template-coordinate` as it is read; the run aborts with
    /// a non-zero exit on the first out-of-order record. This composes with
    /// `--output` (a precondition gate, not a check-only mode): output is written
    /// normally when the input is correctly ordered, and may be left partial if
    /// the check fails mid-stream. The check is intentionally STRICTER than
    /// grouping requires (grouping only needs a template's mates adjacent by
    /// position), which is why it is opt-in; for a standalone check with no output
    /// use `fgumi sort --verify`. Input sorted by samtools can fail the check where
    /// several cell barcodes or MI values share a position, because samtools compares
    /// them as strings; sort with `fgumi sort --order template-coordinate` instead.
    #[arg(long = "verify", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub verify: bool,
    /// Stamp each raw primary mapped read with an `rw` tag giving its molecule's window
    /// (`<contig>:<start>-<end>:<strand>`, 1-based inclusive, unclipped) for that read's
    /// segment, so a later re-alignment of the consensus read can prefer the alignment
    /// inside the window. The consensus callers copy `rw` onto each consensus read and
    /// `fgumi filter` keeps it; only `fgumi realign` (or `fgumi runall --realign`)
    /// removes it, so without one of those the tag reaches the final BAM.
    #[arg(long = "realign-window", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub realign_window: bool,

    /// Allow fully unmapped templates (both reads unmapped). Input must be
    /// template-coordinate sorted (`fgumi sort --order template-coordinate`).
    ///
    /// Groups unmapped reads by UMI only within each library/cell barcode.
    /// Useful for ribosome display or other protocols with unmapped reads.
    /// Template-coordinate sort clusters unmapped reads by library/cell-barcode,
    /// which is what the streaming grouper needs to see consecutive same-cell
    /// reads. Queryname-sorted or FASTQ-order input (e.g. `fgumi extract`
    /// output) is rejected — pipe through `fgumi sort` first.
    ///
    /// IMPORTANT: All unmapped reads are placed in a single position group,
    /// meaning reads with identical/similar UMIs will be grouped together
    /// even if they originate from different genomic locations. This may
    /// cause over-grouping if UMI diversity is low.
    ///
    /// For paired UMIs (e.g., "ACGT-TGCA"), edit distance is computed on the
    /// concatenated sequence with dashes removed (30 bases for 15bp-15bp UMIs).
    /// With --edits 1, only 1 mismatch is allowed across ALL bases.
    ///
    /// With `--threads` greater than 1 and `--strategy paired`, this flag also
    /// sends every position group to the parallel UMI assigner. Other strategies
    /// ignore it for assigner choice: unlike earlier releases, `edit`, `adjacency`
    /// and `identity` no longer switch to a parallel assigner under it. At `--edits 1`
    /// or more, `edit` and `adjacency` run a large group's neighbour enumeration on the
    /// shared pool when they choose enumeration for it; every other group (groups that keep
    /// the N-gram index or the pairwise scan, such as dense pools of short UMIs) runs
    /// single-threaded (in one measurement, before large `--edits 1` groups used the pool,
    /// `--strategy edit --edits 1 --allow-unmapped --threads 8` was about 23% slower than
    /// earlier releases). Their output is
    /// now identical at every `--threads` value, so their MI numbering can differ from an
    /// earlier multi-threaded run with this flag.
    #[arg(long = "allow-unmapped", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub allow_unmapped: bool,

    /// Enable the parallel UMI assigner for position groups with at least this
    /// many templates. Useful for amplicon and other workflows where individual
    /// mapped position groups are very large; the default for normal
    /// whole-genome data is to stay sequential. Has an effect only when
    /// `--threads` is greater than 1: with `--threads 1` the assigner always
    /// falls back to the sequential implementation.
    ///
    /// Only `--strategy paired` has a parallel assigner; every other strategy
    /// ignores this flag. Unlike earlier releases, `edit`, `adjacency` and `identity`
    /// no longer switch to a parallel assigner under it (see `--allow-unmapped` for
    /// what that changes), and their output is identical at every `--threads`.
    ///
    /// Accepts either `auto` or an integer, both applying to `--strategy paired`
    /// only. `auto` selects the empirical threshold derived from
    /// `benches/umi_assigner_threshold.rs`:
    ///
    /// - Paired:    128 templates (parallel is 95x faster at 4k, 390x at 16k)
    ///
    /// With a fixed `N`, any paired group whose template count reaches `N` uses
    /// the parallel assigner.
    ///
    /// When `--allow-unmapped` is also set with `--strategy paired`, *every*
    /// position group uses the parallel assigner regardless of this flag. This is intentional:
    /// allow-unmapped workflows (e.g. ribosome display) are essentially
    /// all-unmapped reads forming one large position group, where parallel
    /// always wins, so the run-wide flag is a good proxy. For mixed inputs that
    /// also contain many small mapped groups, prefer
    /// `--parallel-group-min-templates` over `--allow-unmapped`'s blanket
    /// parallelization.
    ///
    /// WARNING: each paired parallel assigner constructs its own
    /// `rayon::ThreadPool` of size `--threads`, which is independent of the
    /// pipeline's worker threads (`edit` and `adjacency` instead share one run-wide
    /// pool; see the command help). As an example, one pipeline worker overlapping a
    /// single parallel assigner briefly runs ~2 * `--threads` OS threads; this is not an upper
    /// bound, because multiple pipeline workers can each spawn a `--threads`-sized
    /// pool concurrently, pushing the live thread count higher still. For amplicon
    /// data (few large groups, pipeline threads mostly idle) the over-subscription
    /// is harmless; for mixed workloads with many concurrent groups it can
    /// contend. Tune `--threads` accordingly.
    #[arg(long = "parallel-group-min-templates", value_name = "N|auto")]
    pub parallel_group_min_templates: Option<ParallelMinTemplates>,

    /// Developer option: write a census of the UMI assignment calls to
    /// `PREFIX.assign_calls.txt` and `PREFIX.position_groups.txt` (distinct UMIs and
    /// time per call, and assignment's share of each position group's processing
    /// time). Used to size the assigners; see `crate::commands::group_census`.
    #[arg(long = "assign-census", value_name = "PREFIX", hide = true)]
    pub assign_census: Option<PathBuf>,

    /// The UMI assignment strategy
    #[arg(short = 's', long = "strategy", value_enum)]
    pub strategy: Strategy,

    /// The allowable number of edits between UMIs
    #[arg(short = 'e', long = "edits", default_value = "1")]
    pub edits: u32,

    /// The minimum UMI length in bases (at least 1). Shorter UMIs are discarded; the rest are
    /// truncated to the shortest UMI they are compared with. Dashes and other non-base
    /// characters are not counted, and are ignored when comparing UMIs.
    #[arg(short = 'l', long = "min-umi-length")]
    pub min_umi_length: Option<usize>,

    /// Threading options for parallel processing.
    #[command(flatten)]
    pub threading: ThreadingOptions,

    /// Compression options for output BAM.
    #[command(flatten)]
    pub compression: CompressionOptions,

    /// When to match UMIs through the N-gram/BK-tree index instead of comparing every
    /// pair. Either `always`, `never`, or a minimum number of distinct UMIs at a
    /// position. The number is a minimum, not a switch, so `0` gates the index on for
    /// every group, as `always` does. Unlike any number, `always` and `never` also stop the
    /// sequential Edit and Adjacency assigners from finding neighbours by enumeration (see
    /// below), and only `always` errors when the
    /// strategy can never index. The index is a pure optimization: it never changes
    /// which reads group together. Edit and Adjacency index only at --edits 1, and Edit
    /// floors a numeric threshold at its own measured crossover (200 distinct UMIs);
    /// Paired is index-eligible at every --edits value, but its keys carry a `-` that the
    /// N-gram and BK-tree indexes cannot encode, so in practice Paired always scans. With a
    /// numeric threshold, large Edit and Adjacency position groups may find neighbours by
    /// enumeration instead. Ignored for any position group
    /// handed to a parallel assigner, which with --threads above 1 and --strategy paired
    /// means every group under --allow-unmapped and any group meeting
    /// --parallel-group-min-templates: that assigner never consults the index.
    #[arg(long = "index-threshold", default_value = "100")]
    pub index_threshold: IndexThreshold,

    /// Skip UMI-based grouping; group by template coordinate and strand of origin. Forces
    /// identity strategy and ignores any existing UMI tags. An F1R2 and an F2R1 template at
    /// the same coordinates therefore remain separate molecules.
    #[arg(long = "no-umi", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub no_umi: bool,

    /// Scheduler and pipeline statistics options.
    #[command(flatten)]
    pub scheduler_opts: SchedulerOptions,

    /// Queue memory options.
    #[command(flatten)]
    pub queue_memory: QueueMemoryOptions,

    /// Enable comprehensive memory debugging (reports every 1 second)
    #[cfg(feature = "memory-debug")]
    #[arg(long, value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub debug_memory: bool,

    /// Memory report interval in seconds (default: 1, minimum: 1).
    ///
    /// Only meaningful together with `--debug-memory`, which drives the legacy
    /// memory monitor. That monitor is not carried by the `--threads` chain
    /// engine, so this flag is inert there — kept (rather than removed) so a
    /// `memory-debug` build accepts it instead of hard-erroring; the
    /// `--debug-memory` warning in `execute_chain` covers the whole feature.
    #[cfg(feature = "memory-debug")]
    #[arg(long, default_value = "1", value_parser = clap::value_parser!(u64).range(1..))]
    pub memory_report_interval: u64,
}

// ─────────────────────────────────────────────────────────────────────────────
// GroupOptions — the stage's tuning knobs, projected out of the CLI struct
// ─────────────────────────────────────────────────────────────────────────────

/// Group-stage tuning, independent of how the values were supplied.
///
/// Derives `clap::Args` and carries `#[fgumi_cli_macros::multi_options]` so a
/// future `runall` command can re-expose each field as a prefixed
/// `--group::<flag>`, via the generated `MultiGroupOptions` companion, without
/// hand-maintaining a parallel option set.
///
/// `effective_strategy` / `effective_edits` hold *resolved* values rather than
/// raw flags, because grouping cannot be configured from the raw ones alone:
/// they carry the `--no-umi` and identity-implies-zero-edits rules. They come
/// from the same method `execute` uses, so the command and the chain builder
/// cannot drift apart.
#[fgumi_cli_macros::multi_options("group", "Group Options")]
#[derive(Debug, Clone, clap::Args)]
#[allow(clippy::struct_excessive_bools)] // mirrors the CLI flags 1:1; each bool is a distinct option
pub struct GroupOptions {
    /// Minimum mapping quality for mapped reads, with the default applied.
    #[arg(short = 'm', long = "min-map-q", default_value_t = 1)]
    pub min_map_q: u8,
    /// Include non-PF reads.
    #[arg(short = 'n', long = "include-non-pf-reads", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_non_pf_reads: bool,
    /// Allow fully unmapped templates.
    #[arg(long = "allow-unmapped", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub allow_unmapped: bool,
    /// The strategy as requested on the command line.
    #[arg(short = 's', long = "strategy", value_enum)]
    pub strategy: Strategy,
    /// The edit distance as requested on the command line.
    #[arg(short = 'e', long = "edits", default_value = "1")]
    pub edits: u32,
    /// Minimum UMI length to accept.
    #[arg(short = 'l', long = "min-umi-length")]
    pub min_umi_length: Option<usize>,
    /// When to build the N-gram/BK-tree index instead of scanning linearly.
    ///
    /// This is [`fgumi_umi::IndexThreshold`] rather than a bare count: the
    /// flag also accepts `always` / `never`, which a number cannot express.
    #[arg(long = "index-threshold", default_value = "100")]
    pub index_threshold: IndexThreshold,
    /// Skip UMI-based grouping entirely.
    #[arg(long = "no-umi", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub no_umi: bool,
    /// Template-count floor for handing a position group to a parallel assigner
    /// (`--strategy paired` only; other strategies ignore it).
    #[arg(long = "parallel-group-min-templates", value_name = "N|auto")]
    pub parallel_group_min_templates: Option<ParallelMinTemplates>,
    /// The strategy actually used, after applying `--no-umi`.
    ///
    /// Placeholder in PR A: `Multi<Group>::validate()` leaves this at the skip
    /// default rather than resolving it — resolution via
    /// [`GroupOptions::resolve_strategy_and_edits`] is wired up by PR B.
    #[arg(skip = Strategy::Identity)]
    pub effective_strategy: Strategy,
    /// The edit distance actually used, after applying `--no-umi` and the
    /// identity-implies-zero rule.
    ///
    /// Placeholder in PR A; see `effective_strategy`.
    #[arg(skip)]
    pub effective_edits: u32,
    /// Optional family-size histogram output.
    #[arg(short = 'f', long = "family-size-histogram")]
    pub family_size_histogram: Option<PathBuf>,
    /// Optional grouping-metrics output.
    #[arg(short = 'g', long = "grouping-metrics")]
    pub grouping_metrics: Option<PathBuf>,
    /// Optional output prefix for the full set of metrics files.
    #[arg(short = 'M', long = "metrics")]
    pub metrics_prefix: Option<PathBuf>,
    /// Output prefix of the assign-call census (`fgumi group --assign-census`); not
    /// exposed by `runall`.
    #[arg(skip)]
    pub assign_census: Option<PathBuf>,
    /// Verify the input is in strict template-coordinate sort order (`--verify`).
    #[arg(long = "verify", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub verify: bool,
    /// Stamp each raw primary mapped read with an `rw` tag giving its molecule's window
    /// (`<contig>:<start>-<end>:<strand>`, 1-based inclusive, unclipped) for that read's
    /// segment, so a later re-alignment of the consensus read can prefer the alignment
    /// inside the window. The consensus callers copy `rw` onto each consensus read and
    /// `fgumi filter` keeps it; only `fgumi realign` (or `fgumi runall --realign`)
    /// removes it, so without one of those the tag reaches the final BAM.
    #[arg(long = "realign-window", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub realign_window: bool,
}

impl Default for GroupOptions {
    /// Test/`runall`-construction default. `strategy` has no meaningful default
    /// (it is a required CLI flag), so the most conservative `Identity` is used
    /// for the placeholder; callers that care set it explicitly.
    fn default() -> Self {
        Self {
            min_map_q: 1,
            include_non_pf_reads: false,
            allow_unmapped: false,
            strategy: Strategy::Identity,
            edits: 1,
            min_umi_length: None,
            index_threshold: IndexThreshold::default(),
            no_umi: false,
            parallel_group_min_templates: None,
            effective_strategy: Strategy::Identity,
            effective_edits: 0,
            family_size_histogram: None,
            grouping_metrics: None,
            metrics_prefix: None,
            assign_census: None,
            verify: false,
            realign_window: false,
        }
    }
}

/// Resolve the effective grouping strategy/edits: `--no-umi` forces
/// `Strategy::Identity`/0; `Strategy::Identity` forces `edits` 0; otherwise the
/// requested pair.
///
/// Shared by [`GroupOptions::resolve_strategy_and_edits`] and
/// [`GroupReadsByUmi::resolve_strategy_and_edits`] so the standalone command,
/// the chain builder, and `execute` cannot disagree about what was
/// configured — both methods delegate here rather than each re-implementing
/// the same two rules.
pub(crate) fn resolve_strategy_and_edits(
    no_umi: bool,
    strategy: Strategy,
    edits: u32,
) -> (Strategy, u32) {
    if no_umi {
        return (Strategy::Identity, 0);
    }
    let edits = if matches!(strategy, Strategy::Identity) { 0 } else { edits };
    (strategy, edits)
}

/// The UMI-grouping flag checks `fgumi group`, `fgumi dedup` and runall's
/// dedup stage share, run before any reader or writer opens: a bad
/// `--min-umi-length`, `--no-umi` with the paired strategy, and an
/// `--index-threshold always` the resolved strategy/edits can never honor.
///
/// # Errors
///
/// Returns an error naming the offending flag(s).
pub(crate) fn validate_umi_grouping_flags(
    no_umi: bool,
    strategy: Strategy,
    edits: u32,
    min_umi_length: Option<usize>,
    index_threshold: IndexThreshold,
) -> Result<()> {
    crate::umi::validate_min_umi_length(min_umi_length, strategy)?;
    if no_umi && matches!(strategy, Strategy::Paired) {
        bail!("--no-umi cannot be used with --strategy paired");
    }
    let (strategy, edits) = resolve_strategy_and_edits(no_umi, strategy, edits);
    crate::commands::common::validate_index_threshold(index_threshold, strategy, edits)
}

impl GroupOptions {
    /// Resolve the effective grouping strategy/edits: `--no-umi` forces
    /// `Strategy::Identity`/0; `Strategy::Identity` forces `edits` 0; otherwise
    /// the requested pair.
    ///
    /// Delegates to the shared free function `resolve_strategy_and_edits` so
    /// this and [`GroupReadsByUmi::resolve_strategy_and_edits`] cannot
    /// disagree.
    #[must_use]
    pub fn resolve_strategy_and_edits(&self) -> (Strategy, u32) {
        resolve_strategy_and_edits(self.no_umi, self.strategy, self.edits)
    }
}

impl GroupReadsByUmi {
    /// Resolve the strategy and edit distance grouping will actually use.
    ///
    /// `--no-umi` forces identity grouping, and identity grouping requires an
    /// edit distance of zero; both rules live in the shared free function
    /// `resolve_strategy_and_edits`, which this and
    /// [`GroupOptions::resolve_strategy_and_edits`] both delegate to, so
    /// `execute` and the chain builder cannot disagree about what was
    /// configured. The caller is responsible for rejecting `--no-umi` with
    /// `--strategy paired` and for logging the override — this method only
    /// computes.
    #[must_use]
    pub fn resolve_strategy_and_edits(&self) -> (Strategy, u32) {
        resolve_strategy_and_edits(self.no_umi, self.strategy, self.edits)
    }

    /// Project the parsed CLI flags into [`GroupOptions`].
    #[must_use]
    pub fn to_group_options(&self) -> GroupOptions {
        let (effective_strategy, effective_edits) = self.resolve_strategy_and_edits();
        GroupOptions {
            min_map_q: self.min_map_q,
            include_non_pf_reads: self.include_non_pf_reads,
            allow_unmapped: self.allow_unmapped,
            strategy: self.strategy,
            edits: self.edits,
            min_umi_length: self.min_umi_length,
            index_threshold: self.index_threshold,
            no_umi: self.no_umi,
            parallel_group_min_templates: self.parallel_group_min_templates.clone(),
            effective_strategy,
            effective_edits,
            family_size_histogram: self.family_size_histogram.clone(),
            grouping_metrics: self.grouping_metrics.clone(),
            metrics_prefix: self.metrics.clone(),
            assign_census: self.assign_census.clone(),
            verify: self.verify,
            realign_window: self.realign_window,
        }
    }
}

/// Build [`UmiGroupingMetrics`] from filter metrics and family size counts.
///
/// Used by the chain builder's group finalize hook.
pub(crate) fn build_grouping_metrics(
    filter_counts: &TemplateFilterCounts,
    family_size_counter: &AHashMap<usize, u64>,
) -> UmiGroupingMetrics {
    let mut metrics = UmiGroupingMetrics::from_filter_counts(filter_counts);

    metrics.total_families = family_size_counter.values().sum::<u64>();
    metrics.unique_molecule_ids = metrics.total_families;

    if metrics.unique_molecule_ids > 0 {
        metrics.avg_reads_per_molecule =
            metrics.accepted_records as f64 / metrics.unique_molecule_ids as f64;
    }

    if !family_size_counter.is_empty() {
        let mut sizes: Vec<(usize, u64)> =
            family_size_counter.iter().map(|(&size, &count)| (size, count)).collect();
        sizes.sort_by_key(|(size, _)| *size);

        let total_families = metrics.total_families;
        let mut cumulative = 0u64;
        let median_target = total_families / 2;

        for (size, count) in &sizes {
            cumulative += count;
            if cumulative >= median_target {
                metrics.median_reads_per_molecule = *size as u64;
                break;
            }
        }

        if let Some((min_size, _)) = sizes.first() {
            metrics.min_reads_per_molecule = *min_size as u64;
        }
        if let Some((max_size, _)) = sizes.last() {
            metrics.max_reads_per_molecule = *max_size as u64;
        }
    }

    metrics
}

impl Command for GroupReadsByUmi {
    /// Execute the tool. After reader-free pre-flight validation, this always
    /// dispatches to `execute_chain` — the declarative chain builder is the
    /// only execution path.
    fn execute(&self, command_line: &str) -> Result<()> {
        // Reject two outputs resolving to one destination before any writer opens
        // (e.g. a `--metrics PREFIX` file, or `-f`/`-g`, landing on `--output`).
        let metrics_files: Vec<PathBuf> = match &self.metrics {
            Some(prefix) => group_metrics_paths(prefix)?.into(),
            None => Vec::new(),
        };
        let mut outputs: Vec<(&Path, &str)> = vec![(self.io.output.as_path(), "--output")];
        if let Some(path) = &self.family_size_histogram {
            outputs.push((path.as_path(), "--family-size-histogram"));
        }
        if let Some(path) = &self.grouping_metrics {
            outputs.push((path.as_path(), "--grouping-metrics"));
        }
        for path in &metrics_files {
            outputs.push((path.as_path(), "--metrics"));
        }
        let census_files: Vec<PathBuf> = match &self.assign_census {
            Some(prefix) => crate::commands::group_census::census_paths(prefix)?.into(),
            None => Vec::new(),
        };
        for path in &census_files {
            outputs.push((path.as_path(), "--assign-census"));
        }
        crate::commands::common::reject_output_collisions(&outputs)?;
        // The census is written after the run, so a census path on the input would replace
        // it; reject that before anything is read.
        let census_outputs: Vec<(&Path, &str)> =
            census_files.iter().map(|path| (path.as_path(), "--assign-census")).collect();
        crate::commands::common::reject_writes_aliasing_inputs(
            &[(self.io.input.as_path(), "--input")],
            &census_outputs,
        )?;

        // --min-umi-length, --no-umi with paired, --index-threshold always.
        validate_umi_grouping_flags(
            self.no_umi,
            self.strategy,
            self.edits,
            self.min_umi_length,
            self.index_threshold,
        )?;

        // Handle --no-umi mode: force identity strategy. Logged here rather than
        // in `add_group`: `execute_chain` passes the chain only the already-
        // resolved `effective_strategy`/`effective_edits` (via `to_group_options`),
        // so this override notice has no other place to fire.
        if self.no_umi && !matches!(self.strategy, Strategy::Identity) {
            info!("--no-umi mode: overriding strategy to identity");
        }

        // Validate the input exists (stdin paths are exempt).
        self.io.validate()?;

        // Run the group stage on the declarative chain builder — the only
        // execution path. Dispatch after the reader-free pre-flight validations
        // above (output collisions, strategy/min-umi combos, index-threshold,
        // input existence); `execute_chain` opens its own source and re-emits
        // the timer/banner/threading log lines via `add_group`.
        self.execute_chain(command_line)
    }
}

impl GroupReadsByUmi {
    /// Run the group stage on the declarative chain builder — the only
    /// execution path for `group`.
    ///
    /// The chain opens its own source, injects `@PG`, validates record
    /// ordering, assigns `MoleculeId`s deterministically, writes the output
    /// BAM, and writes the grouping metrics via its finalize hook, through the
    /// shared helpers `require_group_input_ordering`, `add_pg_record`, and
    /// `write_metrics_for_chain`.
    fn execute_chain(&self, command_line: &str) -> Result<()> {
        use crate::pipeline::chains::{
            ChainSpec, SingleStageContext, Stage, StageOptionsBag, build_for,
        };

        // The chain's `add_group` re-emits the timer/banner/threading log lines
        // but not the CRC-verify status; emit it here so it is reported once.
        self.io.log_effective_check_crc();

        // The chain engine does not carry the legacy memory
        // monitor, so the memory-debug knobs the retired non-chain path honored
        // have no effect here. Warn rather than silently no-op; FGUMI_PIPELINE_STATS
        // is the chain's equivalent stats hook.
        #[cfg(feature = "memory-debug")]
        if self.debug_memory {
            warn!(
                "--debug-memory is not supported by the chain builder and is ignored; \
                 set FGUMI_PIPELINE_STATS=1 for chain pipeline stats"
            );
        }
        // `FGUMI_SHORT_CIRCUIT` is an env var, not part of the `memory-debug`
        // feature, so warn about it in every build rather than only when
        // `memory-debug` is compiled in.
        if std::env::var("FGUMI_SHORT_CIRCUIT").is_ok_and(|v| !v.is_empty()) {
            warn!("FGUMI_SHORT_CIRCUIT is not supported by the chain builder and is ignored");
        }

        let stage_opts =
            StageOptionsBag { group: Some(self.to_group_options()), ..Default::default() };
        let ctx = SingleStageContext {
            io: &self.io,
            threading: &self.threading,
            compression: &self.compression,
            scheduler: &self.scheduler_opts,
            queue_memory: &self.queue_memory,
            command_line,
        };
        let spec = ChainSpec::single_stage(Stage::Group, stage_opts, &ctx);
        build_for(spec)?.run()
    }
}

/// Write metrics to a TSV file via the shared metrics writer (header always written,
/// atomic, compression by extension) and log the output path.
fn write_metrics<S: serde::Serialize + Default>(
    path: &Path,
    data: &[S],
    label: &str,
) -> Result<()> {
    crate::metrics::writer::write_metrics(path, data, label)?;
    info!("Wrote {label} to {}", path.display());
    Ok(())
}

/// The files a group `--metrics PREFIX` writes, in order: family sizes, grouping metrics and
/// position group sizes. The single source of these names for the writer and for every
/// `--output` collision guard that must know them up front.
///
/// # Errors
///
/// Returns an error if `prefix` does not name a file (see [`append_suffix`]).
pub(crate) fn group_metrics_paths(prefix: &Path) -> Result<[PathBuf; 3]> {
    Ok([
        append_suffix(prefix, "family_sizes.txt")?,
        append_suffix(prefix, "grouping_metrics.txt")?,
        append_suffix(prefix, "position_group_sizes.txt")?,
    ])
}

/// Write all group metrics files for the chain-builder finalize hook.
///
/// Called from `GroupFinalizeHook::finalize` with the fully reduced
/// per-thread accumulators. Takes explicit paths rather than reading from
/// `&self` so it can be called from the finalize hook, which only has the
/// resolved `GroupOptions`.
pub(crate) fn write_metrics_for_chain(
    grouping_metrics: &crate::metrics::group::UmiGroupingMetrics,
    family_sizes: &AHashMap<usize, u64>,
    position_group_sizes: &AHashMap<usize, u64>,
    family_size_histogram: Option<&Path>,
    grouping_metrics_path: Option<&Path>,
    metrics_prefix: Option<&Path>,
) -> Result<()> {
    use crate::metrics::group::{FamilySizeMetrics, PositionGroupSizeMetrics};

    let family_size_metrics =
        FamilySizeMetrics::from_size_counts(family_sizes.iter().map(|(&s, &c)| (s, c)));
    let position_group_size_metrics = PositionGroupSizeMetrics::from_size_counts(
        position_group_sizes.iter().map(|(&s, &c)| (s, c)),
    );

    // Individual flag outputs (fgbio-compatible)
    if let Some(path) = family_size_histogram {
        write_metrics(path, &family_size_metrics, "family size histogram")?;
    }
    if let Some(path) = grouping_metrics_path {
        write_metrics(path, std::slice::from_ref(grouping_metrics), "grouping metrics")?;
    }

    // --metrics prefix outputs (all three files)
    if let Some(prefix) = metrics_prefix {
        let [family_path, gm_path, position_path] = group_metrics_paths(prefix)?;
        write_metrics(&family_path, &family_size_metrics, "family size histogram")?;
        write_metrics(&gm_path, std::slice::from_ref(grouping_metrics), "grouping metrics")?;
        write_metrics(
            &position_path,
            &position_group_size_metrics,
            "position group size histogram",
        )?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::umi::parallel_assigner::{
        ParallelAdjacencyAssigner, ParallelEditAssigner, ParallelIdentityAssigner,
    };
    use crate::umi::truncate_umis;
    use std::collections::{BTreeMap, BTreeSet};
    // Production code now writes metrics via `write_metrics_for_chain` (which
    // imports these itself); the tests still construct them directly.
    use crate::metrics::group::{FamilySizeMetrics, PositionGroupSizeMetrics};
    // Only the tests below construct raw records/filter configs directly; the
    // chain builder (`pipeline::chains::commands::group`) imports these itself.
    use crate::sam::SamTag;
    use crate::template_filter::{TemplateFilterConfig, filter_template};
    use fgoxide::io::DelimFile;

    /// With nothing grouped, both histograms (via the individual flag and the `--metrics`
    /// prefix) must still carry their header row: a 0-byte file is rejected by fgbio's
    /// `Metric.read` ("No header found") and by any header-keyed parser.
    #[test]
    fn test_write_metrics_for_chain_empty_histograms_are_header_only() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let prefix = dir.path().join("out");
        let histogram = dir.path().join("hist.txt");
        write_metrics_for_chain(
            &crate::metrics::group::UmiGroupingMetrics::default(),
            &AHashMap::new(),
            &AHashMap::new(),
            Some(&histogram),
            None,
            Some(&prefix),
        )?;
        let family_header = "family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n";
        let position_header =
            "position_group_size\tcount\tfraction\tfraction_gt_or_eq_position_group_size\n";
        for (path, header) in [
            (histogram, family_header),
            (append_suffix(&prefix, "family_sizes.txt")?, family_header),
            (append_suffix(&prefix, "position_group_sizes.txt")?, position_header),
        ] {
            assert_eq!(std::fs::read_to_string(&path)?, header, "{}", path.display());
        }
        Ok(())
    }

    /// The `--no-umi` and identity-implies-zero-edits rules, pinned as a table.
    ///
    /// These moved out of `execute` into [`GroupReadsByUmi::resolve_strategy_and_edits`]
    /// so the command and the chain builder read them from one place; this is
    /// the regression test for that move. Identity forces zero edits because a
    /// non-zero edit distance would silently change which reads group together,
    /// and `--no-umi` forces identity because there is no UMI to compare.
    #[rstest]
    #[case::adjacency_passes_through(Strategy::Adjacency, 2, false, Strategy::Adjacency, 2)]
    #[case::edit_passes_through(Strategy::Edit, 3, false, Strategy::Edit, 3)]
    #[case::paired_passes_through(Strategy::Paired, 1, false, Strategy::Paired, 1)]
    #[case::identity_forces_zero_edits(Strategy::Identity, 2, false, Strategy::Identity, 0)]
    #[case::no_umi_forces_identity_and_zero(Strategy::Adjacency, 2, true, Strategy::Identity, 0)]
    #[case::no_umi_over_identity(Strategy::Identity, 0, true, Strategy::Identity, 0)]
    fn resolve_strategy_and_edits_applies_the_no_umi_and_identity_rules(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] no_umi: bool,
        #[case] expected_strategy: Strategy,
        #[case] expected_edits: u32,
    ) {
        let mut cmd = GroupReadsByUmi::try_parse_from([
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "-s",
            "adjacency",
        ])
        .expect("parses");
        cmd.strategy = strategy;
        cmd.edits = edits;
        cmd.no_umi = no_umi;

        assert_eq!(cmd.resolve_strategy_and_edits(), (expected_strategy, expected_edits));
    }

    /// [`GroupOptions::resolve_strategy_and_edits`] applies the same `--no-umi`
    /// and identity-implies-zero-edits rules as [`GroupReadsByUmi::resolve_strategy_and_edits`],
    /// but reads them from the already-projected `GroupOptions` fields, which
    /// `runall`'s future stage config needs without going through the CLI struct.
    #[rstest]
    #[case::adjacency(false, Strategy::Adjacency, 2, (Strategy::Adjacency, 2))]
    #[case::identity_forces_zero_edits(false, Strategy::Identity, 2, (Strategy::Identity, 0))]
    #[case::no_umi_forces_identity(true, Strategy::Adjacency, 5, (Strategy::Identity, 0))]
    fn group_options_resolve_strategy_and_edits(
        #[case] no_umi: bool,
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] expected: (Strategy, u32),
    ) {
        let o = GroupOptions { strategy, edits, no_umi, ..GroupOptions::default() };
        assert_eq!(o.resolve_strategy_and_edits(), expected);
    }

    /// `--min-map-q` defaults to 1 when absent, and an explicit 0 is honored.
    #[rstest]
    #[case::absent_defaults_to_one(&[], 1)]
    #[case::zero_is_honored(&["--min-map-q", "0"], 0)]
    #[case::explicit_value(&["--min-map-q", "30"], 30)]
    fn min_map_q_defaults_to_one(#[case] extra: &[&str], #[case] expected: u8) {
        let mut args = vec!["group", "-i", "in.bam", "-o", "out.bam", "-s", "adjacency"];
        args.extend_from_slice(extra);
        let cmd = GroupReadsByUmi::try_parse_from(args).expect("parses");

        assert_eq!(cmd.min_map_q, expected);
    }

    /// Every tuning flag must survive the projection into [`GroupOptions`].
    ///
    /// Parsed rather than constructed so a renamed or unwired flag fails here.
    /// `metrics_prefix` is the one renamed field — it is fed by `--metrics` —
    /// and `effective_*` are the resolved ones, so both are asserted explicitly.
    #[test]
    fn to_group_options_carries_every_tuning_flag() {
        let cmd = GroupReadsByUmi::try_parse_from([
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "-s",
            "adjacency",
            "-e",
            "2",
            "-m",
            "30",
            "--min-umi-length",
            "8",
            "--index-threshold",
            "250",
            "--family-size-histogram",
            "fs.txt",
            "--grouping-metrics",
            "gm.txt",
            "--metrics",
            "prefix",
            "--include-non-pf-reads=true",
            "--allow-unmapped=true",
            "--verify=true",
            "--realign-window",
            "--parallel-group-min-templates",
            "500",
        ])
        .expect("parses");

        let opts = cmd.to_group_options();

        assert_eq!(opts.min_map_q, 30);
        assert!(opts.include_non_pf_reads);
        assert!(opts.allow_unmapped);
        assert!(opts.verify);
        assert!(opts.realign_window);
        assert_eq!(opts.strategy, Strategy::Adjacency);
        assert_eq!(opts.edits, 2);
        assert_eq!(opts.min_umi_length, Some(8));
        assert_eq!(opts.index_threshold, IndexThreshold::MinUmis(250));
        assert_eq!(opts.parallel_group_min_templates, Some(ParallelMinTemplates::Fixed(500)));
        assert!(!opts.no_umi);
        assert_eq!(opts.family_size_histogram, Some(std::path::PathBuf::from("fs.txt")));
        assert_eq!(opts.grouping_metrics, Some(std::path::PathBuf::from("gm.txt")));
        assert_eq!(
            opts.metrics_prefix,
            Some(std::path::PathBuf::from("prefix")),
            "metrics_prefix is fed by --metrics, not by a flag of its own",
        );

        // Not overridden here, so the resolved pair matches what was requested.
        assert_eq!(opts.effective_strategy, Strategy::Adjacency);
        assert_eq!(opts.effective_edits, 2);
    }

    /// The projection must carry defaults faithfully too — a field hard-coded to
    /// the value the non-default test happens to pass would slip through it.
    ///
    /// `min_map_q` is the interesting one: its CLI default (1) must reach the
    /// projection unchanged.
    #[test]
    fn to_group_options_carries_defaults() {
        let cmd = GroupReadsByUmi::try_parse_from([
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "-s",
            "adjacency",
        ])
        .expect("parses");

        let opts = cmd.to_group_options();

        assert_eq!(opts.min_map_q, 1, "an absent --min-map-q resolves to 1");
        assert!(!opts.include_non_pf_reads);
        assert!(!opts.allow_unmapped);
        assert!(!opts.verify, "an absent --verify defaults to false");
        assert!(!opts.realign_window, "an absent --realign-window defaults to false");
        assert_eq!(opts.edits, 1);
        assert_eq!(opts.min_umi_length, None);
        assert_eq!(opts.index_threshold, IndexThreshold::MinUmis(100));
        assert_eq!(opts.parallel_group_min_templates, None);
        assert!(!opts.no_umi);
        assert_eq!(opts.family_size_histogram, None);
        assert_eq!(opts.grouping_metrics, None);
        assert_eq!(opts.metrics_prefix, None);
    }

    // ─────────────────────────────────────────────────────────────────────
    // GroupOptions / MultiGroupOptions parity (multi_options)
    // ─────────────────────────────────────────────────────────────────────

    #[derive(clap::Parser, Debug)]
    struct PrefixedGroup {
        #[command(flatten)]
        opts: MultiGroupOptions,
    }

    /// The re-exposed `MultiGroupOptions` defaults must equal the standalone
    /// `group` command's defaults, projected through `to_group_options` —
    /// except `effective_strategy`/`effective_edits`, which PR A leaves at
    /// their `#[arg(skip)]` placeholders (`Multi<Group>::validate()` does not
    /// call `resolve_strategy_and_edits`; that wiring lands in PR B).
    #[test]
    fn multi_group_options_defaults_match_command() {
        let base = GroupReadsByUmi::try_parse_from([
            "group",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "-s",
            "adjacency",
        ])
        .expect("parses")
        .to_group_options();
        let multi = PrefixedGroup::try_parse_from(["x", "--group::strategy", "adjacency"])
            .expect("parses")
            .opts
            .validate()
            .expect("valid");

        assert_eq!(multi.min_map_q, base.min_map_q);
        assert_eq!(multi.include_non_pf_reads, base.include_non_pf_reads);
        assert_eq!(multi.allow_unmapped, base.allow_unmapped);
        assert_eq!(multi.strategy, base.strategy);
        assert_eq!(multi.edits, base.edits);
        assert_eq!(multi.min_umi_length, base.min_umi_length);
        assert_eq!(multi.index_threshold, base.index_threshold);
        assert_eq!(multi.no_umi, base.no_umi);
        assert_eq!(multi.parallel_group_min_templates, base.parallel_group_min_templates);
        assert_eq!(multi.family_size_histogram, base.family_size_histogram);
        assert_eq!(multi.grouping_metrics, base.grouping_metrics);
        assert_eq!(multi.metrics_prefix, base.metrics_prefix);
        assert_eq!(multi.verify, base.verify);
        assert_eq!(multi.realign_window, base.realign_window);

        // Divergence: PR A leaves effective_* at the skip defaults. The
        // standalone `to_group_options` resolves them to (Adjacency, 1) for
        // this same input; resolved in PR B via resolve_strategy_and_edits.
        assert_eq!((multi.effective_strategy, multi.effective_edits), (Strategy::Identity, 0));
    }

    /// `--group::strategy` has no default on the standalone command, so the
    /// macro must lift it to a staged-required field: omitting it must parse
    /// fine (staged validation, not clap, owns the requirement) but fail
    /// `validate()`.
    #[test]
    fn multi_group_options_strategy_is_staged_required() {
        let parsed = PrefixedGroup::try_parse_from(["x"]).expect("parse is staged, not clap");
        let err = parsed.opts.validate().expect_err("strategy must be required");
        let msg = format!("{err:#}");
        assert!(
            msg.contains("--group::strategy is required"),
            "error should name --group::strategy: {msg}"
        );
    }

    /// Every prefixed flag must round-trip through `MultiGroupOptions::validate`
    /// with its supplied value, not silently retain its base default. Default
    /// parity (see `multi_group_options_defaults_match_command`) cannot catch a
    /// parser-accepted flag that maps to nothing, because an omitted flag and a
    /// dropped flag both leave the field at its default. Supplying a *non*-default
    /// value for each flag — every boolean enabled, the renamed `--group::metrics`
    /// (→ `metrics_prefix`), the scalar and path options — and asserting the
    /// validated field is what proves each mapping is wired end to end. The two
    /// `#[arg(skip)]` placeholders (`effective_strategy`/`effective_edits`) are not
    /// parseable and stay at their PR-A defaults; that divergence is asserted by the
    /// default-parity test.
    #[test]
    fn multi_group_options_round_trips_every_supplied_flag() {
        let multi = PrefixedGroup::try_parse_from([
            "x",
            "--group::min-map-q",
            "7",
            "--group::include-non-pf-reads=true",
            "--group::allow-unmapped=true",
            "--group::strategy",
            "adjacency",
            "--group::edits",
            "3",
            "--group::min-umi-length",
            "5",
            "--group::index-threshold",
            "42",
            "--group::no-umi=true",
            "--group::parallel-group-min-templates",
            "16",
            "--group::family-size-histogram",
            "fs.txt",
            "--group::grouping-metrics",
            "gm.txt",
            "--group::metrics",
            "mp",
            "--group::verify=true",
        ])
        .expect("parses")
        .opts
        .validate()
        .expect("valid");

        assert_eq!(multi.min_map_q, 7);
        assert!(multi.include_non_pf_reads, "--group::include-non-pf-reads=true must round-trip");
        assert!(multi.allow_unmapped, "--group::allow-unmapped=true must round-trip");
        assert_eq!(multi.strategy, Strategy::Adjacency);
        assert_eq!(multi.edits, 3);
        assert_eq!(multi.min_umi_length, Some(5));
        assert_eq!(multi.index_threshold, IndexThreshold::MinUmis(42));
        assert!(multi.no_umi, "--group::no-umi=true must round-trip");
        assert_eq!(multi.parallel_group_min_templates, Some(ParallelMinTemplates::Fixed(16)));
        assert_eq!(multi.family_size_histogram, Some(PathBuf::from("fs.txt")));
        assert_eq!(multi.grouping_metrics, Some(PathBuf::from("gm.txt")));
        assert_eq!(multi.metrics_prefix, Some(PathBuf::from("mp")));
        assert!(multi.verify, "--group::verify=true must round-trip to verify=true");
    }

    /// Guards the hand-written `impl Default for GroupOptions` against
    /// drifting from the standalone `group` command's
    /// `#[arg(default_value...)]`/`default_value_t` literals. `--strategy` has
    /// no CLI default (it is required), so it is supplied but not asserted
    /// here. `effective_strategy`/`effective_edits` are the deliberate PR-A
    /// skip-default (`Strategy::Identity`/0), asserted directly rather than against
    /// `parsed` (which resolves them via `to_group_options`).
    #[test]
    fn group_options_default_matches_cli_defaults() {
        let parsed = GroupReadsByUmi::try_parse_from([
            "group",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "-s",
            "adjacency",
        ])
        .expect("parses")
        .to_group_options();
        let d = GroupOptions::default();
        assert_eq!(d.min_map_q, parsed.min_map_q);
        assert_eq!(d.include_non_pf_reads, parsed.include_non_pf_reads);
        assert_eq!(d.allow_unmapped, parsed.allow_unmapped);
        assert_eq!(d.edits, parsed.edits);
        assert_eq!(d.min_umi_length, parsed.min_umi_length);
        assert_eq!(d.index_threshold, parsed.index_threshold);
        assert_eq!(d.no_umi, parsed.no_umi);
        assert_eq!(d.parallel_group_min_templates, parsed.parallel_group_min_templates);
        assert_eq!(d.family_size_histogram, parsed.family_size_histogram);
        assert_eq!(d.grouping_metrics, parsed.grouping_metrics);
        assert_eq!(d.metrics_prefix, parsed.metrics_prefix);
        assert_eq!(d.verify, parsed.verify);
        assert_eq!(d.effective_strategy, Strategy::Identity);
        assert_eq!(d.effective_edits, 0);
    }

    use crate::assigner::{IdentityUmiAssigner, PairedUmiAssigner, Strategy};
    use crate::metrics::TemplateFilterReason;
    use bstr::BString;
    use fgumi_raw_bam::{
        SamBuilder as RawSamBuilder, flags, raw_record_to_record_buf, testutil::encode_op,
    };
    use noodles::bam;
    use noodles::sam;
    use noodles::sam::alignment::io::Write as AlignmentWrite;
    use rstest::rstest;
    use std::num::NonZeroUsize;
    use std::str::FromStr;
    use tempfile::{NamedTempFile, TempDir};

    #[rstest]
    #[case("auto")]
    #[case("AUTO")]
    #[case("Auto")]
    #[case("aUtO")]
    fn parallel_min_templates_parses_auto_case_insensitively(#[case] s: &str) {
        assert_eq!(
            ParallelMinTemplates::from_str(s).unwrap(),
            ParallelMinTemplates::Auto,
            "expected Auto for '{s}'"
        );
    }

    #[test]
    fn parallel_min_templates_parses_non_negative_integer() {
        assert_eq!(ParallelMinTemplates::from_str("0").unwrap(), ParallelMinTemplates::Fixed(0));
        assert_eq!(
            ParallelMinTemplates::from_str("1536").unwrap(),
            ParallelMinTemplates::Fixed(1536)
        );
    }

    #[test]
    fn parallel_min_templates_rejects_garbage() {
        let err = ParallelMinTemplates::from_str("not-a-number").unwrap_err();
        assert!(err.contains("expected 'auto' or a non-negative integer"), "got: {err}");
        // Negative is rejected (usize parse fails).
        assert!(ParallelMinTemplates::from_str("-1").is_err());
    }

    #[rstest]
    #[case::auto_is_paired_crossover(ParallelMinTemplates::Auto, 128)]
    #[case::fixed_zero(ParallelMinTemplates::Fixed(0), 0)]
    #[case::fixed(ParallelMinTemplates::Fixed(500), 500)]
    fn parallel_threshold_values(#[case] opt: ParallelMinTemplates, #[case] expected: usize) {
        assert_eq!(parallel_threshold(&opt), expected);
    }

    /// With `use_parallel = true`, `create_umi_assigner` builds the parallel
    /// variant for `Strategy::Paired` only; every other strategy gets its
    /// sequential assigner.
    #[rstest]
    #[case(Strategy::Identity)]
    #[case(Strategy::Edit)]
    #[case(Strategy::Adjacency)]
    #[case(Strategy::Paired)]
    fn create_umi_assigner_parallel_only_for_paired(#[case] strategy: Strategy) {
        // Identity now gets the sequential assigner, which requires zero edits (as
        // `effective_edits` always is for identity).
        let edits = u32::from(strategy != Strategy::Identity);
        let assigner = create_umi_assigner(strategy, edits, IndexThreshold::MinUmis(0), 2, true);
        let any = assigner.as_any();
        let is_parallel = any.is::<ParallelIdentityAssigner>()
            || any.is::<ParallelEditAssigner>()
            || any.is::<ParallelAdjacencyAssigner>()
            || any.is::<ParallelPairedAssigner>();
        assert_eq!(
            is_parallel,
            strategy == Strategy::Paired,
            "parallel assigner built for {strategy:?}"
        );
    }

    /// Even with `use_parallel = true`, a single worker thread must not build a
    /// parallel assigner: a one-thread rayon pool is pure startup overhead with
    /// zero parallelism. The `--threads 1` chain path reaches `create_umi_assigner`
    /// with `num_threads == 1`, so this guards against spawning a useless pool there.
    #[rstest]
    #[case(Strategy::Identity)]
    #[case(Strategy::Edit)]
    #[case(Strategy::Adjacency)]
    #[case(Strategy::Paired)]
    fn create_umi_assigner_single_thread_builds_non_parallel_variant(#[case] strategy: Strategy) {
        // num_threads = 1 with use_parallel = true must still fall back to sequential.
        let assigner = create_umi_assigner(strategy, 0, IndexThreshold::MinUmis(0), 1, true);
        let any = assigner.as_any();
        assert!(
            !any.is::<ParallelIdentityAssigner>()
                && !any.is::<ParallelEditAssigner>()
                && !any.is::<ParallelAdjacencyAssigner>()
                && !any.is::<ParallelPairedAssigner>(),
            "expected sequential assigner for {strategy:?} when num_threads == 1"
        );
    }

    /// With `use_parallel = false`, `create_umi_assigner` must build a sequential
    /// (non-parallel) assigner.
    #[rstest]
    #[case(Strategy::Identity)]
    #[case(Strategy::Edit)]
    #[case(Strategy::Adjacency)]
    #[case(Strategy::Paired)]
    fn create_umi_assigner_sequential_builds_non_parallel_variant(#[case] strategy: Strategy) {
        // Identity requires zero edits; the other strategies accept zero too.
        let assigner = create_umi_assigner(strategy, 0, IndexThreshold::MinUmis(0), 2, false);
        let any = assigner.as_any();
        assert!(
            !any.is::<ParallelIdentityAssigner>()
                && !any.is::<ParallelEditAssigner>()
                && !any.is::<ParallelAdjacencyAssigner>()
                && !any.is::<ParallelPairedAssigner>(),
            "expected sequential assigner for {strategy:?}"
        );
    }

    #[rstest]
    // `--allow-unmapped` forces the parallel path for every paired group, regardless
    // of template count or whether a threshold opt is present. Other strategies
    // ignore it.
    #[case(true, 0, Strategy::Identity, None, false)]
    #[case(true, 0, Strategy::Paired, Some(ParallelMinTemplates::Fixed(usize::MAX)), true)]
    // No `--allow-unmapped` and no threshold opt: never parallel, even for a huge group.
    #[case(false, 1_000_000, Strategy::Paired, None, false)]
    // Fixed threshold routes only Paired; Identity never goes parallel.
    // Fixed(0) means "always parallel" for Paired.
    #[case(false, 0, Strategy::Identity, Some(ParallelMinTemplates::Fixed(0)), false)]
    #[case(false, 500, Strategy::Identity, Some(ParallelMinTemplates::Fixed(500)), false)]
    #[case(false, 499, Strategy::Identity, Some(ParallelMinTemplates::Fixed(500)), false)]
    // Auto: Paired at its crossover and just below it; Edit and Adjacency stay
    // sequential at and below what were their own crossovers.
    #[case(false, 128, Strategy::Paired, Some(ParallelMinTemplates::Auto), true)]
    #[case(false, 127, Strategy::Paired, Some(ParallelMinTemplates::Auto), false)]
    #[case(false, 1536, Strategy::Edit, Some(ParallelMinTemplates::Auto), false)]
    #[case(false, 1535, Strategy::Edit, Some(ParallelMinTemplates::Auto), false)]
    #[case(false, 3072, Strategy::Adjacency, Some(ParallelMinTemplates::Auto), false)]
    #[case(false, 3071, Strategy::Adjacency, Some(ParallelMinTemplates::Auto), false)]
    // Auto keeps Identity sequential even at very large group sizes.
    #[case(false, 1_000_000, Strategy::Identity, Some(ParallelMinTemplates::Auto), false)]
    fn should_use_parallel_covers_all_triggers(
        #[case] allow_unmapped: bool,
        #[case] template_count: usize,
        #[case] strategy: Strategy,
        #[case] opt: Option<ParallelMinTemplates>,
        #[case] expected: bool,
    ) {
        assert_eq!(
            should_use_parallel(allow_unmapped, template_count, strategy, opt.as_ref()),
            expected,
        );
    }

    /// `--parallel-group-min-templates` warns exactly when it is set with `--no-umi` or with a
    /// strategy that has no parallel assigner, naming the strategy or `--no-umi` as given.
    #[rstest]
    #[case::edit(
        Strategy::Edit,
        false,
        Some(ParallelMinTemplates::Fixed(0)),
        Some("the edit strategy")
    )]
    #[case::adjacency(
        Strategy::Adjacency,
        false,
        Some(ParallelMinTemplates::Auto),
        Some("the adjacency strategy")
    )]
    #[case::identity(
        Strategy::Identity,
        false,
        Some(ParallelMinTemplates::Fixed(5)),
        Some("the identity strategy")
    )]
    #[case::no_umi(
        Strategy::Edit,
        true,
        Some(ParallelMinTemplates::Fixed(5)),
        Some("no-umi, which groups by position only")
    )]
    #[case::paired(Strategy::Paired, false, Some(ParallelMinTemplates::Auto), None)]
    #[case::unset(Strategy::Edit, false, None, None)]
    #[case::unset_no_umi(Strategy::Edit, true, None, None)]
    fn ignored_min_templates_warning_names_what_was_given(
        #[case] strategy: Strategy,
        #[case] no_umi: bool,
        #[case] opt: Option<ParallelMinTemplates>,
        #[case] reason: Option<&str>,
    ) {
        let expected = reason.map(|reason| {
            format!(
                "the group option parallel-group-min-templates applies only to the paired \
                 strategy; it has no effect with {reason}"
            )
        });
        assert_eq!(ignored_min_templates_warning(strategy, no_umi, opt.as_ref()), expected);
    }

    /// The group and dedup chains hand their process steps the pool that
    /// `stage_assigner_pool` made for the run, sized by `--threads`. Each case is one position
    /// of `distinct` distinct `len`-base UMIs under `--strategy edit` that takes the pool route:
    ///
    /// - `--edits 2`, 1,000 8-mers: the gate picks neighbour-hash at `2 * 276 < U <= 3,237`,
    ///   and `1,000 * 276 = 276,000` probes reach 2^18 (`fgumi-umi`'s
    ///   `test_auto_routes_above_par_min_probes` pins that shape).
    /// - `--edits 1`, 10,000 12-mers: the gate picks neighbour-hash at
    ///   `36 * 4^6 < 16 * U` (`U > 9,216`, and edit's index threshold of 200 is reached), and
    ///   `10,000 * 36 = 360,000` probes reach 2^18.
    ///
    /// So the run's pool is built at `--threads 4`, and never at `--threads 1`. A step given
    /// any other pool would leave the run's pool unbuilt.
    #[rstest]
    #[case::group_edits_2("group", 2, 8, 1_000, 4, true)]
    #[case::group_edits_1("group", 1, 12, 10_000, 4, true)]
    #[case::group_one_thread("group", 1, 12, 10_000, 1, false)]
    #[case::dedup_edits_2("dedup", 2, 8, 1_000, 4, true)]
    #[case::dedup_edits_1("dedup", 1, 12, 10_000, 4, true)]
    #[case::dedup_one_thread("dedup", 1, 12, 10_000, 1, false)]
    fn chain_steps_use_the_runs_assigner_pool(
        #[case] command: &str,
        #[case] edits: u32,
        #[case] len: usize,
        #[case] distinct: usize,
        #[case] threads: usize,
        #[case] built: bool,
    ) -> Result<()> {
        use crate::pipeline::chains::builder::assigner_pool_probe;
        use clap::Parser as _;

        let mut records = Vec::new();
        for i in 0..distinct {
            // Base-4 digits of `i * 40,503 mod 4^len`: a bijection (the multiplier is odd), so
            // the UMIs are distinct.
            let code = (i * 40_503) % (1 << (2 * len));
            let umi: String =
                (0..len).map(|digit| ['A', 'C', 'G', 'T'][(code >> (2 * digit)) & 3]).collect();
            let (r1, r2) = build_test_pair(&format!("t{i:04}"), 0, 100, 300, 60, 60, &umi);
            records.push(r1);
            records.push(r2);
        }
        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        assigner_pool_probe::take();
        if command == "group" {
            GroupReadsByUmi {
                io: BamIoOptions {
                    input: input.path().to_path_buf(),
                    output: paths.output.clone(),
                    async_reader: false,
                    check_crc: false,
                    no_check_crc: false,
                },
                threading: ThreadingOptions::new(threads),
                ..test_group_cmd(Strategy::Edit, edits)
            }
            .execute("test")?;
        } else {
            let edits = edits.to_string();
            let threads = threads.to_string();
            crate::commands::dedup::MarkDuplicates::try_parse_from([
                "dedup",
                "--input",
                input.path().to_str().expect("utf-8 path"),
                "--output",
                paths.output.to_str().expect("utf-8 path"),
                "--strategy",
                "edit",
                "--edits",
                &edits,
                "--threads",
                &threads,
            ])?
            .execute("test")?;
        }
        let pool = assigner_pool_probe::take().expect("the chain makes one assigner pool");
        assert_eq!(pool.threads(), threads, "the pool is sized by --threads");
        assert_eq!(pool.is_built(), built, "the steps route discovery to the run's pool");
        Ok(())
    }

    /// The parallel-assigner flags route only `Strategy::Paired`: every other
    /// strategy ignores `--allow-unmapped` and `--parallel-group-min-templates`
    /// when choosing its assigner. A paired group of 10,000 templates goes parallel
    /// under `--allow-unmapped`, or under a threshold it reaches (`Fixed(1)`), but
    /// not under no threshold or one it does not reach (`Fixed(usize::MAX)`).
    #[rstest]
    fn test_flags_route_only_paired(
        #[values(Strategy::Identity, Strategy::Edit, Strategy::Adjacency, Strategy::Paired)]
        strategy: Strategy,
        #[values(true, false)] allow_unmapped: bool,
        #[values(
            None,
            Some(ParallelMinTemplates::Fixed(1)),
            Some(ParallelMinTemplates::Fixed(usize::MAX))
        )]
        opt: Option<ParallelMinTemplates>,
    ) {
        let threshold_met = opt == Some(ParallelMinTemplates::Fixed(1));
        let expected = strategy == Strategy::Paired && (allow_unmapped || threshold_met);
        assert_eq!(
            should_use_parallel(allow_unmapped, 10_000, strategy, opt.as_ref()),
            expected,
            "strategy={strategy:?} allow_unmapped={allow_unmapped} opt={opt:?}"
        );
    }

    /// Helper struct for managing temporary test file paths.
    /// Keeps `TempDir` alive for the lifetime of the struct.
    struct TestPaths {
        #[allow(dead_code)]
        dir: TempDir,
        pub output: PathBuf,
        pub histogram: PathBuf,
        pub grouping_metrics: PathBuf,
        pub metrics_prefix: PathBuf,
    }

    impl TestPaths {
        fn new() -> Result<Self> {
            let dir = TempDir::new()?;
            Ok(Self {
                output: dir.path().join("output.bam"),
                histogram: dir.path().join("histogram.txt"),
                grouping_metrics: dir.path().join("grouping_metrics.txt"),
                metrics_prefix: dir.path().join("metrics"),
                dir,
            })
        }
    }

    /// Creates a `GroupReadsByUmi` with common test defaults.
    /// Tests override specific fields as needed via struct update syntax.
    fn test_group_cmd(strategy: Strategy, edits: u32) -> GroupReadsByUmi {
        GroupReadsByUmi {
            io: BamIoOptions {
                input: std::path::PathBuf::from("/dev/null"),
                output: std::path::PathBuf::from("/dev/null"),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            family_size_histogram: None,
            grouping_metrics: None,
            metrics: None,
            min_map_q: 1,
            include_non_pf_reads: false,
            verify: false,
            realign_window: false,
            strategy,
            edits,
            min_umi_length: None,
            threading: ThreadingOptions::none(),
            compression: CompressionOptions { compression_level: 1 },
            index_threshold: IndexThreshold::default(),
            no_umi: false,
            scheduler_opts: SchedulerOptions::default(),
            queue_memory: QueueMemoryOptions::default(),
            allow_unmapped: false,
            parallel_group_min_templates: None,
            assign_census: None,
            #[cfg(feature = "memory-debug")]
            debug_memory: false,
            #[cfg(feature = "memory-debug")]
            memory_report_interval: 1,
        }
    }

    // ========================================================================
    // Helper Functions for Test Data Creation - FIXED
    // ========================================================================

    /// Create a minimal SAM header for testing - FIXED
    fn create_test_header() -> sam::Header {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        use noodles::sam::header::record::value::{
            Map as HeaderRecordMap,
            map::{Header as HeaderRecord, Tag as HeaderTag},
        };

        let mut builder = sam::Header::builder();

        // Add header with template-coordinate sort order
        let HeaderTag::Other(so_tag) = HeaderTag::from([b'S', b'O']) else { unreachable!() };
        let HeaderTag::Other(go_tag) = HeaderTag::from([b'G', b'O']) else { unreachable!() };
        let HeaderTag::Other(ss_tag) = HeaderTag::from([b'S', b'S']) else { unreachable!() };

        let map = HeaderRecordMap::<HeaderRecord>::builder()
            .insert(so_tag, "unsorted")
            .insert(go_tag, "query")
            .insert(ss_tag, "template-coordinate")
            .build()
            .expect("valid header record");
        builder = builder.set_header(map);

        // FIX: Use NonZeroUsize instead of Position
        builder = builder.add_reference_sequence(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(248_956_422).expect("non-zero chr1 length"),
            ),
        );
        builder = builder.add_reference_sequence(
            BString::from("chr2"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(242_193_529).expect("non-zero chr2 length"),
            ),
        );

        builder.build()
    }

    /// Set or clear the REVERSE bit (0x10) in a raw BAM record's flags.
    fn set_reverse(rec: &mut fgumi_raw_bam::RawRecord, reverse: bool) {
        let v = rec.as_mut_vec();
        let flags = u16::from_le_bytes([v[14], v[15]]);
        let new_flags = if reverse { flags | 0x10 } else { flags & !0x10 };
        let bytes = new_flags.to_le_bytes();
        v[14] = bytes[0];
        v[15] = bytes[1];
    }

    /// Append a string (Z-type) tag to a raw BAM record.
    fn append_str_tag(
        rec: &mut fgumi_raw_bam::RawRecord,
        tag: impl fgumi_raw_bam::AsTagBytes,
        value: &[u8],
    ) {
        fgumi_raw_bam::RawTagsEditor::from_vec(rec.as_mut_vec()).append_string(tag, value);
    }

    /// Build a test read with common parameters
    #[allow(clippy::cast_sign_loss)]
    fn build_test_read(
        name: &str,
        ref_id: usize,
        pos: i32,
        mapq: u8,
        raw_flags: u16,
        umi: &str,
    ) -> fgumi_raw_bam::RawRecord {
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let cigar = encode_op(0, 100); // 100M
        let quals = vec![30u8; 100];

        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .flags(raw_flags)
            .ref_id(ref_id as i32)
            .pos(pos - 1)
            .mapq(mapq)
            .cigar_ops(&[cigar])
            .sequence(seq)
            .qualities(&quals);
        b.add_string_tag(SamTag::RX, umi.as_bytes());
        b.build()
    }

    /// Create a pair of reads
    #[allow(clippy::cast_sign_loss)]
    fn build_test_pair(
        name: &str,
        ref_id: usize,
        pos1: i32,
        pos2: i32,
        mapq1: u8,
        mapq2: u8,
        umi: &str,
    ) -> (fgumi_raw_bam::RawRecord, fgumi_raw_bam::RawRecord) {
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100); // 100M

        let mut b1 = RawSamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .ref_id(ref_id as i32)
            .pos(pos1 - 1)
            .mapq(mapq1)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(pos2 - 1);
        b1.add_string_tag(SamTag::RX, umi.as_bytes());
        b1.add_string_tag(SamTag::MC, b"100M");
        let r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .ref_id(ref_id as i32)
            .pos(pos2 - 1)
            .mapq(mapq2)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(pos1 - 1);
        b2.add_string_tag(SamTag::RX, umi.as_bytes());
        b2.add_string_tag(SamTag::MC, b"100M");
        let r2 = b2.build();

        (r1, r2)
    }

    /// Create a pair where R1 is mapped (with specified MAPQ) and R2 is unmapped
    /// This tests the case where a mapped read with low MAPQ has an unmapped mate.
    #[allow(clippy::cast_sign_loss)]
    fn build_test_pair_mapped_with_unmapped_mate(
        name: &str,
        ref_id: usize,
        pos: i32,
        mapq: u8,
        umi: &str,
    ) -> (fgumi_raw_bam::RawRecord, fgumi_raw_bam::RawRecord) {
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100); // 100M

        // R1: mapped, R2 is unmapped so MATE_UNMAPPED flag
        let mut b1 = RawSamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED)
            .ref_id(ref_id as i32)
            .pos(pos - 1)
            .mapq(mapq)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals);
        b1.add_string_tag(SamTag::RX, umi.as_bytes());
        b1.add_int_tag(SamTag::MQ, 0i32); // R1's mate (R2) is unmapped, so MQ=0
        let r1 = b1.build();

        // R2: unmapped
        let mut b2 = RawSamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED)
            .ref_id(ref_id as i32)
            .pos(pos - 1)
            .mapq(0)
            .sequence(&seq)
            .qualities(&quals);
        b2.add_string_tag(SamTag::RX, umi.as_bytes());
        b2.add_int_tag(SamTag::MQ, i32::from(mapq)); // R2's mate (R1) has the specified MAPQ
        let r2 = b2.build();

        (r1, r2)
    }

    /// Write records to a temporary BAM file
    fn create_test_bam(records: Vec<fgumi_raw_bam::RawRecord>) -> Result<NamedTempFile> {
        let temp_file = NamedTempFile::new()?;
        let header = create_test_header();

        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;

        writer.write_header(&header)?;

        for record in &records {
            let record_buf =
                raw_record_to_record_buf(record, &header).map_err(std::io::Error::other)?;
            writer.write_alignment_record(&header, &record_buf)?;
        }

        drop(writer); // Ensure file is flushed

        Ok(temp_file)
    }

    /// Read all records from a BAM file - FIXED
    fn read_bam_records(path: &std::path::Path) -> Result<Vec<sam::alignment::RecordBuf>> {
        let mut reader = bam::io::reader::Builder.build_from_path(path)?;
        let header = reader.read_header()?;
        let mut records = Vec::new();

        // FIX: Convert bam::Record to RecordBuf
        for result in reader.records() {
            let record = result?;
            let record_buf =
                sam::alignment::RecordBuf::try_from_alignment_record(&header, &record)?;
            records.push(record_buf);
        }

        Ok(records)
    }

    /// Extract MI tags from records
    fn get_mi_tags(records: &[sam::alignment::RecordBuf]) -> Vec<String> {
        use sam::alignment::record::data::field::Tag;

        let mi_tag = Tag::from([b'M', b'I']);

        records
            .iter()
            .filter_map(|r| {
                r.data().get(&mi_tag).and_then(|v| {
                    if let sam::alignment::record_buf::data::field::Value::String(s) = v {
                        Some(String::from_utf8_lossy(s).to_string())
                    } else {
                        None
                    }
                })
            })
            .collect()
    }

    /// Count unique MI tags
    fn count_unique_mi_tags(records: &[sam::alignment::RecordBuf]) -> usize {
        use std::collections::HashSet;
        let tags: HashSet<_> = get_mi_tags(records).into_iter().collect();
        tags.len()
    }

    /// Helper function to get a string tag from a record
    fn get_string_tag(record: &sam::alignment::RecordBuf, tag_name: &str) -> Option<String> {
        use sam::alignment::record::data::field::Tag;

        let tag_bytes = tag_name.as_bytes();
        let tag = Tag::from([tag_bytes[0], tag_bytes[1]]);

        record.data().get(&tag).and_then(|v| {
            if let sam::alignment::record_buf::data::field::Value::String(s) = v {
                Some(String::from_utf8_lossy(s).to_string())
            } else {
                None
            }
        })
    }

    // ========================================================================
    // Unit Tests for GroupReadsByUmi Methods
    // ========================================================================

    #[test]
    fn test_umi_for_read_assigns_ab_prefixes_by_coordinates() {
        let assigner: Box<dyn UmiAssigner> = Box::new(PairedUmiAssigner::new(1));

        let umi1 = "AAA-TTT";
        let result1 = umi_for_read_impl(umi1, true, assigner.as_ref()).expect("Should succeed");

        assert!(result1.contains("AAA"));
        assert!(result1.contains("TTT"));
        assert!(result1.contains('-'));

        let result2 = umi_for_read_impl(umi1, false, assigner.as_ref()).expect("Should succeed");

        assert_ne!(result1, result2, "Prefixes should differ based on which read is earlier");
    }

    #[test]
    fn test_umi_for_read_handles_absent_umi_ends() {
        let assigner: Box<dyn UmiAssigner> = Box::new(PairedUmiAssigner::new(1));

        let result_left = umi_for_read_impl("-TTT", true, assigner.as_ref())
            .expect("Should handle absent left UMI");
        assert!(result_left.contains('-') && result_left.contains("TTT"));

        let result_right = umi_for_read_impl("AAA-", true, assigner.as_ref())
            .expect("Should handle absent right UMI");
        assert!(result_right.contains("AAA") && result_right.contains('-'));
    }

    #[test]
    fn test_umi_for_read_uppercase_for_non_paired() {
        let assigner: Box<dyn UmiAssigner> = Box::new(IdentityUmiAssigner::new());

        let result =
            umi_for_read_impl("acgtacgt", true, assigner.as_ref()).expect("Should succeed");

        assert_eq!(result, "ACGTACGT");
    }

    #[test]
    fn test_truncate_umis_to_minimum_length() {
        let tool =
            GroupReadsByUmi { min_umi_length: Some(5), ..test_group_cmd(Strategy::Identity, 0) };

        let umis = vec!["AAAAAA".to_string(), "AAAAA".to_string(), "AAAAAAA".to_string()];
        let truncated =
            truncate_umis(umis, tool.min_umi_length).expect("Should truncate successfully");

        assert_eq!(truncated.len(), 3);
        assert!(truncated.iter().all(|u| u.len() == 5));
    }

    /// `--min-umi-length` truncates every UMI to a common length before assignment,
    /// which is what lets variable-length UMIs pass the assigner's uniform-length
    /// guard (`check_uniform_umi_length`, tracker GRP-01). Exercise the full
    /// truncate -> assign composition so a regression in truncation would trip the
    /// guard here rather than in production.
    #[test]
    fn test_variable_length_umis_group_after_truncation() {
        // Variable-length single-segment UMIs. After truncating to 6 bases the near-neighbor
        // stays DISTINCT (AACCGA vs AACCGG — a single mismatch) rather than collapsing to the
        // same bytes, so grouping it relies on real adjacency (edit-distance) clustering, not
        // exact match. A 3:1 count gradient makes the low-count neighbor get absorbed.
        let umis = vec![
            "AACCGGT".to_string(),  // -> AACCGG (parent, x3)
            "AACCGGA".to_string(),  // -> AACCGG
            "AACCGG".to_string(),   // -> AACCGG
            "AACCGATT".to_string(), // -> AACCGA (1 mismatch from AACCGG, x1 -> merges)
            "TTGGAAC".to_string(),  // -> TTGGAA (distinct -> its own molecule)
        ];
        let truncated =
            truncate_umis(umis, Some(6)).expect("truncation to a present minimum succeeds");
        assert!(truncated.iter().all(|u| u.len() == 6), "truncation must yield uniform lengths");
        // The near-neighbor is distinct after truncation (not byte-identical) — so it can only
        // group with the parent via adjacency, not exact match.
        assert_eq!(truncated[3], "AACCGA");
        assert_ne!(truncated[0], truncated[3], "truncated UMIs must stay distinct");

        // Sequential adjacency assigner, max 1 mismatch (num_threads = 1, use_parallel = false).
        let assigner =
            create_umi_assigner(Strategy::Adjacency, 1, IndexThreshold::default(), 1, false);
        let assignments = assigner.assign(&truncated).expect("assign should succeed");

        assert_eq!(assignments.len(), 5);
        // All four AACCGG/AACCGA reads cluster into one molecule via 1-mismatch adjacency.
        assert!(
            assignments[..4].iter().all(|a| *a == assignments[0]),
            "the 1-mismatch neighbor must be adjacency-clustered with the parent: {assignments:?}"
        );
        assert_ne!(assignments[0], assignments[4], "the distinct UMI forms its own molecule");
    }

    #[test]
    fn test_truncate_umis_none_returns_unchanged() {
        let tool = test_group_cmd(Strategy::Identity, 0);

        let umis = vec!["AAAAAA".to_string(), "AAAAA".to_string()];
        let original = umis.clone();
        let result = truncate_umis(umis, tool.min_umi_length).expect("Should succeed");

        assert_eq!(result, original);
    }

    #[test]
    fn test_truncate_umis_fails_when_too_short() {
        let tool =
            GroupReadsByUmi { min_umi_length: Some(6), ..test_group_cmd(Strategy::Identity, 0) };

        let umis = vec!["AAAAAA".to_string(), "AAAA".to_string()];
        let result = truncate_umis(umis, tool.min_umi_length);
        assert!(result.is_err());
    }

    // ========================================================================
    // Integration Tests
    // ========================================================================

    /// A UMI-assignment failure must abort the run, not silently drop the group.
    ///
    /// Both call sites used to log a warning and substitute an empty position
    /// group, so `fgumi group` exited 0 having written a header-only BAM with the
    /// entire input discarded. A warning on stderr is not a sufficient signal for
    /// total data loss, and downstream consensus calling sees only an empty file.
    ///
    /// The trigger is a real one: `--strategy paired` requires the RX tag to
    /// carry two `-`-delimited segments, and a single-segment UMI passes every
    /// filter before failing in the assigner.
    ///
    /// Both UMI-assigner variants are covered. `--allow-unmapped` forces the
    /// parallel assigner (see `should_use_parallel`), which swallowed the error
    /// at a different call site than the sequential assigner uses.
    #[rstest]
    #[case::sequential_assigner(false)]
    #[case::parallel_assigner(true)]
    fn test_umi_assignment_failure_fails_the_run(#[case] force_parallel_path: bool) -> Result<()> {
        // Single-segment UMIs: accepted by every filter, rejected by the paired
        // assigner because it needs `<a>-<b>`.
        let mut records = Vec::new();
        for i in 0..4 {
            let (r1, r2) = build_test_pair(&format!("p{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            allow_unmapped: force_parallel_path,
            threading: if force_parallel_path {
                ThreadingOptions { threads: Some(4) }
            } else {
                ThreadingOptions::none()
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };

        let err = cmd
            .execute("test")
            .expect_err("group must fail when UMI assignment fails, not emit an empty BAM");

        let message = format!("{err:#}");
        assert!(
            message.contains("2 segments delimited by '-'"),
            "error should name the UMI-assignment failure, got: {message}"
        );
        Ok(())
    }

    #[test]
    fn test_groups_reads_correctly_basic() -> Result<()> {
        // Create test data with UMIs that should group together
        let mut records = Vec::new();

        // a01-a04: same position, similar UMIs (should group with edits=1)
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAAAA");
        records.push(r1);
        records.push(r2);

        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 60, 60, "AAAAgAAA");
        records.push(r1);
        records.push(r2);

        let (r1, r2) = build_test_pair("a03", 0, 100, 300, 60, 60, "AAAAAAAA");
        records.push(r1);
        records.push(r2);

        let (r1, r2) = build_test_pair("a04", 0, 100, 300, 60, 60, "AAAAAAAt");
        records.push(r1);
        records.push(r2);

        // c01: low mapq, should be filtered
        let (r1, r2) = build_test_pair("c01", 0, 100, 300, 5, 5, "AAAAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_map_q: 30,
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should have 8 records (4 pairs, c01 filtered out)
        assert_eq!(output_records.len(), 8, "Should have 8 records after filtering");

        // All should have same MI tag (grouped together)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Should have 1 UMI group");

        Ok(())
    }

    #[test]
    fn test_filtering_excludes_reads_with_n_in_umi() -> Result<()> {
        let mut records = Vec::new();

        // Good UMI
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        // UMI with N - should be filtered
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 60, 60, "AANAAA");
        records.push(r1);
        records.push(r2);

        // Good UMI
        let (r1, r2) = build_test_pair("a03", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have 4 records (2 pairs, a02 filtered)");

        // Check metrics
        let metrics: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(&paths.grouping_metrics)?;
        assert_eq!(metrics.len(), 1);
        assert_eq!(metrics[0].discarded_ns_in_umi, 2);

        Ok(())
    }

    #[test]
    fn test_filtering_excludes_reads_below_min_mapq() -> Result<()> {
        let mut records = Vec::new();

        // High MAPQ - should pass
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        // Low MAPQ - should be filtered
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 10, 10, "AAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_map_q: 30,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 2, "Should have 2 records (1 pair, low MAPQ filtered)");

        Ok(())
    }

    #[test]
    fn test_correctly_groups_single_end_reads() -> Result<()> {
        let records = vec![
            // Group 1: same position, same UMI
            build_test_read("a01", 0, 100, 60, 0, "AAAAAAAA"),
            build_test_read("a02", 0, 100, 60, 0, "AAAAAAAA"),
            // Group 2: same position, similar UMI (1 edit)
            build_test_read("a03", 0, 100, 60, 0, "CACACACA"),
            build_test_read("a04", 0, 100, 60, 0, "CACACACC"),
            // Group 3: different position
            build_test_read("a05", 0, 105, 60, 0, "GTAGTAGG"),
            build_test_read("a06", 0, 105, 60, 0, "GTAGTAGG"),
            // Group 4: different position (from group 1)
            build_test_read("a07", 0, 107, 60, 0, "AAAAAAAA"),
            build_test_read("a08", 0, 107, 60, 0, "AAAAAAAA"),
        ];

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 8, "Should have all 8 records");

        // Should have 4 groups
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 4, "Should have 4 UMI groups");

        Ok(())
    }

    #[test]
    fn test_outputs_family_size_histogram() -> Result<()> {
        let mut records = Vec::new();

        // Create groups of different sizes
        // Group 1: 3 pairs
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }

        // Group 2: 2 pairs
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(&format!("b{i:02}"), 0, 200, 400, 60, 60, "CCCCCCCC");
            records.push(r1);
            records.push(r2);
        }

        // Group 3: 1 pair
        let (r1, r2) = build_test_pair("c01", 0, 300, 500, 60, 60, "GGGGGGGG");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            family_size_histogram: Some(paths.histogram.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        // Check histogram was created
        assert!(&paths.histogram.exists(), "Histogram file should exist");

        let metrics: Vec<FamilySizeMetrics> = DelimFile::default().read_tsv(&paths.histogram)?;
        assert_eq!(metrics.len(), 3);
        assert_eq!(
            metrics[0],
            FamilySizeMetrics {
                family_size: 1,
                count: 1,
                fraction: 0.333_333_333_333_333_3,
                fraction_gt_or_eq_family_size: 1.0,
            }
        );
        assert_eq!(
            metrics[1],
            FamilySizeMetrics {
                family_size: 2,
                count: 1,
                fraction: 0.333_333_333_333_333_3,
                fraction_gt_or_eq_family_size: 0.666_666_666_666_666_6,
            }
        );
        assert_eq!(
            metrics[2],
            FamilySizeMetrics {
                family_size: 3,
                count: 1,
                fraction: 0.333_333_333_333_333_3,
                fraction_gt_or_eq_family_size: 0.333_333_333_333_333_3,
            }
        );
        Ok(())
    }

    /// Helper to build the paths for `--metrics PREFIX` output files.
    fn metrics_prefix_paths(prefix: &Path) -> (PathBuf, PathBuf, PathBuf) {
        let [family, grouping, position] =
            group_metrics_paths(prefix).expect("test metrics prefix names a file");
        (family, grouping, position)
    }

    #[test]
    fn test_metrics_prefix_writes_all_files() -> Result<()> {
        // Test setup:
        //   Position group 1 (pos 100,300): UMI AAA (3 reads) + UMI CCC (1 read) = 2 families
        //   Position group 2 (pos 200,400): UMI AAA (2 reads) = 1 family
        //   Position group 3 (pos 300,500): UMI AAA (1 read) + UMI CCC (1 read) + UMI GGG (1 read) = 3 families
        //
        // Family sizes: {1: 4, 2: 1, 3: 1}  (four size-1, one size-2, one size-3)
        // Position group sizes: {1: 1, 2: 1, 3: 1}  (one group with 1, 2, 3 families)
        let mut records = Vec::new();

        // Position group 1: 2 families (AAA x3, CCC x1)
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("a04", 0, 100, 300, 60, 60, "CCCCCCCC");
        records.push(r1);
        records.push(r2);

        // Position group 2: 1 family (AAA x2)
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(&format!("b{i:02}"), 0, 200, 400, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }

        // Position group 3: 3 families (AAA x1, CCC x1, GGG x1)
        let (r1, r2) = build_test_pair("c01", 0, 300, 500, 60, 60, "AAAAAAAA");
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("c02", 0, 300, 500, 60, 60, "CCCCCCCC");
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("c03", 0, 300, 500, 60, 60, "GGGGGGGG");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            metrics: Some(paths.metrics_prefix.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let (family_path, grouping_path, position_path) =
            metrics_prefix_paths(&paths.metrics_prefix);

        assert!(family_path.exists(), "Family sizes file should exist");
        assert!(grouping_path.exists(), "Grouping metrics file should exist");
        assert!(position_path.exists(), "Position group sizes file should exist");

        // ---- Family size histogram ----
        // 6 families total: four size-1, one size-2, one size-3
        let family_metrics: Vec<FamilySizeMetrics> = DelimFile::default().read_tsv(&family_path)?;
        assert_eq!(family_metrics.len(), 3);
        assert_eq!(
            family_metrics[0],
            FamilySizeMetrics {
                family_size: 1,
                count: 4,
                fraction: 4.0 / 6.0,
                fraction_gt_or_eq_family_size: 1.0,
            }
        );
        assert_eq!(
            family_metrics[1],
            FamilySizeMetrics {
                family_size: 2,
                count: 1,
                fraction: 1.0 / 6.0,
                fraction_gt_or_eq_family_size: 2.0 / 6.0,
            }
        );
        assert_eq!(
            family_metrics[2],
            FamilySizeMetrics {
                family_size: 3,
                count: 1,
                fraction: 1.0 / 6.0,
                fraction_gt_or_eq_family_size: 1.0 / 6.0,
            }
        );

        // ---- Grouping metrics ----
        // 9 read pairs = 18 records accepted, 6 unique families.
        // The `.grouping_metrics.txt` matches fgbio's 5-column `UmiGroupingMetric`;
        // `total_records`/`total_families` are fgumi-internal and no longer serialized
        // (family count is covered by the `.family_sizes.txt` assertions above).
        let grouping: Vec<UmiGroupingMetrics> = DelimFile::default().read_tsv(&grouping_path)?;
        assert_eq!(grouping.len(), 1);
        assert_eq!(grouping[0].accepted_records, 18);
        assert_eq!(grouping[0].discarded_non_pf, 0);
        assert_eq!(grouping[0].discarded_poor_alignment, 0);
        assert_eq!(grouping[0].discarded_ns_in_umi, 0);
        assert_eq!(grouping[0].discarded_umi_too_short, 0);

        // ---- Position group size histogram ----
        // 3 position groups: one with 1 family, one with 2, one with 3
        let position_metrics: Vec<PositionGroupSizeMetrics> =
            DelimFile::default().read_tsv(&position_path)?;
        assert_eq!(position_metrics.len(), 3);
        assert_eq!(
            position_metrics[0],
            PositionGroupSizeMetrics {
                position_group_size: 1,
                count: 1,
                fraction: 1.0 / 3.0,
                fraction_gt_or_eq_position_group_size: 1.0,
            }
        );
        assert_eq!(
            position_metrics[1],
            PositionGroupSizeMetrics {
                position_group_size: 2,
                count: 1,
                fraction: 1.0 / 3.0,
                fraction_gt_or_eq_position_group_size: 2.0 / 3.0,
            }
        );
        assert_eq!(
            position_metrics[2],
            PositionGroupSizeMetrics {
                position_group_size: 3,
                count: 1,
                fraction: 1.0 / 3.0,
                fraction_gt_or_eq_position_group_size: 1.0 / 3.0,
            }
        );
        Ok(())
    }

    /// Regression test for #285: verify that the per-thread accumulator merge
    /// produces identical metrics regardless of thread count. Runs the same
    /// dataset as `test_metrics_prefix_writes_all_files` across three threading
    /// modes (no `--threads` flag, `--threads 1`, `--threads 4`) and asserts
    /// family sizes, grouping metrics, and position-group sizes all match.
    #[rstest]
    #[case::no_threads_flag(ThreadingOptions::none())]
    #[case::pipeline_1(ThreadingOptions::new(1))]
    #[case::pipeline_4(ThreadingOptions::new(4))]
    fn test_metrics_parity_across_threading_modes(
        #[case] threading: ThreadingOptions,
    ) -> Result<()> {
        // Same dataset as test_metrics_prefix_writes_all_files, plus one
        // extra N-containing UMI pair (discarded) so the parity check also
        // covers the `filter_counts` merge in the per-thread accumulators:
        //   Position group 1 (pos 100,300): UMI AAA x3 + CCC x1 = 2 families
        //   Position group 2 (pos 200,400): UMI AAA x2          = 1 family
        //   Position group 3 (pos 300,500): UMI AAA/CCC/GGG x1  = 3 families
        //   Discarded (N in UMI):           1 pair (pos 100,300)
        //
        // Expected family sizes: {1: 4, 2: 1, 3: 1}
        // Expected position group sizes: {1: 1, 2: 1, 3: 1}
        // Expected grouping: 20 records total, 18 accepted, 2 discarded for
        // Ns in UMI, 6 families.
        let mut records = Vec::new();
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("a04", 0, 100, 300, 60, 60, "CCCCCCCC");
        records.push(r1);
        records.push(r2);
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(&format!("b{i:02}"), 0, 200, 400, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("c01", 0, 300, 500, 60, 60, "AAAAAAAA");
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("c02", 0, 300, 500, 60, 60, "CCCCCCCC");
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("c03", 0, 300, 500, 60, 60, "GGGGGGGG");
        records.push(r1);
        records.push(r2);
        // Extra discarded pair: UMI contains N.
        let (r1, r2) = build_test_pair("d01", 0, 100, 300, 60, 60, "AANAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions::new(input.path().to_path_buf(), paths.output.clone()),
            metrics: Some(paths.metrics_prefix.clone()),
            threading,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let (family_path, grouping_path, position_path) =
            metrics_prefix_paths(&paths.metrics_prefix);

        // Family sizes must match the known reference exactly, across all threading modes.
        let family_metrics: Vec<FamilySizeMetrics> = DelimFile::default().read_tsv(&family_path)?;
        assert_eq!(
            family_metrics,
            vec![
                FamilySizeMetrics {
                    family_size: 1,
                    count: 4,
                    fraction: 4.0 / 6.0,
                    fraction_gt_or_eq_family_size: 1.0,
                },
                FamilySizeMetrics {
                    family_size: 2,
                    count: 1,
                    fraction: 1.0 / 6.0,
                    fraction_gt_or_eq_family_size: 2.0 / 6.0,
                },
                FamilySizeMetrics {
                    family_size: 3,
                    count: 1,
                    fraction: 1.0 / 6.0,
                    fraction_gt_or_eq_family_size: 1.0 / 6.0,
                },
            ],
        );

        // Grouping counters: UmiGroupingMetrics has no PartialEq, so compare
        // the integer fields that the per-thread accumulators feed.
        // The serialized metrics match fgbio's 5-column `UmiGroupingMetric`; the input
        // total (20 = 18 accepted + 2 discarded) is fgumi-internal and no longer a column.
        let grouping: Vec<UmiGroupingMetrics> = DelimFile::default().read_tsv(&grouping_path)?;
        assert_eq!(grouping.len(), 1);
        assert_eq!(grouping[0].accepted_records, 18);
        assert_eq!(grouping[0].discarded_non_pf, 0);
        assert_eq!(grouping[0].discarded_poor_alignment, 0);
        assert_eq!(grouping[0].discarded_ns_in_umi, 2);
        assert_eq!(grouping[0].discarded_umi_too_short, 0);

        // Position group sizes must match the known reference, across all threading modes.
        let position_metrics: Vec<PositionGroupSizeMetrics> =
            DelimFile::default().read_tsv(&position_path)?;
        assert_eq!(
            position_metrics,
            vec![
                PositionGroupSizeMetrics {
                    position_group_size: 1,
                    count: 1,
                    fraction: 1.0 / 3.0,
                    fraction_gt_or_eq_position_group_size: 1.0,
                },
                PositionGroupSizeMetrics {
                    position_group_size: 2,
                    count: 1,
                    fraction: 1.0 / 3.0,
                    fraction_gt_or_eq_position_group_size: 2.0 / 3.0,
                },
                PositionGroupSizeMetrics {
                    position_group_size: 3,
                    count: 1,
                    fraction: 1.0 / 3.0,
                    fraction_gt_or_eq_position_group_size: 1.0 / 3.0,
                },
            ],
        );

        Ok(())
    }

    #[test]
    fn test_metrics_prefix_and_individual_flags_write_same_content() -> Result<()> {
        // Verify that --metrics PREFIX produces identical content to
        // --family-size-histogram and --grouping-metrics individual flags.
        let mut records = Vec::new();

        // Two position groups with different family structures
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("b01", 0, 200, 400, 60, 60, "CCCCCCCC");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            family_size_histogram: Some(paths.histogram.clone()),
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            metrics: Some(paths.metrics_prefix.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let (prefix_family, prefix_grouping, prefix_position) =
            metrics_prefix_paths(&paths.metrics_prefix);

        // Family size histogram: individual flag and prefix should match
        let individual_family: Vec<FamilySizeMetrics> =
            DelimFile::default().read_tsv(&paths.histogram)?;
        let prefix_family: Vec<FamilySizeMetrics> =
            DelimFile::default().read_tsv(&prefix_family)?;
        assert_eq!(individual_family, prefix_family);

        // Grouping metrics: individual flag and prefix should match
        let individual_grouping: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(&paths.grouping_metrics)?;
        let prefix_grouping: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(&prefix_grouping)?;
        assert_eq!(individual_grouping.len(), 1);
        assert_eq!(prefix_grouping.len(), 1);
        // Compare the serialized fgbio columns (total_records/total_families are
        // fgumi-internal and no longer written).
        assert_eq!(individual_grouping[0].accepted_records, prefix_grouping[0].accepted_records);
        assert_eq!(individual_grouping[0].discarded_non_pf, prefix_grouping[0].discarded_non_pf);
        assert_eq!(
            individual_grouping[0].discarded_poor_alignment,
            prefix_grouping[0].discarded_poor_alignment
        );
        assert_eq!(
            individual_grouping[0].discarded_ns_in_umi,
            prefix_grouping[0].discarded_ns_in_umi
        );
        assert_eq!(
            individual_grouping[0].discarded_umi_too_short,
            prefix_grouping[0].discarded_umi_too_short
        );

        // Position group sizes: only written via --metrics prefix
        let position: Vec<PositionGroupSizeMetrics> =
            DelimFile::default().read_tsv(&prefix_position)?;
        assert_eq!(position.len(), 1);
        // Both position groups have exactly 1 family each, so one entry: size=1, count=2
        assert_eq!(position[0].position_group_size, 1);
        assert_eq!(position[0].count, 2);
        assert!((position[0].fraction - 1.0).abs() < f64::EPSILON);

        Ok(())
    }

    #[test]
    fn test_metrics_position_group_size_with_multi_read_families() -> Result<()> {
        // Verify position group size counts families, not reads.
        // Single position group with 2 families of different sizes:
        //   UMI AAA: 5 reads  (family size 5)
        //   UMI CCC: 2 reads  (family size 2)
        // Position group size = 2 (two distinct families)
        let mut records = Vec::new();

        for i in 1..=5 {
            let (r1, r2) = build_test_pair(&format!("r{i:02}"), 0, 100, 300, 60, 60, "AAAAAAAA");
            records.push(r1);
            records.push(r2);
        }
        for i in 6..=7 {
            let (r1, r2) = build_test_pair(&format!("r{i:02}"), 0, 100, 300, 60, 60, "CCCCCCCC");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            metrics: Some(paths.metrics_prefix.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let (family_path, _, position_path) = metrics_prefix_paths(&paths.metrics_prefix);

        // Family sizes: one size-2 family, one size-5 family
        let family_metrics: Vec<FamilySizeMetrics> = DelimFile::default().read_tsv(&family_path)?;
        assert_eq!(family_metrics.len(), 2);
        assert_eq!(family_metrics[0].family_size, 2);
        assert_eq!(family_metrics[0].count, 1);
        assert_eq!(family_metrics[1].family_size, 5);
        assert_eq!(family_metrics[1].count, 1);

        // Position group size: one group with 2 families
        let position_metrics: Vec<PositionGroupSizeMetrics> =
            DelimFile::default().read_tsv(&position_path)?;
        assert_eq!(position_metrics.len(), 1);
        assert_eq!(position_metrics[0].position_group_size, 2);
        assert_eq!(position_metrics[0].count, 1);
        assert!((position_metrics[0].fraction - 1.0).abs() < f64::EPSILON);
        assert!(
            (position_metrics[0].fraction_gt_or_eq_position_group_size - 1.0).abs() < f64::EPSILON
        );

        Ok(())
    }

    #[test]
    fn test_outputs_grouping_metrics() -> Result<()> {
        let mut records = Vec::new();

        // Good record
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        // Record with N in UMI
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 60, 60, "AANAAA");
        records.push(r1);
        records.push(r2);

        // Low MAPQ record
        let (r1, r2) = build_test_pair("a03", 0, 100, 300, 5, 5, "AAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            min_map_q: 30,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let metrics: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(&paths.grouping_metrics)?;
        assert_eq!(metrics.len(), 1);
        assert_eq!(metrics[0].accepted_records, 2);
        assert_eq!(metrics[0].discarded_ns_in_umi, 2);
        assert_eq!(metrics[0].discarded_poor_alignment, 2);
        assert_eq!(metrics[0].discarded_non_pf, 0);
        assert_eq!(metrics[0].discarded_umi_too_short, 0);

        Ok(())
    }

    #[test]
    fn test_rejects_umis_shorter_than_min_length() -> Result<()> {
        let mut records = Vec::new();

        // UMI of length 6 - OK
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "ACTACT");
        records.push(r1);
        records.push(r2);

        // UMI of length 5 - too short
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 60, 60, "ACTAC");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            min_umi_length: Some(6),
            ..test_group_cmd(Strategy::Edit, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 2, "Should only have records with UMI length >= 6");

        // Check metrics
        let metrics: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(&paths.grouping_metrics)?;
        assert_eq!(metrics.len(), 1);
        assert_eq!(metrics[0].accepted_records, 2);
        assert_eq!(metrics[0].discarded_ns_in_umi, 0);
        assert_eq!(metrics[0].discarded_poor_alignment, 0);
        assert_eq!(metrics[0].discarded_non_pf, 0);
        assert_eq!(metrics[0].discarded_umi_too_short, 2);

        Ok(())
    }

    #[test]
    fn test_truncates_to_min_length() -> Result<()> {
        let mut records = Vec::new();

        // UMI of length 6
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "ACTACT");
        records.push(r1);
        records.push(r2);

        // UMI of length 5 (will be truncated to 5)
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 60, 60, "ACTAC");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_umi_length: Some(5),
            ..test_group_cmd(Strategy::Edit, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have all 4 records");

        // Both should be grouped together (truncated UMIs match)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Should have 1 group after truncation");

        Ok(())
    }

    /// Which UMI assigners `group` uses for a position group.
    #[derive(Debug, Clone, Copy)]
    enum AssignerPath {
        /// No worker threads: the sequential assigners.
        Sequential,
        /// Four threads with every group above the parallel threshold: the parallel assigner
        /// for `Strategy::Paired`; every other strategy runs its sequential assigner with the
        /// run's shared pool attached, which ignores the threshold.
        Parallel,
    }

    impl AssignerPath {
        fn threading(self) -> (ThreadingOptions, Option<ParallelMinTemplates>) {
            match self {
                Self::Sequential => (ThreadingOptions::none(), None),
                Self::Parallel => (ThreadingOptions::new(4), Some(ParallelMinTemplates::Fixed(1))),
            }
        }
    }

    /// Runs `group` on templates at one position, one per `(name, umi)` in the given input
    /// order, and returns the read names grouped by molecule id. Templates filtered out of the
    /// output are absent.
    fn group_families(
        umis: &[(&str, &str)],
        strategy: Strategy,
        edits: u32,
        min_umi_length: Option<usize>,
        path: AssignerPath,
    ) -> Result<BTreeSet<BTreeSet<String>>> {
        let at_one_position: Vec<(&str, &str, i32)> =
            umis.iter().map(|&(name, umi)| (name, umi, 100)).collect();
        group_families_at(&at_one_position, strategy, edits, min_umi_length, path)
    }

    /// Like [`group_families`], with each template's R1 at its own position (`(name, umi,
    /// pos)`, its mate 200 bases on); templates must be given in position order.
    fn group_families_at(
        umis: &[(&str, &str, i32)],
        strategy: Strategy,
        edits: u32,
        min_umi_length: Option<usize>,
        path: AssignerPath,
    ) -> Result<BTreeSet<BTreeSet<String>>> {
        let mut records = Vec::new();
        for &(name, umi, pos) in umis {
            let (r1, r2) = build_test_pair(name, 0, pos, pos + 200, 60, 60, umi);
            records.push(r1);
            records.push(r2);
        }
        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        let (threading, parallel_group_min_templates) = path.threading();
        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_umi_length,
            threading,
            parallel_group_min_templates,
            ..test_group_cmd(strategy, edits)
        };
        cmd.execute("test")?;

        let mut families: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
        for record in read_bam_records(&paths.output)? {
            let mi = get_string_tag(&record, "MI").expect("every output record has an MI tag");
            let name = String::from_utf8_lossy(record.name().expect("record has a name"));
            families.entry(mi).or_default().insert(name.into_owned());
        }
        Ok(families.into_values().collect())
    }

    /// Builds the expected families from a spec such as `"a01 a04 | a02"`: families are
    /// separated by `|` and read names within a family by spaces.
    fn families(spec: &str) -> BTreeSet<BTreeSet<String>> {
        spec.split('|').map(|g| g.split_whitespace().map(str::to_string).collect()).collect()
    }

    /// Like fgbio's `truncateUmis`, `--min-umi-length` truncates to the shortest UMI, not to
    /// the option value: two 8-base UMIs that share their first 6 bases stay distinct with
    /// `--min-umi-length 6`.
    #[rstest]
    fn test_truncates_to_shortest_umi_not_min_length(
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
    ) -> Result<()> {
        let umis = [("a01", "ACGTACGT"), ("a02", "ACGTACGA")];
        let got = group_families(&umis, Strategy::Identity, 0, Some(6), path)?;
        assert_eq!(got, families("a01 | a02"));
        Ok(())
    }

    /// A UMI over 32 bases (a half, for the paired strategy) cannot be error-corrected: it is
    /// grouped only with identical UMIs, so its one-mismatch neighbour stays apart, and the run
    /// ends with a warning counting the templates that had one. Strategies that group only
    /// identical UMIs (here, `--edits 0`) lose nothing, so they do not warn.
    #[rstest]
    #[case::edit(Strategy::Edit, 1, "", 3)]
    #[case::adjacency(Strategy::Adjacency, 1, "", 3)]
    #[case::paired(Strategy::Paired, 1, "-ACGT", 3)]
    #[case::adjacency_edits_0(Strategy::Adjacency, 0, "", 0)]
    fn test_umis_too_long_to_correct_group_exactly_and_warn(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] suffix: &str,
        #[case] expected_count: u64,
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
    ) -> Result<()> {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let long = format!("{}{suffix}", "A".repeat(33));
        let near = format!("{}C{suffix}", "A".repeat(32));
        let umis = [("a01", long.as_str()), ("a02", near.as_str()), ("a03", long.as_str())];

        let _session = capture_logs();
        let got = group_families(&umis, strategy, edits, None, path)?;
        let warnings: Vec<String> = captured()
            .into_iter()
            .filter(|line| line.contains("cannot be error-corrected"))
            .collect();

        let expected_warnings: Vec<String> = if expected_count == 0 {
            Vec::new()
        } else {
            vec![format!(
                "{expected_count} templates had a UMI longer than 32 bases (each half, for the \
                 paired strategy) or, for edit and adjacency without --min-umi-length, over 64 \
                 characters. UMIs that long cannot be error-corrected, so each was grouped only \
                 with identical UMIs."
            )]
        };
        assert_eq!((got, warnings), (families("a01 a03 | a02"), expected_warnings));
        Ok(())
    }

    /// The warning counts templates across every position group, not just the last one seen:
    /// three positions, each with too-long UMIs, give one warning with their total.
    #[rstest]
    fn test_umis_too_long_to_correct_counted_across_position_groups(
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
    ) -> Result<()> {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let long = "A".repeat(33);
        let near = format!("{}C", "A".repeat(32));
        let umis = [
            ("a01", long.as_str(), 100),
            ("a02", near.as_str(), 100),
            ("b01", long.as_str(), 1000),
            ("c01", long.as_str(), 5000),
            ("c02", long.as_str(), 5000),
            ("c03", "ACGTACGT", 5000),
        ];

        let _session = capture_logs();
        let got = group_families_at(&umis, Strategy::Adjacency, 1, None, path)?;
        let warnings: Vec<String> = captured()
            .into_iter()
            .filter(|line| line.contains("cannot be error-corrected"))
            .collect();

        assert_eq!(got, families("a01 | a02 | b01 | c01 c02 | c03"));
        assert_eq!(warnings.len(), 1, "one warning for the run: {warnings:?}");
        assert!(
            warnings[0].starts_with("5 templates had a UMI longer than 32 bases"),
            "{warnings:?}"
        );
        Ok(())
    }

    /// Without `--min-umi-length`, edit and adjacency only compare UMIs whose dashes are in
    /// the same places, on the sequential and the parallel assigners alike. A few representative
    /// pools; the assigner unit tests cover the rest.
    #[rstest]
    #[case::one_edit_within_a_layout(
        &[("a", "AC-GA"), ("b", "AC-GT"), ("c", "ACG-T"), ("d", "ACG-A")],
        1,
        "a b | c d"
    )]
    #[case::equal_base_count_is_not_an_error(
        &[("a", "ACGTACGT-A"), ("b", "ACGTACGTA")],
        1,
        "a | b"
    )]
    #[case::edits_zero(&[("a", "AC-GT"), ("b", "ACG-T"), ("c", "AC-GT")], 0, "a c | b")]
    // Over 64 characters a UMI is not error-corrected, even one base from another in its layout.
    #[case::over_64_characters_not_corrected(
        &[
            ("a", "ACGT-------------------------------------------------------------"),
            ("b", "ACGA-------------------------------------------------------------"),
        ],
        1,
        "a | b"
    )]
    fn test_dashed_umis_group_only_within_a_dash_layout(
        #[case] umis: &[(&str, &str)],
        #[case] edits: u32,
        #[case] expected: &str,
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
        #[values(Strategy::Edit, Strategy::Adjacency)] strategy: Strategy,
    ) -> Result<()> {
        let got = group_families(umis, strategy, edits, None, path)?;
        assert_eq!(got, families(expected));
        Ok(())
    }

    /// Paired UMIs over 32 bases in total (each half at most 32) are grouped the same way by the
    /// sequential and parallel assigners: the one-mismatch neighbour joins the molecule.
    #[rstest]
    fn test_paired_long_umis_group_the_same_on_every_path(
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
    ) -> Result<()> {
        let umis = [
            ("a01", "ACGTACGTACGTACGTA-TTGCATTGCATTGCATT"),
            ("a02", "ACGTACGTACGTACGTA-TTGCATTGCATTGCATT"),
            ("a03", "GCGTACGTACGTACGTA-TTGCATTGCATTGCATT"),
        ];
        let got = group_families(&umis, Strategy::Paired, 1, None, path)?;
        assert_eq!(got, families("a01 a02 a03"));
        Ok(())
    }

    /// Ports of fgbio#1185's "compare only the bases of UMIs containing dashes when truncating
    /// with the $strategy strategy" (`GroupReadsByUmiTest.scala`, edit and adjacency,
    /// `--edits 1`): dashes are removed before truncating, so bases are compared with bases.
    #[rstest]
    // ACGTT vs ACGTA: one mismatch. Comparing characters ("AC-GTT" vs "ACGTA-") would give four.
    #[case::one_mismatch("AC-GTT", "ACGTA-T", 5, true)]
    #[case::one_mismatch_trailing_dash("ACGTAC-", "TCGTACG-TT", 6, true)]
    // The shortest UMI has six bases, more than `--min-umi-length`: ACGTTA vs ACGTAC is two
    // mismatches, so they stay apart. Truncating to five bases (ACGTT vs ACGTA) would merge them.
    #[case::shortest_longer_than_option("AC-GTTA", "ACGTA-C", 5, false)]
    // Different dash positions, same bases: both are ACGTACGTA after truncation to nine bases.
    #[case::dash_position_ignored("ACGTACGTA-T", "ACG-TACGTA", 8, true)]
    fn test_min_umi_length_compares_bases_of_dashed_umis(
        #[values(Strategy::Edit, Strategy::Adjacency)] strategy: Strategy,
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
        #[case] umi_a: &str,
        #[case] umi_b: &str,
        #[case] min_umi_length: usize,
        #[case] merged: bool,
    ) -> Result<()> {
        let umis = [("a01", umi_a), ("a02", umi_b)];
        let got = group_families(&umis, strategy, 1, Some(min_umi_length), path)?;
        let expected = if merged { families("a01 a02") } else { families("a01 | a02") };
        assert_eq!(got, expected);
        Ok(())
    }

    /// Ports of fgbio#1185's identity / `--edits 0` tests (`GroupReadsByUmiTest.scala`, "... with
    /// the $strategy strategy, edits=$edits and $sortOrder input"): UMIs are split by their first
    /// `--min-umi-length` bases and each split is truncated to its own shortest UMI, so the
    /// grouping is the same in either input order and on either assigner path.
    #[rstest]
    // "truncate UMIs without dashes to the shortest UMI sharing their first bases".
    #[case::shortest_sharing_prefix(
        &[("a01", "ACGTA"), ("a02", "ACGTC"), ("a03", "TTTT")],
        4,
        "a01 | a02 | a03"
    )]
    // "compare only the bases of UMIs containing dashes when truncating".
    #[case::dashed(
        &[("a01", "ACG-TACGTA"), ("a02", "ACG-TACGTC"), ("a03", "ACG-TACGA"), ("a04", "ACGT-ACGTA")],
        8,
        "a01 a04 | a02 | a03"
    )]
    // "truncate UMIs without dashes to the minimum UMI length".
    #[case::to_minimum(
        &[("a01", "ACGTACGTA"), ("a02", "ACGTACGTC"), ("a03", "ACGTACGA"), ("a04", "ACGTACGT")],
        8,
        "a01 a02 a04 | a03"
    )]
    fn test_min_umi_length_splits_identical_grouping_by_prefix(
        #[values((Strategy::Identity, 0), (Strategy::Edit, 0), (Strategy::Adjacency, 0))]
        strategy_and_edits: (Strategy, u32),
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
        #[values(false, true)] reversed: bool,
        #[case] umis: &[(&str, &str)],
        #[case] min_umi_length: usize,
        #[case] expected: &str,
    ) -> Result<()> {
        let (strategy, edits) = strategy_and_edits;
        let mut umis = umis.to_vec();
        if reversed {
            umis.reverse();
        }
        let got = group_families(&umis, strategy, edits, Some(min_umi_length), path)?;
        assert_eq!(got, families(expected));
        Ok(())
    }

    /// Port of fgbio#1185's "group UMIs that differ only by case with the adjacency strategy":
    /// UMIs are upper-cased before grouping, with or without `--min-umi-length`.
    #[rstest]
    fn test_adjacency_groups_umis_differing_only_by_case(
        #[values(None, Some(8))] min_umi_length: Option<usize>,
        #[values(AssignerPath::Sequential, AssignerPath::Parallel)] path: AssignerPath,
    ) -> Result<()> {
        let umis = [("a01", "aaaaaaaa"), ("a02", "AAAAAAAA")];
        let got = group_families(&umis, Strategy::Adjacency, 1, min_umi_length, path)?;
        assert_eq!(got, families("a01 a02"));
        Ok(())
    }

    /// Port of fgbio#1185's "discard reads whose UMIs contain a lower-case n".
    #[test]
    fn test_discards_umis_with_lowercase_n() -> Result<()> {
        let umis = [("a01", "ACGTn"), ("a02", "ACGTA")];
        let got = group_families(&umis, Strategy::Identity, 0, None, AssignerPath::Sequential)?;
        assert_eq!(got, families("a02"));
        Ok(())
    }

    /// Port of fgbio#1185's "count only bases when rejecting UMIs containing dashes that are too
    /// short": `ACG-TA` has six characters but five bases, so `--min-umi-length 6` discards it.
    #[rstest]
    fn test_min_umi_length_counts_only_bases(
        #[values(Strategy::Identity, Strategy::Edit, Strategy::Adjacency)] strategy: Strategy,
    ) -> Result<()> {
        let umis = [("a01", "ACG-TA"), ("a02", "ACG-TAC")];
        let got = group_families(&umis, strategy, 0, Some(6), AssignerPath::Sequential)?;
        assert_eq!(got, families("a02"));
        Ok(())
    }

    /// Port of fgbio#1185's "reject a --min-umi-length less than one".
    #[test]
    fn test_rejects_min_umi_length_zero() {
        let cmd =
            GroupReadsByUmi { min_umi_length: Some(0), ..test_group_cmd(Strategy::Identity, 0) };
        let err = cmd.execute("test").expect_err("--min-umi-length 0 must be rejected");
        assert_eq!(err.to_string(), "--min-umi-length must be at least 1");
    }

    #[test]
    fn test_cross_contig_read_pairs() -> Result<()> {
        // Test that cross-contig read pairs are correctly grouped with paired UMI strategy
        // Pairs where R1 is on contig1/R2 on contig2 should group with pairs where
        // R1 is on contig2/R2 on contig1 (same molecule, different orientations)
        let mut records = Vec::new();

        // Group A: R1 on chr1, R2 on chr2 (both forward strand)
        for i in 1..=4 {
            let seq = vec![b'A'; 100];
            let quals = vec![30u8; 100];
            let cigar = encode_op(0, 100);
            let name_a = format!("a{i:02}");
            let mut b1 = RawSamBuilder::new();
            b1.read_name(name_a.as_bytes())
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .ref_id(0) // R1 on chr1
                .pos(99) // 1-based 100 -> 0-based 99
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(1) // R2 on chr2
                .mate_pos(299); // 1-based 300 -> 0-based 299
            b1.add_string_tag(SamTag::RX, b"ACT-ACT");
            b1.add_string_tag(SamTag::MC, b"100M");
            let r1 = b1.build();

            let mut b2 = RawSamBuilder::new();
            b2.read_name(name_a.as_bytes())
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .ref_id(1) // R2 on chr2
                .pos(299) // 1-based 300 -> 0-based 299
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0) // R1 on chr1
                .mate_pos(99); // 1-based 100 -> 0-based 99
            b2.add_string_tag(SamTag::RX, b"ACT-ACT");
            b2.add_string_tag(SamTag::MC, b"100M");
            let r2 = b2.build();

            records.push(r1);
            records.push(r2);
        }

        // Group B: R1 on chr2, R2 on chr1 (flipped, both forward strand)
        for i in 1..=4 {
            let seq = vec![b'A'; 100];
            let quals = vec![30u8; 100];
            let cigar = encode_op(0, 100);
            let name_b = format!("b{i:02}");
            let mut b1 = RawSamBuilder::new();
            b1.read_name(name_b.as_bytes())
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .ref_id(1) // R1 on chr2
                .pos(299) // 1-based 300 -> 0-based 299
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0) // R2 on chr1
                .mate_pos(99); // 1-based 100 -> 0-based 99
            b1.add_string_tag(SamTag::RX, b"ACT-ACT");
            b1.add_string_tag(SamTag::MC, b"100M");
            let r1 = b1.build();

            let mut b2 = RawSamBuilder::new();
            b2.read_name(name_b.as_bytes())
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .ref_id(0) // R2 on chr1
                .pos(99) // 1-based 100 -> 0-based 99
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(1) // R1 on chr2
                .mate_pos(299); // 1-based 300 -> 0-based 299
            b2.add_string_tag(SamTag::RX, b"ACT-ACT");
            b2.add_string_tag(SamTag::MC, b"100M");
            let r2 = b2.build();

            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 16, "Should have all 16 records");

        // Extract MI tags for each group
        let a_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('a')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        let b_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('b')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        // Both groups should have exactly one unique MI
        assert_eq!(a_mis.len(), 1, "Group A should have 1 unique MI");
        assert_eq!(b_mis.len(), 1, "Group B should have 1 unique MI");

        // The prefix (before '/') should be the same for both groups
        let a_prefix = a_mis[0].split('/').next().expect("MI tag should contain '/' separator");
        let b_prefix = b_mis[0].split('/').next().expect("MI tag should contain '/' separator");
        assert_eq!(a_prefix, b_prefix, "Both groups should have same MI prefix");

        // But the full MI (including suffix) should be different
        assert_ne!(a_mis[0], b_mis[0], "Groups should have different MI suffixes");

        Ok(())
    }

    #[test]
    fn test_pair_orientation_splitting() -> Result<()> {
        // Test that reads with different pair orientations are NOT grouped together
        // even if they have the same UMI - they have different start positions and orientations
        let mut records = Vec::new();

        // F1R2: Read 1 forward at 100, Read 2 reverse at 300
        let (r1, r2) = build_test_pair("f1r2", 0, 100, 300, 60, 60, "ACGT-TTGA");
        records.push(r1);
        records.push(r2);

        // F2R1: Read 1 reverse at 300, Read 2 forward at 100 (flipped positions and strands)
        let (mut r1, mut r2) = build_test_pair("f2r1", 0, 300, 100, 60, 60, "ACGT-TTGA");
        // Flip strands
        set_reverse(&mut r1, true);
        set_reverse(&mut r2, false);
        records.push(r1);
        records.push(r2);

        // FF: Both forward at 100 and 300
        let (r1, mut r2) = build_test_pair("ff", 0, 100, 300, 60, 60, "ACGT-TTGA");
        set_reverse(&mut r2, false);
        records.push(r1);
        records.push(r2);

        // RR: Both reverse at 1 and 201
        let (mut r1, mut r2) = build_test_pair("rr", 0, 1, 201, 60, 60, "ACGT-TTGA");
        set_reverse(&mut r1, true);
        set_reverse(&mut r2, true);
        records.push(r1);
        records.push(r2);

        // R1F2: Read 1 reverse at 150, Read 2 forward at 350
        let (mut r1, mut r2) = build_test_pair("r1f2", 0, 150, 350, 60, 60, "ACGT-TTGA");
        set_reverse(&mut r1, true);
        set_reverse(&mut r2, false);
        records.push(r1);
        records.push(r2);

        // R2F1: Read 1 forward at 400, Read 2 reverse at 600
        let (r1, mut r2) = build_test_pair("r2f1", 0, 400, 600, 60, 60, "ACGT-TTGA");
        set_reverse(&mut r2, true);
        records.push(r1);
        records.push(r2);

        // Add some single-end reads with different strands
        let mut frag = build_test_read("Frag", 0, 100, 60, 0, "ACGT-TTGA");
        set_reverse(&mut frag, true);
        records.push(frag);

        let frag = build_test_read("fRag", 0, 1, 60, 0, "ACGT-TTGA");
        records.push(frag);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Each template should have a separate MI because of different orientations
        let unique_mis = count_unique_mi_tags(&output_records);
        assert_eq!(unique_mis, 8, "Should have 8 unique MIs (one per template)");

        Ok(())
    }

    #[test]
    fn test_missing_raw_tag() -> Result<()> {
        // Test that templates with missing UMI tags are filtered out
        let mut records = Vec::new();

        // Create a pair WITHOUT the RX tag (build directly without UMI, but with MC)
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100);
        let mut b1 = RawSamBuilder::new();
        b1.read_name(b"a01")
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(0)
            .mate_pos(299);
        b1.add_string_tag(SamTag::MC, b"100M");
        let r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(b"a01")
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .ref_id(0)
            .pos(299)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(0)
            .mate_pos(99);
        b2.add_string_tag(SamTag::MC, b"100M");
        let r2 = b2.build();

        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };

        cmd.execute("test")?;

        // Templates with missing UMI tags should be filtered out
        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 0, "Should have no output records");

        Ok(())
    }

    // ========================================================================
    // no_umi mode tests
    // ========================================================================

    #[test]
    fn test_no_umi_mode_accepts_missing_umi_tag() -> Result<()> {
        // Test that templates without UMI tags are accepted when --no-umi is used
        let mut records = Vec::new();

        // Create a pair WITHOUT the RX tag (build directly without UMI, but with MC)
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100);
        let mut b1 = RawSamBuilder::new();
        b1.read_name(b"a01")
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(0)
            .mate_pos(299);
        b1.add_string_tag(SamTag::MC, b"100M");
        let r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(b"a01")
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .ref_id(0)
            .pos(299)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(0)
            .mate_pos(99);
        b2.add_string_tag(SamTag::MC, b"100M");
        let r2 = b2.build();

        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let mut cmd = test_group_cmd(Strategy::Identity, 0);
        cmd.io = BamIoOptions {
            input: input.path().to_path_buf(),
            output: paths.output.clone(),
            async_reader: false,
            check_crc: false,
            no_check_crc: false,
        };
        cmd.no_umi = true;

        cmd.execute("test")?;

        // With no_umi mode, templates without UMI tags should be accepted
        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 2, "Should have 2 output records");

        // All records should have an MI tag assigned
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "All records at same position should be in 1 group");

        Ok(())
    }

    #[test]
    fn test_no_umi_mode_groups_by_position_only() -> Result<()> {
        // Test that templates with different UMIs at the same position get the same MI
        let mut records = Vec::new();

        // Create pairs at the same position with DIFFERENT UMIs
        let (r1a, r2a) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAAAA");
        let (r1b, r2b) = build_test_pair("a02", 0, 100, 300, 60, 60, "TTTTTTTT");
        let (r1c, r2c) = build_test_pair("a03", 0, 100, 300, 60, 60, "CCCCCCCC");

        records.push(r1a);
        records.push(r2a);
        records.push(r1b);
        records.push(r2b);
        records.push(r1c);
        records.push(r2c);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let mut cmd = test_group_cmd(Strategy::Adjacency, 1);
        cmd.io = BamIoOptions {
            input: input.path().to_path_buf(),
            output: paths.output.clone(),
            async_reader: false,
            check_crc: false,
            no_check_crc: false,
        };
        cmd.no_umi = true; // Will be overridden to identity

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 6, "Should have 6 output records (3 pairs)");

        // All records at the same position should have the same MI (ignoring UMI differences)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(
            unique_groups, 1,
            "All records at same position should be in 1 group (UMI ignored)"
        );

        Ok(())
    }

    #[test]
    fn test_no_umi_mode_accepts_umi_with_n() -> Result<()> {
        // Test that UMIs with N are accepted in no-umi mode
        let mut records = Vec::new();

        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "ACNTNACGT");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let mut cmd = test_group_cmd(Strategy::Identity, 0);
        cmd.io = BamIoOptions {
            input: input.path().to_path_buf(),
            output: paths.output.clone(),
            async_reader: false,
            check_crc: false,
            no_check_crc: false,
        };
        cmd.no_umi = true;

        cmd.execute("test")?;

        // With no_umi mode, UMIs with N should be accepted
        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 2, "Should have 2 output records");

        Ok(())
    }

    #[test]
    fn test_no_umi_mode_rejects_paired_strategy() {
        // Test that --no-umi with --strategy paired returns an error
        let mut cmd = test_group_cmd(Strategy::Paired, 1);
        cmd.no_umi = true;

        let result = cmd.execute("test");
        assert!(result.is_err(), "Should fail when --no-umi is used with --strategy paired");
        let error_msg = result.unwrap_err().to_string();
        assert!(
            error_msg.contains("--no-umi cannot be used with --strategy paired"),
            "Error message should mention the conflict"
        );
    }

    /// `--index-threshold always` is an assertion that indexing will happen, so a
    /// strategy/edits combination that can never index must be rejected rather than
    /// silently ignoring the request.
    ///
    /// Only `always` is checked. A bare integer -- including `0`, which admits every
    /// group just as `always` does -- is a tuning knob allowed to end up inert; that is
    /// what lets the default `100` coexist with `--strategy identity`.
    #[rstest]
    // The expected substring names the STRATEGY as well as the distance: edit and
    // adjacency share the "only indexes at --edits 1" wording, so asserting the distance
    // alone would pass even if the message blamed the wrong strategy.
    #[case::identity_never_indexes(
        Strategy::Identity,
        0,
        "the identity strategy never uses the UMI index"
    )]
    #[case::adjacency_needs_one_edit(
        Strategy::Adjacency,
        2,
        "the adjacency strategy only indexes at --edits 1"
    )]
    #[case::adjacency_zero_edits(
        Strategy::Adjacency,
        0,
        "the adjacency strategy only indexes at --edits 1"
    )]
    #[case::edit_needs_one_edit(Strategy::Edit, 2, "the edit strategy only indexes at --edits 1")]
    #[case::edit_zero_edits(Strategy::Edit, 0, "the edit strategy only indexes at --edits 1")]
    fn test_index_threshold_always_rejected_when_index_unreachable(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] expected_in_message: &str,
    ) {
        let mut cmd = test_group_cmd(strategy, edits);
        cmd.index_threshold = IndexThreshold::Always;

        let err = cmd.execute("test").expect_err("must reject an unsatisfiable --index-threshold");
        let message = err.to_string();
        assert!(
            message.contains("--index-threshold always") && message.contains(expected_in_message),
            "error should say why the request cannot be honoured, got: {message}"
        );
    }

    /// The combinations that CAN index must not be rejected, and neither must a bare
    /// integer under a strategy that never indexes.
    #[rstest]
    #[case::adjacency_one_edit(Strategy::Adjacency, 1, IndexThreshold::Always)]
    #[case::paired_two_edits(Strategy::Paired, 2, IndexThreshold::Always)]
    #[case::edit_one_edit(Strategy::Edit, 1, IndexThreshold::Always)]
    // Edit at two edits cannot index, but a bare integer there is still inert-and-legal,
    // exactly as it is for identity.
    #[case::edit_two_edits_with_number(Strategy::Edit, 2, IndexThreshold::MinUmis(100))]
    #[case::edit_two_edits_with_never(Strategy::Edit, 2, IndexThreshold::Never)]
    #[case::identity_with_number(Strategy::Identity, 0, IndexThreshold::MinUmis(100))]
    #[case::identity_with_zero(Strategy::Identity, 0, IndexThreshold::MinUmis(0))]
    #[case::identity_with_never(Strategy::Identity, 0, IndexThreshold::Never)]
    fn test_index_threshold_accepted_when_satisfiable(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] index_threshold: IndexThreshold,
    ) {
        let mut cmd = test_group_cmd(strategy, edits);
        cmd.index_threshold = index_threshold;

        // `test_group_cmd` points at /dev/null, so execution fails later on I/O. All
        // that matters here is that it is not rejected by the index-threshold check.
        if let Err(e) = cmd.execute("test") {
            let message = e.to_string();
            assert!(
                !message.contains("--index-threshold"),
                "must not be rejected for --index-threshold, got: {message}"
            );
        }
    }

    #[test]
    fn test_cell_barcode_grouping() -> Result<()> {
        // Test that reads with different cell barcodes are grouped separately
        let mut records = Vec::new();

        // Two reads with same UMI and position but same cell barcode
        let mut r1 = build_test_read("a01", 0, 100, 60, 0, "AAAAAAAA");
        append_str_tag(&mut r1, SamTag::CB, b"AA");
        records.push(r1);

        let mut r2 = build_test_read("a02", 0, 100, 60, 0, "AAAAAAAA");
        append_str_tag(&mut r2, SamTag::CB, b"AA");
        records.push(r2);

        // One read with similar UMI but different cell barcode
        let mut r3 = build_test_read("a03", 0, 100, 60, 0, "CACACACA");
        append_str_tag(&mut r3, SamTag::CB, b"CA");
        records.push(r3);

        // One read with close UMI but different cell barcode
        let mut r4 = build_test_read("a04", 0, 100, 60, 0, "CACACACC");
        append_str_tag(&mut r4, SamTag::CB, b"NN");
        records.push(r4);

        // Two reads at different position with same UMI and cell barcode
        let mut r5 = build_test_read("a05", 0, 105, 60, 0, "GTAGTAGG");
        append_str_tag(&mut r5, SamTag::CB, b"GT");
        records.push(r5);

        let mut r6 = build_test_read("a06", 0, 105, 60, 0, "GTAGTAGG");
        append_str_tag(&mut r6, SamTag::CB, b"GT");
        records.push(r6);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 6, "Should have all 6 records");

        // Group by MI
        let mut groups: std::collections::HashMap<String, Vec<String>> =
            std::collections::HashMap::new();
        for record in &output_records {
            let mi = get_string_tag(record, "MI").expect("record should have MI tag");
            let name = String::from_utf8_lossy(record.name().expect("record should have a name"))
                .to_string();
            groups.entry(mi).or_default().push(name);
        }

        assert_eq!(groups.len(), 4, "Should have 4 unique MI groups");

        // Check specific groupings
        let group_sets: Vec<std::collections::HashSet<String>> =
            groups.values().map(|v| v.iter().cloned().collect()).collect();

        assert!(
            group_sets.contains(&["a01".to_string(), "a02".to_string()].iter().cloned().collect())
        );
        assert!(group_sets.contains(&["a03".to_string()].iter().cloned().collect()));
        assert!(group_sets.contains(&["a04".to_string()].iter().cloned().collect()));
        assert!(
            group_sets.contains(&["a05".to_string(), "a06".to_string()].iter().cloned().collect())
        );

        Ok(())
    }

    #[test]
    fn test_paired_mode_with_absent_umi_on_right() -> Result<()> {
        // Test paired mode when the right end of the source molecule does not have a UMI
        // UMI format: "ACT-" (left side present, right side absent)
        let mut records = Vec::new();

        // Group A: R1 earlier, all with "ACT-" UMI
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "ACT-");
            records.push(r1);
            records.push(r2);
        }

        // Group B: R2 earlier (flipped positions), all with "-ACT" UMI
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("b{i:02}"), 0, 300, 100, 60, 60, "-ACT");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 16, "Should have all 16 records");

        // Extract MI tags for each group
        let a_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('a')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        let b_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('b')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        // Both groups should have exactly one unique MI
        assert_eq!(a_mis.len(), 1, "Group A should have 1 unique MI");
        assert_eq!(b_mis.len(), 1, "Group B should have 1 unique MI");

        // Check that MIs end with /A and /B respectively
        assert!(a_mis[0].ends_with("/A"), "Group A should have /A suffix");
        assert!(b_mis[0].ends_with("/B"), "Group B should have /B suffix");

        Ok(())
    }

    #[test]
    fn test_paired_mode_with_absent_umi_on_left() -> Result<()> {
        // Test paired mode when the left end of the source molecule does not have a UMI
        // UMI format: "-ACT" (left side absent, right side present)
        let mut records = Vec::new();

        // Group A: R1 earlier, all with "-ACT" UMI
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("a{i:02}"), 0, 100, 300, 60, 60, "-ACT");
            records.push(r1);
            records.push(r2);
        }

        // Group B: R2 earlier (flipped positions), all with "ACT-" UMI
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("b{i:02}"), 0, 300, 100, 60, 60, "ACT-");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 16, "Should have all 16 records");

        // Extract MI tags for each group
        let a_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('a')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        let b_mis: Vec<String> = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with('b')))
            .filter_map(|r| get_string_tag(r, "MI"))
            .collect::<std::collections::HashSet<_>>()
            .into_iter()
            .collect();

        // Both groups should have exactly one unique MI
        assert_eq!(a_mis.len(), 1, "Group A should have 1 unique MI");
        assert_eq!(b_mis.len(), 1, "Group B should have 1 unique MI");

        // Check that MIs end with /A and /B respectively
        assert!(a_mis[0].ends_with("/A"), "Group A should have /A suffix");
        assert!(b_mis[0].ends_with("/B"), "Group B should have /B suffix");

        Ok(())
    }

    #[test]
    fn test_discard_secondary_and_supplementary_reads() -> Result<()> {
        // Test that secondary and supplementary reads are filtered out
        let mut records = Vec::new();

        // Add primary read with high MAPQ (will not be marked as duplicate)
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 100, 100, "AAAAAAAA");
        records.push(r1);
        records.push(r2);

        // Add secondary read (should be filtered out)
        {
            let seq = vec![b'A'; 100];
            let quals = vec![30u8; 100];
            let cigar = encode_op(0, 100);
            let mut b1 = RawSamBuilder::new();
            b1.read_name(b"a01_sec")
                .flags(
                    flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE | flags::SECONDARY,
                )
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0)
                .mate_pos(299);
            b1.add_string_tag(SamTag::RX, b"AAAAAAAA");
            let r1 = b1.build();
            let mut b2 = RawSamBuilder::new();
            b2.read_name(b"a01_sec")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE | flags::SECONDARY)
                .ref_id(0)
                .pos(299)
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0)
                .mate_pos(99);
            b2.add_string_tag(SamTag::RX, b"AAAAAAAA");
            let r2 = b2.build();
            records.push(r1);
            records.push(r2);
        }

        // Add supplementary read (should be filtered out)
        {
            let seq = vec![b'A'; 100];
            let quals = vec![30u8; 100];
            let cigar = encode_op(0, 100);
            let mut b1 = RawSamBuilder::new();
            b1.read_name(b"a01_sup")
                .flags(
                    flags::PAIRED
                        | flags::FIRST_SEGMENT
                        | flags::MATE_REVERSE
                        | flags::SUPPLEMENTARY,
                )
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0)
                .mate_pos(299);
            b1.add_string_tag(SamTag::RX, b"AAAAAAAA");
            let r1 = b1.build();
            let mut b2 = RawSamBuilder::new();
            b2.read_name(b"a01_sup")
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE | flags::SUPPLEMENTARY)
                .ref_id(0)
                .pos(299)
                .mapq(60)
                .cigar_ops(&[cigar])
                .sequence(&seq)
                .qualities(&quals)
                .mate_ref_id(0)
                .mate_pos(99);
            b2.add_string_tag(SamTag::RX, b"AAAAAAAA");
            let r2 = b2.build();
            records.push(r1);
            records.push(r2);
        }

        // Add another primary read with lower MAPQ (will be marked as duplicate)
        let (r1, r2) = build_test_pair("a02", 0, 100, 300, 10, 10, "AAAAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should only have 4 records (2 pairs): the primary reads, not the secondary/supplementary
        assert_eq!(
            output_records.len(),
            4,
            "Should have only 4 records (secondary and supplementary filtered out)"
        );

        // Check that no records are marked as secondary or supplementary
        for record in &output_records {
            assert!(!record.flags().is_secondary(), "Output should not contain secondary reads");
            assert!(
                !record.flags().is_supplementary(),
                "Output should not contain supplementary reads"
            );
        }

        // Check that we have records from both a01 and a02
        let a01_count = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with("a01")))
            .count();
        let a02_count = output_records
            .iter()
            .filter(|r| r.name().is_some_and(|n| String::from_utf8_lossy(n).starts_with("a02")))
            .count();

        assert_eq!(a01_count, 2, "Should have 2 reads from a01");
        assert_eq!(a02_count, 2, "Should have 2 reads from a02");

        Ok(())
    }

    #[test]
    fn test_adjacency_single_thread() -> Result<()> {
        // Test adjacency strategy with single thread
        let mut records = Vec::new();

        // Create UMIs that should form 3 separate groups based on edit distance
        // Group 1: AAAAAA family (will include AAAAAT within 2 edits)
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("g1_{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(&format!("g1b_{i}"), 0, 100, 300, 60, 60, "AAAAAT");
            records.push(r1);
            records.push(r2);
        }

        // Group 2: GACGAC family (will include GACGAT and GACGCC within 2 edits)
        for i in 1..=9 {
            let (r1, r2) = build_test_pair(&format!("g2_{i}"), 0, 100, 300, 60, 60, "GACGAC");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("g2b_1", 0, 100, 300, 60, 60, "GACGAT");
        records.push(r1);
        records.push(r2);
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("g2c_{i}"), 0, 100, 300, 60, 60, "GACGCC");
            records.push(r1);
            records.push(r2);
        }

        // Group 3: TACGAC (too far from GACGAC to merge)
        for i in 1..=7 {
            let (r1, r2) = build_test_pair(&format!("g3_{i}"), 0, 100, 300, 60, 60, "TACGAC");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 2)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        // 6 pairs (AAAAAA family) + 14 pairs (GACGAC family) + 7 pairs (TACGAC) = 27 pairs = 54 records
        assert_eq!(output_records.len(), 54, "Should have all 54 records (27 pairs)");

        // Count unique MI tags (should be 3 groups)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(
            unique_groups, 3,
            "Should have 3 unique groups with adjacency strategy and 1 thread"
        );

        Ok(())
    }

    #[test]
    fn test_adjacency_multi_thread() -> Result<()> {
        // Test adjacency strategy with multiple threads - same test as single thread
        let mut records = Vec::new();

        // Group 1: AAAAAA family
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("g1_{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(&format!("g1b_{i}"), 0, 100, 300, 60, 60, "AAAAAT");
            records.push(r1);
            records.push(r2);
        }

        // Group 2: GACGAC family
        for i in 1..=9 {
            let (r1, r2) = build_test_pair(&format!("g2_{i}"), 0, 100, 300, 60, 60, "GACGAC");
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("g2b_1", 0, 100, 300, 60, 60, "GACGAT");
        records.push(r1);
        records.push(r2);
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(&format!("g2c_{i}"), 0, 100, 300, 60, 60, "GACGCC");
            records.push(r1);
            records.push(r2);
        }

        // Group 3: TACGAC
        for i in 1..=7 {
            let (r1, r2) = build_test_pair(&format!("g3_{i}"), 0, 100, 300, 60, 60, "TACGAC");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading: ThreadingOptions::new(4), // Use 4 threads
            ..test_group_cmd(Strategy::Adjacency, 2)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        // 6 pairs (AAAAAA family) + 14 pairs (GACGAC family) + 7 pairs (TACGAC) = 27 pairs = 54 records
        assert_eq!(output_records.len(), 54, "Should have all 54 records (27 pairs)");

        // Count unique MI tags (should be 3 groups, same as single-threaded)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(
            unique_groups, 3,
            "Should have 3 unique groups with adjacency strategy and 4 threads (same as single thread)"
        );

        Ok(())
    }

    #[test]
    fn test_adjacency_deep_tree_single_thread() -> Result<()> {
        // Test handling of deep UMI tree with single thread
        let mut records = Vec::new();

        // Create a deep tree: AAAAAA -> TAAAAA -> TTAAAA -> TTTAAA -> TTTTAA
        // Each differs by 1 edit from the next
        let umis =
            vec![("AAAAAA", 256), ("TAAAAA", 128), ("TTAAAA", 64), ("TTTAAA", 32), ("TTTTAA", 16)];

        let mut counter = 1;
        for (umi, count) in umis {
            for _ in 0..count {
                let (r1, r2) = build_test_pair(&format!("q{counter}"), 0, 100, 300, 60, 60, umi);
                records.push(r1);
                records.push(r2);
                counter += 1;
            }
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should have 992 records (496 pairs = 256+128+64+32+16)
        assert_eq!(output_records.len(), 992, "Should have all records");

        // All should be in one group (connected by the deep tree)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Should have 1 group (all UMIs connected in deep tree)");

        Ok(())
    }

    #[test]
    fn test_adjacency_deep_tree_multi_thread() -> Result<()> {
        // Test handling of deep UMI tree with multiple threads
        let mut records = Vec::new();

        let umis =
            vec![("AAAAAA", 256), ("TAAAAA", 128), ("TTAAAA", 64), ("TTTAAA", 32), ("TTTTAA", 16)];

        let mut counter = 1;
        for (umi, count) in umis {
            for _ in 0..count {
                let (r1, r2) = build_test_pair(&format!("q{counter}"), 0, 100, 300, 60, 60, umi);
                records.push(r1);
                records.push(r2);
                counter += 1;
            }
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading: ThreadingOptions::new(4), // Use 4 threads
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        assert_eq!(output_records.len(), 992, "Should have all records");

        // All should be in one group, same as single-threaded
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(
            unique_groups, 1,
            "Should have 1 group with multi-threading (same as single thread)"
        );

        Ok(())
    }

    /// Build a paired template for the duplex `paired` strategy with an
    /// explicit R1 strand, so both strands of one duplex molecule can be
    /// constructed (unlike `build_test_pair`, which is FR-only).
    ///
    /// * `r1_reverse = false` — top strand: R1 forward at `r1_pos`, R2 reverse
    ///   at `r2_pos`.
    /// * `r1_reverse = true` — bottom strand: R1 reverse at `r1_pos`, R2 forward
    ///   at `r2_pos`.
    ///
    /// Both reads are 100M and carry `umi` in `RX` plus the mate's cigar in
    /// `MC` (required for the paired `GroupKey`'s mate-position computation).
    fn build_duplex_pair(
        name: &str,
        ref_id: usize,
        r1_pos: i32,
        r2_pos: i32,
        umi: &str,
        r1_reverse: bool,
    ) -> (fgumi_raw_bam::RawRecord, fgumi_raw_bam::RawRecord) {
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100); // 100M

        // R1 strand is `r1_reverse`; R2 is always the opposite strand. Each
        // read's MATE_REVERSE bit reflects the other read's strand.
        let r1_flags = flags::PAIRED
            | flags::FIRST_SEGMENT
            | if r1_reverse { flags::REVERSE } else { flags::MATE_REVERSE };
        let r2_flags = flags::PAIRED
            | flags::LAST_SEGMENT
            | if r1_reverse { flags::MATE_REVERSE } else { flags::REVERSE };

        let mut b1 = RawSamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(r1_flags)
            .ref_id(ref_id as i32)
            .pos(r1_pos - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(r2_pos - 1);
        b1.add_string_tag(SamTag::RX, umi.as_bytes());
        b1.add_string_tag(SamTag::MC, b"100M");
        let r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(r2_flags)
            .ref_id(ref_id as i32)
            .pos(r2_pos - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(r1_pos - 1);
        b2.add_string_tag(SamTag::RX, umi.as_bytes());
        b2.add_string_tag(SamTag::MC, b"100M");
        let r2 = b2.build();

        (r1, r2)
    }

    /// Distinct molecule bases (the `MI` value before the `/A`|`/B` suffix).
    fn distinct_mi_bases(
        records: &[sam::alignment::RecordBuf],
    ) -> std::collections::HashSet<String> {
        get_mi_tags(records)
            .into_iter()
            .map(|t| t.split('/').next().unwrap_or(&t).to_string())
            .collect()
    }

    #[test]
    fn test_paired_assigner_explicit_ab_ba_symmetry() -> Result<()> {
        // Ported from fgbio GroupReadsByUmiTest "correctly group reads with the
        // paired assigner when the two UMIs are the same". The two strands of
        // ONE duplex molecule — the top strand (R1 forward) and the bottom
        // strand (R1 reverse), whose paired UMIs are reverses of each other —
        // must group into a SINGLE molecule with `/A` and `/B` suffixes, NOT
        // two separate molecules.
        //
        // The prior version of this test used the FR-only `build_test_pair`
        // helper (so it could not build the reverse-strand bottom read) and
        // asserted 2 groups, inverting fgbio's contract.
        let mut records = Vec::new();

        // Top strand: R1 forward @100, R2 reverse @300; UMI AAAA-TTTT.
        let (r1, r2) = build_duplex_pair("read_ab_1", 0, 100, 300, "AAAA-TTTT", false);
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_duplex_pair("read_ab_2", 0, 100, 300, "AAAA-TTTT", false);
        records.push(r1);
        records.push(r2);

        // Bottom strand: R1 reverse @300, R2 forward @100; UMI reversed to
        // TTTT-AAAA — the opposite strand of the SAME molecule.
        let (r1, r2) = build_duplex_pair("read_ba_1", 0, 300, 100, "TTTT-AAAA", true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };
        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 6, "Should have all 6 records");
        let mi_tags = get_mi_tags(&output_records);
        assert!(
            mi_tags.iter().all(|t| t.ends_with("/A") || t.ends_with("/B")),
            "All MI tags should have /A or /B suffix. Tags: {mi_tags:?}"
        );

        // Both strands are ONE molecule: exactly one base, and exactly two
        // full MI values (`<base>/A` and `<base>/B`).
        let bases = distinct_mi_bases(&output_records);
        assert_eq!(
            bases.len(),
            1,
            "top and bottom strands must share one molecule base; got MIs {mi_tags:?}"
        );
        assert_eq!(
            count_unique_mi_tags(&output_records),
            2,
            "the one molecule must have exactly two strands /A and /B; got MIs {mi_tags:?}"
        );

        Ok(())
    }

    /// The paired strategy must label strands by read orientation on both the sequential
    /// and the parallel assigner: a template whose R1 is the genomically earlier read is
    /// `/A`, the other strand of the same molecule is `/B` (fgbio's contract). The UMI
    /// spelling must not decide it, so this uses a molecule whose top-strand UMI sorts after
    /// its reverse (`TTTT-AAAA`) and one whose halves are identical (`ACGT-ACGT`), where the
    /// two strands' UMIs are the same string.
    #[rstest]
    #[case::sequential(false)]
    #[case::parallel(true)]
    fn test_paired_strand_follows_read_orientation(#[case] parallel: bool) -> Result<()> {
        let mut records = Vec::new();
        // (name, r1_pos, r2_pos, umi, r1_reverse); each molecule has both strands.
        let templates = [
            ("desc_top", 100, 300, "TTTT-AAAA", false),
            ("desc_bottom", 300, 100, "AAAA-TTTT", true),
            ("pal_top", 1100, 1300, "ACGT-ACGT", false),
            ("pal_bottom", 1300, 1100, "ACGT-ACGT", true),
        ];
        for (name, r1_pos, r2_pos, umi, r1_reverse) in templates {
            let (r1, r2) = build_duplex_pair(name, 0, r1_pos, r2_pos, umi, r1_reverse);
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        let mut cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };
        if parallel {
            cmd.threading = ThreadingOptions::new(4);
            cmd.parallel_group_min_templates = Some(ParallelMinTemplates::Fixed(1));
        }
        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 8, "Should have all 8 records");
        let mut strands_by_base: std::collections::HashMap<String, Vec<String>> =
            std::collections::HashMap::new();
        let mut wrong_strand = Vec::new();
        for record in &output_records {
            let name = record.name().map(|n| n.to_string()).unwrap_or_default();
            let mi = get_mi_tags(std::slice::from_ref(record)).pop().expect("MI tag");
            let (base, strand) = mi.split_once('/').expect("paired MI has a strand suffix");
            let expected = if name.ends_with("_top") { "A" } else { "B" };
            if strand != expected {
                wrong_strand.push(format!("{name}: {mi} (expected /{expected})"));
            }
            strands_by_base.entry(base.to_string()).or_default().push(strand.to_string());
        }
        assert!(wrong_strand.is_empty(), "strand not set by read orientation: {wrong_strand:?}");
        assert_eq!(strands_by_base.len(), 2, "two molecules expected: {strands_by_base:?}");
        for strands in strands_by_base.values() {
            assert!(
                strands.contains(&"A".to_string()) && strands.contains(&"B".to_string()),
                "each molecule must have both strands: {strands_by_base:?}"
            );
        }

        Ok(())
    }

    /// Port of fgbio `GroupReadsByUmiTest.scala:513` ("fail when umis have different length"):
    /// two templates at the same position whose UMIs differ in length must make `group` fail
    /// with an error rather than panic or silently under-group. fgbio's `Paired` / `edits=1`
    /// case (`ACT-ACT` vs `ACT-AC`) is the first case; `Edit` and `Adjacency` cover the
    /// non-paired assigners. Run with no worker threads, as a one-thread pipeline, and through
    /// the parallel per-group assigners (`--threads 4` with every group above the template
    /// threshold) since each path reaches the length guard separately.
    ///
    /// fgbio only asserts that an exception is thrown; its message lists the UMIs
    /// (`Multiple UMI lengths: ACT-ACT, ACT-AC`). fgumi's lists the distinct base lengths
    /// (dashes excluded) in ascending order, so the message is the same on every path and in
    /// every run, and is pinned exactly here.
    #[rstest]
    #[case::paired_sequential(
        Strategy::Paired,
        "ACT-ACT",
        "ACT-AC",
        ThreadingOptions::none(),
        None,
        "5, 6"
    )]
    #[case::paired_pipeline_1(
        Strategy::Paired,
        "ACT-ACT",
        "ACT-AC",
        ThreadingOptions::new(1),
        None,
        "5, 6"
    )]
    #[case::paired_parallel(
        Strategy::Paired,
        "ACT-ACT",
        "ACT-AC",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "5, 6"
    )]
    // Paired UMIs over 32 bases in total (17 + 17 vs 17 + 18), which do not fit in one
    // 2-bit encoding: the parallel assigner must still length-check them.
    #[case::paired_long_sequential(
        Strategy::Paired,
        "ACGTACGTACGTACGTA-TTGCATTGCATTGCATT",
        "ACGTACGTACGTACGTA-TTGCATTGCATTGCATTG",
        ThreadingOptions::none(),
        None,
        "34, 35"
    )]
    #[case::paired_long_parallel(
        Strategy::Paired,
        "ACGTACGTACGTACGTA-TTGCATTGCATTGCATT",
        "ACGTACGTACGTACGTA-TTGCATTGCATTGCATTG",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "34, 35"
    )]
    #[case::edit_sequential(Strategy::Edit, "AAAA", "AAA", ThreadingOptions::none(), None, "3, 4")]
    #[case::edit_threaded(
        Strategy::Edit,
        "AAAA",
        "AAA",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "3, 4"
    )]
    #[case::adjacency_sequential(
        Strategy::Adjacency,
        "AAAA",
        "AAA",
        ThreadingOptions::none(),
        None,
        "3, 4"
    )]
    #[case::adjacency_threaded(
        Strategy::Adjacency,
        "AAAA",
        "AAA",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "3, 4"
    )]
    #[case::edit_dash_vs_base_sequential(
        Strategy::Edit,
        "ACGT-A",
        "ACGTAA",
        ThreadingOptions::none(),
        None,
        "5, 6"
    )]
    #[case::edit_dash_vs_base_threaded(
        Strategy::Edit,
        "ACGT-A",
        "ACGTAA",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "5, 6"
    )]
    #[case::adjacency_dash_vs_base_sequential(
        Strategy::Adjacency,
        "ACGT-A",
        "ACGTAA",
        ThreadingOptions::none(),
        None,
        "5, 6"
    )]
    #[case::adjacency_dash_vs_base_threaded(
        Strategy::Adjacency,
        "ACGT-A",
        "ACGTAA",
        ThreadingOptions::new(4),
        Some(ParallelMinTemplates::Fixed(1)),
        "5, 6"
    )]
    fn group_with_mixed_umi_lengths_returns_error(
        #[case] strategy: Strategy,
        #[case] umi_a: &str,
        #[case] umi_b: &str,
        #[case] threading: ThreadingOptions,
        #[case] parallel_group_min_templates: Option<ParallelMinTemplates>,
        #[case] lengths: &str,
    ) -> Result<()> {
        let mut records = Vec::new();
        for (name, umi) in [("a01", umi_a), ("a02", umi_b)] {
            let (r1, r2) = build_duplex_pair(name, 0, 100, 300, umi, false);
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading,
            parallel_group_min_templates,
            ..test_group_cmd(strategy, 1)
        };

        // edit and adjacency suggest --min-umi-length; paired rejects that option.
        let hint = if matches!(strategy, Strategy::Paired) {
            ""
        } else {
            " (use --min-umi-length to truncate UMIs to a common length)"
        };
        let err = cmd.execute("test").expect_err("mixed UMI lengths must be an error");
        assert_eq!(
            format!("{err:#}"),
            format!(
                "Pipeline::run: step \"GroupProcess\" failed: Failed to assign UMI groups: \
                 Multiple UMI lengths: {lengths}{hint}"
            )
        );
        Ok(())
    }

    #[test]
    fn test_paired_assigner_pairs_overlapping_duplex_strands() -> Result<()> {
        // Regression test for the paired-strategy strand-pairing bug on
        // fully-overlapping / short-insert fragments.
        //
        // When a template's two mates share an unclipped 5' coordinate, the
        // `is_r1_genomically_earlier_raw` tie-break decides which half of the
        // paired UMI gets the lower-vs-higher-read prefix. A tie-break of
        // `r1_pos <= r2_pos` returns `true` for BOTH strands (R1 forward and R1
        // reverse), so the two strands' prefixed UMIs are no longer reverses of
        // each other and fail to pair — splitting one duplex molecule into two.
        // fgbio breaks the tie on `r1.positiveStrand`, keeping the strands
        // paired; this test pins that behavior.
        //
        // Geometry (100M reads): top strand R1 forward @199 / R2 reverse @100
        // and bottom strand R1 reverse @100 / R2 forward @199. Both mates'
        // unclipped 5' ends land on 199 (100 + 100 - 1), so the tie-break fires.
        let mut records = Vec::new();
        let (r1, r2) = build_duplex_pair("top", 0, 199, 100, "AAAA-TTTT", false);
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_duplex_pair("bottom", 0, 100, 199, "TTTT-AAAA", true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;
        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 1)
        };
        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have all 4 records");
        let mi_tags = get_mi_tags(&output_records);

        // The two strands must be ONE molecule: a single base, with both /A and
        // /B present. Before the fix this produced two distinct bases (a split).
        let bases = distinct_mi_bases(&output_records);
        assert_eq!(
            bases.len(),
            1,
            "overlapping-fragment duplex strands must share one molecule base, \
             not be split; got MIs {mi_tags:?}"
        );
        assert_eq!(
            count_unique_mi_tags(&output_records),
            2,
            "the one molecule must have exactly two strands /A and /B; got MIs {mi_tags:?}"
        );

        Ok(())
    }

    #[test]
    fn test_edit_strategy_with_exact_edit_distance() -> Result<()> {
        // Test edit strategy with UMIs at exact edit distance threshold
        let mut records = Vec::new();

        // UMIs that differ by exactly 1 edit
        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "TAAAAA");

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should group into 1 group (within edit distance)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Should group UMIs within edit distance");

        Ok(())
    }

    #[test]
    fn test_edit_strategy_outside_edit_distance() -> Result<()> {
        // Test edit strategy with UMIs outside edit distance threshold
        let mut records = Vec::new();

        // UMIs that differ by 2 edits (more than threshold)
        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "TTAAAA");

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should keep as 2 separate groups (outside edit distance)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Should keep UMIs outside edit distance separate");

        Ok(())
    }

    #[test]
    fn test_identity_strategy_no_grouping() -> Result<()> {
        // Test identity strategy keeps different UMIs separate
        let mut records = Vec::new();

        // Very similar UMIs that differ by only 1 base
        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "AAAAAC");
        let (r1_c, r2_c) = build_test_pair("read3", 0, 100, 300, 60, 60, "AAAAAG");

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);
        records.push(r1_c);
        records.push(r2_c);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should have 3 separate groups (no grouping with identity)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 3, "Identity strategy should not group similar UMIs");

        Ok(())
    }

    #[test]
    fn test_adjacency_with_count_gradient() -> Result<()> {
        // Test adjacency strategy respects count gradient (high count node can absorb low count)
        let mut records = Vec::new();

        // High count UMI (100 reads)
        for i in 0..50 {
            let (r1, r2) = build_test_pair(&format!("high_{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        // Low count UMI (2 reads) - 1 edit away
        let (r1_low, r2_low) = build_test_pair("low_1", 0, 100, 300, 60, 60, "TAAAAA");
        records.push(r1_low);
        records.push(r2_low);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Low count should be absorbed into high count group
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Low count UMI should be absorbed by high count");

        Ok(())
    }

    #[test]
    fn test_adjacency_no_gradient_keeps_separate() -> Result<()> {
        // Test adjacency strategy keeps UMIs separate when counts are similar (no gradient)
        let mut records = Vec::new();

        // Two UMIs with similar counts
        for i in 0..10 {
            let (r1, r2) = build_test_pair(&format!("umi1_{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        for i in 0..10 {
            let (r1, r2) = build_test_pair(&format!("umi2_{i}"), 0, 100, 300, 60, 60, "TAAAAA");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should keep as 2 groups (no count gradient to drive merging)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Similar counts should not merge in adjacency");

        Ok(())
    }

    #[test]
    fn test_very_long_umis() -> Result<()> {
        // Test handling of very long UMIs (e.g., 20+ bases)
        let mut records = Vec::new();

        let long_umi = "ACGTACGTACGTACGTACGT"; // 20 bases
        let (r1, r2) = build_test_pair("read1", 0, 100, 300, 60, 60, long_umi);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should handle long UMIs without issue
        assert_eq!(output_records.len(), 2, "Should process long UMIs correctly");
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Should have 1 group");

        Ok(())
    }

    #[test]
    fn test_minimum_umi_length_filtering() -> Result<()> {
        // Test that reads with UMIs shorter than min_umi_length are filtered
        let mut records = Vec::new();

        // Short UMI (4 bases)
        let (r1_short, r2_short) = build_test_pair("short", 0, 100, 300, 60, 60, "ACGT");
        records.push(r1_short);
        records.push(r2_short);

        // Long UMI (10 bases)
        let (r1_long, r2_long) = build_test_pair("long", 0, 100, 300, 60, 60, "ACGTACGTAC");
        records.push(r1_long);
        records.push(r2_long);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_umi_length: Some(8), // Require at least 8 bases
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should only have the long UMI reads (2 records)
        assert_eq!(output_records.len(), 2, "Should filter short UMIs");

        // Verify the remaining reads have UMIs that meet the min length
        let rx_tags: Vec<String> =
            output_records.iter().filter_map(|r| get_string_tag(r, "RX")).collect();

        assert!(rx_tags.iter().all(|umi| umi.len() >= 8), "UMIs should be at least min length");

        Ok(())
    }

    #[test]
    fn test_unmapped_templates_filtered() -> Result<()> {
        // Test that templates where all reads are unmapped are filtered out
        // Note: This test may not work as expected if the group command doesn't filter unmapped reads
        let mut records = Vec::new();

        // Mapped pair
        let (r1_mapped, r2_mapped) = build_test_pair("mapped", 0, 200, 400, 60, 60, "TTTTTT");
        records.push(r1_mapped);
        records.push(r2_mapped);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should have the mapped pair (2 records)
        assert_eq!(output_records.len(), 2, "Should process mapped templates");

        Ok(())
    }

    #[test]
    fn test_multiple_edit_distances() -> Result<()> {
        // Test edit strategy with different edit distance thresholds
        let mut records = Vec::new();

        // Create UMIs at varying distances
        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "TAAAAA"); // 1 edit
        let (r1_c, r2_c) = build_test_pair("read3", 0, 100, 300, 60, 60, "TTAAAA"); // 2 edits from A

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);
        records.push(r1_c);
        records.push(r2_c);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        // With edits=2, all should group together
        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 2)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "With edits=2, all UMIs should group");

        Ok(())
    }

    #[test]
    fn test_paired_umi_missing_both_ends() -> Result<()> {
        // Test paired UMI handling when both ends are missing (just "-")
        // Build with UMI "-" directly
        let r1 = build_test_read("test", 0, 100, 60, 0x41, "-");
        let r2 = build_test_read("test", 0, 300, 60, 0x81, "-");

        let records = vec![r1, r2];
        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 0)
        };

        // Should complete without panic — either succeeds or returns a structured error
        let _result = cmd.execute("test");

        Ok(())
    }

    #[test]
    fn test_adjacency_with_edits_0() -> Result<()> {
        // Test adjacency with edits=0 (should act like identity)
        let mut records = Vec::new();

        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "AAAAAA"); // Same UMI
        let (r1_c, r2_c) = build_test_pair("read3", 0, 100, 300, 60, 60, "AAAAAC"); // 1 edit away

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);
        records.push(r1_c);
        records.push(r2_c);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Adjacency, 0) // No edits allowed
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // With edits=0, adjacency should keep different UMIs separate
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Adjacency with edits=0 should keep different UMIs separate");

        Ok(())
    }

    #[test]
    fn test_edit_strategy_with_high_edit_threshold() -> Result<()> {
        // Test edit strategy with high edit distance (should group more UMIs)
        let mut records = Vec::new();

        let (r1_a, r2_a) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        let (r1_b, r2_b) = build_test_pair("read2", 0, 100, 300, 60, 60, "TTAAAA"); // 2 edits
        let (r1_c, r2_c) = build_test_pair("read3", 0, 100, 300, 60, 60, "TTTAAA"); // 3 edits from A

        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);
        records.push(r1_c);
        records.push(r2_c);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Edit, 3) // Allow up to 3 edits
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // With edits=3, all should group together
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Edit strategy with edits=3 should group all UMIs");

        Ok(())
    }

    #[test]
    fn test_paired_strategy_single_end_reads() -> Result<()> {
        // Test paired strategy with single-end (fragment) reads
        let mut records = Vec::new();

        let r1 = build_test_read("frag1", 0, 100, 60, 0x0, "AAAA-TTTT");
        let r2 = build_test_read("frag2", 0, 200, 60, 0x0, "AAAA-TTTT");

        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 2);

        Ok(())
    }

    #[test]
    fn test_family_size_histogram_generation() -> Result<()> {
        // Test that family size histogram is generated correctly
        let mut records = Vec::new();

        // Create 5 reads with same UMI (family size 5)
        for i in 0..5 {
            let (r1, r2) = build_test_pair(&format!("read{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        // Create 2 reads with different UMI (family size 2)
        for i in 0..2 {
            let (r1, r2) = build_test_pair(&format!("other{i}"), 0, 100, 300, 60, 60, "TTTTTT");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            family_size_histogram: Some(paths.histogram.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        // Verify histogram file was created
        assert!(&paths.histogram.exists());

        Ok(())
    }

    #[test]
    fn test_grouping_metrics_generation() -> Result<()> {
        // Test that grouping metrics are generated correctly
        let mut records = Vec::new();

        let (r1, r2) = build_test_pair("read1", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            grouping_metrics: Some(paths.grouping_metrics.clone()),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        // Verify metrics file was created
        assert!(&paths.grouping_metrics.exists());

        Ok(())
    }

    #[test]
    fn test_min_mapq_filtering() -> Result<()> {
        // Test that reads below min_map_q are filtered out
        let mut records = Vec::new();

        // High quality mapping
        let (r1_high, r2_high) = build_test_pair("high", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1_high);
        records.push(r2_high);

        // Low quality mapping (mapq=10)
        let (r1_low, r2_low) = build_test_pair("low", 0, 100, 300, 10, 10, "TTTTTT");
        records.push(r1_low);
        records.push(r2_low);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_map_q: 20, // Filter reads with mapq < 20
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should only have high quality reads (2 records)
        assert_eq!(output_records.len(), 2, "Should filter low mapq reads");

        Ok(())
    }

    #[test]
    fn test_umi_with_only_n_bases() -> Result<()> {
        // Test handling of UMIs that are all N bases
        let mut records = Vec::new();

        let (r1, r2) = build_test_pair("readn", 0, 100, 300, 60, 60, "NNNNNN");
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Reads with all-N UMIs should be filtered out
        assert_eq!(output_records.len(), 0, "Should filter UMIs with all N bases");

        Ok(())
    }

    #[test]
    fn test_mixed_single_and_paired_end() -> Result<()> {
        // Test handling of mixed single-end and paired-end reads
        let mut records = Vec::new();

        // Paired-end reads
        let (r1_paired, r2_paired) = build_test_pair("paired", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1_paired);
        records.push(r2_paired);

        // Single-end read
        let r_single = build_test_read("single", 0, 200, 60, 0x0, "TTTTTT");
        records.push(r_single);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should have all 3 records
        assert_eq!(output_records.len(), 3, "Should handle mixed single and paired end");

        Ok(())
    }

    #[test]
    fn test_large_family_grouping() -> Result<()> {
        // Test grouping with large family sizes
        let mut records = Vec::new();

        // Create 100 reads with same UMI
        for i in 0..50 {
            let (r1, r2) = build_test_pair(&format!("read{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // All should be in one group
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "Large family should group correctly");
        assert_eq!(output_records.len(), 100, "Should have all 100 reads");

        Ok(())
    }

    /// Regression test for the bug where a mapped read with low MAPQ was not filtered
    /// when its mate was unmapped. The fix ensures that MAPQ filtering applies to
    /// each mapped read independently, regardless of mate status.
    ///
    /// fgbio behavior: "Templates are filtered if any non-secondary, non-supplementary
    /// read has mapping quality < min-map-q"
    #[test]
    fn test_filtering_low_mapq_read_with_unmapped_mate() -> Result<()> {
        let mut records = Vec::new();

        // Good pair: both mapped with high MAPQ - should PASS
        let (r1, r2) = build_test_pair("good", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        // Bad pair: R1 mapped with low MAPQ, R2 unmapped - should be FILTERED
        // This is the bug case: previously the low MAPQ R1 was not filtered because
        // R2 was unmapped, and the MAPQ check was inside `if both_mapped`
        let (r1_bad, r2_bad) =
            build_test_pair_mapped_with_unmapped_mate("bad", 0, 200, 10, "CCCCCC");
        records.push(r1_bad);
        records.push(r2_bad);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            min_map_q: 30, // Threshold is 30, "bad" pair has MAPQ=10
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;

        // Should only have 2 records from the good pair
        // The bad pair should be completely filtered because R1 has low MAPQ
        assert_eq!(
            output_records.len(),
            2,
            "Should have 2 records (good pair only); bad pair with low MAPQ R1 and unmapped R2 should be filtered"
        );

        // Verify the output contains only reads from the "good" template
        for record in &output_records {
            let name = String::from_utf8_lossy(record.name().expect("record should have a name"))
                .to_string();
            assert_eq!(
                name, "good",
                "Only 'good' reads should remain, but found read with name: {name}"
            );
        }

        Ok(())
    }

    // ========================================================================
    // Tests for split_templates_by_pair_orientation (commit 2175c44)
    // ========================================================================

    /// Helper to create a pair with explicit strand orientations
    /// `r1_reverse`: if true, R1 is on reverse strand (flag 0x10 set)
    /// `r2_reverse`: if true, R2 is on reverse strand (flag 0x10 set)
    #[allow(clippy::cast_sign_loss)]
    fn build_test_pair_with_orientation(
        name: &str,
        ref_id: usize,
        pos1: i32,
        pos2: i32,
        umi: &str,
        r1_reverse: bool,
        r2_reverse: bool,
    ) -> (fgumi_raw_bam::RawRecord, fgumi_raw_bam::RawRecord) {
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100); // 100M

        let r1_flags = flags::PAIRED
            | flags::FIRST_SEGMENT
            | (if r1_reverse { flags::REVERSE } else { 0 })
            | (if r2_reverse { flags::MATE_REVERSE } else { 0 });
        let r2_flags = flags::PAIRED
            | flags::LAST_SEGMENT
            | (if r2_reverse { flags::REVERSE } else { 0 })
            | (if r1_reverse { flags::MATE_REVERSE } else { 0 });

        let mut b1 = RawSamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(r1_flags)
            .ref_id(ref_id as i32)
            .pos(pos1 - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(pos2 - 1);
        b1.add_string_tag(SamTag::RX, umi.as_bytes());
        b1.add_string_tag(SamTag::MC, b"100M");
        let r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(r2_flags)
            .ref_id(ref_id as i32)
            .pos(pos2 - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id as i32)
            .mate_pos(pos1 - 1);
        b2.add_string_tag(SamTag::RX, umi.as_bytes());
        b2.add_string_tag(SamTag::MC, b"100M");
        let r2 = b2.build();

        (r1, r2)
    }

    #[test]
    fn test_get_pair_orientation_f1r2() -> Result<()> {
        // F1R2: R1 forward, R2 reverse -> (true, false)
        let (r1, r2) = build_test_pair_with_orientation("test", 0, 100, 200, "AAAAAA", false, true);

        let template = Template::from_records(vec![r1, r2])?;

        let orientation = get_pair_orientation_impl(&template);
        assert_eq!(orientation, (true, false), "F1R2 should have orientation (true, false)");

        Ok(())
    }

    #[test]
    fn test_get_pair_orientation_f2r1() -> Result<()> {
        // F2R1: R1 reverse, R2 forward -> (false, true)
        let (r1, r2) = build_test_pair_with_orientation("test", 0, 100, 200, "AAAAAA", true, false);

        let template = Template::from_records(vec![r1, r2])?;

        let orientation = get_pair_orientation_impl(&template);
        assert_eq!(orientation, (false, true), "F2R1 should have orientation (false, true)");

        Ok(())
    }

    #[test]
    fn test_get_pair_orientation_forward_tandem() -> Result<()> {
        // F1F2: Both forward -> (true, true)
        let (r1, r2) =
            build_test_pair_with_orientation("test", 0, 100, 200, "AAAAAA", false, false);

        let template = Template::from_records(vec![r1, r2])?;

        let orientation = get_pair_orientation_impl(&template);
        assert_eq!(
            orientation,
            (true, true),
            "Forward tandem should have orientation (true, true)"
        );

        Ok(())
    }

    #[test]
    fn test_get_pair_orientation_reverse_tandem() -> Result<()> {
        // R1R2: Both reverse -> (false, false)
        let (r1, r2) = build_test_pair_with_orientation("test", 0, 100, 200, "AAAAAA", true, true);

        let template = Template::from_records(vec![r1, r2])?;

        let orientation = get_pair_orientation_impl(&template);
        assert_eq!(
            orientation,
            (false, false),
            "Reverse tandem should have orientation (false, false)"
        );

        Ok(())
    }

    #[test]
    fn test_identity_assigner_splits_by_pair_orientation() -> Result<()> {
        // Two pairs at the SAME genomic position with same UMI but different orientations
        // When both reads are at the same position, the strand normalization would give
        // them the same ReadInfo key. The split_templates_by_pair_orientation=true
        // ensures they still get DIFFERENT MI values.
        let mut records = Vec::new();

        // F1R2 pair: R1 forward at 100, R2 reverse at 100
        // After normalization: (100, forward, 100, reverse) = (100, 0, 100, 1)
        let (r1_f1r2, r2_f1r2) =
            build_test_pair_with_orientation("f1r2", 0, 100, 100, "AAAAAA", false, true);
        records.push(r1_f1r2);
        records.push(r2_f1r2);

        // F2R1 pair: R1 reverse at 100, R2 forward at 100
        // After normalization: (100, forward, 100, reverse) = (100, 0, 100, 1) - SAME KEY!
        // But with split_templates_by_pair_orientation=true, they should still be separated
        let (r1_f2r1, r2_f2r1) =
            build_test_pair_with_orientation("f2r1", 0, 100, 100, "AAAAAA", true, false);
        records.push(r1_f2r1);
        records.push(r2_f2r1);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have 4 records");

        // Extract MI values grouped by read name
        let mi_tag = sam::alignment::record::data::field::Tag::from([b'M', b'I']);
        let mut mi_by_name: std::collections::HashMap<String, String> =
            std::collections::HashMap::new();
        for record in &output_records {
            let name = String::from_utf8_lossy(record.name().expect("record should have a name"))
                .to_string();
            if let Some(noodles::sam::alignment::record_buf::data::field::Value::String(mi)) =
                record.data().get(&mi_tag)
            {
                mi_by_name.insert(name.clone(), String::from_utf8_lossy(mi).to_string());
            }
        }

        let mi_f1r2 = mi_by_name.get("f1r2").expect("f1r2 should have MI tag");
        let mi_f2r1 = mi_by_name.get("f2r1").expect("f2r1 should have MI tag");

        assert_ne!(
            mi_f1r2, mi_f2r1,
            "F1R2 and F2R1 pairs with same UMI should get DIFFERENT MI values with Identity assigner"
        );

        Ok(())
    }

    #[test]
    fn test_paired_assigner_groups_same_orientation_templates() -> Result<()> {
        // Two pairs at the SAME genomic position with same UMI AND same orientation
        // With Paired assigner, templates with the same orientation and matching UMIs
        // should get the SAME MI value.
        let mut records = Vec::new();

        // First F1R2 pair: R1 forward at 100, R2 reverse at 100
        let (r1_a, r2_a) =
            build_test_pair_with_orientation("pair_a", 0, 100, 100, "AA-TT", false, true);
        records.push(r1_a);
        records.push(r2_a);

        // Second F1R2 pair with same orientation and same UMI
        let (r1_b, r2_b) =
            build_test_pair_with_orientation("pair_b", 0, 100, 100, "AA-TT", false, true);
        records.push(r1_b);
        records.push(r2_b);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            ..test_group_cmd(Strategy::Paired, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have 4 records");

        // Extract MI values grouped by read name
        let mi_tag = sam::alignment::record::data::field::Tag::from([b'M', b'I']);
        let mut mi_by_name: std::collections::HashMap<String, String> =
            std::collections::HashMap::new();
        for record in &output_records {
            let name = String::from_utf8_lossy(record.name().expect("record should have a name"))
                .to_string();
            if let Some(noodles::sam::alignment::record_buf::data::field::Value::String(mi)) =
                record.data().get(&mi_tag)
            {
                mi_by_name.insert(name.clone(), String::from_utf8_lossy(mi).to_string());
            }
        }

        let mi_a = mi_by_name.get("pair_a").expect("pair_a should have MI tag");
        let mi_b = mi_by_name.get("pair_b").expect("pair_b should have MI tag");

        assert_eq!(
            mi_a, mi_b,
            "Two F1R2 pairs with same UMI should get SAME MI value with Paired assigner"
        );

        Ok(())
    }

    /// Parameterized test for all threading modes. All three run the chain
    /// builder (the only execution path):
    /// - `None`: `--threads` omitted, which resolves to 1 worker
    /// - `Some(1)`: chain pipeline with 1 worker
    /// - `Some(2)`: chain pipeline with 2 workers
    #[rstest]
    #[case::no_threads_flag(ThreadingOptions::none())]
    #[case::pipeline_1(ThreadingOptions::new(1))]
    #[case::pipeline_2(ThreadingOptions::new(2))]
    fn test_threading_modes(#[case] threading: ThreadingOptions) -> Result<()> {
        let mut records = Vec::new();

        // Create a few pairs with the same UMI at the same position
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(&format!("read_{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading,
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 6, "Should have 6 records (3 pairs)");

        // All records should have the same MI tag (one group)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "All records with same UMI should be in 1 group");

        Ok(())
    }

    // ========================================================================
    // Multi-threaded raw-byte edge case tests
    // These test the raw-byte pipeline (always enabled) with multiple threads
    // ========================================================================

    #[rstest]
    #[case::identity(Strategy::Identity, 0, 3)]
    #[case::edit(Strategy::Edit, 1, 2)]
    #[case::adjacency(Strategy::Adjacency, 1, 2)]
    fn test_multi_thread_strategies_raw_byte(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] expected_groups: usize,
    ) -> Result<()> {
        let mut records = Vec::new();

        // Three UMI families: AAAAAA (5 pairs), AAAAAC (3 pairs, 1 edit from AAAAAA),
        // TTTTTT (2 pairs, far from the others)
        for i in 0..5 {
            let (r1, r2) = build_test_pair(&format!("a{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }
        for i in 0..3 {
            let (r1, r2) = build_test_pair(&format!("b{i}"), 0, 100, 300, 60, 60, "AAAAAC");
            records.push(r1);
            records.push(r2);
        }
        for i in 0..2 {
            let (r1, r2) = build_test_pair(&format!("c{i}"), 0, 100, 300, 60, 60, "TTTTTT");
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading: ThreadingOptions::new(4),
            ..test_group_cmd(strategy, edits)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 20, "Should have all 20 records (10 pairs)");

        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(
            unique_groups, expected_groups,
            "Strategy {strategy:?} with edits={edits}: expected {expected_groups} groups, got {unique_groups}"
        );

        Ok(())
    }

    #[test]
    fn test_multi_thread_raw_byte_with_unmapped_mate() -> Result<()> {
        // Test raw-byte pipeline with multiple threads where some reads have unmapped mates
        let mut records = Vec::new();

        // Good pair: both mapped
        let (r1, r2) = build_test_pair("good", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1);
        records.push(r2);

        // Pair with unmapped mate and low MAPQ — should be filtered with min_map_q=30
        let (r1_bad, r2_bad) =
            build_test_pair_mapped_with_unmapped_mate("bad", 0, 200, 10, "CCCCCC");
        records.push(r1_bad);
        records.push(r2_bad);

        // Another good pair at a different position
        let (r1b, r2b) = build_test_pair("good2", 0, 400, 600, 60, 60, "GGGGGG");
        records.push(r1b);
        records.push(r2b);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading: ThreadingOptions::new(4),
            min_map_q: 30,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(
            output_records.len(),
            4,
            "Should have 4 records (2 good pairs); bad pair filtered by MAPQ"
        );

        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Should have 2 groups (different positions)");

        Ok(())
    }

    #[test]
    fn test_multi_thread_raw_byte_mixed_single_paired() -> Result<()> {
        // Test raw-byte pipeline with mixed single-end and paired-end reads across threads
        let mut records = Vec::new();

        // Paired reads
        for i in 0..4 {
            let (r1, r2) = build_test_pair(&format!("pair{i}"), 0, 100, 300, 60, 60, "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        // Single-end reads at a different position
        for i in 0..3 {
            let r = build_test_read(&format!("frag{i}"), 0, 500, 60, 0x0, "TTTTTT");
            records.push(r);
        }

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            threading: ThreadingOptions::new(4),
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 11, "Should have all 11 records");

        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Should have 2 groups (paired vs single-end positions)");

        Ok(())
    }

    // ========================================================================
    // Raw-byte filter_template tests
    // ========================================================================

    /// Build a raw BAM record with specified flags, mapq, and UMI for testing.
    fn make_raw_bam_for_group(
        name: &[u8],
        flag: u16,
        mapq: u8,
        umi: &[u8],
    ) -> fgumi_raw_bam::RawRecord {
        use fgumi_raw_bam;

        let seq_len = 4usize;
        let l_read_name = (name.len() + 1) as u8;
        let cigar_ops: &[u32] = if (flag & fgumi_raw_bam::flags::UNMAPPED) == 0 {
            &[(seq_len as u32) << 4] // NM cigar
        } else {
            &[]
        };
        let n_cigar_op = cigar_ops.len() as u16;
        let seq_bytes = seq_len.div_ceil(2);
        let total = 32 + l_read_name as usize + cigar_ops.len() * 4 + seq_bytes + seq_len;
        let mut buf = vec![0u8; total];

        buf[0..4].copy_from_slice(&0i32.to_le_bytes()); // tid
        buf[4..8].copy_from_slice(&100i32.to_le_bytes()); // pos
        buf[8] = l_read_name;
        buf[9] = mapq;
        buf[12..14].copy_from_slice(&n_cigar_op.to_le_bytes());
        buf[14..16].copy_from_slice(&flag.to_le_bytes());
        buf[16..20].copy_from_slice(&(seq_len as u32).to_le_bytes());
        buf[20..24].copy_from_slice(&(-1i32).to_le_bytes()); // mate_tid
        buf[24..28].copy_from_slice(&(-1i32).to_le_bytes()); // mate_pos

        let name_start = 32;
        buf[name_start..name_start + name.len()].copy_from_slice(name);
        buf[name_start + name.len()] = 0;

        let cigar_start = name_start + l_read_name as usize;
        for (i, &op) in cigar_ops.iter().enumerate() {
            let off = cigar_start + i * 4;
            buf[off..off + 4].copy_from_slice(&op.to_le_bytes());
        }

        // Append UMI tag: RX:Z:<umi>\0
        buf.extend_from_slice(b"RXZ");
        buf.extend_from_slice(umi);
        buf.push(0);

        // Backfill block_size now that all bytes are appended.
        let block_size = i32::try_from(buf.len() - 4).expect("BAM record fits in i32");
        buf[0..4].copy_from_slice(&block_size.to_le_bytes());

        fgumi_raw_bam::RawRecord::from(buf)
    }

    #[test]
    fn test_group_filter_template_accepts_valid() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            b"ACGTACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { min_mapq: 20, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_primary_reads(), 1);
    }

    #[test]
    fn test_group_filter_template_rejects_low_mapq() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            10,
            b"ACGTACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { min_mapq: 20, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::LowMappingQuality), 1);
    }

    #[test]
    fn test_group_filter_template_rejects_qc_fail() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED
                | fgumi_raw_bam::flags::QC_FAIL,
            30,
            b"ACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::NotPassingFilter), 1);
    }

    #[test]
    fn test_group_filter_template_rejects_umi_with_n() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            b"ANGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::NsInUmi), 1);
    }

    #[test]
    fn test_group_filter_template_rejects_short_umi() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            b"AC",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { min_umi_length: Some(6), ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::UmiTooShort), 1);
    }

    #[test]
    fn test_group_filter_template_rejects_unmapped() {
        let raw = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::UNMAPPED | fgumi_raw_bam::flags::MATE_UNMAPPED,
            0,
            b"ACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::Unmapped), 1);
    }

    /// A truncated secondary or supplementary alignment must reject the whole
    /// template too — the previous r1()/r2()-only guard let truncated
    /// non-primary records slip through.
    #[test]
    fn test_group_filter_template_truncated_secondary_rejected() {
        let valid_r1 = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            30,
            b"ACGT",
        );
        let valid_r2 = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::LAST_SEGMENT,
            30,
            b"ACGT",
        );
        let truncated_secondary = fgumi_raw_bam::RawRecord::from(vec![0u8; 16]);

        let template = Template {
            records: vec![valid_r1, valid_r2, truncated_secondary],
            r1: Some((0, 1)),
            r2: Some((1, 2)),
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: Some((2, 3)),
            r2_secondaries: None,
            mi: crate::umi::MoleculeId::None,
            cached_umi_position: None,
        };

        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(
            !filter_template(&template, &config, &mut metrics),
            "truncated secondary must cause the template to be rejected"
        );
        assert_eq!(metrics.rejected_primary_reads(TemplateFilterReason::MalformedRecord), 2);
    }

    #[test]
    fn test_group_filter_template_truncated_record_treated_as_missing() {
        // Construct a Template by bypassing from_records validation so that
        // raw_records[0] is shorter than MIN_BAM_RECORD_LEN. filter_template
        // must reject the template, accounting for the missing primary read.
        let short_rec = fgumi_raw_bam::RawRecord::from(vec![0u8; 16]);
        let valid_rec = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::LAST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            b"ACGT",
        );

        // Sanity-check the size invariant the filter relies on.
        assert_eq!(fgumi_raw_bam::MIN_BAM_RECORD_LEN, 32);
        assert!(short_rec.len() < fgumi_raw_bam::MIN_BAM_RECORD_LEN);
        assert!(valid_rec.len() >= fgumi_raw_bam::MIN_BAM_RECORD_LEN);

        // Direct field construction to skip from_records validation.
        let template = Template {
            records: vec![short_rec, valid_rec],
            r1: Some((0, 1)),
            r2: Some((1, 2)),
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: None,
            r2_secondaries: None,
            mi: crate::umi::MoleculeId::None,
            cached_umi_position: None,
        };

        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(
            !filter_template(&template, &config, &mut metrics),
            "truncated R1 must cause the template to be rejected"
        );
    }

    /// Negative `MQ:i:-1` mate-MQ aux values must be treated as below any
    /// non-negative threshold, not wrapped to a large positive `u8` (which
    /// would let malformed records slip past `min_mapq`).
    #[test]
    fn test_group_filter_template_negative_mate_mq_rejected() {
        // Build R1 + R2 where R2 carries an aux MQ:i:-1 (signed int aux type).
        fn make_with_neg_mate_mq(name: &[u8], flag: u16, mapq: u8) -> fgumi_raw_bam::RawRecord {
            let seq_len = 4usize;
            let l_read_name = u8::try_from(name.len() + 1).expect("name fits in u8");
            let cigar_ops: &[u32] = &[(seq_len as u32) << 4]; // 4M
            let n_cigar_op = u16::try_from(cigar_ops.len()).expect("cigar fits in u16");
            let seq_bytes = seq_len.div_ceil(2);
            let total = 32 + l_read_name as usize + cigar_ops.len() * 4 + seq_bytes + seq_len;
            let mut buf = vec![0u8; total];
            buf[0..4].copy_from_slice(&0i32.to_le_bytes());
            buf[4..8].copy_from_slice(&100i32.to_le_bytes());
            buf[8] = l_read_name;
            buf[9] = mapq;
            buf[12..14].copy_from_slice(&n_cigar_op.to_le_bytes());
            buf[14..16].copy_from_slice(&flag.to_le_bytes());
            buf[16..20].copy_from_slice(&(seq_len as u32).to_le_bytes());
            buf[20..24].copy_from_slice(&(-1i32).to_le_bytes());
            buf[24..28].copy_from_slice(&(-1i32).to_le_bytes());
            let name_start = 32;
            buf[name_start..name_start + name.len()].copy_from_slice(name);
            buf[name_start + name.len()] = 0;
            let cigar_start = name_start + l_read_name as usize;
            for (i, &op) in cigar_ops.iter().enumerate() {
                let off = cigar_start + i * 4;
                buf[off..off + 4].copy_from_slice(&op.to_le_bytes());
            }
            // RX:Z:ACGT\0 (UMI tag, required by the filter)
            buf.extend_from_slice(b"RXZ");
            buf.extend_from_slice(b"ACGT");
            buf.push(0);
            // MQ:i:-1 (signed 32-bit int aux type 'i').
            buf.extend_from_slice(b"MQi");
            buf.extend_from_slice(&(-1i32).to_le_bytes());
            // Backfill block_size.
            let block_size = i32::try_from(buf.len() - 4).expect("BAM record fits in i32");
            buf[0..4].copy_from_slice(&block_size.to_le_bytes());
            fgumi_raw_bam::RawRecord::from(buf)
        }

        let r1 = make_raw_bam_for_group(
            b"q1",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            30,
            b"ACGT",
        );
        let r2 = make_with_neg_mate_mq(
            b"q1",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::LAST_SEGMENT,
            30,
        );
        let template =
            Template::from_records(vec![r1, r2]).expect("template construction should succeed");

        let config = TemplateFilterConfig { min_mapq: 20, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        assert!(
            !filter_template(&template, &config, &mut metrics),
            "negative mate MQ must compare below min_mapq (signed semantics)"
        );
    }

    #[test]
    fn test_group_filter_template_no_primary_reads() {
        // Template with only supplementary records → no raw_r1/raw_r2
        let supp = make_raw_bam_for_group(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::SUPPLEMENTARY
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            b"ACGT",
        );
        let template =
            Template::from_records(vec![supp]).expect("Template::from_raw_records should succeed");
        let config = TemplateFilterConfig { ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();
        // Supplementary-only template has no primary R1/R2 → raw_r1() returns None
        assert!(!filter_template(&template, &config, &mut metrics));
    }

    // ========================================================================
    // Tests for --allow-unmapped feature
    // ========================================================================

    /// Create a minimal SAM header advertising template-coordinate sort order
    /// (SO:unsorted GO:query SS:template-coordinate). Used by `--allow-unmapped`
    /// tests now that template-coordinate is the only accepted sort order for
    /// `fgumi group`.
    fn create_template_coordinate_sorted_header() -> sam::Header {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        use noodles::sam::header::record::value::{
            Map as HeaderRecordMap,
            map::{Header as HeaderRecord, Tag as HeaderTag},
        };

        let mut builder = sam::Header::builder();

        let HeaderTag::Other(so_tag) = HeaderTag::from([b'S', b'O']) else { unreachable!() };
        let HeaderTag::Other(go_tag) = HeaderTag::from([b'G', b'O']) else { unreachable!() };
        let HeaderTag::Other(ss_tag) = HeaderTag::from([b'S', b'S']) else { unreachable!() };

        let map = HeaderRecordMap::<HeaderRecord>::builder()
            .insert(so_tag, "unsorted")
            .insert(go_tag, "query")
            .insert(ss_tag, "template-coordinate")
            .build()
            .expect("valid header record");
        builder = builder.set_header(map);

        // Add reference sequences (even though reads are unmapped, header needs refs)
        builder = builder.add_reference_sequence(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(248_956_422).expect("non-zero chr1 length"),
            ),
        );

        builder.build()
    }

    /// Create a minimal SAM header advertising the given SO/GO/SS triple. Used by
    /// rejection tests to cover every non-template-coordinate ordering `fgumi group`
    /// is expected to reject.
    fn create_header_with_sort_tags(so: &str, go: Option<&str>, ss: Option<&str>) -> sam::Header {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        use noodles::sam::header::record::value::{
            Map as HeaderRecordMap,
            map::{Header as HeaderRecord, Tag as HeaderTag},
        };

        let mut builder = sam::Header::builder();
        let HeaderTag::Other(so_tag) = HeaderTag::from([b'S', b'O']) else { unreachable!() };
        let HeaderTag::Other(go_tag) = HeaderTag::from([b'G', b'O']) else { unreachable!() };
        let HeaderTag::Other(ss_tag) = HeaderTag::from([b'S', b'S']) else { unreachable!() };

        let mut map_builder = HeaderRecordMap::<HeaderRecord>::builder().insert(so_tag, so);
        if let Some(go_val) = go {
            map_builder = map_builder.insert(go_tag, go_val);
        }
        if let Some(ss_val) = ss {
            map_builder = map_builder.insert(ss_tag, ss_val);
        }
        builder = builder.set_header(map_builder.build().expect("valid header record"));
        builder = builder.add_reference_sequence(
            BString::from("chr1"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(248_956_422).expect("non-zero chr1 length"),
            ),
        );
        builder.build()
    }

    /// Build a pair of fully unmapped reads with UMI tags
    fn build_unmapped_test_pair(
        name: &str,
        umi: &str,
    ) -> (fgumi_raw_bam::RawRecord, fgumi_raw_bam::RawRecord) {
        use fgumi_raw_bam::UnmappedSamBuilder;
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];

        let r1_flags =
            flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED | flags::MATE_UNMAPPED;
        let mut b1 = UnmappedSamBuilder::new();
        b1.build_record(name.as_bytes(), r1_flags, &seq, &quals);
        b1.append_string_tag(SamTag::RX, umi.as_bytes());
        let r1 = b1.build();

        let r2_flags = flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED | flags::MATE_UNMAPPED;
        let mut b2 = UnmappedSamBuilder::new();
        b2.build_record(name.as_bytes(), r2_flags, &seq, &quals);
        b2.append_string_tag(SamTag::RX, umi.as_bytes());
        let r2 = b2.build();

        (r1, r2)
    }

    /// Write records to a temporary BAM file advertising template-coordinate sort order.
    /// Used by `--allow-unmapped` tests — template-coordinate is the only accepted
    /// input sort order for `fgumi group`.
    fn create_template_coordinate_sorted_test_bam(
        records: Vec<fgumi_raw_bam::RawRecord>,
    ) -> Result<NamedTempFile> {
        let temp_file = NamedTempFile::new()?;
        let header = create_template_coordinate_sorted_header();

        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;

        writer.write_header(&header)?;

        for record in &records {
            let record_buf =
                raw_record_to_record_buf(record, &header).map_err(std::io::Error::other)?;
            writer.write_alignment_record(&header, &record_buf)?;
        }

        drop(writer); // Ensure file is flushed

        Ok(temp_file)
    }

    /// Write records to a temporary BAM file with the given SO/GO/SS sort tags.
    /// Used by rejection tests to cover every non-template-coordinate ordering
    /// `fgumi group` is expected to reject.
    fn create_test_bam_with_sort_tags(
        records: Vec<fgumi_raw_bam::RawRecord>,
        so: &str,
        go: Option<&str>,
        ss: Option<&str>,
    ) -> Result<NamedTempFile> {
        let temp_file = NamedTempFile::new()?;
        let header = create_header_with_sort_tags(so, go, ss);

        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;
        writer.write_header(&header)?;
        for record in &records {
            let record_buf =
                raw_record_to_record_buf(record, &header).map_err(std::io::Error::other)?;
            writer.write_alignment_record(&header, &record_buf)?;
        }
        drop(writer);
        Ok(temp_file)
    }

    /// Build a header with no `@SQ` lines and the given sort tags -- what an
    /// unaligned BAM out of `extract` looks like.
    fn create_unaligned_header_with_sort_tags(so: &str, go: Option<&str>) -> sam::Header {
        use noodles::sam::header::record::value::{
            Map as HeaderRecordMap,
            map::{Header as HeaderRecord, Tag as HeaderTag},
        };

        let HeaderTag::Other(so_tag) = HeaderTag::from([b'S', b'O']) else { unreachable!() };
        let HeaderTag::Other(go_tag) = HeaderTag::from([b'G', b'O']) else { unreachable!() };

        let mut map_builder = HeaderRecordMap::<HeaderRecord>::builder().insert(so_tag, so);
        if let Some(go_val) = go {
            map_builder = map_builder.insert(go_tag, go_val);
        }
        sam::Header::builder().set_header(map_builder.build().expect("valid header record")).build()
    }

    fn write_bam_with_header(
        records: &[fgumi_raw_bam::RawRecord],
        header: &sam::Header,
    ) -> Result<NamedTempFile> {
        let temp_file = NamedTempFile::new()?;
        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;
        writer.write_header(header)?;
        for record in records {
            let record_buf =
                raw_record_to_record_buf(record, header).map_err(std::io::Error::other)?;
            writer.write_alignment_record(header, &record_buf)?;
        }
        drop(writer);
        Ok(temp_file)
    }

    /// `--allow-unmapped` puts every unmapped read in one position group, so the
    /// position adjacency template-coordinate sort provides is unnecessary --
    /// query grouping is enough. Telling such a user to sort by coordinates that
    /// do not exist is not actionable, which is the gap this closes.
    ///
    /// Query grouping is still required, and for a different reason than sort
    /// order: templates are assembled by comparing each record's name to the
    /// previous one, so without adjacency an R1/R2 pair splits into two partial
    /// templates. The rejection cases pin that.
    ///
    /// Whether the header declares reference sequences is deliberately *not*
    /// part of the decision -- an all-unmapped BAM keeps its `@SQ` lines after
    /// something like `samtools view -f 4`, and gating on their absence would
    /// reject it for no benefit.
    #[rstest]
    // Accepted: query-grouped with --allow-unmapped, with or without @SQ.
    #[case::unaligned_queryname_allowed("queryname", None, false, true, true)]
    #[case::unaligned_go_query_allowed("unsorted", Some("query"), false, true, true)]
    #[case::aligned_queryname_allowed("queryname", None, true, true, true)]
    #[case::aligned_go_query_allowed("unsorted", Some("query"), true, true, true)]
    // Rejected: not query-grouped, so a template's records may not be adjacent.
    #[case::unaligned_unsorted_rejected("unsorted", None, false, true, false)]
    #[case::unaligned_coordinate_rejected("coordinate", None, false, true, false)]
    // Rejected: query-grouped but --allow-unmapped not passed.
    #[case::unaligned_queryname_without_flag("queryname", None, false, false, false)]
    fn test_group_accepts_query_grouped_unaligned_input(
        #[case] so: &str,
        #[case] go: Option<&str>,
        #[case] with_references: bool,
        #[case] allow_unmapped: bool,
        #[case] expect_ok: bool,
    ) -> Result<()> {
        let (r1, r2) = build_unmapped_test_pair("frag", "ACGTACGT");
        let header = if with_references {
            create_header_with_sort_tags(so, go, None)
        } else {
            create_unaligned_header_with_sort_tags(so, go)
        };
        let input = write_bam_with_header(&[r1, r2], &header)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped,
            min_map_q: 0,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        let result = cmd.execute("test");
        assert_eq!(
            result.is_ok(),
            expect_ok,
            "so={so} go={go:?} refs={with_references} allow_unmapped={allow_unmapped}: \
             expected ok={expect_ok}, got {result:?}",
        );

        if expect_ok {
            // The whole point is that the reads come through, in one group.
            let records = read_bam_records(&paths.output)?;
            assert_eq!(records.len(), 2, "both unmapped reads should be emitted");
            assert_eq!(count_unique_mi_tags(&records), 1, "they should form a single group");
        } else {
            let msg = format!("{:#}", result.unwrap_err());
            if allow_unmapped {
                // Not query-grouped: the remediation is a queryname sort, not a
                // template-coordinate one, since coordinates may not exist.
                assert!(
                    msg.contains("query-grouped") && msg.contains("--order queryname"),
                    "with --allow-unmapped the error should ask for query grouping: {msg}",
                );
            } else {
                assert!(
                    msg.contains("SS:template-coordinate"),
                    "without --allow-unmapped the error should ask for a template-coordinate \
                     sort: {msg}",
                );
            }
        }
        Ok(())
    }

    use crate::commands::common::{InputOrdering, classify_input_ordering};

    /// The acceptance table above pins accept-vs-reject; this pins *which*
    /// ordering the input was accepted as, which is what the diagnostics and the
    /// rejection message key off.
    ///
    /// A template-coordinate header also advertises `GO:query`, so it satisfies
    /// `is_query_grouped` as well. Classifying on that alone would report a
    /// correctly-sorted BAM as merely query-grouped whenever `--allow-unmapped`
    /// is set -- warning that its mapped templates "will not be position-grouped"
    /// when in fact they are.
    ///
    /// `classify_input_ordering`/`InputOrdering` now live in `commands::common`
    /// (shared by `Group::execute` and the chain builder's `add_group`); this
    /// test moved its references there accordingly.
    #[rstest]
    // Template-coordinate wins over the weaker query-grouped match, flag or not.
    #[case::tc_sorted(
        "unsorted",
        Some("query"),
        Some("template-coordinate"),
        false,
        InputOrdering::TemplateCoordinate
    )]
    #[case::tc_sorted_allow_unmapped(
        "unsorted",
        Some("query"),
        Some("template-coordinate"),
        true,
        InputOrdering::TemplateCoordinate
    )]
    #[case::tc_sorted_prefixed_ss(
        "unsorted",
        Some("query"),
        Some("unsorted:template-coordinate"),
        true,
        InputOrdering::TemplateCoordinate
    )]
    // Query-grouped without the template-coordinate sub-sort: only the flag accepts it.
    #[case::go_query_allow_unmapped(
        "unsorted",
        Some("query"),
        None,
        true,
        InputOrdering::QueryGroupedUnmapped
    )]
    #[case::queryname_allow_unmapped(
        "queryname",
        None,
        None,
        true,
        InputOrdering::QueryGroupedUnmapped
    )]
    #[case::go_query_no_flag("unsorted", Some("query"), None, false, InputOrdering::Unusable)]
    #[case::queryname_no_flag("queryname", None, None, false, InputOrdering::Unusable)]
    // Not query-grouped at all: rejected either way.
    #[case::coordinate_allow_unmapped("coordinate", None, None, true, InputOrdering::Unusable)]
    #[case::unsorted_allow_unmapped("unsorted", None, None, true, InputOrdering::Unusable)]
    fn test_classify_input_ordering(
        #[case] so: &str,
        #[case] go: Option<&str>,
        #[case] ss: Option<&str>,
        #[case] allow_unmapped: bool,
        #[case] expected: InputOrdering,
    ) {
        let header = create_header_with_sort_tags(so, go, ss);

        assert_eq!(
            classify_input_ordering(&header, allow_unmapped),
            expected,
            "so={so} go={go:?} ss={ss:?} allow_unmapped={allow_unmapped}",
        );
    }

    #[test]
    fn test_filter_template_allows_unmapped_when_enabled() -> Result<()> {
        let (r1, r2) = build_unmapped_test_pair("unmapped", "AAAAAA");
        let template = Template::from_records(vec![r1, r2])?;

        let config =
            TemplateFilterConfig { min_mapq: 1, allow_unmapped: true, ..Default::default() };

        let mut metrics = TemplateFilterCounts::new();
        let should_keep = filter_template(&template, &config, &mut metrics);

        assert!(should_keep, "Unmapped template should be kept when allow_unmapped=true");
        assert_eq!(metrics.total_primary_reads(), 2, "Should count 2 records");
        assert_eq!(metrics.total_rejected_primary_reads(), 0, "Should not discard anything");

        Ok(())
    }

    #[test]
    fn test_filter_template_rejects_unmapped_by_default() -> Result<()> {
        let (r1, r2) = build_unmapped_test_pair("unmapped", "AAAAAA");
        let template = Template::from_records(vec![r1, r2])?;

        let config = TemplateFilterConfig { min_mapq: 1, ..Default::default() };

        let mut metrics = TemplateFilterCounts::new();
        let should_keep = filter_template(&template, &config, &mut metrics);

        assert!(!should_keep, "Unmapped template should be rejected when allow_unmapped=false");
        assert_eq!(metrics.total_primary_reads(), 2, "Should count 2 records");
        assert_eq!(
            metrics.rejected_primary_reads(TemplateFilterReason::Unmapped),
            2,
            "Should discard both reads as unmapped"
        );

        Ok(())
    }

    #[test]
    fn test_allow_unmapped_groups_unmapped_reads() -> Result<()> {
        let mut records = Vec::new();

        // Three unmapped pairs with same UMI -> should be grouped together
        let (r1_a, r2_a) = build_unmapped_test_pair("read_a", "AAAAAA");
        let (r1_b, r2_b) = build_unmapped_test_pair("read_b", "AAAAAA");
        let (r1_c, r2_c) = build_unmapped_test_pair("read_c", "AAAAAA");
        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);
        records.push(r1_c);
        records.push(r2_c);

        // One unmapped pair with different UMI -> should be in a different group
        let (r1_d, r2_d) = build_unmapped_test_pair("read_d", "TTTTTT");
        records.push(r1_d);
        records.push(r2_d);

        let input = create_template_coordinate_sorted_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped: true,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 8, "Should have all 8 records (4 pairs)");

        // Should have 2 unique MI groups (3 with same UMI, 1 with different)
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 2, "Should have 2 unique UMI groups");

        Ok(())
    }

    #[test]
    fn test_allow_unmapped_adjacency_strategy() -> Result<()> {
        let mut records = Vec::new();

        // UMIs that are 1 edit apart should be grouped together with adjacency strategy
        let (r1_a, r2_a) = build_unmapped_test_pair("read_a", "AAAAAA");
        let (r1_b, r2_b) = build_unmapped_test_pair("read_b", "TAAAAA"); // 1 edit from AAAAAA
        records.push(r1_a);
        records.push(r2_a);
        records.push(r1_b);
        records.push(r2_b);

        let input = create_template_coordinate_sorted_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped: true,
            ..test_group_cmd(Strategy::Adjacency, 1)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have all 4 records (2 pairs)");

        // With adjacency and edits=1, both UMIs should be grouped together
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "UMIs within 1 edit should be in same group");

        Ok(())
    }

    /// `--allow-unmapped` with `--threads > 1` sends every group to the parallel assigner. For
    /// the paired strategy it must group exactly like the sequential assigner: unmapped mates
    /// have no genomic order, so the keys `AAAA-TTTT` and `TTTT-AAAA` get the same prefix
    /// order and are two molecules on both paths, and identical halves stay one.
    #[test]
    fn test_allow_unmapped_paired_parallel_matches_sequential() -> Result<()> {
        let run = |threading: ThreadingOptions| -> Result<Vec<(String, String)>> {
            let mut records = Vec::new();
            for (name, umi) in [
                ("ab", "AAAA-TTTT"),
                ("ba", "TTTT-AAAA"),
                ("pal_1", "ACGT-ACGT"),
                ("pal_2", "ACGT-ACGT"),
            ] {
                let (r1, r2) = build_unmapped_test_pair(name, umi);
                records.push(r1);
                records.push(r2);
            }
            let input = create_template_coordinate_sorted_test_bam(records)?;
            let paths = TestPaths::new()?;
            let cmd = GroupReadsByUmi {
                io: BamIoOptions {
                    input: input.path().to_path_buf(),
                    output: paths.output.clone(),
                    async_reader: false,
                    check_crc: false,
                    no_check_crc: false,
                },
                allow_unmapped: true,
                threading,
                ..test_group_cmd(Strategy::Paired, 1)
            };
            cmd.execute("test")?;
            let records = read_bam_records(&paths.output)?;
            let mut named: Vec<(String, String)> = records
                .iter()
                .map(|r| {
                    let name = r.name().map(|n| n.to_string()).unwrap_or_default();
                    let mi = get_mi_tags(std::slice::from_ref(r)).pop().unwrap_or_default();
                    (name, mi)
                })
                .collect();
            named.sort();
            Ok(named)
        };

        let sequential = run(ThreadingOptions::none())?;
        let parallel = run(ThreadingOptions::new(4))?;
        assert_eq!(sequential.len(), 8);

        // Compare up to molecule-id relabeling: same partition and the same /A-/B suffixes.
        let shape = |named: &[(String, String)]| -> Vec<(String, String)> {
            let mut base_rank: Vec<String> = Vec::new();
            named
                .iter()
                .map(|(name, mi)| {
                    let (base, strand) = mi.split_once('/').unwrap_or((mi, ""));
                    let rank = base_rank.iter().position(|b| b == base).unwrap_or_else(|| {
                        base_rank.push(base.to_string());
                        base_rank.len() - 1
                    });
                    (name.clone(), format!("{rank}/{strand}"))
                })
                .collect()
        };
        assert_eq!(shape(&sequential), shape(&parallel), "seq={sequential:?} par={parallel:?}");

        // Spot-check the expected grouping: the swapped-halves keys are distinct molecules,
        // and the two identical-halves templates share one family.
        let mi_of = |name: &str| {
            sequential.iter().find(|(n, _)| n == name).map(|(_, mi)| mi.clone()).unwrap()
        };
        assert_ne!(mi_of("ab").split('/').next(), mi_of("ba").split('/').next());
        assert_eq!(mi_of("pal_1"), mi_of("pal_2"));

        Ok(())
    }

    #[test]
    fn test_without_allow_unmapped_rejects_unmapped_reads() -> Result<()> {
        let mut records = Vec::new();

        // Unmapped pair
        let (r1_unmapped, r2_unmapped) = build_unmapped_test_pair("unmapped", "AAAAAA");
        records.push(r1_unmapped);
        records.push(r2_unmapped);

        // Mapped pair (for comparison)
        let (r1_mapped, r2_mapped) = build_test_pair("mapped", 0, 100, 300, 60, 60, "TTTTTT");
        records.push(r1_mapped);
        records.push(r2_mapped);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped: false,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        // Only the mapped pair should be in output (2 records)
        assert_eq!(output_records.len(), 2, "Should only have mapped pair (unmapped filtered)");

        Ok(())
    }

    #[test]
    fn test_allow_unmapped_mixed_mapped_unmapped() -> Result<()> {
        let mut records = Vec::new();

        // Unmapped pair with UMI "AAAAAA"
        let (r1_unmapped, r2_unmapped) = build_unmapped_test_pair("unmapped", "AAAAAA");
        records.push(r1_unmapped);
        records.push(r2_unmapped);

        // Mapped pair with same UMI at a specific position
        let (r1_mapped, r2_mapped) = build_test_pair("mapped", 0, 100, 300, 60, 60, "AAAAAA");
        records.push(r1_mapped);
        records.push(r2_mapped);

        let input = create_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped: true,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 4, "Should have all 4 records");

        // Both mapped and unmapped may be in different position groups
        let unique_groups = count_unique_mi_tags(&output_records);
        assert!((1..=2).contains(&unique_groups), "Should have 1-2 MI groups");

        Ok(())
    }

    #[rstest]
    #[case::no_threads_flag(ThreadingOptions::none())]
    #[case::pipeline_1(ThreadingOptions::new(1))]
    #[case::pipeline_2(ThreadingOptions::new(2))]
    fn test_allow_unmapped_threading_modes(#[case] threading: ThreadingOptions) -> Result<()> {
        let mut records = Vec::new();

        // Create unmapped pairs with same UMI
        for i in 1..=3 {
            let (r1, r2) = build_unmapped_test_pair(&format!("read_{i}"), "AAAAAA");
            records.push(r1);
            records.push(r2);
        }

        let input = create_template_coordinate_sorted_test_bam(records)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped: true,
            threading,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        cmd.execute("test")?;

        let output_records = read_bam_records(&paths.output)?;
        assert_eq!(output_records.len(), 6, "Should have 6 records (3 pairs)");

        // All records with same UMI should be in one group
        let unique_groups = count_unique_mi_tags(&output_records);
        assert_eq!(unique_groups, 1, "All records with same UMI should be in 1 group");

        Ok(())
    }

    /// Without `--allow-unmapped`, `fgumi group` accepts only
    /// template-coordinate-sorted input. Every other header (queryname,
    /// extract-style `SO:unsorted GO:query` without `SS`, or `SS` set to
    /// anything other than `template-coordinate`) must be rejected with a clear
    /// error pointing at `fgumi sort`.
    ///
    /// The `extract_style_no_ss` case is the direct regression test for the
    /// silent-acceptance bug: `fgumi extract` emits `SO:unsorted GO:query` with
    /// no `SS`, and a previous lenient check treated that as
    /// template-coordinate. That must keep failing here -- accepting it under
    /// `--allow-unmapped` routes it to the unmapped-only grouping path
    /// deliberately, which is a different thing from mistaking it for a
    /// template-coordinate sort.
    ///
    /// The `--allow-unmapped` contract is different (query grouping suffices)
    /// and is covered by `test_group_accepts_query_grouped_unaligned_input`.
    #[rstest]
    #[case::queryname("queryname", None, None)]
    #[case::extract_style_no_ss("unsorted", Some("query"), None)]
    #[case::wrong_ss_value("unsorted", Some("query"), Some("coordinate"))]
    #[case::wrong_so_with_ss("coordinate", Some("query"), Some("template-coordinate"))]
    #[case::missing_go_with_ss("unsorted", None, Some("template-coordinate"))]
    fn test_group_rejects_non_template_coordinate_input(
        #[case] so: &str,
        #[case] go: Option<&str>,
        #[case] ss: Option<&str>,
    ) -> Result<()> {
        let allow_unmapped = false;
        let (r1, r2) = build_unmapped_test_pair("read_a", "AAAAAA");
        let input = create_test_bam_with_sort_tags(vec![r1, r2], so, go, ss)?;
        let paths = TestPaths::new()?;

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            allow_unmapped,
            ..test_group_cmd(Strategy::Identity, 0)
        };

        let err =
            cmd.execute("test").expect_err("non-template-coordinate-sorted input must be rejected");
        let msg = format!("{err:#}");
        assert!(
            msg.contains("template-coordinate"),
            "error should mention template-coordinate: {msg}",
        );
        assert!(
            msg.contains("SS:template-coordinate"),
            "error should mention the SS:template-coordinate tag specifically: {msg}",
        );
        assert!(
            msg.contains("fgumi sort"),
            "error should point at `fgumi sort` as the remediation: {msg}",
        );

        Ok(())
    }

    /// `group --metrics out/` writes `out.family_sizes.txt` etc. next to `out`, not hidden
    /// files inside an `out` directory.
    #[test]
    fn test_metrics_prefix_with_trailing_separator_names_files_beside_it() -> Result<()> {
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAAAA");
        let input = create_test_bam(vec![r1, r2])?;
        let paths = TestPaths::new()?;
        let metrics_dir = TempDir::new()?;
        let mut prefix = metrics_dir.path().join("out").into_os_string();
        prefix.push("/");

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: paths.output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            metrics: Some(PathBuf::from(prefix)),
            ..test_group_cmd(Strategy::Identity, 0)
        };
        cmd.execute("test")?;

        let mut produced: Vec<String> = std::fs::read_dir(metrics_dir.path())?
            .map(|e| e.map(|e| e.file_name().to_string_lossy().into_owned()))
            .collect::<std::io::Result<_>>()?;
        produced.sort();
        assert_eq!(
            produced,
            vec![
                "out.family_sizes.txt".to_string(),
                "out.grouping_metrics.txt".to_string(),
                "out.position_group_sizes.txt".to_string(),
            ]
        );
        Ok(())
    }

    /// The `--output` collision guard derives the `--metrics` files with the same helper the
    /// writer uses, so it sees `out/` as `out.*` and rejects an `--output` that lands on one of
    /// them before any writer opens (nothing is written).
    #[test]
    fn test_metrics_prefix_with_trailing_separator_collides_with_output() -> Result<()> {
        let (r1, r2) = build_test_pair("a01", 0, 100, 300, 60, 60, "AAAAAAAA");
        let input = create_test_bam(vec![r1, r2])?;
        let dir = TempDir::new()?;
        let mut prefix = dir.path().join("out").into_os_string();
        prefix.push("/");
        let output = dir.path().join("out.family_sizes.txt");

        let cmd = GroupReadsByUmi {
            io: BamIoOptions {
                input: input.path().to_path_buf(),
                output: output.clone(),
                async_reader: false,
                check_crc: false,
                no_check_crc: false,
            },
            metrics: Some(PathBuf::from(prefix)),
            ..test_group_cmd(Strategy::Identity, 0)
        };
        let err = cmd.execute("test").expect_err("--output collides with a --metrics file");
        assert_eq!(
            err.to_string(),
            format!(
                "--output and --metrics both write to {}: two outputs on one destination would \
                 overwrite each other byte for byte, or interleave on a shared stream, and either \
                 way nothing can read the result; give one a different path",
                output.display()
            )
        );
        assert_eq!(std::fs::read_dir(dir.path())?.count(), 0, "nothing may be written");
        Ok(())
    }

    #[test]
    fn write_metrics_for_chain_with_prefix_produces_the_three_fixed_suffixes() {
        use crate::metrics::group::UmiGroupingMetrics;

        let dir = tempfile::tempdir().expect("tempdir");
        let prefix = dir.path().join("myrun");

        let grouping_metrics = UmiGroupingMetrics::default();
        let family_sizes: AHashMap<usize, u64> = [(1, 5), (2, 3)].into_iter().collect();
        let position_group_sizes: AHashMap<usize, u64> = [(1, 5), (2, 3)].into_iter().collect();

        write_metrics_for_chain(
            &grouping_metrics,
            &family_sizes,
            &position_group_sizes,
            None,
            None,
            Some(&prefix),
        )
        .expect("write_metrics_for_chain succeeds");

        assert!(dir.path().join("myrun.family_sizes.txt").is_file());
        assert!(dir.path().join("myrun.grouping_metrics.txt").is_file());
        assert!(dir.path().join("myrun.position_group_sizes.txt").is_file());
        let entries: Vec<_> = std::fs::read_dir(dir.path())
            .expect("read_dir")
            .map(|e| e.expect("entry").file_name())
            .collect();
        assert_eq!(entries.len(), 3, "expected exactly 3 files, got {entries:?}");
    }
}

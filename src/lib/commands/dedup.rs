//! UMI-aware duplicate marking command.
//!
//! This command marks or removes PCR duplicates using UMI information.
//! It operates on template-coordinate sorted BAM files and requires
//! the `tc` tag on secondary/supplementary reads (added by `fgumi zipper`).
//!
//! # Algorithm
//!
//! 1. Group templates by genomic position (like `fgumi group`)
//! 2. Within each position group, cluster by UMI using the specified strategy
//! 3. Score each template (sum of base qualities from primary reads)
//! 4. Select the highest-scoring template as the representative
//! 5. Mark all other templates as duplicates
//!
//! # Output Modes
//!
//! - Mark only: Set duplicate flag on non-representative reads (default)
//! - Remove: Exclude duplicate reads from output

use std::io;
use std::path::{Path, PathBuf};

use crate::assigner::{PairedUmiAssigner, Strategy, UmiAssigner};
use crate::batch_weight::BatchWeight;
use crate::grouper::{RawPositionGroup, build_templates_from_records};
use crate::half_mapped::HalfMappedMode;
use crate::half_mapped::copies::Outcome;
use crate::half_mapped::output::{is_first_form, is_resolved_by_earlier_join};
use crate::half_mapped::{
    EndReader, at_second_end, is_lone_mate, outcomes_of_placed, split_off_placed,
};
use crate::metrics::group::FamilySizeMetrics;
use crate::metrics::writer::write_metrics;
use crate::metrics::{DeduplicationCounts, DeduplicationMetrics, DuplicationLadderMetrics};
use crate::metrics::{TemplateFilterCounts, TemplateFilterReason};
use crate::pipeline::chains::commands::dedup_order::GroupOrder;
use crate::read_info::LibraryIndex;
use crate::sam::SamTag;
use crate::template::Template;
use crate::template_filter::{
    TemplateFilterConfig, check_template, check_template_ignoring_umi,
    template_has_malformed_record, template_has_overrunning_record, template_is_fully_unmapped,
};
use crate::umi::assign_umis;
use ahash::AHashMap;
use anyhow::{Result, bail};
use clap::Parser;
use fgumi_bam_io::{DecodedRecord, GroupKey, MemoryEstimate};
use fgumi_umi::{IndexThreshold, MoleculeId};

use log::info;
use noodles::sam::Header;

use crate::commands::command::Command;
use crate::commands::common::{
    BamIoOptions, CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
    is_r1_genomically_earlier_raw,
};
use crate::sam::TC_TAG;
use fgumi_raw_bam;
use fgumi_raw_bam::{RawRecord, RawRecordView};

/// Duplicate flag bit in SAM flags (0x400)
pub(crate) const DUPLICATE_FLAG: u16 = 0x400;

//////////////////////////////////////////////////////////////////////////////
// Metrics
//////////////////////////////////////////////////////////////////////////////

/// Per-worker deduplication counters, merged into a single total and then
/// rendered into the serializable metrics schema for output.
///
/// Named `Counts` rather than `Metrics` to keep it distinct from the file
/// schema: this is the accumulator, that is the file.
#[derive(Debug, Default, Clone)]
pub struct DedupCounts {
    /// Templates that passed the filter (excludes filtered)
    ///
    /// Not "written": under `--remove-duplicates` the duplicates are dropped at
    /// serialization, after this counter has already taken them.
    pub total_templates: u64,
    /// Templates marked as duplicates
    pub duplicate_templates: u64,
    /// Templates kept (not duplicates)
    pub unique_templates: u64,
    /// Reads in templates that passed the filter (excludes filtered)
    pub total_reads: u64,
    /// Reads marked as duplicates
    pub duplicate_reads: u64,
    /// Unique reads (not duplicates)
    pub unique_reads: u64,
    /// Secondary reads processed
    pub secondary_reads: u64,
    /// Supplementary reads processed
    pub supplementary_reads: u64,
    /// Secondary/supplementary without `tc` tag; any fails the run
    pub missing_tc_tag: u64,
    /// Per-reason counts from the template filter
    pub filter_counts: TemplateFilterCounts,
    /// Templates emitted untouched by `--include-unmapped` (bypass the filter)
    pub passthrough_unmapped: u64,
    /// Templates emitted untouched by `--include-invalid-umis` for a missing UMI tag
    pub passthrough_missing_umi: u64,
    /// Templates emitted untouched by `--include-invalid-umis` for an N in the UMI
    pub passthrough_ns_in_umi: u64,
    /// Templates emitted untouched by `--include-invalid-umis` for a too-short UMI
    pub passthrough_umi_too_short: u64,
    /// Mapped primary reads whose mate is also mapped, i.e. one half of a mapped
    /// pair. Accumulated in read (pair-half) units — a mapped pair's two primary
    /// reads are each counted here — and halved to `mapped_pairs`
    /// (Picard `READ_PAIRS_EXAMINED`) only when the final row is built.
    pub mapped_pair_reads: u64,
    /// Duplicate-marked half of a mapped pair; halved to `duplicate_pairs`
    /// (Picard `READ_PAIR_DUPLICATES`) at row-build time.
    pub duplicate_pair_reads: u64,
    /// Mapped primary reads with no mapped mate — single-end, or mate unmapped
    /// (Picard `UNPAIRED_READS_EXAMINED`); read units, not halved.
    pub mapped_orphans: u64,
    /// Single-mapped-end reads marked duplicate (Picard `UNPAIRED_READ_DUPLICATES`)
    pub duplicate_orphans: u64,
    /// Unmapped primary reads carrying the paired flag (diagnostic, read units)
    pub unmapped_pairs: u64,
    /// Unmapped primary reads not carrying the paired flag (diagnostic, read units)
    pub unmapped_orphans: u64,
    /// Primary reads not carrying the paired flag, i.e. single-end (diagnostic)
    pub unmated_templates: u64,
    /// Templates whose UMI was too long to error-correct, so it was grouped only with
    /// identical UMIs (logged as a warning; not written to the metrics file)
    pub too_long_to_correct: u64,
}

impl DedupCounts {
    /// The number of words [`DedupCounts::to_words`] gives: the 21 counters, then the filter
    /// counts.
    pub(crate) const WORDS: usize = 21 + fgumi_metrics::TemplateFilterCounts::WORDS;

    /// The counts as words, in a fixed order: the counters in field order, then the filter
    /// counts.
    pub(crate) fn to_words(&self) -> [u64; Self::WORDS] {
        let Self {
            total_templates,
            duplicate_templates,
            unique_templates,
            total_reads,
            duplicate_reads,
            unique_reads,
            secondary_reads,
            supplementary_reads,
            missing_tc_tag,
            filter_counts,
            passthrough_unmapped,
            passthrough_missing_umi,
            passthrough_ns_in_umi,
            passthrough_umi_too_short,
            mapped_pair_reads,
            duplicate_pair_reads,
            mapped_orphans,
            duplicate_orphans,
            unmapped_pairs,
            unmapped_orphans,
            unmated_templates,
            too_long_to_correct,
        } = self;
        let counters = [
            *total_templates,
            *duplicate_templates,
            *unique_templates,
            *total_reads,
            *duplicate_reads,
            *unique_reads,
            *secondary_reads,
            *supplementary_reads,
            *missing_tc_tag,
            *passthrough_unmapped,
            *passthrough_missing_umi,
            *passthrough_ns_in_umi,
            *passthrough_umi_too_short,
            *mapped_pair_reads,
            *duplicate_pair_reads,
            *mapped_orphans,
            *duplicate_orphans,
            *unmapped_pairs,
            *unmapped_orphans,
            *unmated_templates,
            *too_long_to_correct,
        ];
        let mut words = [0; Self::WORDS];
        let (own, filter) = words.split_at_mut(counters.len());
        own.copy_from_slice(&counters);
        filter.copy_from_slice(&filter_counts.to_words());
        words
    }

    /// The counts that [`DedupCounts::to_words`] wrote as `words`.
    pub(crate) fn from_words(words: &[u64; Self::WORDS]) -> Self {
        let (counters, filter) =
            words.split_at(Self::WORDS - fgumi_metrics::TemplateFilterCounts::WORDS);
        let filter = filter.try_into().expect("the filter counts' words");
        let &[
            total_templates,
            duplicate_templates,
            unique_templates,
            total_reads,
            duplicate_reads,
            unique_reads,
            secondary_reads,
            supplementary_reads,
            missing_tc_tag,
            passthrough_unmapped,
            passthrough_missing_umi,
            passthrough_ns_in_umi,
            passthrough_umi_too_short,
            mapped_pair_reads,
            duplicate_pair_reads,
            mapped_orphans,
            duplicate_orphans,
            unmapped_pairs,
            unmapped_orphans,
            unmated_templates,
            too_long_to_correct,
        ] = counters
        else {
            unreachable!("the counters are 21 words")
        };
        Self {
            total_templates,
            duplicate_templates,
            unique_templates,
            total_reads,
            duplicate_reads,
            unique_reads,
            secondary_reads,
            supplementary_reads,
            missing_tc_tag,
            filter_counts: fgumi_metrics::TemplateFilterCounts::from_words(filter),
            passthrough_unmapped,
            passthrough_missing_umi,
            passthrough_ns_in_umi,
            passthrough_umi_too_short,
            mapped_pair_reads,
            duplicate_pair_reads,
            mapped_orphans,
            duplicate_orphans,
            unmapped_pairs,
            unmapped_orphans,
            unmated_templates,
            too_long_to_correct,
        }
    }

    /// Merge another `DedupCounts` into this one.
    pub fn merge(&mut self, other: &DedupCounts) {
        self.total_templates += other.total_templates;
        self.duplicate_templates += other.duplicate_templates;
        self.unique_templates += other.unique_templates;
        self.total_reads += other.total_reads;
        self.duplicate_reads += other.duplicate_reads;
        self.unique_reads += other.unique_reads;
        self.secondary_reads += other.secondary_reads;
        self.supplementary_reads += other.supplementary_reads;
        self.missing_tc_tag += other.missing_tc_tag;
        self.filter_counts.merge(&other.filter_counts);
        self.passthrough_unmapped += other.passthrough_unmapped;
        self.passthrough_missing_umi += other.passthrough_missing_umi;
        self.passthrough_ns_in_umi += other.passthrough_ns_in_umi;
        self.passthrough_umi_too_short += other.passthrough_umi_too_short;
        self.mapped_pair_reads += other.mapped_pair_reads;
        self.duplicate_pair_reads += other.duplicate_pair_reads;
        self.mapped_orphans += other.mapped_orphans;
        self.duplicate_orphans += other.duplicate_orphans;
        self.unmapped_pairs += other.unmapped_pairs;
        self.unmapped_orphans += other.unmapped_orphans;
        self.unmated_templates += other.unmated_templates;
        self.too_long_to_correct += other.too_long_to_correct;
    }

    /// Templates emitted untouched by `--include-unmapped` or `--include-invalid-umis`,
    /// for any reason. Derived from the per-reason counts so the total cannot drift.
    #[must_use]
    pub fn passthrough_templates(&self) -> u64 {
        self.passthrough_unmapped
            + self.passthrough_missing_umi
            + self.passthrough_ns_in_umi
            + self.passthrough_umi_too_short
    }

    /// Counts one pass-through template under the filter `reason` it bypassed.
    ///
    /// Only the reasons a pass-through flag can route are valid: `Unmapped`
    /// (`--include-unmapped`) and the three UMI reasons (`--include-invalid-umis`).
    fn record_passthrough(&mut self, reason: TemplateFilterReason) {
        use TemplateFilterReason as Reason;
        match reason {
            Reason::Unmapped => self.passthrough_unmapped += 1,
            Reason::MissingUmi => self.passthrough_missing_umi += 1,
            Reason::NsInUmi => self.passthrough_ns_in_umi += 1,
            Reason::UmiTooShort => self.passthrough_umi_too_short += 1,
            Reason::MalformedRecord
            | Reason::NoPrimaryReads
            | Reason::NotPassingFilter
            | Reason::LowMappingQuality
            | Reason::LowMateMappingQuality => {
                unreachable!("no pass-through flag routes templates rejected for {reason:?}")
            }
        }
    }

    /// Calculate duplicate rate.
    #[must_use]
    pub fn duplicate_rate(&self) -> f64 {
        if self.total_templates == 0 {
            0.0
        } else {
            self.duplicate_templates as f64 / self.total_templates as f64
        }
    }
}

/// Converts accumulated dedup counts for one library (or the aggregate total
/// across all libraries) into the serializable [`DeduplicationMetrics`] row.
///
/// The raw counts are copied into a [`DeduplicationCounts`], and
/// [`DeduplicationMetrics::from_counts`] computes the derived columns.
/// `duplicate_rate` stays template-level, while the Picard-parity
/// `percent_duplication` and `estimated_library_size` are computed from the
/// pair/orphan units below: the accumulated pair-half read counts are halved to
/// whole pairs (Picard `READ_PAIRS_EXAMINED`/`READ_PAIR_DUPLICATES`) here, once,
/// after all per-library and cross-worker merging.
fn to_deduplication_metrics(
    sample: String,
    library: String,
    counts: &DedupCounts,
) -> DeduplicationMetrics {
    use TemplateFilterReason as Reason;
    let filter = &counts.filter_counts;
    DeduplicationMetrics::from_counts(DeduplicationCounts {
        sample,
        library,
        filtered_templates: filter.total_rejected_templates(),
        filtered_malformed_record: filter.rejected_templates(Reason::MalformedRecord),
        filtered_no_primary_reads: filter.rejected_templates(Reason::NoPrimaryReads),
        filtered_unmapped: filter.rejected_templates(Reason::Unmapped),
        filtered_not_passing_filter: filter.rejected_templates(Reason::NotPassingFilter),
        filtered_low_mapping_quality: filter.rejected_templates(Reason::LowMappingQuality),
        filtered_low_mate_mapping_quality: filter.rejected_templates(Reason::LowMateMappingQuality),
        filtered_missing_umi: filter.rejected_templates(Reason::MissingUmi),
        filtered_ns_in_umi: filter.rejected_templates(Reason::NsInUmi),
        filtered_umi_too_short: filter.rejected_templates(Reason::UmiTooShort),
        passthrough_unmapped: counts.passthrough_unmapped,
        passthrough_missing_umi: counts.passthrough_missing_umi,
        passthrough_ns_in_umi: counts.passthrough_ns_in_umi,
        passthrough_umi_too_short: counts.passthrough_umi_too_short,
        total_templates: counts.total_templates,
        unique_templates: counts.unique_templates,
        duplicate_templates: counts.duplicate_templates,
        total_reads: counts.total_reads,
        unique_reads: counts.unique_reads,
        duplicate_reads: counts.duplicate_reads,
        secondary_reads: counts.secondary_reads,
        supplementary_reads: counts.supplementary_reads,
        missing_tc_tag: counts.missing_tc_tag,
        // Pair-half read counts -> pair units (Picard `READ_PAIRS_EXAMINED` /
        // `READ_PAIR_DUPLICATES`). Halved here, once, after all per-library and
        // cross-worker merging, so the two mates of every pair — dedup'd in
        // separate position groups — are both counted before the division.
        // Integer floor: a mate missing from the input leaves an odd half that
        // rounds down, matching the "count complete pairs" intent.
        mapped_pairs: counts.mapped_pair_reads / 2,
        duplicate_pairs: counts.duplicate_pair_reads / 2,
        mapped_orphans: counts.mapped_orphans,
        duplicate_orphans: counts.duplicate_orphans,
        unmapped_pairs: counts.unmapped_pairs,
        unmapped_orphans: counts.unmapped_orphans,
        unmated_templates: counts.unmated_templates,
    })
}

/// Resolves the display name for a metrics row's library index.
///
/// `LibraryIndex` reserves index 0 for reads whose `@RG` has no `LB` field
/// (or no `RG` tag at all). For metrics *display*, match Picard
/// `DuplicationMetrics`' convention of naming that bucket "Unknown Library".
pub(crate) fn library_display_name(idx: u16, library_index: &LibraryIndex) -> String {
    if idx == 0 {
        "Unknown Library".to_string()
    } else {
        library_index.library_name(idx).to_string()
    }
}

/// Resolves the `sample` column value for the `--metrics` output: the
/// `--sample` override when given, otherwise the comma-joined unique `@RG SM:`
/// values from the header (empty string when the header declares none).
pub(crate) fn resolve_sample(header: &Header, override_sample: Option<&str>) -> String {
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    if let Some(s) = override_sample {
        return s.to_string();
    }
    let mut samples: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
    for (_id, rg) in header.read_groups() {
        if let Some(sm) = rg.other_fields().get(&rg_tag::SAMPLE) {
            let s = sm.to_string();
            if !s.is_empty() {
                samples.insert(s);
            }
        }
    }
    samples.into_iter().collect::<Vec<_>>().join(",")
}

//////////////////////////////////////////////////////////////////////////////
// Collected metrics for pipeline aggregation
//////////////////////////////////////////////////////////////////////////////

/// Metrics collected per position group, aggregated after pipeline completion.
///
/// The chain's `DedupMetricsFinalizeHook` reduces per-thread slots of this type
/// (aliased as `CollectedDedupMetrics`).
#[derive(Default, Debug)]
pub(crate) struct CollectedDedupCounts {
    /// Dedup-specific counts, aggregated per library (keyed by
    /// `GroupKey::library_idx` / `ProcessedDedupGroup::library_idx`). One
    /// position group belongs to exactly one library (library is part of the
    /// grouping key), so merging is unambiguous per group; a group of
    /// name-only keys can mix libraries and counts under index 0.
    pub(crate) dedup_counts_by_library: AHashMap<u16, DedupCounts>,
    /// Family size counts, global across all libraries (out of scope for
    /// per-library splitting).
    pub(crate) family_sizes: AHashMap<usize, u64>,
}

impl CollectedDedupCounts {
    /// Adds one position group's counts.
    pub(crate) fn record(&mut self, processed: &ProcessedDedupGroup) {
        // A position group is always single-library, so its counts
        // belong entirely to `processed.library_idx`.
        self.dedup_counts_by_library
            .entry(processed.library_idx)
            .or_default()
            .merge(&processed.dedup_counts);
        for (size, count) in &processed.family_sizes {
            *self.family_sizes.entry(*size).or_insert(0) += count;
        }
    }
}

//////////////////////////////////////////////////////////////////////////////
// Duplication ladder (--duplication-ladder)
//////////////////////////////////////////////////////////////////////////////

/// Per-library cumulative counters and emitted snapshot rows backing
/// `--duplication-ladder`.
///
/// # Ordering
///
/// The ladder records "after N templates processed, in coordinate order, what
/// cumulative fraction were duplicates" — so [`Self::record`]
/// MUST be called in strict serial/coordinate order, one call per position
/// group. It is wired into the chain's `MiAssignDedup` step (see
/// `pipeline::chains::commands::dedup::build_mi_assign_step`), which the
/// pipeline runs in serial order by the MI Assign zone before each item's
/// serialize step. `dedup` installs this hook unconditionally — not gated on
/// `--no-umi`, strategy, or any other flag — so it runs for every position
/// group in every mode, making it the correct accumulation point. Do NOT
/// accumulate this in the serialize step: that also runs once per group, but
/// workers execute it in parallel completion order, not coordinate order.
#[derive(Default)]
pub(crate) struct DuplicationLadderRecorder {
    /// Snapshot interval in cumulative templates (`--ladder-interval`).
    interval: u64,
    /// Per-library running totals and next snapshot threshold.
    per_library: AHashMap<u16, LadderLibraryState>,
    /// Emitted `(library_idx, templates_seen, duplicate_templates,
    /// window_templates, window_duplicate_templates)` rows, in emission order
    /// (interval crossings interleaved across libraries as groups are
    /// processed, plus the final per-library rows appended by [`Self::finish`]).
    /// The two `window_*` values cover only the templates added since the
    /// previous snapshot for that library. Sorted into deterministic (library,
    /// `templates_seen`) order only at write time.
    rows: Vec<(u16, u64, u64, u64, u64)>,
}

/// Running cumulative state for one library's duplication ladder.
#[derive(Default)]
struct LadderLibraryState {
    /// Cumulative templates seen so far for this library.
    templates_seen: u64,
    /// Cumulative duplicate templates seen so far for this library.
    duplicate_templates: u64,
    /// Next cumulative `templates_seen` value that triggers a snapshot row.
    next_threshold: u64,
    /// `templates_seen` at the last emitted row, used by
    /// [`DuplicationLadderRecorder::finish`] to avoid a duplicate final row
    /// when the true total already landed exactly on an interval crossing, and
    /// to size each snapshot's window (`templates_seen - last_emitted_at`).
    last_emitted_at: u64,
    /// `duplicate_templates` at the last emitted row, so a snapshot's window
    /// duplicate count is `duplicate_templates - last_emitted_duplicates`.
    last_emitted_duplicates: u64,
}

impl DuplicationLadderRecorder {
    pub(crate) fn new(interval: u64) -> Self {
        Self { interval, per_library: AHashMap::new(), rows: Vec::new() }
    }

    /// Adds one position group's per-library template/duplicate counts.
    ///
    /// A position group belongs to a single library (library partitions the
    /// grouping key), so `group_counts`'s counts belong entirely to
    /// `library_idx`; a group of name-only keys can mix libraries and is
    /// counted under index 0. Emits at most one snapshot row per call,
    /// the moment cumulative `templates_seen` reaches or passes a multiple of
    /// `interval` — even when a single group's increment is large enough to
    /// leap past more than one multiple at once (a small `--ladder-interval`
    /// against a large position group), only one row is emitted, at the
    /// group's true cumulative total, and `next_threshold` is re-based to the
    /// next multiple strictly above it.
    ///
    /// MUST be called in serial/coordinate order — see the ordering note on
    /// [`DuplicationLadderRecorder`].
    pub(crate) fn record(&mut self, library_idx: u16, group_counts: &DedupCounts) {
        if group_counts.total_templates == 0 {
            return;
        }
        let interval = self.interval;
        let state = self.per_library.entry(library_idx).or_insert_with(|| LadderLibraryState {
            templates_seen: 0,
            duplicate_templates: 0,
            next_threshold: interval,
            last_emitted_at: 0,
            last_emitted_duplicates: 0,
        });
        state.templates_seen += group_counts.total_templates;
        state.duplicate_templates += group_counts.duplicate_templates;
        // At most one row per `record()` call, even if this group's increment
        // is large enough to cross more than one `interval` multiple at once
        // (e.g. a single big position group with a small `--ladder-interval`).
        // Jump `next_threshold` to the first multiple of `interval` strictly
        // above the new cumulative `templates_seen` rather than a single
        // `+= interval` step, so the next crossing check is correct instead
        // of re-firing on the very next call.
        if state.templates_seen >= state.next_threshold {
            let window_templates = state.templates_seen - state.last_emitted_at;
            let window_duplicates = state.duplicate_templates - state.last_emitted_duplicates;
            self.rows.push((
                library_idx,
                state.templates_seen,
                state.duplicate_templates,
                window_templates,
                window_duplicates,
            ));
            state.last_emitted_at = state.templates_seen;
            state.last_emitted_duplicates = state.duplicate_templates;
            state.next_threshold =
                state.templates_seen - (state.templates_seen % interval) + interval;
        }
    }

    /// Emits a final snapshot per library at its true total, unless the last
    /// interval snapshot already landed exactly on that total.
    pub(crate) fn finish(&mut self) {
        for (&library_idx, state) in &self.per_library {
            if state.templates_seen > state.last_emitted_at {
                self.rows.push((
                    library_idx,
                    state.templates_seen,
                    state.duplicate_templates,
                    state.templates_seen - state.last_emitted_at,
                    state.duplicate_templates - state.last_emitted_duplicates,
                ));
            }
        }
    }
}

//////////////////////////////////////////////////////////////////////////////
// Processed position group for dedup
//////////////////////////////////////////////////////////////////////////////

/// Result of processing a position group for deduplication.
pub struct ProcessedDedupGroup {
    /// Templates with duplicate flags set appropriately.
    pub templates: Vec<Template>,
    /// Family size counts for this group.
    pub family_sizes: AHashMap<usize, u64>,
    /// Dedup metrics for this group.
    pub dedup_counts: DedupCounts,
    /// Library index (`GroupKey::library_idx`) this group is counted under. A
    /// resolved position group is a single library, since library partitions
    /// the grouping key; a group of name-only keys can mix libraries and
    /// uses index 0.
    pub library_idx: u16,
    /// Total input records processed (for progress tracking).
    pub input_record_count: u64,
    /// Number of distinct numeric `MoleculeId`s assigned in this group.
    /// Derived directly from the templates the MI Assign hook will mutate, so
    /// the cumulative MI counter stays in lockstep with what `serialize_fn`
    /// emits even if the family-size histogram semantics change.
    pub distinct_mi_count: u64,
    /// The group's output-order facts, set by the chain's process step.
    /// Serializing a group without them is an error.
    pub(crate) order: Option<GroupOrder>,
    /// The key of the position group.
    pub(crate) group_key: GroupKey,
    /// Whether the group's counts are added to the metrics only once the half-mapped join has
    /// checked its half-mapped templates against the full pairs, rather than when the group is
    /// processed.
    pub(crate) counts_deferred: bool,
}

impl BatchWeight for ProcessedDedupGroup {
    fn batch_weight(&self) -> usize {
        self.templates.len()
    }
}

impl MemoryEstimate for ProcessedDedupGroup {
    fn estimate_heap_size(&self) -> usize {
        self.templates.iter().map(MemoryEstimate::estimate_heap_size).sum::<usize>()
            + self.templates.capacity() * std::mem::size_of::<Template>()
            + self.family_sizes.capacity() * std::mem::size_of::<(usize, u64)>()
    }
}

//////////////////////////////////////////////////////////////////////////////
// Configuration
//////////////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////
// Duplicate scoring
//////////////////////////////////////////////////////////////////////////////

/// Minimum base quality counted by Picard's `SUM_OF_BASE_QUALITIES` scoring.
///
/// HTSJDK `DuplicateScoringStrategy.getSumOfBaseQualities` sums only base
/// qualities `>= 15`; anything below is excluded. This is a threshold, not a cap.
const PICARD_MIN_BASE_QUALITY: u8 = 15;

/// Per-read cap on the summed base-quality score, mirroring HTSJDK
/// `DuplicateScoringStrategy.computeDuplicateScore`, which caps each read at
/// `Short.MAX_VALUE / 2` (`Math.min(getSumOfBaseQualities(rec), Short.MAX_VALUE/2)`)
/// so the two mates' scores can be summed without overflowing a `short`.
const PICARD_MAX_SCORE_PER_READ: i64 = i16::MAX as i64 / 2; // 16383

/// Score penalty for a read failing vendor quality checks (QC-fail), mirroring
/// HTSJDK `computeDuplicateScore`'s `Short.MIN_VALUE / 2` discount so a QC-fail
/// read is never preferred as the duplicate representative. Only reachable with
/// `--include-non-pf` (QC-fail reads are otherwise filtered before scoring).
const PICARD_QC_FAIL_DISCOUNT: i64 = i16::MIN as i64 / 2; // -16384

/// Scores a template for duplicate selection.
/// Higher score = more likely to be chosen as representative.
///
/// Implements Picard/HTSJDK's `SUM_OF_BASE_QUALITIES`
/// `DuplicateScoringStrategy.computeDuplicateScore`, summed over the primary reads
/// (R1 and R2) exactly as Picard `MarkDuplicates` sums the two mates:
/// 1. per read, sum every base quality `>= 15` at its **full value**
///    (`getSumOfBaseQualities`; the 15 is a threshold, not a cap),
/// 2. cap that per-read sum at `Short.MAX_VALUE / 2` (16383), and
/// 3. subtract `Short.MIN_VALUE / 2` (16384) from any read flagged QC-fail.
///
/// No mapping-quality term is added: fgumi `dedup` is a Picard `MarkDuplicates`
/// drop-in, whereas fgbio's `GroupReadsByUmi` additionally adds `mapq`. Omitting
/// `mapq` is intentional (see tracker DEDUP-01).
#[inline]
fn score_template(template: &Template) -> i64 {
    let mut score: i64 = 0;

    for raw in [template.r1(), template.r2()].into_iter().flatten() {
        if raw.len() < 32 {
            continue;
        }
        let qo = fgumi_raw_bam::qual_offset(raw);
        let seq_len = fgumi_raw_bam::l_seq(raw) as usize;
        if qo >= raw.len() {
            continue;
        }
        let max_len = std::cmp::min(seq_len, raw.len() - qo);
        // Slice-iterate for auto-vectorization (compiler can vectorize the
        // threshold filter + sum).
        let read_sum: u32 = raw[qo..qo + max_len]
            .iter()
            .filter(|&&q| q >= PICARD_MIN_BASE_QUALITY)
            .map(|&q| u32::from(q))
            .sum();
        // Cap per read (Short.MAX_VALUE/2), then discount QC-fail reads, matching
        // HTSJDK computeDuplicateScore before the two mates' scores are summed.
        let mut read_score = i64::from(read_sum).min(PICARD_MAX_SCORE_PER_READ);
        if (RawRecordView::new(raw).flags() & fgumi_raw_bam::flags::QC_FAIL) != 0 {
            read_score += PICARD_QC_FAIL_DISCOUNT;
        }
        score += read_score;
    }

    score
}

//////////////////////////////////////////////////////////////////////////////
// Template filtering (adapted from group command)
//////////////////////////////////////////////////////////////////////////////

/// Returns `true` when a template has no mapped primary read (both mates unmapped,
/// or a single unmapped read) and is not truncated/corrupt (no record shorter than the
/// minimum BAM record length, and none whose payload overruns its length).
///
/// Such templates carry no alignment coordinate and thus no deduplication signal.
/// With `--include-unmapped` they are emitted untouched (never marked, never
/// MI-tagged) rather than discarded, mirroring Picard `MarkDuplicates`, which never
/// drops unmapped reads. Truncated/corrupt records are deliberately *excluded* here
/// so they still fall through to `filter_template` and are dropped — a corrupt record
/// must never be passed through to the output.
fn template_is_unmapped_passthrough(template: &Template) -> bool {
    // The predicates are the shared filter module's own, so dedup's two pass-throughs and
    // the filter cannot drift on what "malformed" or "unmapped" means. A truncated or
    // overrunning record is deliberately NOT a pass-through: it is left for
    // `filter_template` to reject, so a corrupt record is never emitted verbatim. A
    // template with no primary read at all is likewise left to the filter, which
    // accounts for it as `NoPrimaryReads`.
    !template_has_malformed_record(template)
        && !template_has_overrunning_record(template)
        && template_is_fully_unmapped(template)
}

/// How [`process_position_group`] routes one candidate template (one not already split
/// off by `--include-unmapped`), decided by a single [`check_template`] pass against the
/// configured filter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CandidateRoute {
    /// Passed the filter, carrying its primary-read count: UMI-assign and deduplicate it.
    Accepted(u64),
    /// Rejected only for this UMI reason and `--include-invalid-umis` is set: emit it
    /// untouched and count it under this reason's `passthrough_*` column.
    InvalidUmiPassthrough(TemplateFilterReason),
    /// Rejected for this reason, carrying its primary-read count: drop it and count it
    /// under the reason's `filtered_*` column.
    Rejected(TemplateFilterReason, u64),
}

/// Routes one candidate template (see [`CandidateRoute`]) without recording anything; the
/// caller records the outcome.
///
/// The configured filter runs once. A template it accepts or rejects for a non-UMI reason
/// is settled by that pass. A template it rejects for a UMI reason — the UMI tag is missing
/// ([`TemplateFilterReason::MissingUmi`]), contains an N
/// ([`TemplateFilterReason::NsInUmi`]), or is shorter than `--min-umi-length`
/// ([`TemplateFilterReason::UmiTooShort`]) — is passed through only when
/// `include_invalid_umis` is set and [`check_template_ignoring_umi`] also accepts it, so a
/// template that fails any other check as well (unmapped, QC-fail, below `--min-map-q`,
/// ...) is still dropped under the configured filter's reason. The routed reason is the
/// one the configured filter rejected for, which is the first failing check: when both
/// mates have a bad UMI, or one mate a bad UMI and the other a non-UMI failure, that can be
/// the UMI reason.
///
/// The second pass scans each record's aux block exactly as the configured filter does,
/// still looking for the UMI and only ignoring its verdict. Switching the UMI checks off
/// with `no_umi` instead would change which `MQ` the scan reports when a record carries
/// the tag twice, and could accept a template that fails mate-mapping-quality filtering.
///
/// A record whose payload overruns its length (see [`template_has_overrunning_record`])
/// reads as having no UMI, so it would otherwise reach the pass-through and be written
/// with an inconsistent `l_seq`; such a template is rejected as
/// [`TemplateFilterReason::MalformedRecord`] instead. The same holds for a no-mapped-read
/// template that `--include-unmapped` kept out of its pass-through for an overrunning
/// record: it is counted as malformed, not as unmapped. Both checks run only for a template
/// a pass-through flag would otherwise have emitted, so the default rejection reasons are
/// unchanged.
///
/// Fails closed: only the three UMI reasons can ever route to a pass-through.
fn route_candidate(
    template: &Template,
    filter_config: &TemplateFilterConfig,
    passthrough: DedupPassthrough,
) -> CandidateRoute {
    use TemplateFilterReason as Reason;
    let (reason, primary_reads) = match check_template(template, filter_config) {
        Ok(primary_reads) => return CandidateRoute::Accepted(primary_reads),
        Err(rejection) => rejection,
    };
    if reason == Reason::Unmapped
        && passthrough.include_unmapped
        && template_has_overrunning_record(template)
    {
        return CandidateRoute::Rejected(Reason::MalformedRecord, primary_reads);
    }
    let is_umi_reason =
        matches!(reason, Reason::MissingUmi | Reason::NsInUmi | Reason::UmiTooShort);
    if !(is_umi_reason
        && passthrough.include_invalid_umis
        && check_template_ignoring_umi(template, filter_config).is_ok())
    {
        return CandidateRoute::Rejected(reason, primary_reads);
    }
    if template_has_overrunning_record(template) {
        return CandidateRoute::Rejected(Reason::MalformedRecord, primary_reads);
    }
    CandidateRoute::InvalidUmiPassthrough(reason)
}

/// Resets the dedup state a pass-through template may carry from the input, so that what
/// is written matches what is counted.
///
/// Clears the duplicate flag (0x400) on every record, as the deduplicated templates have
/// theirs cleared before re-marking and as Picard `MarkDuplicates` does for every read: a
/// stale flag would otherwise get the template dropped under `--remove-duplicates` while
/// the metrics count it as unique output. Also removes any `MI` tag (the assign tag, which
/// the serialize step writes only for templates with an assigned molecule ID), so a
/// pass-through is never MI-tagged.
fn reset_passthrough_template(template: &mut Template) {
    for raw in template.records_mut() {
        let flg = RawRecordView::new(raw.as_ref()).flags();
        fgumi_raw_bam::set_flags(raw, flg & !DUPLICATE_FLAG);
        fgumi_raw_bam::remove_tag(raw.as_mut_vec(), SamTag::MI);
    }
}

/// Which templates `dedup` emits untouched instead of filtering them.
///
/// Pass-through templates bypass the filter, UMI assignment and duplicate marking: they are
/// written with their duplicate flag cleared and any `MI` tag removed but otherwise
/// verbatim (see [`reset_passthrough_template`]), kept under `--remove-duplicates`, and
/// counted in `passthrough_templates` plus the `passthrough_*` column for the filter reason
/// they bypassed.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct DedupPassthrough {
    /// `--include-unmapped`: templates with no mapped primary read.
    pub include_unmapped: bool,
    /// `--include-invalid-umis`: templates rejected only for a missing, N-containing,
    /// or too-short UMI (see [`route_candidate`]).
    pub include_invalid_umis: bool,
}

//////////////////////////////////////////////////////////////////////////////
// UMI assignment (adapted from group command)
//////////////////////////////////////////////////////////////////////////////

/// Count one output record into `counts`: the read itself, whether it is secondary
/// and/or supplementary, and whether a non-primary record is missing its `tc` tag.
///
/// Shared by both counting loops in `process_position_group` — the filtered templates
/// and the `--include-unmapped` pass-throughs — so the two cannot drift on which
/// records are checked. A missing `tc` on a non-primary record is a hard failure once
/// the per-worker counts are merged, so a loop that counts non-primary reads without
/// checking their `tc` tag is a hole in that check, not just an accounting gap.
fn count_record(raw: &RawRecord, tc_tag_bytes: [u8; 2], counts: &mut DedupCounts) {
    counts.total_reads += 1;
    let flg = RawRecordView::new(raw.as_ref()).flags();
    let is_secondary = (flg & fgumi_raw_bam::flags::SECONDARY) != 0;
    let is_supplementary = (flg & fgumi_raw_bam::flags::SUPPLEMENTARY) != 0;

    if is_secondary {
        counts.secondary_reads += 1;
    }
    if is_supplementary {
        counts.supplementary_reads += 1;
    }
    if is_secondary || is_supplementary {
        let aux = fgumi_raw_bam::aux_data_slice(raw);
        if fgumi_raw_bam::find_tag_type(aux, tc_tag_bytes).is_none() {
            counts.missing_tc_tag += 1;
        }
    }
}

/// Count one pass-through template (`--include-unmapped` or `--include-invalid-umis`) into
/// `counts` as unique output, so the record totals match what is written, and under the
/// filter `reason` it bypassed (see [`DedupCounts::record_passthrough`]).
///
/// Every record goes through [`count_record`], `tc` check included: the pass-through
/// predicates inspect only the primary r1/r2, so a template routed here can still carry
/// secondary/supplementary records, and if those were counted but not checked a
/// pass-through flag would be a way to slip a `tc`-less non-primary read past the hard
/// failure on missing `tc` tags.
fn count_passthrough_template(
    template: &Template,
    reason: TemplateFilterReason,
    tc_tag_bytes: [u8; 2],
    counts: &mut DedupCounts,
) {
    counts.record_passthrough(reason);
    counts.total_templates += 1;
    counts.unique_templates += 1;
    count_template_pair_orphan(template, counts);
    for raw in template.records() {
        count_record(raw, tc_tag_bytes, counts);
    }
}

/// Extract UMI for a read, handling paired UMI strategies.
fn umi_for_read(umi: &str, is_r1_earlier: bool, assigner: &dyn UmiAssigner) -> Result<String> {
    if assigner.split_templates_by_pair_orientation() {
        if umi.bytes().all(|b| !b.is_ascii_lowercase()) {
            Ok(umi.to_owned())
        } else {
            Ok(umi.to_uppercase())
        }
    } else {
        let parts: Vec<&str> = umi.split('-').collect();
        if parts.len() != 2 {
            bail!("Paired strategy used but UMI did not contain 2 segments: {umi}");
        }

        let Some(paired) = assigner.as_any().downcast_ref::<PairedUmiAssigner>() else {
            bail!("Expected PairedUmiAssigner")
        };

        Ok(paired.orientation_key(parts[0], parts[1], is_r1_earlier))
    }
}

/// Get pair orientation for a template.
fn get_pair_orientation(template: &Template) -> (bool, bool) {
    let r1_positive = template
        .r1()
        .is_none_or(|r| (RawRecordView::new(r).flags() & fgumi_raw_bam::flags::REVERSE) == 0);
    let r2_positive = template
        .r2()
        .is_none_or(|r| (RawRecordView::new(r).flags() & fgumi_raw_bam::flags::REVERSE) == 0);
    (r1_positive, r2_positive)
}

/// Assign UMI groups to a subset of templates. Returns the number of templates whose UMI was
/// too long to error-correct.
fn assign_umi_groups_for_indices(
    templates: &mut [Template],
    indices: &[usize],
    assigner: &dyn UmiAssigner,
    raw_tag: SamTag,
    min_umi_length: Option<usize>,
    no_umi: bool,
) -> Result<u64> {
    if indices.is_empty() {
        return Ok(0);
    }

    let mut umis = Vec::with_capacity(indices.len());

    for &idx in indices {
        let template = &templates[idx];

        // In no-umi mode, use empty string for all templates
        let processed_umi = if no_umi {
            String::new()
        } else {
            // Prefer the UMI position cached during the parallel Decode step
            // (enabled via GroupKeyConfig::with_umi_tag). The fallback exists
            // for templates built outside the Decode path and for cases where
            // the cache was disabled.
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
            let umi_str = std::str::from_utf8(umi_bytes)
                .map_err(|e| anyhow::anyhow!("Invalid UTF-8: {e}"))?;
            let is_r1_earlier = if let (Some(r1), Some(r2)) = (template.r1(), template.r2()) {
                is_r1_genomically_earlier_raw(r1, r2)
            } else {
                true
            };

            umi_for_read(umi_str, is_r1_earlier, assigner)?
        };

        umis.push(processed_umi);
    }

    // Apply --min-umi-length (skipped in no-umi mode) and assign
    let assignment = assign_umis(assigner, umis, if no_umi { None } else { min_umi_length })?;

    for (i, &idx) in indices.iter().enumerate() {
        templates[idx].mi = assignment.ids[i];
    }

    Ok(assignment.too_long_to_correct)
}

/// Whether to sub-partition a position group by strand of origin before grouping.
///
/// Standard library prep ligates the same asymmetric Y-adapter to both ends of a
/// double-stranded fragment, so the top strand carries P5 at the left breakpoint
/// and the bottom strand carries P5 at the right. Read 1 is always primed from the
/// P5 end, so a *single* input fragment yields both an F1R2 and an F2R1 cluster.
/// Strand of origin therefore distinguishes the two halves of one molecule, not two
/// molecules.
///
/// That distinction is essential for consensus calling, which is a positional
/// pileup over a molecule's reads: every read 1 in a group must be the same
/// physical strand read from the same 5' start for base `i` to mean the same thing
/// in each. `group` keeps the split for exactly that reason.
///
/// `dedup` calls no consensus. Its job is to keep one read per input *molecule*, so
/// splitting on strand of origin makes it keep two — double-counting every fragment
/// sequenced from both strands. Under `--no-umi` there is no UMI to separate
/// molecules either, so the split is pure harm and is disabled: grouping is then
/// orientation-agnostic, matching Picard `MarkDuplicates`.
///
/// With UMIs the split is retained. `identity`/`adjacency` already separate the
/// strands anyway (a duplex pair reads `A-B` on one strand and `B-A` on the other),
/// and `paired` re-introduces the separation through `MoleculeId::PairedA`/`PairedB`
/// instead — which is why it reports `false` here.
fn splits_by_strand_of_origin(assigner: &dyn UmiAssigner, no_umi: bool) -> bool {
    assigner.split_templates_by_pair_orientation() && !no_umi
}

/// Assign UMI groups to templates.
///
/// Templates are normally sub-partitioned by strand of origin (which mate defines
/// the forward end) before grouping, so the two strands of a duplex molecule stay
/// separate for consensus calling. `--no-umi` is the exception: it deliberately
/// groups orientation-agnostically, like Picard `MarkDuplicates`. See
/// [`splits_by_strand_of_origin`] for why.
fn assign_umi_groups(
    templates: &mut [Template],
    assigner: &dyn UmiAssigner,
    raw_tag: SamTag,
    min_umi_length: Option<usize>,
    no_umi: bool,
) -> Result<u64> {
    let mut too_long_to_correct = 0;
    if splits_by_strand_of_origin(assigner, no_umi) {
        let mut subgroups: AHashMap<(bool, bool), Vec<usize>> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for (idx, template) in templates.iter().enumerate() {
            let orientation = get_pair_orientation(template);
            subgroups.entry(orientation).or_default().push(idx);
        }

        // Iterate orientation subgroups in a deterministic order.
        // `AHashMap`'s per-process random hasher would otherwise walk
        // FR/RF subgroups in different orders across runs and assign
        // different local `MoleculeId`s to the same templates.
        let mut ordered_subgroups: Vec<((bool, bool), Vec<usize>)> =
            subgroups.into_iter().collect();
        ordered_subgroups.sort_by_key(|(orientation, _)| *orientation);
        for (_orientation, indices) in &ordered_subgroups {
            too_long_to_correct += assign_umi_groups_for_indices(
                templates,
                indices,
                assigner,
                raw_tag,
                min_umi_length,
                no_umi,
            )?;
        }
    } else {
        let all_indices: Vec<usize> = (0..templates.len()).collect();
        too_long_to_correct += assign_umi_groups_for_indices(
            templates,
            &all_indices,
            assigner,
            raw_tag,
            min_umi_length,
            no_umi,
        )?;
    }

    Ok(too_long_to_correct)
}

//////////////////////////////////////////////////////////////////////////////
// Duplicate marking
//////////////////////////////////////////////////////////////////////////////

/// Marks duplicates within a UMI family.
/// The highest-scoring template is kept; others are marked as duplicates.
///
/// Optimized with fast paths for small families (size 1-3) to avoid
/// allocation and sorting overhead for the common case.
fn mark_duplicates_in_family(templates: &mut [&mut Template], dedup_counts: &mut DedupCounts) {
    match templates.len() {
        0 => return,
        1 => {
            // Single template - not a duplicate
            dedup_counts.unique_templates += 1;
            return;
        }
        2 => {
            // Fast path for size 2 (very common case) - no allocation needed
            let s0 = score_template(templates[0]);
            let s1 = score_template(templates[1]);
            dedup_counts.unique_templates += 1;
            dedup_counts.duplicate_templates += 1;
            if s0 >= s1 {
                mark_template_as_duplicate(templates[1], dedup_counts);
            } else {
                mark_template_as_duplicate(templates[0], dedup_counts);
            }
            return;
        }
        3 => {
            // Fast path for size 3 - find max without allocation
            let s0 = score_template(templates[0]);
            let s1 = score_template(templates[1]);
            let s2 = score_template(templates[2]);
            dedup_counts.unique_templates += 1;
            dedup_counts.duplicate_templates += 2;
            if s0 >= s1 && s0 >= s2 {
                mark_template_as_duplicate(templates[1], dedup_counts);
                mark_template_as_duplicate(templates[2], dedup_counts);
            } else if s1 >= s0 && s1 >= s2 {
                mark_template_as_duplicate(templates[0], dedup_counts);
                mark_template_as_duplicate(templates[2], dedup_counts);
            } else {
                mark_template_as_duplicate(templates[0], dedup_counts);
                mark_template_as_duplicate(templates[1], dedup_counts);
            }
            return;
        }
        _ => {} // Fall through to general case
    }

    // General case for families of size 4+
    // Score all templates
    let mut scores: Vec<(usize, i64)> =
        templates.iter().enumerate().map(|(i, t)| (i, score_template(t))).collect();

    // Sort by score descending (highest first)
    scores.sort_by_key(|&(_, score)| std::cmp::Reverse(score));

    // First template (highest score) is representative
    dedup_counts.unique_templates += 1;

    // Mark all others as duplicates
    for (idx, _score) in scores.iter().skip(1) {
        mark_template_as_duplicate(templates[*idx], dedup_counts);
        dedup_counts.duplicate_templates += 1;
    }
}

/// Marks `template`, a half-mapped template counted in `counts` as unmarked, as a duplicate or, if
/// `marked` is false, one counted as marked as unmarked, and moves its counts. Does nothing if it
/// is already so.
fn set_half_mapped_mark(template: &mut Template, marked: bool, counts: &mut DedupCounts) {
    if is_marked(template) == marked {
        return;
    }
    let DedupCounts {
        unique_reads,
        duplicate_reads,
        unique_templates,
        duplicate_templates,
        duplicate_orphans,
        ..
    } = counts;
    let records = template.records().len() as u64;
    let moved =
        [(unique_reads, duplicate_reads, records), (unique_templates, duplicate_templates, 1)];
    for (unique, duplicate, n) in moved {
        let (from, to) = if marked { (unique, duplicate) } else { (duplicate, unique) };
        *from -= n;
        *to += n;
    }
    if marked {
        *duplicate_orphans += 1;
    } else {
        *duplicate_orphans -= 1;
    }
    for raw in template.records_mut() {
        let flags = RawRecordView::new(raw.as_ref()).flags();
        let flags = if marked { flags | DUPLICATE_FLAG } else { flags & !DUPLICATE_FLAG };
        fgumi_raw_bam::set_flags(raw, flags);
    }
}

/// Marks all but the best of `family`, half-mapped templates counted in `counts` with the marks
/// they have, and unmarks that one. The best is the one [`mark_duplicates_in_family`] keeps: the
/// first of those with the highest score.
fn keep_best_half_mapped(family: &mut [Template], counts: &mut DedupCounts) {
    let scores = family.iter().map(score_template).enumerate();
    let best = scores.min_by_key(|&(_, score)| std::cmp::Reverse(score)).map(|(i, _)| i);
    for (i, template) in family.iter_mut().enumerate() {
        set_half_mapped_mark(template, Some(i) != best, counts);
    }
}

/// Marks all reads in a template as duplicates.
fn mark_template_as_duplicate(template: &mut Template, dedup_counts: &mut DedupCounts) {
    for raw in template.records_mut().iter_mut() {
        let flg = RawRecordView::new(raw.as_ref()).flags();
        fgumi_raw_bam::set_flags(raw, flg | DUPLICATE_FLAG);
        dedup_counts.duplicate_reads += 1;
    }
}

/// Classify each primary read of a counted template into the Picard-style
/// pair/orphan breakdown (#804).
///
/// A template holds a read pair's primary reads (a read pair is one template but
/// two reads). Classifying **per primary read** (rather than per template) is
/// what mirrors Picard `DuplicationMetrics`: a mapped pair contributes two
/// pair-halves, one per mate, later halved to whole pairs. Each read is bucketed
/// by its own SAM flags:
///
/// - mapped with a mapped mate  -> `mapped_pair_reads` (a pair half; Picard
///   `READ_PAIRS_EXAMINED` after halving), and `duplicate_pair_reads` if marked.
/// - mapped with no mapped mate -> `mapped_orphans` (Picard
///   `UNPAIRED_READS_EXAMINED`), and `duplicate_orphans` if marked.
/// - unmapped                   -> `unmapped_pairs` / `unmapped_orphans` by the
///   paired flag (diagnostic; never marked duplicate).
///
/// `unmated_templates` counts primary reads with no paired flag (single-end),
/// independently of the buckets above. Duplicate status is read from the record's
/// own `DUPLICATE_FLAG` (marking set it on every record of a duplicate template).
fn count_template_pair_orphan(template: &Template, dedup_counts: &mut DedupCounts) {
    for read in template.primary_reads() {
        let flags = RawRecordView::new(read).flags();
        let is_mapped = (flags & fgumi_raw_bam::flags::UNMAPPED) == 0;
        let is_paired = (flags & fgumi_raw_bam::flags::PAIRED) != 0;
        let mate_mapped = is_paired && (flags & fgumi_raw_bam::flags::MATE_UNMAPPED) == 0;
        let is_duplicate = (flags & DUPLICATE_FLAG) != 0;

        if !is_paired {
            dedup_counts.unmated_templates += 1;
        }

        if !is_mapped {
            if is_paired {
                dedup_counts.unmapped_pairs += 1;
            } else {
                dedup_counts.unmapped_orphans += 1;
            }
        } else if mate_mapped {
            dedup_counts.mapped_pair_reads += 1;
            if is_duplicate {
                dedup_counts.duplicate_pair_reads += 1;
            }
        } else {
            dedup_counts.mapped_orphans += 1;
            if is_duplicate {
                dedup_counts.duplicate_orphans += 1;
            }
        }
    }
}

//////////////////////////////////////////////////////////////////////////////
// Position group processing
//////////////////////////////////////////////////////////////////////////////

/// Bring the records of each read name together, keeping names in first-seen
/// order (and so the template order and IDs) and each name's records in order.
fn colocate_names(records: Vec<DecodedRecord>) -> Vec<DecodedRecord> {
    let ranks: Vec<usize> = {
        let mut seen: AHashMap<&[u8], usize> = AHashMap::new();
        records
            .iter()
            .map(|record| {
                let next = seen.len();
                *seen.entry(fgumi_raw_bam::read_name(record.raw_bytes())).or_insert(next)
            })
            .collect()
    };
    // First-seen ranks ascend exactly when every name is already contiguous.
    if ranks.is_sorted() {
        return records;
    }
    let mut ranked: Vec<_> = ranks.into_iter().zip(records).collect();
    ranked.sort_by_key(|(rank, _)| *rank);
    ranked.into_iter().map(|(_, record)| record).collect()
}

/// Whether `template`, in a group keyed by one end, is a half-mapped template that `fgumi zipper`
/// stamped to sort at the head of its contig: one with the "first" form of `tc`. A lone mate (its
/// other primary read missing), which zipper cannot stamp, is not, even if a stamp survived the
/// removal of its unmapped mate; it comes after the pairs.
fn is_head_half_mapped(template: &Template) -> bool {
    !is_lone_mate(template) && is_first_form(template)
}

/// Whether `template` is a half-mapped template an earlier join resolved (the one-primary form of
/// `tc`) and not a lone mate: a lone mate with that form was written so by a join (which writes
/// every lone mate that kept the "first" `tc` so), and is deduplicated again with the fragments at
/// its end, so it is taken as one of them. Such a template is deduplicated apart from them
/// ([`part_of`]), and keeps the duplicate flag the earlier join gave it.
fn is_resolved_copy(template: &Template) -> bool {
    is_resolved_by_earlier_join(template) && !is_lone_mate(template)
}

/// Which part of a group keyed by one end, deduplicated apart from the others with the
/// half-mapped join, a template is in: the half-mapped templates stamped to sort at the head of
/// their contig ([`is_head_half_mapped`]), then the half-mapped templates that an earlier join
/// resolved (the one-primary form of `tc`), then the rest (unpaired fragments, lone mates, and
/// unstamped half-mapped templates, which are deduplicated as with `--no-half-mapped-join`).
fn part_of(template: &Template) -> usize {
    if is_head_half_mapped(template) {
        0
    } else if is_resolved_copy(template) {
        1
    } else {
        2
    }
}

/// Whether a template is in the last part of its group keyed by one end (see [`part_of`]): an
/// unpaired fragment, a lone mate or an unstamped half-mapped template, deduplicated together
/// wherever each sorts.
pub(crate) fn is_rest_template(template: &Template) -> bool {
    part_of(template) == 2
}

/// The settings that deduplicate a position group: every group's process step reads them, with or
/// without the half-mapped join, and the join keeps them to read the ends of templates
/// ([`Self::end_reader`]) and to deduplicate again together two processed parts of one position
/// group that stamped input puts apart ([`Self::merge`]): the lone mates at the head of their
/// contig, and the fragments of the tail at the same end.
#[derive(Clone)]
pub(crate) struct DedupSettings {
    pub(crate) filter_config: TemplateFilterConfig,
    pub(crate) strategy: Strategy,
    pub(crate) edits: u32,
    pub(crate) index_threshold: IndexThreshold,
    /// The run's shared pool, also used when the join deduplicates a merged group again.
    pub(crate) assigner_pool: fgumi_umi::AssignerPool,
    pub(crate) raw_tag: SamTag,
    pub(crate) min_umi_length: Option<usize>,
    pub(crate) no_umi: bool,
    pub(crate) passthrough: DedupPassthrough,
}

impl DedupSettings {
    /// How the half-mapped join reads and compares the ends of templates: as `group`'s does under
    /// the same strategy ([`EndReader::for_strategy`]), except that `--no-umi` does not keep R1 and
    /// R2 ends apart, as it does not keep the two strands of a molecule apart
    /// ([`splits_by_strand_of_origin`]).
    pub(crate) fn end_reader(&self) -> EndReader {
        let reader = EndReader::for_strategy(
            *self.raw_tag,
            self.no_umi,
            self.strategy,
            self.edits,
            self.min_umi_length,
        );
        EndReader { by_segment: reader.by_segment && !self.no_umi, ..reader }
    }

    /// A new UMI assigner for these settings: one per position group, or per worker reset for
    /// each group.
    pub(crate) fn new_assigner(&self) -> Box<dyn UmiAssigner> {
        self.strategy.new_assigner_with_pool(
            self.edits,
            self.index_threshold,
            self.assigner_pool.clone(),
        )
    }

    /// Deduplicates the templates of `first` and `second`, two processed parts of one position
    /// group on stamped input, as the one group it would be without the stamp: the
    /// molecules, the duplicates and every count that depends on them are those of the whole.
    /// What the template filter rejected is counted as each part counted it, since the filter
    /// does not depend on the other templates.
    ///
    /// # Errors
    ///
    /// Returns an error if a UMI cannot be read.
    pub(crate) fn merge(
        &self,
        first: ProcessedDedupGroup,
        second: ProcessedDedupGroup,
    ) -> io::Result<ProcessedDedupGroup> {
        let group_key = first.group_key;
        let input_record_count = first.input_record_count + second.input_record_count;
        let mut filter_counts = first.dedup_counts.filter_counts;
        filter_counts.merge(&second.dedup_counts.filter_counts);
        let mut templates = first.templates;
        templates.extend(second.templates);
        // The order the sort gives them in a position group, as the molecules are numbered in the
        // order the templates come: by the sort's name lane, `(name_hash << 1) | is_upper`, of the
        // template's first record. Fragments and the mapped read of a half-mapped template, the
        // usual first records here, are keyed `is_upper = false`, so the lane is the hash shifted
        // left, its top bit dropped as there. An untagged lone mate can be keyed `true`, which
        // matters only on an exact tie of name hashes, and the stable sort here and the later
        // `(MI, name)` sort absorb it.
        templates.sort_by_cached_key(|template| {
            template
                .records()
                .first()
                .map_or(0, |record| fgumi_bam_io::name_hash_key(record.as_ref()).name_hash << 1)
        });
        let assigner = self.new_assigner();
        let mut merged = process_templates(
            group_key,
            input_record_count,
            templates,
            self,
            assigner.as_ref(),
            HalfMappedMode::Join,
        )?;
        merged.dedup_counts.filter_counts = filter_counts;
        Ok(merged)
    }

    /// Finishes `group`, a group of half-mapped templates at the head of their contig, with `held`,
    /// its templates that have a molecule, each with what the pairs at its end say of it.
    /// `group.templates` has the others (pass-throughs).
    ///
    /// The templates were deduplicated with each other when the group was processed. If none is a
    /// copy of a pair, that stands. Otherwise every copy is marked, and the others are
    /// deduplicated again without the copies, as `group` groups what joins nothing: a copy never
    /// stands for a template that is none.
    ///
    /// # Errors
    ///
    /// Returns an error if a UMI cannot be read.
    pub(crate) fn finish_held(
        &self,
        group: &mut ProcessedDedupGroup,
        held: Vec<(Template, HeldOutcome)>,
    ) -> io::Result<()> {
        let is_copy = |outcome: &HeldOutcome| *outcome != HeldOutcome::NoCopy;
        let any_copy = held.iter().any(|(_, outcome)| is_copy(outcome));
        let (copies, others): (Vec<_>, Vec<_>) =
            held.into_iter().partition(|(_, outcome)| is_copy(outcome));
        let mut templates: Vec<Template> = others.into_iter().map(|(t, _)| t).collect();
        if any_copy {
            let assigner = self.new_assigner();
            assign_umi_groups(
                &mut templates,
                assigner.as_ref(),
                self.raw_tag,
                self.min_umi_length,
                self.no_umi,
            )
            .map_err(|e| crate::umi::assign_umi_groups_error(&e))?;
            sort_by_molecule(&mut templates, |template| template);
            for family in templates.chunk_by_mut(|a, b| a.mi == b.mi) {
                keep_best_half_mapped(family, &mut group.dedup_counts);
            }
            // The copies' molecules are numbered after the others': one for the copies of each
            // molecule, and one for those of a family that are as close to two.
            let mut renumber = MoleculeNumbers::after(&templates);
            for (mut template, outcome) in copies {
                template.mi = match outcome {
                    HeldOutcome::CopyOf(group, molecule) => {
                        renumber.number(template.mi, |_| (Some(group), molecule.id()))
                    }
                    HeldOutcome::CopyOfSeveral | HeldOutcome::NoCopy => {
                        renumber.number(template.mi, |id| (None, Some(id)))
                    }
                };
                set_half_mapped_mark(&mut template, true, &mut group.dedup_counts);
                templates.push(template);
            }
            sort_by_molecule(&mut templates, |template| template);
            group.family_sizes.clear();
            for family in templates.chunk_by_mut(|a, b| a.mi == b.mi) {
                *group.family_sizes.entry(family.len()).or_insert(0) += 1;
            }
        }
        group.distinct_mi_count = distinct_molecules(&templates);
        templates.append(&mut group.templates);
        group.templates = templates;
        Ok(())
    }
}

/// What the pairs at the end of a held half-mapped template say of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum HeldOutcome {
    /// It is a copy of a pair of this molecule of the group with this ordinal.
    CopyOf(u64, MoleculeId),
    /// It is a copy, as close to two molecules as to any, one of them with a pair on its strand.
    CopyOfSeveral,
    /// It copies no pair, or only molecules without a pair on its strand.
    NoCopy,
}

/// Numbers molecules in the order they are first seen, those of the two strands of one alike.
struct MoleculeNumbers<K> {
    numbers: AHashMap<K, u64>,
    next: u64,
}

impl<K: std::hash::Hash + Eq> MoleculeNumbers<K> {
    /// Numbers from the first that no molecule of `templates` has.
    fn after(templates: &[Template]) -> Self {
        Self { numbers: AHashMap::new(), next: distinct_molecules(templates) }
    }

    /// The number of the molecule whose id and whatever else tells it apart are `key`, with the
    /// strand of `mi`.
    fn number(&mut self, mi: MoleculeId, key: impl FnOnce(u64) -> K) -> MoleculeId {
        let Some(id) = mi.id() else { return mi };
        let next = &mut self.next;
        let number = *self.numbers.entry(key(id)).or_insert_with(|| {
            *next += 1;
            *next - 1
        });
        match mi {
            MoleculeId::PairedA(_) => MoleculeId::PairedA(number),
            MoleculeId::PairedB(_) => MoleculeId::PairedB(number),
            _ => MoleculeId::Single(number),
        }
    }
}

/// The number of molecule ids assigned to `templates`: the assigners give 0, 1, 2 and on, so one
/// more than the largest.
fn distinct_molecules(templates: &[Template]) -> u64 {
    templates.iter().filter_map(|t| t.mi.id()).max().map_or(0, |max| max + 1)
}

/// Sorts `items` by the molecule, then the name, of the template `template` gives of each.
fn sort_by_molecule<T>(items: &mut [T], template: impl Fn(&T) -> &Template) {
    items.sort_by(|a, b| {
        let (a, b) = (template(a), template(b));
        a.mi.to_vec_index().cmp(&b.mi.to_vec_index()).then_with(|| a.name().cmp(b.name()))
    });
}

/// A template to deduplicate.
struct Candidate {
    template: Template,
    /// It is a duplicate whatever its family: never kept, and not counted against another.
    copy: bool,
    /// Which of the sets its molecule's templates are deduplicated in. All in one, except the
    /// half-mapped templates of a strand that has no pair, apart by the end they share.
    set: u8,
}

/// Gives `resolved`, half-mapped templates an earlier join resolved, with the molecules the
/// assigner gave them, the families they had after that join: templates with different `MI` tags
/// stay apart.
///
/// That join's families are those of the templates that were no copies, and the copies may now
/// link two of them, or the templates of two runs' families may link each other. Merging them
/// would mark a template on a second run that the first left unmarked.
fn keep_earlier_families(resolved: &mut [Template]) {
    let mut numbers = MoleculeNumbers::after(&[]);
    for template in resolved {
        let earlier: Option<Vec<u8>> = template.records().first().and_then(|record| {
            let mi =
                fgumi_raw_bam::find_string_tag(fgumi_raw_bam::aux_data_slice(record), SamTag::MI)?;
            // Without the strand, which the assigner gives again.
            Some(mi.split(|&b| b == b'/').next().unwrap_or(mi).to_vec())
        });
        template.mi = numbers.number(template.mi, |id| (id, earlier));
    }
}

/// Deduplicates `placed`, the half-mapped templates that an earlier `group` join wrote with the
/// pairs `templates` of the group keyed `key`, whose molecules are assigned: the copies of a pair
/// are marked and change nothing else, those of a strand without a pair are deduplicated with each
/// other, and those that copy nothing here are given molecules of their own, end by end. A lone
/// mate (its unmapped read was removed after that join) copies nothing and links no other template
/// to a pair: it is deduplicated only with the other lone mates at its end.
fn add_placed(
    templates: Vec<Template>,
    placed: Vec<Template>,
    key: &GroupKey,
    settings: &DedupSettings,
    assigner: &dyn UmiAssigner,
) -> Result<Vec<Candidate>> {
    let reader = settings.end_reader();
    let (lone, mut placed): (Vec<Template>, Vec<Template>) =
        placed.into_iter().partition(is_lone_mate);
    let mut outcomes = outcomes_of_placed(&templates, &placed, key, reader);
    outcomes.extend(lone.iter().map(|_| Outcome::NoMatch));
    placed.extend(lone);
    // Molecules of their own for all, in case.
    let taken = distinct_molecules(&templates);
    assigner.reset();
    assign_umi_groups(
        &mut placed,
        assigner,
        settings.raw_tag,
        settings.min_umi_length,
        settings.no_umi,
    )?;
    let mut numbers = MoleculeNumbers { numbers: AHashMap::new(), next: taken };
    let mut candidates: Vec<Candidate> =
        templates.into_iter().map(|template| Candidate { template, copy: false, set: 0 }).collect();
    for (mut template, outcome) in placed.into_iter().zip(outcomes) {
        let (copy, set) = match outcome {
            Outcome::Joined { molecule, strand_has_pair, via_upper_end, .. } => {
                template.mi = molecule;
                (strand_has_pair, if strand_has_pair { 0 } else { 1 + u8::from(via_upper_end) })
            }
            Outcome::Ambiguous { .. } | Outcome::NoMatch => {
                // The assigner takes no account of the end a template is mapped at.
                let end = at_second_end(&template, key, reader);
                let lone = is_lone_mate(&template);
                template.mi = numbers.number(template.mi, |id| (id, end, lone));
                (matches!(outcome, Outcome::Ambiguous { strand_has_pair: true }), 0)
            }
        };
        candidates.push(Candidate { template, copy, set });
    }
    Ok(candidates)
}

/// Processes a position group for deduplication, giving one processed group, or up to three with
/// the half-mapped join (the default).
///
/// With the half-mapped join, a group keyed by one end is deduplicated as separate groups with its
/// key: first its half-mapped templates that `fgumi zipper` stamped to sort at the head of their
/// contig ([`is_head_half_mapped`]), then the half-mapped templates that an earlier join resolved,
/// then the rest (unpaired fragments, lone mates and unstamped half-mapped templates). On stamped
/// input those are at the head and the tail of the contig, in groups of their own, except where
/// they meet on a contig without full pairs; deduplicating them apart keeps a family of
/// half-mapped templates (which may be marked whole as copies of a pair) free of fragments. A group
/// with no stamped or resolved template is one part, deduplicated as without the join.
pub(crate) fn process_position_group(
    group: RawPositionGroup,
    settings: &DedupSettings,
    assigner: &dyn UmiAssigner,
    mode: HalfMappedMode,
) -> io::Result<Vec<ProcessedDedupGroup>> {
    let input_record_count = group.records.len() as u64;
    let group_key = group.group_key;

    // Unresolved/terminal groups can contain interleaved QNAMEs: input
    // verification intentionally ignores name/segment tie-breaks.
    let records = if group.group_key.ref_id1 == GroupKey::UNKNOWN_REF {
        colocate_names(group.records)
    } else {
        group.records
    };
    let all_templates = build_templates_from_records(records)?;

    let mut parts: [Vec<Template>; 3] = Default::default();
    let first_part = all_templates.first().map(part_of);
    let split = mode == HalfMappedMode::Join
        && !group_key.has_mate_position()
        && all_templates.iter().any(|t| Some(part_of(t)) != first_part);
    if !split {
        let processed = process_templates(
            group_key,
            input_record_count,
            all_templates,
            settings,
            assigner,
            mode,
        )?;
        return Ok(vec![processed]);
    }
    for template in all_templates {
        parts[part_of(&template)].push(template);
    }
    let mut processed_parts = Vec::with_capacity(3);
    for templates in parts.into_iter().filter(|templates| !templates.is_empty()) {
        let records = templates.iter().map(|t| t.records().len() as u64).sum();
        // Each part numbers its molecules from zero, as a group of its own does.
        assigner.reset();
        processed_parts
            .push(process_templates(group_key, records, templates, settings, assigner, mode)?);
    }
    Ok(processed_parts)
}

/// Deduplicates the templates of one position group keyed `group_key`, which came from
/// `input_record_count` records.
fn process_templates(
    group_key: GroupKey,
    input_record_count: u64,
    all_templates: Vec<Template>,
    settings: &DedupSettings,
    assigner: &dyn UmiAssigner,
    mode: HalfMappedMode,
) -> io::Result<ProcessedDedupGroup> {
    let DedupSettings { filter_config, raw_tag, min_umi_length, no_umi, passthrough, .. } =
        settings;
    let (raw_tag, min_umi_length, no_umi, passthrough) =
        (*raw_tag, *min_umi_length, *no_umi, *passthrough);
    let mut dedup_counts = DedupCounts::default();
    // Resolved positions are single-library. Preserve the existing default
    // metrics bucket for name-only keys; output ordering resolves library
    // separately from the header without changing these counts.
    let library_idx = group_key.library_idx;

    // When --include-unmapped is set, split off templates with no mapped read so they
    // bypass filtering and deduplication entirely and are emitted untouched. They carry
    // no coordinate, so passing them through leaves the dedup result unchanged while
    // preserving a complete record set (mirrors Picard MarkDuplicates).
    let (mut unmapped_templates, candidate_templates): (Vec<Template>, Vec<Template>) =
        if passthrough.include_unmapped {
            all_templates.into_iter().partition(template_is_unmapped_passthrough)
        } else {
            (Vec::new(), all_templates)
        };

    // Filter the remaining templates, routing each with one filter pass. When
    // --include-invalid-umis is set, a template the filter rejects only for a UMI reason
    // (missing, N-containing, or too short) is split off as a pass-through, keeping the UMI
    // reason it bypassed for its per-reason metrics column; it is recorded in no
    // `filter_counts` bucket. This runs after the unmapped split, so a no-mapped-read
    // template is routed by --include-unmapped alone.
    let mut filter_counts = TemplateFilterCounts::new();
    let mut invalid_umi_templates: Vec<(Template, TemplateFilterReason)> = Vec::new();
    let mut filtered_templates: Vec<Template> = Vec::with_capacity(candidate_templates.len());
    for template in candidate_templates {
        match route_candidate(&template, filter_config, passthrough) {
            CandidateRoute::Accepted(primary_reads) => {
                filter_counts.record_accepted(primary_reads);
                filtered_templates.push(template);
            }
            CandidateRoute::InvalidUmiPassthrough(reason) => {
                invalid_umi_templates.push((template, reason));
            }
            CandidateRoute::Rejected(reason, primary_reads) => {
                filter_counts.record_rejected(reason, primary_reads);
            }
        }
    }

    dedup_counts.filter_counts = filter_counts;

    if filtered_templates.is_empty()
        && unmapped_templates.is_empty()
        && invalid_umi_templates.is_empty()
    {
        return Ok(ProcessedDedupGroup {
            templates: Vec::new(),
            family_sizes: AHashMap::with_hasher(crate::hashing::deterministic_state()),
            dedup_counts,
            library_idx,
            input_record_count,
            distinct_mi_count: 0,
            order: None,
            group_key,
            counts_deferred: false,
        });
    }

    // Assign UMI groups before clearing duplicate flags, so this read runs while
    // `cached_umi_position` (recorded during the parallel Decode step; see
    // `GroupKeyConfig::with_umi_tag` and `Template::from_decoded_records`) is
    // still valid. `assign_umi_groups` only reads record state (`cached_umi()`,
    // and R1/R2 orientation for `get_pair_orientation`) and writes
    // `Template::mi`; it never calls `records_mut()` or touches the BAM bytes.
    let mut templates: Vec<Template> = filtered_templates;
    let join = mode == HalfMappedMode::Join;
    // The half-mapped templates an earlier `group` join wrote with the pairs they copy never
    // change the pairs' molecules or which pair is kept.
    let placed = if join { split_off_placed(&mut templates, &group_key) } else { Vec::new() };
    match assign_umi_groups(&mut templates, assigner, raw_tag, min_umi_length, no_umi) {
        Ok(count) => dedup_counts.too_long_to_correct = count,
        // Same wording as `group`'s chain step, with the full cause chain.
        Err(e) => return Err(crate::umi::assign_umi_groups_error(&e)),
    }
    let resolved = join && !templates.is_empty() && templates.iter().all(is_resolved_copy);
    if resolved {
        keep_earlier_families(&mut templates);
    }
    let mut templates = if placed.is_empty() {
        templates
            .into_iter()
            .map(|template| {
                let copy = resolved && is_marked(&template);
                Candidate { template, copy, set: 0 }
            })
            .collect()
    } else {
        add_placed(templates, placed, &group_key, settings, assigner)
            .map_err(|e| crate::umi::assign_umi_groups_error(&e))?
    };

    // Clear existing duplicate flags before re-marking. This runs *after* UMI
    // assignment above: nothing reads `cached_umi()` again below, so
    // `records_mut()`'s blanket cache invalidation (needed for callers like
    // `fix_mate_info` that rewrite aux tags) is harmless here, and
    // `fgumi_raw_bam::set_flags` only ever writes the 2-byte FLAG field
    // (`bam[14..16]`), never the aux block, so it cannot itself move RX. The
    // two steps touch disjoint state (the duplicate flag bit vs. `Template::mi`
    // plus read-only record access) and therefore commute, so this reorder is
    // byte-identical to the previous ordering.
    //
    // With the join, a half-mapped template an earlier join resolved (the one-primary form of
    // `tc`) and marked is not matched again (the pairs are not beside it), so it stays marked
    // (`Candidate::copy`, read above): running `dedup` again on its own output changes nothing. A
    // lone mate is never one: one with that form is deduplicated again with the fragments at its
    // end (see [`DedupSettings::merge`]), so its flag is not kept.
    for Candidate { template, .. } in &mut templates {
        for raw in template.records_mut().iter_mut() {
            let flg = RawRecordView::new(raw.as_ref()).flags();
            fgumi_raw_bam::set_flags(raw, flg & !DUPLICATE_FLAG);
        }
    }

    // Sort by molecule ID for grouping
    sort_by_molecule(&mut templates, |candidate| &candidate.template);

    // Group by MI and mark duplicates
    let mut family_sizes: AHashMap<usize, u64> =
        AHashMap::with_capacity_and_hasher(50, crate::hashing::deterministic_state());
    for family in templates.chunk_by_mut(|a, b| a.template.mi == b.template.mi) {
        // Skip unassigned templates
        if !family[0].template.mi.is_assigned() {
            continue;
        }
        *family_sizes.entry(family.len()).or_insert(0) += 1;
        for copy in family.iter_mut().filter(|candidate| candidate.copy) {
            mark_template_as_duplicate(&mut copy.template, &mut dedup_counts);
            dedup_counts.duplicate_templates += 1;
        }
        let sets = family.iter().map(|candidate| candidate.set).max().unwrap_or(0);
        for set in 0..=sets {
            let mut kept: Vec<&mut Template> = family
                .iter_mut()
                .filter(|candidate| !candidate.copy && candidate.set == set)
                .map(|candidate| &mut candidate.template)
                .collect();
            mark_duplicates_in_family(&mut kept, &mut dedup_counts);
        }
    }
    let mut templates: Vec<Template> =
        templates.into_iter().map(|candidate| candidate.template).collect();

    // Count reads and check for missing tc tags
    let tc_tag_bytes: [u8; 2] = *TC_TAG.as_ref();
    for template in &templates {
        dedup_counts.total_templates += 1;
        count_template_pair_orphan(template, &mut dedup_counts);
        for raw in template.records() {
            count_record(raw, tc_tag_bytes, &mut dedup_counts);
        }
    }

    // Emit --include-unmapped pass-through templates untouched. They were never
    // filtered, marked, or MI-assigned, so their `MoleculeId` stays `None` and the
    // serialize step writes them verbatim apart from the reset below (duplicate flag
    // cleared, any stale MI tag removed). Count them as unique output so the record
    // totals match what is written. The reset must run before counting, which reads
    // each record's duplicate flag.
    for template in &mut unmapped_templates {
        reset_passthrough_template(template);
        // Counted separately from `filter_counts`: these templates were split off
        // before the filter ran, so they appear in no rejection bucket and in no
        // accepted count. Without this they would be invisible in the accounting.
        count_passthrough_template(
            template,
            TemplateFilterReason::Unmapped,
            tc_tag_bytes,
            &mut dedup_counts,
        );
    }
    // --include-invalid-umis pass-throughs: same emission, reset and accounting as the
    // --include-unmapped ones above, each under the UMI reason it bypassed.
    for (template, reason) in &mut invalid_umi_templates {
        reset_passthrough_template(template);
        count_passthrough_template(template, *reason, tc_tag_bytes, &mut dedup_counts);
    }
    templates.extend(unmapped_templates);
    templates.extend(invalid_umi_templates.into_iter().map(|(template, _)| template));

    dedup_counts.unique_reads = dedup_counts.total_reads - dedup_counts.duplicate_reads;

    // Compute the number of distinct numeric molecule IDs assigned in this group.
    // Mirrors `fgumi group`: assigners hand out numeric IDs 0, 1, 2, ... contiguously,
    // so `max(id) + 1` equals the count of distinct IDs used. Derived from the
    // templates the MI Assign hook will mutate, which decouples the cumulative MI
    // counter from how `family_sizes` is populated.
    let distinct_mi_count = distinct_molecules(&templates);

    // With the join, a group keyed by one end may be deduplicated again with another part of its
    // position group (see [`DedupSettings::merge`]), and a head half-mapped template may be
    // marked, so its counts wait for the join.
    let counts_deferred = join
        && (!templates.is_empty() && !group_key.has_mate_position()
            || templates.iter().any(is_head_half_mapped));

    Ok(ProcessedDedupGroup {
        templates,
        family_sizes,
        dedup_counts,
        library_idx,
        input_record_count,
        distinct_mi_count,
        order: None,
        group_key,
        counts_deferred,
    })
}

/// Whether the template has been marked as a duplicate, which marks all of its records.
pub(crate) fn is_marked(template: &Template) -> bool {
    template.records().first().is_some_and(RawRecord::is_duplicate)
}

//////////////////////////////////////////////////////////////////////////////
// Command definition
//////////////////////////////////////////////////////////////////////////////

/// Dedup-stage options: every `fgumi dedup` flag except the input/output paths and
/// the engine options (threading, compression, scheduler, queue memory).
///
/// Flattened into [`MarkDuplicates`], so the standalone command's flags are exactly
/// these, and carries `#[fgumi_cli_macros::multi_options]` so `fgumi runall` re-exposes
/// each one as a prefixed `--dedup::<flag>` via the generated `MultiDedupOptions`
/// companion. This is also what the chain builder's dedup stage reads (the
/// `StageOptionsBag::dedup` slot), so the standalone command and the fused `runall`
/// stage configure dedup from one definition.
#[fgumi_cli_macros::multi_options("dedup", "Dedup Options")]
#[derive(Debug, Clone, clap::Args)]
// Each bool is an independent CLI toggle (--remove-duplicates, --include-non-pf-reads,
// --no-umi, --include-unmapped, --include-invalid-umis); a state machine or enum would
// obscure, not clarify, the flat argument surface clap expects.
#[allow(clippy::struct_excessive_bools)]
pub struct DedupOptions {
    /// Path to write deduplication metrics
    #[arg(short = 'm', long = "metrics")]
    pub metrics: Option<PathBuf>,

    /// Sample name written to the `sample` column of the `--metrics` output.
    /// Defaults to the comma-joined unique `@RG SM:` values from the input
    /// header (empty when none are present).
    #[arg(long = "sample")]
    pub sample: Option<String>,

    /// Path to write family size histogram
    #[arg(short = 'H', long = "family-size-histogram")]
    pub family_size_histogram: Option<PathBuf>,

    /// Path to write the sampled duplication ladder: per-library cumulative
    /// duplicate fraction vs. templates seen (in coordinate order),
    /// snapshotted every `--ladder-interval` templates. Because templates are
    /// counted in coordinate order, this shows how the duplicate rate varies
    /// along the genome; it is not a saturation curve. Off by default (no
    /// recorder is built, so no added work).
    #[arg(long = "duplication-ladder")]
    pub duplication_ladder: Option<PathBuf>,

    /// Snapshot interval (in per-library cumulative templates) for
    /// `--duplication-ladder`. Only meaningful when `--duplication-ladder`
    /// is set.
    #[arg(long = "ladder-interval", default_value = "1000000", value_parser = clap::value_parser!(u64).range(1..))]
    pub ladder_interval: u64,

    /// Remove duplicates instead of just marking them
    #[arg(short = 'r', long = "remove-duplicates", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub remove_duplicates: bool,

    /// Minimum mapping quality for a read to be included
    #[arg(short = 'q', long = "min-map-q", default_value_t = 0)]
    pub min_map_q: u8,

    /// Include reads flagged as not passing QC
    #[arg(short = 'n', long = "include-non-pf-reads", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_non_pf_reads: bool,

    /// Verify the input is in strict template-coordinate sort order.
    ///
    /// Off by default; without it, dedup only rejects input whose positions go
    /// backwards. Each record is checked against the exact ordering of
    /// `fgumi sort --order template-coordinate` as it is read; the run aborts with
    /// a non-zero exit on the first out-of-order record. This composes with
    /// `--output` (a precondition gate, not a check-only mode): output is written
    /// normally when the input is correctly ordered, and may be left partial if
    /// the check fails mid-stream. The check is intentionally STRICTER than
    /// deduplication requires (dedup only needs a template's mates adjacent by
    /// position), which is why it is opt-in; for a standalone check with no output
    /// use `fgumi sort --verify`. Input sorted by samtools can fail the check where
    /// several cell barcodes or MI values share a position, because samtools compares
    /// them as strings, or where `fgumi zipper` stamped half-mapped templates and
    /// cross-contig pairs to sort first on their contig, because samtools ignores the `tc` tag;
    /// sort with `fgumi sort --order template-coordinate` instead.
    #[arg(long = "verify", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub verify: bool,

    /// Emit templates with no mapped read (both mates unmapped) untouched instead of
    /// discarding them. Such templates carry no alignment coordinate and no duplicate
    /// signal; passing them through preserves a complete record set (like Picard
    /// `MarkDuplicates`). Truncated/corrupt records are still dropped.
    #[arg(long = "include-unmapped", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_unmapped: bool,

    /// Emit templates whose UMI is missing (no RX tag), contains an N, or is shorter than
    /// `--min-umi-length` untouched instead of discarding them. Such templates have no
    /// usable UMI to group on; passing them through (never marked, never MI-tagged, kept
    /// under `--remove-duplicates`) preserves a complete record set, as needed when dedup
    /// replaces Picard `MarkDuplicates`. Only templates rejected solely for a UMI reason
    /// are passed through; every other filter still applies. No effect with `--no-umi`.
    #[arg(long = "include-invalid-umis", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub include_invalid_umis: bool,

    /// UMI grouping strategy
    ///
    /// The edit and adjacency strategies only compare UMIs whose dashes are in the same places,
    /// so UMIs whose dash-delimited segments differ in length are never grouped together (with
    /// `--min-umi-length`, dashes are removed and only bases are compared).
    ///
    /// The edit, adjacency and paired strategies cannot error-correct a UMI over 32 bases
    /// (for paired, a half over 32 bases; for edit and adjacency without `--min-umi-length`,
    /// also a UMI over 64 characters): it is grouped only with identical UMIs, and the run ends
    /// with a warning counting the templates that had one.
    #[arg(short = 's', long = "strategy", value_enum, default_value = "adjacency")]
    pub strategy: Strategy,

    /// Maximum edit distance for UMI grouping
    #[arg(short = 'e', long = "edits", default_value = "1")]
    pub edits: u32,

    /// Minimum UMI length in bases (at least 1). Shorter UMIs are discarded; the rest are
    /// truncated to the shortest UMI they are compared with. Dashes and other non-base
    /// characters are not counted, and are ignored when comparing UMIs. With `identity` or
    /// `--edits 0`, UMIs are first split by their first `--min-umi-length` bases and each split
    /// is truncated separately (as in `fgumi group`).
    #[arg(short = 'l', long = "min-umi-length")]
    pub min_umi_length: Option<usize>,

    /// When to match UMIs through the N-gram/BK-tree index instead of comparing every
    /// pair. Either `always`, `never`, or a minimum number of distinct UMIs at a
    /// position. The number is a minimum, not a switch, so `0` gates the index on for
    /// every group, as `always` does. Unlike any number, `always` and `never` also stop the
    /// Edit, Adjacency and Paired assigners from finding neighbours by enumeration (see
    /// below), and only `always` errors when the
    /// strategy can never index. The index is a pure optimization: it never changes
    /// which reads group together. Edit and Adjacency index only at --edits 1, and Edit
    /// floors a numeric threshold at its own measured crossover (200 distinct UMIs);
    /// Paired never indexes, at any --edits value: its keys carry a `-` that the N-gram and
    /// BK-tree indexes cannot encode, so it compares every pair or enumerates, and rejects
    /// `always`. With a numeric threshold, large Edit, Adjacency and Paired
    /// position groups may find neighbours by enumeration instead.
    #[arg(long = "index-threshold", default_value = "100")]
    pub index_threshold: IndexThreshold,

    /// Skip UMI-based grouping; group by template coordinate. Forces identity strategy
    /// and ignores any existing UMI tags. Templates are NOT split by strand of origin in
    /// this mode, so F1R2 and F2R1 at the same coordinates are one molecule, as in
    /// Picard `MarkDuplicates`. Library and cell barcode still partition the grouping key
    /// (see "Grouping key" in `fgumi dedup --help`).
    #[arg(long = "no-umi", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub no_umi: bool,

    /// Turn off the half-mapped join: do not mark half-mapped pairs (one read mapped, its mate
    /// not) that copy a full pair, and (in `fgumi runall`) do not stamp them.
    ///
    /// By default, dedup marks a half-mapped pair as a duplicate when it is a copy of a full pair
    /// (see "Half-mapped templates" above). This needs input that `fgumi zipper` stamped (its
    /// default) and `fgumi sort --order template-coordinate` sorted; unstamped pairs are
    /// deduplicated as with this flag, with a warning. In `fgumi runall`, a chain that aligns or
    /// zips stamps them.
    ///
    /// With this flag, dedup deduplicates half-mapped pairs by their mapped end with the other
    /// templates keyed by that one end (unpaired fragments too), as before the join existed. In
    /// `fgumi runall`, the chain then stamps nothing, as with `--zipper::no-half-mapped-join`.
    #[arg(long = "no-half-mapped-join", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub no_half_mapped_join: bool,
}

impl DedupOptions {
    /// What this dedup does with half-mapped pairs: marks their copies unless
    /// `--no-half-mapped-join`.
    pub(crate) fn half_mapped_mode(&self) -> HalfMappedMode {
        HalfMappedMode::from_opt_out(self.no_half_mapped_join)
    }

    /// The strategy and edit distance dedup actually runs with: `--no-umi` forces
    /// the identity strategy, and identity forces zero edits.
    #[must_use]
    pub(crate) fn effective_strategy_and_edits(&self) -> (Strategy, u32) {
        crate::commands::group::resolve_strategy_and_edits(self.no_umi, self.strategy, self.edits)
    }

    /// Reject flag combinations that cannot run, before any reader or writer opens:
    /// a bad `--min-umi-length`, `--no-umi` with the paired strategy, and an
    /// `--index-threshold always` the resolved strategy can never honor. Warns
    /// (without failing) when `--include-invalid-umis` is combined with `--no-umi`,
    /// where it has nothing to pass through. Shared by `fgumi dedup` and the `runall`
    /// dedup stage so the two accept exactly the same flags.
    ///
    /// # Errors
    ///
    /// Returns an error naming the offending flag(s).
    pub(crate) fn validate_combinations(&self) -> Result<()> {
        crate::commands::group::validate_umi_grouping_flags(
            self.no_umi,
            self.strategy,
            self.edits,
            self.min_umi_length,
            self.index_threshold,
        )?;
        // --no-umi never checks the UMI, so nothing is rejected for a UMI reason and
        // --include-invalid-umis has nothing to pass through. Harmless, so warn rather
        // than reject (a pipeline may set both unconditionally).
        if self.no_umi && self.include_invalid_umis {
            log::warn!(
                "--include-invalid-umis has no effect with --no-umi, which skips the UMI checks"
            );
        }
        Ok(())
    }

    /// The output files the dedup stage writes besides the BAM, each with the flag
    /// that names it in standalone `fgumi dedup` and in `runall`: the one list both
    /// commands' output-collision checks read. Unset outputs are omitted.
    #[must_use]
    pub(crate) fn metrics_outputs(&self) -> Vec<DedupOutput<'_>> {
        [
            (&self.metrics, "--metrics", "--dedup::metrics"),
            (
                &self.family_size_histogram,
                "--family-size-histogram",
                "--dedup::family-size-histogram",
            ),
            (&self.duplication_ladder, "--duplication-ladder", "--dedup::duplication-ladder"),
        ]
        .into_iter()
        .filter_map(|(path, standalone_flag, runall_flag)| {
            path.as_deref().map(|path| DedupOutput { path, standalone_flag, runall_flag })
        })
        .collect()
    }
}

/// One of the files the dedup stage writes besides the BAM (see
/// [`DedupOptions::metrics_outputs`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct DedupOutput<'a> {
    pub(crate) path: &'a Path,
    /// The flag naming it in standalone `fgumi dedup` (`--metrics`).
    pub(crate) standalone_flag: &'static str,
    /// The flag naming it in `runall` (`--dedup::metrics`).
    pub(crate) runall_flag: &'static str,
}

/// UMI-aware duplicate marking command.
#[derive(Debug, Clone, Parser)]
#[command(
    name = "dedup",
    about = "\x1b[38;5;151m[DEDUP]\x1b[0m         \x1b[36mMark or remove PCR duplicates using UMI information\x1b[0m",
    long_about = r#"
Marks or removes PCR duplicates from a BAM file using UMI information.
Requires template-coordinate sorted input with `tc` tags on secondary/supplementary
reads (added by `fgumi zipper`).

Within each UMI family, the template with the highest sum of base qualities
is selected as the representative; all others are marked as duplicates.

# Input Requirements

- Must be processed with `fgumi zipper` (adds `tc` tag for secondary/supplementary reads)
- Must be sorted with `fgumi sort --order template-coordinate`; dedup stops with an error if
  positions go backwards (--verify checks the complete order)
- UMI tags on reads (RX tag), unless `--no-umi` is specified

Note: Using `samtools sort` will NOT work correctly because it doesn't use the
`tc` tag for template-coordinate ordering of secondary/supplementary reads.

# Output Modes

- Mark only (default): Set duplicate flag (0x400) on non-representative reads
- Remove (--remove-duplicates): Exclude duplicate reads from output entirely

# Filtering (same as fgbio GroupReadsByUmi)

`fgumi dedup` is a re-implementation of `fgbio GroupReadsByUmi --mark-duplicates`, and like
that tool it acts as a read *filter* in addition to marking duplicates: templates that do
not pass the criteria below are dropped entirely and never reach the output, so the output
record count can be lower than the input. This matches fgbio, which applies exactly these
filters before grouping regardless of whether `--mark-duplicates` is set. It does, however,
differ from Picard `MarkDuplicates`, which passes every record through and only sets the
duplicate flag — so by default `fgumi dedup` is NOT a Picard record-count drop-in (see
"Complete record set" below for the flags that make it one). A template is discarded (not
marked) when:

- Both mates are unmapped (a template with no mapped read), unless --include-unmapped is
  given, in which case such templates are emitted untouched instead of discarded.
- The template has neither a primary R1 nor a primary R2 record.
- Any read is flagged QC-fail (unless -n/--include-non-pf-reads is given).
- A mapped read has mapping quality below -q/--min-map-q (default 0, i.e. no reads are
  dropped for mapping quality unless a threshold is set).
- The mate mapping quality (MQ tag) is below -q/--min-map-q, when the mate is mapped.
- The UMI contains an N or n base (unless --no-umi or --include-invalid-umis is given).
- The UMI is shorter than -l/--min-umi-length, when that option is set (unless
  --include-invalid-umis is given).
- The RX UMI tag is missing (unless --no-umi or --include-invalid-umis is given).
- A record is truncated/corrupt: shorter than the minimum BAM record length, or, in a
  template --include-unmapped or --include-invalid-umis would otherwise emit, with read
  name, CIGAR, sequence or quality running past the end of the record.

To retain as many templates as possible, leave -q/--min-map-q at its default of 0, do not
set -l/--min-umi-length, pass -n/--include-non-pf-reads to keep QC-fail reads, add
--include-unmapped to emit no-mapped-read templates untouched, add --include-invalid-umis to
emit templates with a missing, N-containing, or too-short UMI untouched, and, when the input
has no usable UMIs, use --no-umi to bypass the UMI checks entirely. Unlike fgbio,
--include-unmapped and --include-invalid-umis let you keep those templates; only
truncated/corrupt records and templates with no primary read are always discarded.
Pass-through templates are written as read except that any input duplicate flag (0x400) is
cleared and any MI tag removed: they are never marked, never MI-tagged, kept under
--remove-duplicates, and counted as unique in the metrics.

# Complete record set (Picard MarkDuplicates drop-in)

Pipelines that use `fgumi dedup` in place of Picard `MarkDuplicates` usually expect every
input record in the output. Pass -n/--include-non-pf-reads, --include-unmapped and
--include-invalid-umis (and leave -q/--min-map-q at 0) to get there: QC-fail reads are then
deduplicated like any other, while templates with no mapped read or no usable UMI cannot be
grouped and are passed through unmarked rather than silently dropped. What is still dropped
is input no tool should pass on: templates with no primary read and truncated/corrupt records.
One more case remains even at -q 0: a negative mate mapping quality (e.g. `MQ:i:-1`) is
below any threshold, so such a template is still rejected as low mate mapping quality.

--include-invalid-umis covers the three UMI reasons together — a missing RX tag, an N in the
UMI, and a UMI shorter than -l/--min-umi-length — because they share a single consequence:
the template has no UMI that can be grouped on, so it cannot join a UMI family and has no
duplicate status to mark. It only applies to templates that would be dropped *solely* for
a UMI reason; a template that also fails another filter (mapping quality, QC-fail, unmapped,
truncated) is still dropped, and counted under whichever rejection the filter reaches first,
which may be the UMI reason (e.g. R1 has a bad UMI and R2 a low mate mapping quality). It has
no effect with --no-umi, which never checks the UMI.

The count of templates dropped for each reason is reported in the metrics output
(--metrics), one `filtered_*` column per reason above, plus `filtered_templates` for the
total, `passthrough_templates` for the templates --include-unmapped and --include-invalid-umis
emit untouched, and one `passthrough_*` column per reason those templates bypassed
(`passthrough_unmapped`, `passthrough_missing_umi`, `passthrough_ns_in_umi`,
`passthrough_umi_too_short`, which sum to `passthrough_templates` and come last in the
row). These count
*templates*; the `discarded_*` columns of `fgumi group`'s metrics count primary records, so
the two files are not directly comparable. Templates read from the input are
`filtered_templates + total_templates` — note that `total_templates` counts the templates
that *passed the filter*, not the templates read, and not the templates written either: under
--remove-duplicates the duplicates are dropped at write time, after they have been counted.
A per-reason summary is also logged, so the drops are visible even without --metrics.

Pass-through templates count as unique (non-duplicate) templates and reads, and their primary
reads enter the Picard-style pair/orphan columns like any other: a mapped --include-invalid-umis
pass-through adds to `mapped_pairs` or `mapped_orphans` (Picard READ_PAIRS_EXAMINED /
UNPAIRED_READS_EXAMINED) as a non-duplicate, so it lowers `percent_duplication` and changes
`estimated_library_size`, as Picard does for every mapped read it examines. Unmapped
pass-throughs land in `unmapped_pairs`/`unmapped_orphans` and do not affect either.

For the templates that remain, representative selection (the duplicate score), the 0x400
flag, and --remove-duplicates follow Picard `MarkDuplicates` semantics; the grouping key does
not — see below.

# Grouping key (strand of origin)

With UMIs, templates are grouped by template coordinate — the unclipped 5' position of
both ends — *and* by strand of origin, i.e. which mate defines the forward end. Two
templates at the same coordinates whose read 1 is on opposite strands (F1R2 vs F2R1) are
kept as separate molecules. This matches `fgbio GroupReadsByUmi`, whose model exists to
tell the two strands of a duplex molecule apart for consensus calling, and it applies to
every strategy except `paired`, which re-introduces the same separation through the
`/A` and `/B` molecule-id suffixes instead.

The unclipped 5' position counts soft clips and ignores hard clips, with or without UMIs.
Picard `MarkDuplicates` counts both, so --no-umi can call different duplicates from Picard
for templates whose primary alignments are hard-clipped.

**--no-umi groups orientation-agnostically**, collapsing F1R2 and F2R1 at the same
coordinates into one molecule, as Picard `MarkDuplicates` does. That is deliberate.
Standard library prep ligates the same asymmetric Y-adapter to both ends of a
double-stranded fragment, so read 1 — always primed from the P5 end — starts at the left
breakpoint on one strand and the right breakpoint on the other. A *single* input fragment
therefore produces both an F1R2 and an F2R1 read pair. Strand of origin distinguishes the
two halves of one molecule, not two molecules, so splitting on it while marking duplicates
keeps two reads per input fragment and double-counts it.

The distinction still matters for consensus calling, which is a positional pileup and
requires every read 1 in a molecule to be the same physical strand read from the same 5'
start — which is why `fgumi group` keeps the split even under --no-umi, and why the two
commands deliberately differ here. `dedup` runs no consensus and so needs no such split.

# Half-mapped templates

A half-mapped template has only one of a pair's two primary reads mapped. By default dedup marks it
as a duplicate, whatever the scores, when it is a copy of a fully mapped pair. A half-mapped
template never makes a pair a duplicate, nor changes which pair is kept.

What is a copy is decided as `fgumi group` decides what joins a molecule ("Matching rule" in the UMI
grouping guide), under dedup's own --strategy and --edits:

- Its mapped end is an end of the pair: the same library, cell (CB tag), contig, unclipped 5'
  position and strand. A pair whose reads map to two contigs counts at both of its ends. A pair
  whose other record is missing from the input does not count.
- Its UMI is linked to the pair's as the strategy links UMIs, directly or through the UMIs of other
  half-mapped templates at that end.
- It is on a strand of the molecule that has a pair. The two strands are never duplicates of each
  other when UMIs are used (see above).

A template as close to two molecules as to any is a copy of one of them, so it is marked if either
has a pair on its strand. (`fgumi group` leaves it out of both, as it cannot tell which it belongs
to, and dedup on group's output then does not mark it.) With --no-umi, any pair at its end makes it a copy, as Picard
`MarkDuplicates` marks a read at the end of any pair; unlike Picard, unpaired fragments are not
marked.

Stamped half-mapped templates that are no copies are deduplicated with each other, end by end, and
not with the unpaired fragments there. A copy keeps a molecule id (MI) of its own. Every record of
it is marked, or dropped with --remove-duplicates, and it counts as a duplicate orphan in --metrics.

Running dedup again on its own output marks the same templates. On the output of `fgumi group`, the
templates group joined are marked as the copies they are, and those it joined to nothing are
deduplicated with each other but not compared with the pairs again, even if dedup's options would
match them. Merge files before deduplicating them, not after: the half-mapped templates that two
runs of dedup kept are not compared with each other.

The join needs input stamped by `fgumi zipper` (its default) and sorted with `fgumi sort --order
template-coordinate`, which puts each contig's half-mapped templates ahead of its pairs. Dedup holds
them until the pairs that could share their end have gone by, and writes them at the end of their
contig with the one-primary form of `tc`, so the output is in template-coordinate order. It keeps
their reads in a quarter of --max-memory and spills them to temporary files past that; their
positions and UMIs stay in memory (see Memory).

Unstamped half-mapped templates (from `fgumi zipper --no-half-mapped-join` or `--skip-tc-tags`, an
older fgumi, or another tool) are deduplicated as with --no-half-mapped-join, and one warning at the
end gives their count. To mark their copies, re-run `fgumi zipper`, then `fgumi sort --order
template-coordinate`. Each record goes by its own `tc`, so input that mixes stamped and unstamped
templates is accepted, with one warning per kind that names a read of each. A lone mate (a mapped
read whose unmapped mate's record is missing) is never marked as a copy of a pair: it is
deduplicated with the fragments at its end, and counted in a warning of its own. One that an earlier
`fgumi group` joined to a pair stays beside that pair, and is deduplicated only with the other such
lone mates at its end.

With --no-half-mapped-join, a half-mapped template is deduplicated only with the other templates
keyed by its mapped end (half-mapped templates and unpaired fragments).

# Cell Barcodes

If the input data contains cell barcodes (e.g. from single-cell sequencing), reads at the same
genomic position are partitioned by cell barcode before deduplication. This ensures that reads from
different cells are never marked as duplicates of each other, even if they share a UMI sequence and
mapping position. The cell barcode is read from the standard `CB` tag. No
correction or error-handling is performed on cell barcodes; they must be corrected upstream.

# Threads

With --strategy edit, adjacency or paired at --edits 1 or more and --threads greater than 1, a
large position group whose UMI neighbours are found by enumeration runs that search on one
shared pool of --threads threads, built only when the first such group arrives. An adjacency
or paired enumeration that exceeds the retained-neighbour limit instead looks neighbours up
on demand on the calling thread; when the sample predicts this, it does not build the pool.
This remains enumeration, not the pairwise scan. At --edits 1 a large edit or adjacency group
that would otherwise use the single-threaded N-gram index enumerates instead when it can use
the pool. At --edits 2 or more, a large edit group that would use the single-threaded set-merge,
or adjacency group that would use the single-threaded pairwise scan, enumerates instead when
enumeration on the pool is predicted to be cheaper, modelling a pool of N threads as
min(N, C, 16) / 2 times faster than one, where C is the number of UMIs per discovery chunk.
This override requires at least two UMIs per chunk. An
adjacency pooled-only override keeps its index or scan if its retention sample or shared
admission declines, or the pool cannot be built. A paired group that keeps the pairwise scan
(halves of different lengths, a pair over 32 bases, mixed prefixes, or too few pairs to repay
enumeration) splits each step of that scan over the pool instead, under its own size gate: at
least 2^18 count-eligible scan-range visits across the group, including visits to already-
assigned nodes, and at least 256 unassigned count-eligible forms in the step. It can use the
pool where enumeration would not. At --edits 0 a paired group runs no search, since no two of
its UMIs can match. Groups too small for the pool, and edit or adjacency groups that keep the
set-merge or pairwise scan even on the pool (for example dense pools of short UMIs, such as
8-base UMIs at --edits 3), run on a single thread.
--index-threshold never or always turns enumeration off: edit and adjacency groups then never
use the pool, and under never a large paired group runs its pairwise scan on it. Always is
rejected for paired, which never indexes, and for edit and adjacency at --edits 2 or more. The
pool adds up to --threads threads on top of the pipeline's own (at --threads 8, 20 threads in all were measured, 8 of them the pool's). Output
is identical at every --threads value.

# Output Order

The output is in template-coordinate order, and the reads of one molecule (one MI, or both
strands of a duplex molecule) are always written consecutively. The two can conflict when a
molecule's reads differ in library or cell barcode (LB:unknown and a missing LB, or CB on only
one read of a pair) and another read sorts between them. The molecule is then written whole,
where its first read belongs, and `fgumi sort --verify` can report the output as unsorted there.

# Memory

dedup streams the input and processes one genomic position group at a time, so memory scales mostly
with parallelism, not input size. The contributors are:

  - Pipeline queue: bounded by --max-memory, which is per thread by default. With the default
    (768 MiB/thread), --threads 16 budgets ~12 GiB of queue alone and --threads 8 budgets ~6 GiB.
  - Per-worker working set: each worker transiently holds the templates of the group it is
    processing (building, scoring, sorting). This is on top of the queue budget, so peak RSS is
    higher than --max-memory; empirically ~1-2 GiB/thread on WGS-scale input.
  - Output ordering: records that share a coordinate across position groups are held until they can
    be written in order. This is normally nothing; past 64 MiB of records, the rest goes to a
    temporary file in the first FGUMI_TMP_DIRS directory, else the system one (TMPDIR).
  - With --include-unmapped, the fully unmapped templates of a library (and cell) form one group,
    so memory also grows with their number.
  - Unless --no-half-mapped-join, the half-mapped join: dedup holds the half-mapped templates of
    stamped input (see "Half-mapped templates"), and the far ends of pairs across contigs, within
    a quarter of --max-memory (the queue gets the rest), spilling to temporary files past it (in
    the directories of FGUMI_TMP_DIRS when set). The keys of the held templates (the UMI of each
    and a few words) stay in memory outside that quarter, as do the spill files' buffers, a few
    tens of MB, so a very small --max-memory spills early but does not shrink the process below
    them. The output never depends on --max-memory or --threads.

A practical rule of thumb for WGS-scale input is to budget ~2 GiB per thread of total RSS. On a
fixed-RAM host, prefer one of:

  fgumi dedup ... --threads 16 --max-memory auto              # detect host RAM, self-throttle
  fgumi dedup ... --threads 16 --max-memory 16G --memory-per-thread false   # fixed total budget

--max-memory is a budget for the controllable consumer (the queue), not a hard RSS cap: a single
pathological high-coverage position group is still processed whole.
"#
)]
pub struct MarkDuplicates {
    /// Input and output BAM files
    #[command(flatten)]
    pub io: BamIoOptions,

    /// Dedup options.
    #[command(flatten)]
    pub opts: DedupOptions,

    /// Threading options for parallel processing
    #[command(flatten)]
    pub threading: ThreadingOptions,

    /// Compression options for output BAM
    #[command(flatten)]
    pub compression: CompressionOptions,

    /// Scheduler and pipeline options
    #[command(flatten)]
    pub scheduler_opts: SchedulerOptions,

    /// Queue memory options.
    #[command(flatten)]
    pub queue_memory: QueueMemoryOptions,
}

impl Command for MarkDuplicates {
    /// Execute the tool. After reader-free pre-flight validation, this always
    /// dispatches to `execute_chain` — the declarative chain builder is the
    /// only execution path.
    fn execute(&self, command_line: &str) -> Result<()> {
        // Reject two outputs resolving to one destination before any writer opens.
        let mut outputs: Vec<(&std::path::Path, &str)> =
            vec![(self.io.output.as_path(), "--output")];
        outputs.extend(self.opts.metrics_outputs().iter().map(|o| (o.path, o.standalone_flag)));
        crate::commands::common::reject_output_collisions(&outputs)?;

        // Flag combinations that cannot run (min-umi-length, --no-umi with paired,
        // --index-threshold always); shared with runall's dedup stage.
        self.opts.validate_combinations()?;

        // Validate the input exists (stdin paths are exempt).
        self.io.validate()?;

        // Run the dedup stage on the declarative chain builder — the only
        // execution path. Dispatch after the reader-free pre-flight validations
        // above (output collisions, strategy/min-umi combos, index-threshold,
        // input existence); `execute_chain` opens its own source and re-emits
        // the timer, banner (Starting/Input/Output/Strategy/Edits/etc.), and
        // threading log lines via `add_dedup`. One line the retired legacy
        // multi-thread engine logged and `add_dedup` does not is
        // `Scheduler: <strategy>` — the chain has no equivalent per-pipeline
        // scheduler-strategy diagnostic; this is a pre-existing chain gap
        // (already true of every other `--threads N` dedup run before this
        // change), not something this cutover newly drops.
        self.execute_chain(command_line)
    }
}

impl MarkDuplicates {
    /// Run the dedup stage on the declarative chain builder — the only
    /// execution path for `dedup`.
    ///
    /// The chain opens its own source, validates the template-coordinate sort
    /// order, injects `@PG`, assigns `MoleculeId`s deterministically, writes
    /// the output BAM, and writes the metrics / family-size histogram /
    /// duplication ladder via its finalize hook.
    fn execute_chain(&self, command_line: &str) -> Result<()> {
        use crate::pipeline::chains::{
            ChainSpec, SingleStageContext, Stage, StageOptionsBag, build_for,
        };

        // `add_dedup` re-emits the timer/banner/threading log lines but not the
        // CRC-verify status; emit it here so it is reported once. (dedup has no
        // memory-debug knobs, so unlike group there is no warn block to add here.)
        self.io.log_effective_check_crc();

        let stage_opts = StageOptionsBag { dedup: Some(self.opts.clone()), ..Default::default() };
        let ctx = SingleStageContext {
            io: &self.io,
            threading: &self.threading,
            compression: &self.compression,
            scheduler: &self.scheduler_opts,
            queue_memory: &self.queue_memory,
            command_line,
        };
        let spec = ChainSpec::single_stage(Stage::Dedup, stage_opts, &ctx);
        build_for(spec)?.run()
    }
}

//////////////////////////////////////////////////////////////////////////////
// Metrics writing
//////////////////////////////////////////////////////////////////////////////

/// Writes one metrics row per library observed in `per_library`, followed by a
/// final "All Reads" row summing across every library.
///
/// Row order is deterministic: named libraries first (alphabetical), then the
/// idx-0 "Unknown Library" catch-all (a sentinel, grouped after the real
/// libraries), then the "All Reads" total last.
///
/// Single-library inputs still get two rows (the one library, then "All
/// Reads") rather than collapsing to a single row: this keeps the output
/// shape uniform regardless of how many libraries the input actually has, so
/// downstream readers never need to special-case the single-library count.
///
/// The aggregate "All Reads" row leaves `estimated_library_size` empty whenever
/// it spans more than one library: a Lander-Waterman estimate is only meaningful
/// within a single library, so a value pooled across distinct libraries would be
/// misleading. This matches dupblaster, which never estimates library size across
/// libraries; the per-library rows carry the meaningful estimates.
pub(crate) fn write_dedup_metrics(
    per_library: &AHashMap<u16, DedupCounts>,
    total: &DedupCounts,
    library_index: &LibraryIndex,
    sample: &str,
    path: &PathBuf,
) -> Result<()> {
    let mut ordered: Vec<(u16, &DedupCounts)> =
        per_library.iter().map(|(&idx, counts)| (idx, counts)).collect();
    // Named libraries sort alphabetically; the idx-0 "Unknown Library" catch-all
    // sorts after them (`false` before `true`), so it lands just before the
    // "All Reads" total appended below.
    ordered.sort_by(|a, b| {
        (a.0 == 0).cmp(&(b.0 == 0)).then_with(|| {
            library_display_name(a.0, library_index).cmp(&library_display_name(b.0, library_index))
        })
    });
    let mut rows: Vec<DeduplicationMetrics> = ordered
        .into_iter()
        .map(|(idx, counts)| {
            to_deduplication_metrics(
                sample.to_string(),
                library_display_name(idx, library_index),
                counts,
            )
        })
        .collect();

    let mut total_row =
        to_deduplication_metrics(sample.to_string(), "All Reads".to_string(), total);
    if per_library.len() > 1 {
        total_row.estimated_library_size = None;
    }
    rows.push(total_row);

    write_metrics(path, &rows, "dedup")
}

pub(crate) fn write_family_size_histogram(
    family_sizes: &AHashMap<usize, u64>,
    path: &PathBuf,
) -> Result<()> {
    let metrics = FamilySizeMetrics::from_size_counts(family_sizes.iter().map(|(&s, &c)| (s, c)));
    write_metrics(path, &metrics, "family size histogram")
}

/// Log the "Filtered out N templates before marking" diagnostic, if any were
/// rejected. Called by the chain's `DedupMetricsFinalizeHook`.
///
/// `--metrics` is optional, so this must not be the only channel reporting
/// dropped templates: a run that filters everything otherwise logs a bare
/// "0 templates" and is indistinguishable from empty input. Reasons are named
/// by their column suffix so the log points at the metrics column.
pub(crate) fn log_filtered_templates(filter_counts: &TemplateFilterCounts) {
    let filtered = filter_counts.total_rejected_templates();
    if filtered > 0 {
        let reasons: Vec<String> = TemplateFilterReason::ALL
            .into_iter()
            .filter_map(|reason| {
                let count = filter_counts.rejected_templates(reason);
                (count > 0).then(|| format!("{count} {}", reason.column_suffix()))
            })
            .collect();
        info!("Filtered out {filtered} templates before marking: {}", reasons.join(", "));
    }
}

/// Logs the templates `--include-unmapped` and `--include-invalid-umis` emitted untouched,
/// listing only the non-zero reasons, named like the `passthrough_*` metrics columns (the
/// pass-through counterpart of [`log_filtered_templates`]).
pub(crate) fn log_passthrough_templates(counts: &DedupCounts) {
    use TemplateFilterReason as Reason;
    let passthroughs = counts.passthrough_templates();
    if passthroughs > 0 {
        let reasons: Vec<String> = [
            (Reason::Unmapped, counts.passthrough_unmapped),
            (Reason::MissingUmi, counts.passthrough_missing_umi),
            (Reason::NsInUmi, counts.passthrough_ns_in_umi),
            (Reason::UmiTooShort, counts.passthrough_umi_too_short),
        ]
        .into_iter()
        .filter(|&(_, count)| count > 0)
        .map(|(reason, count)| format!("{count} {}", reason.column_suffix()))
        .collect();
        info!("Passed through {passthroughs} templates untouched: {}", reasons.join(", "));
    }
}

/// Writes the `--duplication-ladder` TSV: one row per (library, snapshot),
/// sorted deterministically by library name then ascending `templates_seen`.
pub(crate) fn write_duplication_ladder(
    recorder: &DuplicationLadderRecorder,
    library_index: &LibraryIndex,
    path: &PathBuf,
) -> Result<()> {
    let mut rows: Vec<DuplicationLadderMetrics> = recorder
        .rows
        .iter()
        .map(|&(idx, templates_seen, duplicate_templates, window_templates, window_duplicates)| {
            DuplicationLadderMetrics::new(
                library_display_name(idx, library_index),
                templates_seen,
                duplicate_templates,
                window_templates,
                window_duplicates,
            )
        })
        .collect();
    rows.sort_by(|a, b| a.library.cmp(&b.library).then(a.templates_seen.cmp(&b.templates_seen)));

    write_metrics(path, &rows, "duplication ladder")
}

//////////////////////////////////////////////////////////////////////////////
// Tests
//////////////////////////////////////////////////////////////////////////////

/// Alias for [`CollectedDedupCounts`] under the name the chain finalize hooks
/// (`DedupFinalizeHook`, `DedupMetricsFinalizeHook`) use for their per-thread accumulator slots.
pub(crate) use self::CollectedDedupCounts as CollectedDedupMetrics;

/// A batch of `ProcessedDedupGroup`s carrying a monotonic ordinal so the
/// downstream `mi_assign` + `serialize` steps preserve input order. Same
/// shape as `BatchedProcessedPositionGroups` (used by group); see
/// `pipeline::steps::group::position` for the rationale.
pub struct BatchedProcessedDedupGroups {
    pub batch_serial: u64,
    pub groups: Vec<ProcessedDedupGroup>,
}

// ==== impls ported from feat-runall for the chain builder (R2) ====
impl crate::pipeline::core::item::HeapSize for BatchedProcessedDedupGroups {
    fn heap_size(&self) -> usize {
        self.groups.iter().map(MemoryEstimate::estimate_heap_size).sum::<usize>()
            + self.groups.capacity() * std::mem::size_of::<ProcessedDedupGroup>()
    }
}

impl crate::pipeline::core::item::Ordered for BatchedProcessedDedupGroups {
    fn ordinal(&self) -> u64 {
        self.batch_serial
    }
}

#[cfg(test)]
mod tests {

    /// The words of a group's counts, which a spill writes, give back every field in its place:
    /// each of the fields is set to a value of its own, filter counts included.
    #[test]
    fn dedup_counts_round_trip_through_words() {
        let filter_words: [u64; fgumi_metrics::TemplateFilterCounts::WORDS] =
            std::array::from_fn(|i| 101 + i as u64);
        let counts = DedupCounts {
            total_templates: 1,
            duplicate_templates: 2,
            unique_templates: 3,
            total_reads: 4,
            duplicate_reads: 5,
            unique_reads: 6,
            secondary_reads: 7,
            supplementary_reads: 8,
            missing_tc_tag: 9,
            filter_counts: fgumi_metrics::TemplateFilterCounts::from_words(filter_words),
            passthrough_unmapped: 10,
            passthrough_missing_umi: 11,
            passthrough_ns_in_umi: 12,
            passthrough_umi_too_short: 13,
            mapped_pair_reads: 14,
            duplicate_pair_reads: 15,
            mapped_orphans: 16,
            duplicate_orphans: 17,
            unmapped_pairs: 18,
            unmapped_orphans: 19,
            unmated_templates: 20,
            too_long_to_correct: 21,
        };
        let words = counts.to_words();
        let mut distinct = words.to_vec();
        distinct.sort_unstable();
        distinct.dedup();
        assert_eq!(distinct.len(), DedupCounts::WORDS, "every word is its own field's");
        assert_eq!(format!("{:?}", DedupCounts::from_words(&words)), format!("{counts:?}"));
    }
    /// `metrics_outputs` lists each set output with its standalone and runall
    /// flag, in a fixed order, and omits the unset ones.
    #[rstest::rstest]
    #[case::all(
        &["--metrics", "m.txt", "--family-size-histogram", "h.txt", "--duplication-ladder", "l.txt"],
        &[
            ("m.txt", "--metrics", "--dedup::metrics"),
            ("h.txt", "--family-size-histogram", "--dedup::family-size-histogram"),
            ("l.txt", "--duplication-ladder", "--dedup::duplication-ladder"),
        ]
    )]
    #[case::ladder_only(
        &["--duplication-ladder", "l.txt"],
        &[("l.txt", "--duplication-ladder", "--dedup::duplication-ladder")]
    )]
    #[case::none(&[], &[])]
    fn metrics_outputs_lists_the_set_outputs(
        #[case] flags: &[&str],
        #[case] expected: &[(&str, &str, &str)],
    ) {
        use clap::Parser as _;
        let cmd = MarkDuplicates::try_parse_from(
            ["dedup", "-i", "in.bam", "-o", "out.bam"].into_iter().chain(flags.iter().copied()),
        )
        .unwrap();
        let got: Vec<(&str, &str, &str)> = cmd
            .opts
            .metrics_outputs()
            .iter()
            .map(|o| (o.path.to_str().unwrap(), o.standalone_flag, o.runall_flag))
            .collect();
        assert_eq!(got, expected);
    }

    use super::*;
    use crate::template_filter::filter_template;
    use crate::umi::IdentityUmiAssigner;

    /// `--min-map-q` defaults to 0 (no mapping-quality filter) when absent.
    #[rstest]
    #[case::absent_defaults_to_zero(&[], 0)]
    #[case::explicit_value(&["--min-map-q", "30"], 30)]
    fn min_map_q_defaults_to_zero(#[case] extra: &[&str], #[case] expected: u8) {
        use clap::Parser;
        let mut args = vec!["dedup", "-i", "in.bam", "-o", "out.bam"];
        args.extend_from_slice(extra);
        let cmd = MarkDuplicates::try_parse_from(args).expect("parses");

        assert_eq!(cmd.opts.min_map_q, expected);
    }

    /// `--no-half-mapped-join` opts out of marking half-mapped copies, which is the default; there
    /// is no `--half-mapped` option, so one is rejected as unknown.
    #[rstest]
    #[case::absent(&[], Some(HalfMappedMode::Join))]
    #[case::bare(&["--no-half-mapped-join"], Some(HalfMappedMode::Separate))]
    #[case::explicit_true(&["--no-half-mapped-join=true"], Some(HalfMappedMode::Separate))]
    #[case::explicit_false(&["--no-half-mapped-join=false"], Some(HalfMappedMode::Join))]
    #[case::half_mapped_join_rejected(&["--half-mapped", "join"], None)]
    #[case::half_mapped_separate_rejected(&["--half-mapped", "separate"], None)]
    fn no_half_mapped_join_flag(#[case] extra: &[&str], #[case] expected: Option<HalfMappedMode>) {
        use clap::Parser;
        let mut args = vec!["dedup", "-i", "in.bam", "-o", "out.bam"];
        args.extend_from_slice(extra);
        match (MarkDuplicates::try_parse_from(args), expected) {
            (Ok(cmd), Some(mode)) => assert_eq!(cmd.opts.half_mapped_mode(), mode),
            (Err(err), None) => {
                assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument, "{err}");
            }
            (result, _) => panic!("unexpected parse result for {extra:?}: {result:?}"),
        }
    }
    /// `runall`'s `--dedup::no-half-mapped-join` reaches the dedup options it builds, and its
    /// absence leaves the join on.
    #[rstest]
    #[case::absent(&[], HalfMappedMode::Join)]
    #[case::bare(&["--dedup::no-half-mapped-join"], HalfMappedMode::Separate)]
    #[case::explicit_false(&["--dedup::no-half-mapped-join=false"], HalfMappedMode::Join)]
    fn runall_no_half_mapped_join_flag(#[case] extra: &[&str], #[case] expected: HalfMappedMode) {
        use clap::Parser;
        #[derive(clap::Parser)]
        struct PrefixedDedup {
            #[command(flatten)]
            opts: MultiDedupOptions,
        }
        let opts = PrefixedDedup::try_parse_from(std::iter::once("x").chain(extra.iter().copied()))
            .expect("parses")
            .opts
            .validate()
            .expect("valid");
        assert_eq!(opts.half_mapped_mode(), expected);
    }
    use crate::umi::truncate_umis;
    use fgumi_raw_bam::{RawRecord, SamBuilder as RawSamBuilder, flags, testutil::encode_op};
    use rstest::rstest;

    // Helper to create a simple template for testing
    fn create_test_template(name: &str, qualities: &[u8]) -> Template {
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGT")
            .qualities(qualities)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT);
        Template::from_records(vec![b.build()]).expect("test template construction should not fail")
    }

    /// Picard/HTSJDK `SUM_OF_BASE_QUALITIES` (`DuplicateScoringStrategy.getSumOfBaseQualities`):
    /// each base quality strictly below 15 is excluded; 15 and above are summed at full value.
    #[rstest]
    #[case::all_above_threshold(&[20, 20, 20, 20], 80)] // 4 * 20
    #[case::all_below_threshold(&[10, 10, 10, 10], 0)] // every q < 15 excluded
    #[case::threshold_boundary(&[14, 15, 16, 40], 71)] // 14 excluded; 15 + 16 + 40
    fn test_score_template_single(#[case] qualities: &[u8], #[case] expected: i64) {
        let template = create_test_template("q1", qualities);
        assert_eq!(score_template(&template), expected);
    }

    /// Creates a paired-end test template with R1 and R2.
    fn create_paired_test_template(
        name: &str,
        r1_qualities: &[u8],
        r2_qualities: &[u8],
    ) -> Template {
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGT")
                .qualities(r1_qualities)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"TGCA")
                .qualities(r2_qualities)
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.build()
        };
        Template::from_records(vec![r1, r2]).expect("test template construction should not fail")
    }

    /// Both R1 and R2 contribute to a paired template's score, applying the same
    /// Picard `>= 15` per-base rule across both mates.
    #[rstest]
    #[case::both_below_threshold(&[10, 10, 10, 10], &[10, 10, 10, 10], 0)]
    #[case::both_high_quality(&[40, 40, 40, 40], &[40, 40, 40, 40], 320)] // 160 + 160, no cap
    #[case::asymmetric_r1_excluded(&[5, 5, 5, 5], &[15, 15, 15, 15], 60)] // R1 all < 15; R2 4*15
    #[case::mixed_threshold(&[10, 20, 5, 30], &[8, 12, 25, 3], 75)] // R1 20+30; R2 25
    fn test_score_template_paired(
        #[case] r1_qualities: &[u8],
        #[case] r2_qualities: &[u8],
        #[case] expected: i64,
    ) {
        let template = create_paired_test_template("q1", r1_qualities, r2_qualities);
        assert_eq!(score_template(&template), expected);
    }

    #[test]
    fn test_duplicate_rate_calculation() {
        let metrics =
            DedupCounts { total_templates: 100, duplicate_templates: 25, ..Default::default() };
        assert!((metrics.duplicate_rate() - 0.25).abs() < 0.001);
    }

    #[test]
    fn test_duplicate_rate_zero_templates() {
        let metrics = DedupCounts::default();
        assert!((metrics.duplicate_rate() - 0.0).abs() < f64::EPSILON);
    }

    #[test]
    fn test_metrics_merge() {
        let mut m1 =
            DedupCounts { total_templates: 10, duplicate_templates: 2, ..Default::default() };

        let m2 = DedupCounts { total_templates: 20, duplicate_templates: 5, ..Default::default() };

        m1.merge(&m2);
        assert_eq!(m1.total_templates, 30);
        assert_eq!(m1.duplicate_templates, 7);
    }

    // ========================================================================
    // mark_duplicates_in_family tests (fast path coverage)
    // ========================================================================

    /// Helper to check if a template is marked as duplicate
    fn is_duplicate(template: &Template) -> bool {
        template.records.iter().any(|r| (r.flags() & DUPLICATE_FLAG) != 0)
    }

    #[test]
    fn test_mark_duplicates_empty_family() {
        let mut metrics = DedupCounts::default();
        let mut templates: Vec<&mut Template> = vec![];
        mark_duplicates_in_family(&mut templates, &mut metrics);
        assert_eq!(metrics.unique_templates, 0);
        assert_eq!(metrics.duplicate_templates, 0);
    }

    #[test]
    fn test_mark_duplicates_single_template() {
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[30, 30, 30, 30]);
        let mut templates: Vec<&mut Template> = vec![&mut t1];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 0);
        assert!(!is_duplicate(&t1));
    }

    #[test]
    fn test_mark_duplicates_size_2_first_higher() {
        // Fast path for size 2: first template has higher score
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[15, 15, 15, 15]); // Score: 60
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0 (all q < 15)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 1);
        assert!(!is_duplicate(&t1)); // Higher score, not duplicate
        assert!(is_duplicate(&t2)); // Lower score, is duplicate
    }

    #[test]
    fn test_mark_duplicates_size_2_second_higher() {
        // Fast path for size 2: second template has higher score
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[5, 5, 5, 5]); // Score: 0 (all q < 15)
        let mut t2 = create_test_template("q2", &[15, 15, 15, 15]); // Score: 60
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 1);
        assert!(is_duplicate(&t1)); // Lower score, is duplicate
        assert!(!is_duplicate(&t2)); // Higher score, not duplicate
    }

    #[test]
    fn test_mark_duplicates_size_3_first_highest() {
        // Fast path for size 3: first template has highest score
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[15, 15, 15, 15]); // Score: 60
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0 (all q < 15)
        let mut t3 = create_test_template("q3", &[5, 5, 5, 5]); // Score: 0 (all q < 15)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 2);
        assert!(!is_duplicate(&t1)); // Highest score
        assert!(is_duplicate(&t2));
        assert!(is_duplicate(&t3));
    }

    #[test]
    fn test_mark_duplicates_size_3_second_highest() {
        // Fast path for size 3: second template has highest score
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[5, 5, 5, 5]); // Score: 0 (all q < 15)
        let mut t2 = create_test_template("q2", &[15, 15, 15, 15]); // Score: 60
        let mut t3 = create_test_template("q3", &[10, 10, 10, 10]); // Score: 0 (all q < 15)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 2);
        assert!(is_duplicate(&t1));
        assert!(!is_duplicate(&t2)); // Highest score
        assert!(is_duplicate(&t3));
    }

    #[test]
    fn test_mark_duplicates_size_3_third_highest() {
        // Fast path for size 3: third template has highest score
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[5, 5, 5, 5]); // Score: 0 (all q < 15)
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0 (all q < 15)
        let mut t3 = create_test_template("q3", &[15, 15, 15, 15]); // Score: 60
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 2);
        assert!(is_duplicate(&t1));
        assert!(is_duplicate(&t2));
        assert!(!is_duplicate(&t3)); // Highest score
    }

    #[test]
    fn test_mark_duplicates_size_4_general_case() {
        // General case for size 4+: uses Vec and sort
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[5, 5, 5, 5]); // Score: 0 (all q < 15)
        let mut t2 = create_test_template("q2", &[15, 15, 15, 15]); // Score: 60 (highest)
        let mut t3 = create_test_template("q3", &[10, 10, 10, 10]); // Score: 0 (all q < 15)
        let mut t4 = create_test_template("q4", &[8, 8, 8, 8]); // Score: 0 (all q < 15)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3, &mut t4];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 3);
        assert!(is_duplicate(&t1));
        assert!(!is_duplicate(&t2)); // Highest score
        assert!(is_duplicate(&t3));
        assert!(is_duplicate(&t4));
    }

    #[test]
    fn test_mark_duplicates_counts_duplicate_reads() {
        // Verify duplicate_reads metric is incremented for each read in duplicate templates
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[15, 15, 15, 15]); // Score: 60 (1 read)
        let mut t2 = create_test_template("q2", &[5, 5, 5, 5]); // Score: 0 (all q < 15; 1 read)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.duplicate_reads, 1); // One read from t2
    }

    // ========================================================================
    // Tie-breaking tests - verify deterministic behavior when scores are equal
    // ========================================================================

    #[test]
    fn test_mark_duplicates_tie_breaking_size_2() {
        // When scores are equal, first template should be kept (deterministic)
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[10, 10, 10, 10]); // Score: 0 (all < 15)
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0 (tie)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 1);
        // First template wins tie (s0 >= s1)
        assert!(!is_duplicate(&t1));
        assert!(is_duplicate(&t2));
    }

    #[test]
    fn test_mark_duplicates_tie_breaking_size_3_all_equal() {
        // All three have equal scores - first template should be kept
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[10, 10, 10, 10]); // Score: 0 (all < 15)
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0
        let mut t3 = create_test_template("q3", &[10, 10, 10, 10]); // Score: 0
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 2);
        // First template wins tie (s0 >= s1 && s0 >= s2)
        assert!(!is_duplicate(&t1));
        assert!(is_duplicate(&t2));
        assert!(is_duplicate(&t3));
    }

    #[test]
    fn test_mark_duplicates_tie_breaking_size_3_second_and_third_tie() {
        // First is lower, second and third tie - second should win
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[10, 10, 10, 10]); // Score: 0 (all < 15)
        let mut t2 = create_test_template("q2", &[20, 20, 20, 20]); // Score: 80
        let mut t3 = create_test_template("q3", &[20, 20, 20, 20]); // Score: 80 (tie with t2)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 2);
        // Second template wins tie (s1 >= s0 && s1 >= s2)
        assert!(is_duplicate(&t1));
        assert!(!is_duplicate(&t2));
        assert!(is_duplicate(&t3));
    }

    #[test]
    fn test_mark_duplicates_tie_breaking_size_4_all_equal() {
        // All four have equal scores - first template should be kept
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[10, 10, 10, 10]); // Score: 0 (all < 15)
        let mut t2 = create_test_template("q2", &[10, 10, 10, 10]); // Score: 0
        let mut t3 = create_test_template("q3", &[10, 10, 10, 10]); // Score: 0
        let mut t4 = create_test_template("q4", &[10, 10, 10, 10]); // Score: 0
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3, &mut t4];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 3);
        // First template wins tie (stable sort preserves order)
        assert!(!is_duplicate(&t1));
        assert!(is_duplicate(&t2));
        assert!(is_duplicate(&t3));
        assert!(is_duplicate(&t4));
    }

    #[test]
    fn test_mark_duplicates_tie_breaking_size_4_partial_tie() {
        // Third and fourth tie for highest - third should win
        let mut metrics = DedupCounts::default();
        let mut t1 = create_test_template("q1", &[10, 10, 10, 10]); // Score: 0 (all < 15)
        let mut t2 = create_test_template("q2", &[16, 16, 16, 16]); // Score: 64
        let mut t3 = create_test_template("q3", &[20, 20, 20, 20]); // Score: 80
        let mut t4 = create_test_template("q4", &[20, 20, 20, 20]); // Score: 80 (tie with t3)
        let mut templates: Vec<&mut Template> = vec![&mut t1, &mut t2, &mut t3, &mut t4];
        mark_duplicates_in_family(&mut templates, &mut metrics);

        assert_eq!(metrics.unique_templates, 1);
        assert_eq!(metrics.duplicate_templates, 3);
        // Third template wins tie (stable sort preserves order)
        assert!(is_duplicate(&t1));
        assert!(is_duplicate(&t2));
        assert!(!is_duplicate(&t3));
        assert!(is_duplicate(&t4));
    }

    // ========================================================================
    // filter_template tests
    // ========================================================================

    fn default_filter_config() -> TemplateFilterConfig {
        TemplateFilterConfig { min_mapq: 20, ..Default::default() }
    }

    /// Settings that deduplicate by identical `RX` UMIs with `filter_config` and `passthrough`.
    fn identity_settings(
        filter_config: TemplateFilterConfig,
        passthrough: DedupPassthrough,
    ) -> DedupSettings {
        DedupSettings {
            filter_config,
            strategy: Strategy::Identity,
            edits: 0,
            index_threshold: IndexThreshold::default(),
            assigner_pool: fgumi_umi::AssignerPool::new(1),
            raw_tag: SamTag::RX,
            min_umi_length: None,
            no_umi: false,
            passthrough,
        }
    }

    /// Helper to create a mapped template with UMI tag
    fn create_mapped_template_with_umi(name: &str, umi: &str, mapq: u8) -> Template {
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(mapq)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT);
        b.add_string_tag(SamTag::RX, umi.as_bytes());
        let record = b.build();
        Template::from_records(vec![record]).expect("test template construction should not fail")
    }

    #[test]
    fn test_filter_template_accepts_valid_template() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACGTACGT", 30);

        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    // ========================================================================
    // template_is_unmapped_passthrough tests (--include-unmapped)
    // ========================================================================

    /// Build a single-read template, OR-ing `extra_flags` into the base flags so a
    /// caller can set (or omit) `flags::UNMAPPED`.
    fn create_single_read_template(name: &str, extra_flags: u16) -> Template {
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | extra_flags);
        Template::from_records(vec![b.build()]).expect("test template construction should not fail")
    }

    /// Build a paired template, setting each mate's `UNMAPPED` bit per the args.
    fn create_paired_mapping_template(
        name: &str,
        r1_unmapped: bool,
        r2_unmapped: bool,
    ) -> Template {
        let build = |seq: &[u8], segment_flag: u16, unmapped: bool| {
            let mut base = flags::PAIRED | segment_flag;
            if unmapped {
                base |= flags::UNMAPPED;
            }
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes()).sequence(seq).qualities(&[30, 30, 30, 30]).flags(base);
            b.build()
        };
        let r1 = build(b"ACGT", flags::FIRST_SEGMENT, r1_unmapped);
        let r2 = build(b"TGCA", flags::LAST_SEGMENT, r2_unmapped);
        Template::from_records(vec![r1, r2]).expect("test template construction should not fail")
    }

    /// A paired template is a pass-through candidate only when *both* mates are
    /// unmapped; any mapped read gives it a coordinate and excludes it.
    #[rstest]
    #[case::both_unmapped(true, true, true)]
    #[case::r1_mapped_r2_unmapped(false, true, false)]
    #[case::r1_unmapped_r2_mapped(true, false, false)]
    #[case::both_mapped(false, false, false)]
    fn test_unmapped_passthrough_paired(
        #[case] r1_unmapped: bool,
        #[case] r2_unmapped: bool,
        #[case] expected: bool,
    ) {
        let template = create_paired_mapping_template("q1", r1_unmapped, r2_unmapped);
        assert_eq!(template_is_unmapped_passthrough(&template), expected);
    }

    /// A single-read template passes through only when its one read is unmapped.
    #[rstest]
    #[case::unmapped(flags::UNMAPPED, true)]
    #[case::mapped(0, false)]
    fn test_unmapped_passthrough_single(#[case] extra_flags: u16, #[case] expected: bool) {
        let template = create_single_read_template("q1", extra_flags);
        assert_eq!(template_is_unmapped_passthrough(&template), expected);
    }

    // ========================================================================
    // route_candidate tests (--include-invalid-umis)
    // ========================================================================

    /// The UMI reason `route_candidate` passes `template` through for with
    /// `--include-invalid-umis` set; `None` when it is accepted or rejected instead.
    fn invalid_umi_passthrough_reason(
        template: &Template,
        config: &TemplateFilterConfig,
    ) -> Option<TemplateFilterReason> {
        match route_candidate(
            template,
            config,
            DedupPassthrough { include_unmapped: false, include_invalid_umis: true },
        ) {
            CandidateRoute::InvalidUmiPassthrough(reason) => Some(reason),
            CandidateRoute::Accepted(_) | CandidateRoute::Rejected(..) => None,
        }
    }

    /// Build a mapped primary read for `segment_flag`, OR-ing in `extra_flags`, with an
    /// optional `RX` UMI (`None` omits the tag) and an optional mate `MQ` tag.
    fn invalid_umi_read(
        segment_flag: u16,
        extra_flags: u16,
        mapq: u8,
        umi: Option<&[u8]>,
        mate_mq: Option<i32>,
    ) -> RawRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(mapq)
            .flags(flags::PAIRED | segment_flag | extra_flags);
        if let Some(umi) = umi {
            b.add_string_tag(SamTag::RX, umi);
        }
        if let Some(mq) = mate_mq {
            b.add_int_tag(*SamTag::MQ, mq);
        }
        b.build()
    }

    /// A single-read template is passed through only when the filter rejects it solely
    /// for its UMI, and the predicate names that UMI reason. Any other rejection — mapping
    /// quality, QC-fail, unmapped — wins, and `--no-umi` disables the UMI checks, so nothing
    /// is passed through for a UMI reason.
    #[rstest]
    #[case::valid_umi(Some(&b"ACGTACGT"[..]), 30, 0, None, false, None)]
    #[case::n_in_umi(Some(&b"ACNTACGT"[..]), 30, 0, None, false, Some(TemplateFilterReason::NsInUmi))]
    #[case::lowercase_n_in_umi(Some(&b"ACnTACGT"[..]), 30, 0, None, false, Some(TemplateFilterReason::NsInUmi))]
    #[case::missing_umi(None, 30, 0, None, false, Some(TemplateFilterReason::MissingUmi))]
    #[case::umi_too_short(Some(&b"ACGT"[..]), 30, 0, Some(8), false, Some(TemplateFilterReason::UmiTooShort))]
    #[case::umi_long_enough(Some(&b"ACGTACGT"[..]), 30, 0, Some(8), false, None)]
    #[case::n_in_umi_and_low_mapq(Some(&b"ACNTACGT"[..]), 10, 0, None, false, None)]
    #[case::missing_umi_and_qc_fail(None, 30, flags::QC_FAIL, None, false, None)]
    #[case::missing_umi_and_unmapped(None, 0, flags::UNMAPPED | flags::MATE_UNMAPPED, None, false, None)]
    #[case::no_umi_mode(None, 30, 0, None, true, None)]
    fn test_invalid_umi_passthrough_single(
        #[case] umi: Option<&[u8]>,
        #[case] mapq: u8,
        #[case] extra_flags: u16,
        #[case] min_umi_length: Option<usize>,
        #[case] no_umi: bool,
        #[case] expected: Option<TemplateFilterReason>,
    ) {
        let read = invalid_umi_read(
            flags::FIRST_SEGMENT,
            flags::MATE_UNMAPPED | extra_flags,
            mapq,
            umi,
            None,
        );
        let template =
            Template::from_records(vec![read]).expect("test template construction should not fail");
        let config = TemplateFilterConfig { min_umi_length, no_umi, ..default_filter_config() };
        assert_eq!(invalid_umi_passthrough_reason(&template, &config), expected);
    }

    /// In a pair, the filter returns at the first failing check, so R1's bad UMI can be
    /// reported before R2's low mate `MQ` is ever looked at. The predicate must still see
    /// the `MQ` failure and refuse the pass-through, while a pair whose only problem is
    /// a UMI is passed through under the first UMI reason the filter reaches.
    #[rstest]
    #[case::r2_n_in_umi(Some(&b"ACGTACGT"[..]), Some(&b"ACGNACGT"[..]), None, Some(TemplateFilterReason::NsInUmi))]
    #[case::r1_missing_umi(None, Some(&b"ACGTACGT"[..]), None, Some(TemplateFilterReason::MissingUmi))]
    #[case::r1_missing_umi_r2_n_in_umi(None, Some(&b"ACGNACGT"[..]), None, Some(TemplateFilterReason::MissingUmi))]
    #[case::r1_n_in_umi_r2_low_mate_mq(Some(&b"ACNTACGT"[..]), Some(&b"ACGTACGT"[..]), Some(5), None)]
    #[case::both_valid(Some(&b"ACGTACGT"[..]), Some(&b"ACGTACGT"[..]), None, None)]
    fn test_invalid_umi_passthrough_paired(
        #[case] r1_umi: Option<&[u8]>,
        #[case] r2_umi: Option<&[u8]>,
        #[case] r2_mate_mq: Option<i32>,
        #[case] expected: Option<TemplateFilterReason>,
    ) {
        let r1 = invalid_umi_read(flags::FIRST_SEGMENT, 0, 30, r1_umi, Some(30));
        let r2 = invalid_umi_read(flags::LAST_SEGMENT, 0, 30, r2_umi, r2_mate_mq.or(Some(30)));
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        assert_eq!(invalid_umi_passthrough_reason(&template, &default_filter_config()), expected);
    }

    /// A truncated record fails the filter with UMI checks on or off, so it is never
    /// passed through by `--include-invalid-umis` and is still dropped as malformed.
    #[test]
    fn test_invalid_umi_passthrough_rejects_truncated() {
        let r1 = invalid_umi_read(flags::FIRST_SEGMENT, flags::MATE_UNMAPPED, 30, None, None);
        let truncated_r2 = RawRecord::from(vec![0u8; 16]); // < MIN_BAM_RECORD_LEN (32)
        let template = Template {
            records: vec![r1, truncated_r2],
            r1: Some((0, 1)),
            r2: Some((1, 2)),
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: None,
            r2_secondaries: None,
            mi: crate::umi::MoleculeId::None,
            cached_umi_position: None,
        };
        assert_eq!(invalid_umi_passthrough_reason(&template, &default_filter_config()), None);
    }

    /// Without `--include-invalid-umis` a UMI rejection is just a
    /// rejection, carrying its primary-read count, exactly as `filter_template` records it.
    #[test]
    fn test_route_candidate_without_flag_rejects_invalid_umi() {
        let read = invalid_umi_read(flags::FIRST_SEGMENT, flags::MATE_UNMAPPED, 30, None, None);
        let template =
            Template::from_records(vec![read]).expect("test template construction should not fail");
        assert_eq!(
            route_candidate(&template, &default_filter_config(), DedupPassthrough::default()),
            CandidateRoute::Rejected(TemplateFilterReason::MissingUmi, 1)
        );
    }

    /// A pair whose R1 carries two `MQ` tags on either side of `min_mapq` (`MQ:i:60` then
    /// `MQ:i:5`) ahead of a valid UMI, R2 a valid UMI and a passing `MQ`.
    fn duplicated_mq_pair() -> (RawRecord, RawRecord) {
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(30)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT);
        b.add_int_tag(*SamTag::MQ, 60);
        b.add_int_tag(*SamTag::MQ, 5);
        b.add_string_tag(SamTag::RX, b"ACGTACGT");
        let r1 = b.build();
        let r2 = invalid_umi_read(flags::LAST_SEGMENT, 0, 30, Some(b"ACGTACGT"), Some(30));
        (r1, r2)
    }

    /// Regression: with the UMI checks on, the aux scan keeps reading past R1's first `MQ`
    /// (it is still looking for the UMI) and reports the second, failing one; with them off
    /// (`no_umi`) it stops at the first, passing one, so a `no_umi` retry would accept a
    /// template the configured pass rejected for its mate mapping quality. A non-UMI
    /// rejection must never become a pass-through: it stays a `LowMateMappingQuality`
    /// rejection with or without the flag.
    #[test]
    fn test_route_candidate_duplicated_mq_is_rejected_not_passed_through() {
        let (r1, r2) = duplicated_mq_pair();
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        let config = TemplateFilterConfig { min_mapq: 10, ..default_filter_config() };
        let no_umi = TemplateFilterConfig { no_umi: true, ..config.clone() };
        assert!(check_template(&template, &no_umi).is_ok(), "fixture: a no_umi pass accepts");

        let expected = CandidateRoute::Rejected(TemplateFilterReason::LowMateMappingQuality, 2);
        assert_eq!(route_candidate(&template, &config, DedupPassthrough::default()), expected);
        assert_eq!(
            route_candidate(
                &template,
                &config,
                DedupPassthrough { include_unmapped: false, include_invalid_umis: true }
            ),
            expected
        );
    }

    /// Regression: R1 carries an N-containing UMI and a passing `MQ`; R2 carries `MQ:i:60`,
    /// `MQ:i:5`, then a valid UMI. The configured filter returns R1's UMI rejection before it
    /// reaches R2. The pass-through check must scan R2 exactly as the configured filter
    /// would (reading on to the failing `MQ:i:5` while it looks for the UMI), so the template
    /// fails mate-MQ and stays a rejection under the configured filter's UMI reason.
    #[test]
    fn test_route_candidate_relaxed_scan_sees_later_duplicated_mq() {
        let r1 = invalid_umi_read(flags::FIRST_SEGMENT, 0, 30, Some(b"ACNTACGT"), Some(30));
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(30)
            .flags(flags::PAIRED | flags::LAST_SEGMENT);
        b.add_int_tag(*SamTag::MQ, 60);
        b.add_int_tag(*SamTag::MQ, 5);
        b.add_string_tag(SamTag::RX, b"ACGTACGT");
        let r2 = b.build();
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        let config = TemplateFilterConfig { min_mapq: 10, ..default_filter_config() };

        assert_eq!(invalid_umi_passthrough_reason(&template, &config), None);
        assert_eq!(
            route_candidate(
                &template,
                &config,
                DedupPassthrough { include_unmapped: false, include_invalid_umis: true }
            ),
            CandidateRoute::Rejected(TemplateFilterReason::NsInUmi, 2)
        );
    }

    /// What `group` and `dedup` do with a half-mapped template whose mapped read's CIGAR runs
    /// past the end of its record (the join leaves the unmapped read without `MC`): its aux block
    /// reads as empty, so the filter rejects it as missing its UMI (`group`'s filter is
    /// `check_template`, and `dedup`'s default route); `dedup` with `--include-invalid-umis`
    /// counts it as malformed rather than passing it through. Never fatal, never emitted.
    #[rstest]
    #[case::group_and_dedup(DedupPassthrough::default(), TemplateFilterReason::MissingUmi)]
    #[case::dedup_include_invalid_umis(
        DedupPassthrough { include_unmapped: false, include_invalid_umis: true },
        TemplateFilterReason::MalformedRecord
    )]
    fn a_truncated_record_is_rejected_by_the_template_filter(
        #[case] passthrough: DedupPassthrough,
        #[case] expected_reason: TemplateFilterReason,
    ) {
        let mut mapped = invalid_umi_read(flags::FIRST_SEGMENT, 0, 30, Some(b"ACGTACGT"), Some(30));
        // `n_cigar_op`, the fixed field at bytes 12-13, past the record's end.
        mapped.as_mut_vec()[12..14].copy_from_slice(&100_u16.to_le_bytes());
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED);
        b.add_string_tag(SamTag::RX, b"ACGTACGT");
        let template = Template::from_records(vec![mapped, b.build()])
            .expect("test template construction should not fail");
        assert_eq!(
            check_template(&template, &default_filter_config()).map_err(|(reason, _)| reason),
            Err(TemplateFilterReason::MissingUmi)
        );
        assert_eq!(
            route_candidate(&template, &default_filter_config(), passthrough),
            CandidateRoute::Rejected(expected_reason, 2)
        );
    }

    /// End to end, the rule above: the grouper joins a half-mapped template whose mapped read's
    /// CIGAR runs past the end of its record to its unmapped read (in either order), and the group
    /// goes on to the template filter, which rejects it as for
    /// [`a_truncated_record_is_rejected_by_the_template_filter`]: `group`'s filter and `dedup`'s
    /// processing of the joined group, by default and with `--include-invalid-umis`.
    #[rstest]
    fn a_truncated_record_is_joined_then_rejected_by_the_template_filter(
        #[values(true, false)] unmapped_first: bool,
    ) {
        use crate::grouper::RecordPositionGrouper;
        use crate::read_info::LibraryIndex;
        use crate::template_filter::filter_template;
        use fgumi_bam_io::{DecodedRecord, Grouper, compute_group_key_from_raw};

        let decoded = |raw: RawRecord| {
            let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);
            DecodedRecord::from_raw_bytes(raw, key)
        };
        // The reads, joined by the grouper into one group.
        let join = || {
            let mut mapped = decoded(invalid_umi_read(
                flags::FIRST_SEGMENT,
                flags::MATE_UNMAPPED,
                30,
                Some(b"ACGTACGT"),
                None,
            ));
            // The key is computed from the record before: `n_cigar_op`, the fixed field at bytes
            // 12-13, past the record's end, as a corrupt record read from a file.
            mapped.raw_bytes_mut().as_mut_vec()[12..14].copy_from_slice(&100_u16.to_le_bytes());
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .mate_ref_id(0)
                .mate_pos(99)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED);
            b.add_string_tag(SamTag::RX, b"ACGTACGT");
            b.add_string_tag(SamTag::MC, b"4M");
            let unmapped = decoded(b.build());
            let records = if unmapped_first { [unmapped, mapped] } else { [mapped, unmapped] };
            let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
            let mut groups = Vec::new();
            for record in records {
                groups.extend(grouper.add_record(record).expect("a truncated CIGAR is no error"));
            }
            while let Some(group) = grouper.finish().expect("no error") {
                groups.push(group);
            }
            let [group] = <[RawPositionGroup; 1]>::try_from(groups).expect("one joined group");
            assert_eq!(group.records.len(), 2, "both reads in one group");
            group
        };

        // `group`'s filter.
        let templates = build_templates_from_records(join().records).expect("templates");
        let mut counts = fgumi_metrics::TemplateFilterCounts::new();
        assert!(templates.iter().all(|t| !filter_template(
            t,
            &default_filter_config(),
            &mut counts
        )));
        assert_eq!(counts.rejected_templates(TemplateFilterReason::MissingUmi), 1);

        // `dedup`'s processing, by default and with `--include-invalid-umis`.
        for (include_invalid_umis, reason) in [
            (false, TemplateFilterReason::MissingUmi),
            (true, TemplateFilterReason::MalformedRecord),
        ] {
            let processed = process_position_group(
                join(),
                &identity_settings(
                    default_filter_config(),
                    DedupPassthrough { include_unmapped: false, include_invalid_umis },
                ),
                &IdentityUmiAssigner::new(),
                HalfMappedMode::Separate,
            )
            .expect("not fatal")
            .pop()
            .expect("one processed group without the half-mapped join");
            assert!(processed.templates.is_empty(), "never emitted");
            let filter_counts = &processed.dedup_counts.filter_counts;
            assert_eq!(filter_counts.rejected_templates(reason), 1, "{include_invalid_umis}");
            assert_eq!(filter_counts.total_rejected_templates(), 1);
        }
    }

    /// A record whose header-declared `l_seq` overruns its stored bytes: it is at least
    /// `MIN_BAM_RECORD_LEN` long, so the minimum-length check passes, but its sequence and
    /// quality payloads do not fit. Its aux block reads as empty, so it has no UMI.
    fn overrunning_read(extra_flags: u16) -> RawRecord {
        let read = invalid_umi_read(
            flags::FIRST_SEGMENT,
            flags::MATE_UNMAPPED | extra_flags,
            30,
            None,
            None,
        );
        let mut bytes = read.as_ref().to_vec();
        bytes[16..20].copy_from_slice(&1000u32.to_le_bytes());
        RawRecord::from(bytes)
    }

    /// A record whose payload overruns its length must never be passed through by
    /// `--include-invalid-umis`: it is rejected as malformed instead. Without the flag the
    /// configured filter's reason is unchanged.
    #[test]
    fn test_route_candidate_overrunning_record_is_not_passed_through() {
        let template = Template::from_records(vec![overrunning_read(0)])
            .expect("test template construction should not fail");
        let config = default_filter_config();
        assert_eq!(
            route_candidate(&template, &config, DedupPassthrough::default()),
            CandidateRoute::Rejected(TemplateFilterReason::MissingUmi, 1)
        );
        assert_eq!(
            route_candidate(
                &template,
                &config,
                DedupPassthrough { include_unmapped: false, include_invalid_umis: true }
            ),
            CandidateRoute::Rejected(TemplateFilterReason::MalformedRecord, 1)
        );
    }

    /// The `--include-unmapped` pass-through applies the same payload check: an unmapped
    /// record whose payload overruns its length is left to the filter, never emitted, and
    /// is counted as malformed rather than unmapped when the flag would have emitted it.
    #[rstest]
    #[case::default(false, TemplateFilterReason::Unmapped)]
    #[case::include_unmapped(true, TemplateFilterReason::MalformedRecord)]
    fn test_unmapped_passthrough_rejects_overrunning_record(
        #[case] include_unmapped: bool,
        #[case] expected_reason: TemplateFilterReason,
    ) {
        let template = Template::from_records(vec![overrunning_read(flags::UNMAPPED)])
            .expect("test template construction should not fail");
        assert!(!template_is_unmapped_passthrough(&template));
        let passthrough = DedupPassthrough { include_unmapped, include_invalid_umis: false };
        assert_eq!(
            route_candidate(&template, &default_filter_config(), passthrough),
            CandidateRoute::Rejected(expected_reason, 1)
        );
    }

    /// The same duplicated-`MQ` pair through `process_position_group`: it must not panic,
    /// and must be counted as `filtered_low_mate_mapping_quality` and not emitted, exactly
    /// as without `--include-invalid-umis`.
    #[rstest]
    #[case::default(false)]
    #[case::include_invalid_umis(true)]
    fn test_process_position_group_duplicated_mq_is_filtered(#[case] include_invalid_umis: bool) {
        use fgumi_bam_io::{DecodedRecord, GroupKey};

        let (r1, r2) = duplicated_mq_pair();
        let group = RawPositionGroup {
            group_key: GroupKey::default(),
            records: vec![
                DecodedRecord::from_raw_bytes(r1, GroupKey::default()),
                DecodedRecord::from_raw_bytes(r2, GroupKey::default()),
            ],
        };
        let filter_config = TemplateFilterConfig { min_mapq: 10, ..default_filter_config() };
        let processed = process_position_group(
            group,
            &identity_settings(
                filter_config,
                DedupPassthrough { include_unmapped: false, include_invalid_umis },
            ),
            &IdentityUmiAssigner::new(),
            HalfMappedMode::Separate,
        )
        .expect("process_position_group should succeed")
        .pop()
        .expect("one processed group without the half-mapped join");

        let counts = &processed.dedup_counts;
        assert!(processed.templates.is_empty(), "the template must be dropped");
        assert_eq!(
            counts.filter_counts.rejected_templates(TemplateFilterReason::LowMateMappingQuality),
            1
        );
        assert_eq!(counts.filter_counts.total_rejected_templates(), 1);
        assert_eq!(counts.passthrough_templates(), 0);
        assert_eq!(counts.total_templates, 0);
    }

    // ========================================================================
    // count_template_pair_orphan tests (#804 pair/orphan breakdown)
    // ========================================================================

    /// Build a single-primary-read template whose read carries exactly `flags`.
    /// The pair/orphan pass classifies per primary read, so a one-read template
    /// exercises exactly one bucket in isolation.
    fn template_with_primary_flags(flags: u16) -> Template {
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1").sequence(b"ACGT").qualities(&[30, 30, 30, 30]).flags(flags);
        Template::from_records(vec![b.build()]).expect("test template construction should not fail")
    }

    /// `(mapped_pair_reads, mapped_orphans, unmapped_pairs, unmapped_orphans, unmated)`
    /// tallied by [`count_template_pair_orphan`].
    fn breakdown(counts: &DedupCounts) -> (u64, u64, u64, u64, u64) {
        (
            counts.mapped_pair_reads,
            counts.mapped_orphans,
            counts.unmapped_pairs,
            counts.unmapped_orphans,
            counts.unmated_templates,
        )
    }

    /// Each primary read is bucketed by its own flags. A mapped read with a mapped
    /// mate is a pair half; mapped with mate unmapped, or unpaired, is an orphan;
    /// unmapped splits by the paired flag. Only unpaired reads are `unmated`.
    #[rstest]
    #[case::mapped_pair(flags::PAIRED | flags::FIRST_SEGMENT, (1, 0, 0, 0, 0))]
    #[case::mapped_mate_unmapped(
        flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED, (0, 1, 0, 0, 0))]
    #[case::mapped_unpaired(0, (0, 1, 0, 0, 1))]
    #[case::unmapped_paired(flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED, (0, 0, 1, 0, 0))]
    #[case::unmapped_unpaired(flags::UNMAPPED, (0, 0, 0, 1, 1))]
    fn test_count_pair_orphan_by_flags(
        #[case] flags: u16,
        #[case] expected: (u64, u64, u64, u64, u64),
    ) {
        let template = template_with_primary_flags(flags);
        let mut counts = DedupCounts::default();
        count_template_pair_orphan(&template, &mut counts);
        assert_eq!(breakdown(&counts), expected);
    }

    /// A mixed-mapping pair (one mate mapped, the other unmapped) is one template
    /// but two primary reads that land in *different* buckets: the mapped mate is a
    /// `mapped_orphan` (mapped, no mapped mate) and the unmapped mate is an
    /// `unmapped_pair`. This is why the pair/orphan breakdown reconciles in **read**
    /// units and NOT in template units — the read-unit sum for this template is 2
    /// (== its reads), while the template-unit sum is also 2 yet the template counts
    /// once. Pins that the documented reconciliation is read-unit, not template-unit
    /// (which the `--include-unmapped` pass-through is not the only exception to).
    #[test]
    fn test_count_pair_orphan_mixed_mapping_pair_reconciles_in_read_units() {
        // R1 mapped with its mate unmapped -> mapped_orphan; R2 unmapped, paired ->
        // unmapped_pair. Both primary reads of ONE template.
        let mut r1 = RawSamBuilder::new();
        r1.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED);
        let mut r2 = RawSamBuilder::new();
        r2.read_name(b"q1")
            .sequence(b"TGCA")
            .qualities(&[30, 30, 30, 30])
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED);
        let template = Template::from_records(vec![r1.build(), r2.build()])
            .expect("test template construction should not fail");

        let mut counts = DedupCounts::default();
        count_template_pair_orphan(&template, &mut counts);
        // mapped_pair_reads, mapped_orphans, unmapped_pairs, unmapped_orphans, unmated.
        assert_eq!(breakdown(&counts), (0, 1, 1, 0, 0));

        // One mixed pair: one surviving template holding two primary reads.
        counts.total_templates = 1;
        counts.total_reads = 2;
        let metrics = to_deduplication_metrics("smpl".to_string(), "lib1".to_string(), &counts);

        // Read-unit reconciliation holds: each primary read is counted in exactly
        // one bucket, so the read-unit sum equals total_reads.
        assert_eq!(
            2 * metrics.mapped_pairs
                + metrics.mapped_orphans
                + metrics.unmapped_pairs
                + metrics.unmapped_orphans,
            metrics.total_reads,
            "the pair/orphan breakdown must reconcile against total_reads",
        );
        // The template-unit identity does NOT hold: a mixed pair adds 2 to the
        // breakdown sum but only 1 to total_templates.
        assert_ne!(
            metrics.mapped_pairs
                + metrics.mapped_orphans
                + metrics.unmapped_pairs
                + metrics.unmapped_orphans,
            metrics.total_templates,
            "a mixed-mapping pair breaks the template-unit reconciliation",
        );
    }

    /// A duplicate-marked read increments the duplicate sub-counter of its bucket:
    /// pair-half reads feed `duplicate_pair_reads`, orphans feed `duplicate_orphans`.
    #[rstest]
    #[case::dup_pair(flags::PAIRED | flags::FIRST_SEGMENT | DUPLICATE_FLAG, 1, 0)]
    #[case::dup_orphan(
        flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED | DUPLICATE_FLAG, 0, 1)]
    #[case::pair_not_duplicate(flags::PAIRED | flags::FIRST_SEGMENT, 0, 0)]
    fn test_count_pair_orphan_duplicate_split(
        #[case] flags: u16,
        #[case] expected_dup_pair_reads: u64,
        #[case] expected_dup_orphans: u64,
    ) {
        let template = template_with_primary_flags(flags);
        let mut counts = DedupCounts::default();
        count_template_pair_orphan(&template, &mut counts);
        assert_eq!(counts.duplicate_pair_reads, expected_dup_pair_reads);
        assert_eq!(counts.duplicate_orphans, expected_dup_orphans);
    }

    /// `to_deduplication_metrics` halves the accumulated pair-half read counts into
    /// whole-pair units (Picard `READ_PAIRS_EXAMINED` / `READ_PAIR_DUPLICATES`),
    /// while orphan counts pass through in read units.
    #[test]
    fn test_to_metrics_halves_pair_reads() {
        let counts = DedupCounts {
            total_templates: 8,
            duplicate_templates: 5,
            mapped_pair_reads: 6,    // 3 pairs
            duplicate_pair_reads: 4, // 2 duplicate pairs
            mapped_orphans: 2,
            duplicate_orphans: 1,
            ..DedupCounts::default()
        };
        let metrics = to_deduplication_metrics("smpl".to_string(), "lib1".to_string(), &counts);
        assert_eq!(metrics.mapped_pairs, 3, "6 pair-half reads -> 3 pairs");
        assert_eq!(metrics.duplicate_pairs, 2, "4 duplicate pair-half reads -> 2 pairs");
        assert_eq!(metrics.mapped_orphans, 2, "orphans stay in read units");
        assert_eq!(metrics.duplicate_orphans, 1);
    }

    /// A truncated/corrupt record must never be treated as pass-through even when the
    /// other mate is unmapped: it has to fall through to `filter_template`, which drops
    /// it, rather than being emitted verbatim.
    #[test]
    fn test_unmapped_passthrough_rejects_truncated() {
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED);
        let unmapped_r1 = b.build();
        let truncated_r2 = RawRecord::from(vec![0u8; 16]); // < MIN_BAM_RECORD_LEN (32)
        let template = Template {
            records: vec![unmapped_r1, truncated_r2],
            r1: Some((0, 1)),
            r2: Some((1, 2)),
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: None,
            r2_secondaries: None,
            mi: crate::umi::MoleculeId::None,
            cached_umi_position: None,
        };
        assert!(!template_is_unmapped_passthrough(&template));
    }

    #[test]
    fn test_filter_template_rejects_low_mapq() {
        let config = default_filter_config(); // min_mapq = 20
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACGTACGT", 10); // MAPQ 10 < 20

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::LowMappingQuality), 1);
    }

    /// Truncated mate must reject the template (fail closed) rather than
    /// silently dropping the malformed record and proceeding on the remaining
    /// valid mate. A truncated record indicates corrupt input.
    #[test]
    fn test_filter_template_rejects_truncated_mate() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();

        // A valid R1 (full record) and a truncated R2 (16 bytes; below MIN_BAM_RECORD_LEN = 32).
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(30)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT);
        b.add_string_tag(SamTag::RX, b"ACGTACGT");
        let valid_r1 = b.build();
        let truncated_r2 = RawRecord::from(vec![0u8; 16]);
        let template = Template {
            records: vec![valid_r1, truncated_r2],
            r1: Some((0, 1)),
            r2: Some((1, 2)),
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: None,
            r2_secondaries: None,
            mi: crate::umi::MoleculeId::None,
            cached_umi_position: None,
        };

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(
            metrics.rejected_templates(TemplateFilterReason::MalformedRecord),
            1,
            "truncated mate must fail closed"
        );
        assert_eq!(metrics.accepted_templates(), 0);
    }

    /// A truncated secondary or supplementary alignment must also reject the
    /// whole template. The previous r1()/r2()-only guard let truncated
    /// non-primary records slip through and later panic in `RawRecordView::new`.
    #[test]
    fn test_filter_template_rejects_truncated_secondary() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();

        let mut b1 = RawSamBuilder::new();
        b1.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(99)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(30)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT);
        b1.add_string_tag(SamTag::RX, b"ACGTACGT");
        let valid_r1 = b1.build();

        let mut b2 = RawSamBuilder::new();
        b2.read_name(b"q1")
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .ref_id(0)
            .pos(199)
            .cigar_ops(&[encode_op(0, 4)])
            .mapq(30)
            .flags(flags::PAIRED | flags::LAST_SEGMENT);
        b2.add_string_tag(SamTag::RX, b"ACGTACGT");
        let valid_r2 = b2.build();

        // 16 bytes is below MIN_BAM_RECORD_LEN = 32.
        let truncated_secondary = RawRecord::from(vec![0u8; 16]);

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

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(
            metrics.rejected_templates(TemplateFilterReason::MalformedRecord),
            1,
            "truncated secondary must fail closed"
        );
        assert_eq!(metrics.accepted_templates(), 0);
    }

    #[test]
    fn test_filter_template_rejects_umi_with_n() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACNTACGT", 30); // N in UMI

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::NsInUmi), 1);
    }

    #[test]
    fn test_filter_template_rejects_short_umi() {
        let mut config = default_filter_config();
        config.min_umi_length = Some(8); // Require 8 bases
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACGT", 30); // Only 4 bases

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::UmiTooShort), 1);
    }

    #[test]
    fn test_filter_template_rejects_missing_umi_tag() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();

        // Create template without RX tag
        let record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };
        let template = Template::from_records(vec![record])
            .expect("test template construction should not fail");

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::MissingUmi), 1);
    }

    #[test]
    fn test_filter_template_rejects_qc_fail() {
        let config = default_filter_config(); // include_non_pf = false
        let mut metrics = TemplateFilterCounts::new();

        let record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::QC_FAIL);
            b.add_string_tag(SamTag::RX, b"ACGTACGT");
            b.build()
        };
        let template = Template::from_records(vec![record])
            .expect("test template construction should not fail");

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::NotPassingFilter), 1);
    }

    #[test]
    fn test_filter_template_accepts_qc_fail_when_included() {
        let mut config = default_filter_config();
        config.include_non_pf = true; // Include QC-fail reads
        let mut metrics = TemplateFilterCounts::new();

        let record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::QC_FAIL);
            b.add_string_tag(SamTag::RX, b"ACGTACGT");
            b.build()
        };
        let template = Template::from_records(vec![record])
            .expect("test template construction should not fail");

        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_template_rejects_unmapped() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();

        let record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED);
            b.add_string_tag(SamTag::RX, b"ACGTACGT");
            b.build()
        };
        let template = Template::from_records(vec![record])
            .expect("test template construction should not fail");

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::Unmapped), 1);
    }

    #[test]
    fn test_filter_template_accepts_paired_umi_with_dash() {
        // Paired UMIs have format "ACGT-TGCA" with a dash separator
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACGT-TGCA", 30);

        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    // ========================================================================
    // umi_for_read tests
    // ========================================================================

    #[test]
    fn test_umi_for_read_identity_uppercase() {
        let assigner = Strategy::Identity.new_assigner_full(0, 100);
        let result =
            umi_for_read("ACGTACGT", true, assigner.as_ref()).expect("valid UMI should not fail");
        assert_eq!(result, "ACGTACGT");
    }

    #[test]
    fn test_umi_for_read_identity_lowercase_gets_uppercased() {
        let assigner = Strategy::Identity.new_assigner_full(0, 100);
        let result = umi_for_read("acgtacgt", true, assigner.as_ref())
            .expect("valid lowercase UMI should not fail");
        assert_eq!(result, "ACGTACGT");
    }

    #[test]
    fn test_umi_for_read_paired_r1_earlier() {
        let assigner = Strategy::Paired.new_assigner_full(1, 100);
        // With max_mismatches=1, prefix_len=2, so lower_prefix="aa", higher_prefix="bb"
        let result = umi_for_read("ACGT-TGCA", true, assigner.as_ref())
            .expect("valid paired UMI should not fail");
        // is_r1_earlier=true => lower_prefix:parts[0]-higher_prefix:parts[1]
        assert_eq!(result, "aa:ACGT-bb:TGCA");
    }

    #[test]
    fn test_umi_for_read_paired_r2_earlier() {
        let assigner = Strategy::Paired.new_assigner_full(1, 100);
        // With max_mismatches=1, prefix_len=2, so lower_prefix="aa", higher_prefix="bb"
        let result = umi_for_read("ACGT-TGCA", false, assigner.as_ref())
            .expect("valid paired UMI should not fail");
        // is_r1_earlier=false => higher_prefix:parts[0]-lower_prefix:parts[1]
        assert_eq!(result, "bb:ACGT-aa:TGCA");
    }

    #[test]
    fn test_umi_for_read_paired_missing_dash_error() {
        let assigner = Strategy::Paired.new_assigner_full(1, 100);
        let result = umi_for_read("ACGTACGT", true, assigner.as_ref());
        assert!(result.is_err());
        assert!(
            result
                .expect_err("should fail for missing dash")
                .to_string()
                .contains("did not contain 2 segments"),
            "Error message should mention missing segments"
        );
    }

    // ========================================================================
    // get_pair_orientation tests
    // ========================================================================

    #[test]
    fn test_get_pair_orientation_both_forward() {
        // Both R1 and R2 on forward strand (no REVERSE flag)
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        let (r1_positive, r2_positive) = get_pair_orientation(&template);
        assert!(r1_positive);
        assert!(r2_positive);
    }

    #[test]
    fn test_get_pair_orientation_r1_reverse() {
        // R1 on reverse strand, R2 on forward strand
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        let (r1_positive, r2_positive) = get_pair_orientation(&template);
        assert!(!r1_positive);
        assert!(r2_positive);
    }

    #[test]
    fn test_get_pair_orientation_both_reverse() {
        // Both R1 and R2 on reverse strand
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE);
            b.add_string_tag(SamTag::RX, b"ACGT-TGCA");
            b.build()
        };
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        let (r1_positive, r2_positive) = get_pair_orientation(&template);
        assert!(!r1_positive);
        assert!(!r2_positive);
    }

    // ========================================================================
    // strand-of-origin split (--no-umi is orientation-agnostic)
    // ========================================================================

    /// Builds a template at a fixed pair of coordinates with the requested strand of
    /// origin. `r1_reverse == false` gives F1R2 (read 1 at the left breakpoint on the
    /// forward strand); `true` gives F2R1, the other strand of the same fragment.
    fn template_with_strand_of_origin(name: &[u8], r1_reverse: bool, umi: &[u8]) -> Template {
        // Both strands of one fragment share the same two breakpoints; only which mate
        // sits at which end differs.
        const LEFT: i32 = 99;
        const RIGHT: i32 = 199;
        let (r1_pos, r2_pos) = if r1_reverse { (RIGHT, LEFT) } else { (LEFT, RIGHT) };
        let (r1_extra, r2_extra) =
            if r1_reverse { (flags::REVERSE, 0) } else { (0, flags::REVERSE) };

        let build = |pos: i32, seg: u16, extra: u16| {
            let mut b = RawSamBuilder::new();
            b.read_name(name)
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(pos)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | seg | extra);
            b.add_string_tag(SamTag::RX, umi);
            b.build()
        };

        Template::from_records(vec![
            build(r1_pos, flags::FIRST_SEGMENT, r1_extra),
            build(r2_pos, flags::LAST_SEGMENT, r2_extra),
        ])
        .expect("test template construction should not fail")
    }

    /// Groups one F1R2 and one F2R1 template at identical coordinates and reports how
    /// many distinct molecule ids came back.
    fn distinct_molecules_across_strands(no_umi: bool, umi: &[u8]) -> usize {
        let mut templates = vec![
            template_with_strand_of_origin(b"top", false, umi),
            template_with_strand_of_origin(b"bottom", true, umi),
        ];
        let assigner = IdentityUmiAssigner::new();
        assign_umi_groups(&mut templates, &assigner, SamTag::RX, None, no_umi)
            .expect("grouping should succeed");
        // Exactly two templates, so distinctness is a single comparison of their ids.
        if templates[0].mi == templates[1].mi { 1 } else { 2 }
    }

    #[rstest]
    // --no-umi: the two strands of one fragment are ONE molecule, matching Picard
    // MarkDuplicates. Splitting them would keep two reads per input fragment.
    #[case::no_umi_merges_strands(true, b"ACGT-TGCA", 1)]
    // With UMIs the split is retained so consensus callers still see one strand per
    // molecule; `paired` re-introduces the same separation via /A and /B.
    #[case::with_umi_splits_strands(false, b"ACGT-TGCA", 2)]
    fn strand_of_origin_split_applies_only_when_umis_are_used(
        #[case] no_umi: bool,
        #[case] umi: &[u8],
        #[case] expected_molecules: usize,
    ) {
        // Exercises `splits_by_strand_of_origin` end-to-end: IdentityUmiAssigner
        // always requests the split, so the molecule count is decided purely by
        // `no_umi` — one molecule when the split is off, two when it is on.
        assert_eq!(distinct_molecules_across_strands(no_umi, umi), expected_molecules);
    }

    /// The mixed-length error for edit and adjacency, which ends with a `--min-umi-length` hint.
    const MIXED_3_4_WITH_HINT: &str =
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)";

    /// The same error for dashed UMIs of 5 and 6 bases.
    const MIXED_5_6_WITH_HINT: &str =
        "Multiple UMI lengths: 5, 6 (use --min-umi-length to truncate UMIs to a common length)";

    /// `--min-umi-length` truncates to the shortest UMI (fgbio `truncateUmis`), not to the
    /// option value: with 8-base UMIs and `--min-umi-length 6`, `ACGTACGT` and `ACGTACGA` stay
    /// distinct under identity instead of collapsing to `ACGTAC`.
    #[test]
    fn assign_umi_groups_truncates_to_shortest_umi_not_option() {
        let mut templates = vec![
            template_with_strand_of_origin(b"a01", false, b"ACGTACGT"),
            template_with_strand_of_origin(b"a02", false, b"ACGTACGA"),
        ];
        let assigner = Strategy::Identity.new_assigner_full(0, 100);
        assign_umi_groups(&mut templates, assigner.as_ref(), SamTag::RX, Some(6), false)
            .expect("UMIs at least 6 bases long must group");
        assert_ne!(templates[0].mi.to_vec_index(), templates[1].mi.to_vec_index());
    }

    /// `--min-umi-length` removes dashes before truncating (fgbio#1185), so dashed UMIs with the
    /// same bases are the same UMI wherever their dashes fall: each pair below truncates to
    /// `ACGTACGTA` on both sides and forms one molecule. Keeping the dash would compare it
    /// against a base, and comparing characters would leave the two at different lengths.
    #[rstest]
    #[case::edit_trailing_dash(Strategy::Edit, b"ACGTACGT-A", b"ACGTACGTAC")]
    #[case::adjacency_trailing_dash(Strategy::Adjacency, b"ACGTACGT-A", b"ACGTACGTAC")]
    #[case::edit_interleaved_dash(Strategy::Edit, b"ACGTACGTA-T", b"ACG-TACGTA")]
    #[case::adjacency_interleaved_dash(Strategy::Adjacency, b"ACGTACGTA-T", b"ACG-TACGTA")]
    fn assign_umi_groups_truncates_dashed_umis_by_bases(
        #[case] strategy: Strategy,
        #[case] umi_a: &[u8],
        #[case] umi_b: &[u8],
    ) {
        let mut templates = vec![
            template_with_strand_of_origin(b"a01", false, umi_a),
            template_with_strand_of_origin(b"a02", false, umi_b),
        ];
        let assigner = strategy.new_assigner_full(1, 100);
        assign_umi_groups(&mut templates, assigner.as_ref(), SamTag::RX, Some(8), false)
            .expect("dashed UMIs must truncate to a common base length");
        assert_eq!(templates[0].mi, templates[1].mi, "same bases must be one molecule");
    }

    /// Identity and `--edits 0` split UMIs by their first `--min-umi-length` bases before
    /// truncating (fgbio#1185), so `TTTT` does not shorten `ACGTA`/`ACGTC` to `ACGT`: all three
    /// stay apart, in either input order.
    #[rstest]
    fn assign_umi_groups_splits_identical_grouping_by_prefix(
        #[values((Strategy::Identity, 0), (Strategy::Edit, 0), (Strategy::Adjacency, 0))]
        strategy_and_edits: (Strategy, u32),
        #[values(false, true)] reversed: bool,
    ) {
        let (strategy, edits) = strategy_and_edits;
        let mut umis: Vec<&[u8]> = vec![b"ACGTA", b"ACGTC", b"TTTT"];
        if reversed {
            umis.reverse();
        }
        let mut templates: Vec<Template> = umis
            .iter()
            .enumerate()
            .map(|(i, umi)| template_with_strand_of_origin(format!("a{i}").as_bytes(), false, umi))
            .collect();
        let assigner = strategy.new_assigner_full(edits, 100);
        assign_umi_groups(&mut templates, assigner.as_ref(), SamTag::RX, Some(4), false)
            .expect("UMIs at least 4 bases long must group");
        let distinct: std::collections::HashSet<_> = templates.iter().map(|t| t.mi).collect();
        assert_eq!(distinct.len(), 3, "each UMI must be its own molecule");
    }

    /// `dedup` shares the UMI assigners with `group`, so mixed UMI lengths at one position
    /// (fgbio `GroupReadsByUmiTest.scala:513`, "fail when umis have different length") must
    /// surface as an error from `assign_umi_groups` rather than a panic. The test builds with
    /// `new_assigner_full` because the differing-length error fires before any discovery, so a
    /// pool cannot change the result.
    #[rstest]
    #[case::edit(Strategy::Edit, b"AAAA", b"AAA", MIXED_3_4_WITH_HINT)]
    #[case::adjacency(Strategy::Adjacency, b"AAAA", b"AAA", MIXED_3_4_WITH_HINT)]
    // The length is the number of bases, dashes excluded: 5 and 6.
    #[case::edit_dash_vs_base(Strategy::Edit, b"ACGT-A", b"ACGTAA", MIXED_5_6_WITH_HINT)]
    #[case::adjacency_dash_vs_base(Strategy::Adjacency, b"ACGT-A", b"ACGTAA", MIXED_5_6_WITH_HINT)]
    #[case::paired(Strategy::Paired, b"ACT-ACT", b"ACT-AC", "Multiple UMI lengths: 5, 6")]
    fn assign_umi_groups_rejects_mixed_umi_lengths(
        #[case] strategy: Strategy,
        #[case] umi_a: &[u8],
        #[case] umi_b: &[u8],
        #[case] expected: &str,
    ) {
        let mut templates = vec![
            template_with_strand_of_origin(b"a01", false, umi_a),
            template_with_strand_of_origin(b"a02", false, umi_b),
        ];
        let assigner = strategy.new_assigner_full(1, 100);
        let err = assign_umi_groups(&mut templates, assigner.as_ref(), SamTag::RX, None, false)
            .expect_err("mixed UMI lengths must be an error");
        assert_eq!(err.to_string(), expected);
    }

    /// Edit and adjacency never group UMIs with different dash layouts, even when their bases
    /// are within `--edits`: equal base counts are not an error, and the UMIs stay apart.
    #[rstest]
    #[case::edit(Strategy::Edit)]
    #[case::adjacency(Strategy::Adjacency)]
    fn assign_umi_groups_keeps_dash_layouts_apart(#[case] strategy: Strategy) {
        let mut templates = vec![
            template_with_strand_of_origin(b"a01", false, b"ACGTACGT-A"),
            template_with_strand_of_origin(b"a02", false, b"ACGTACGTA"),
            template_with_strand_of_origin(b"a03", false, b"ACGTACGT-C"),
        ];
        let assigner = strategy.new_assigner_full(1, 100);
        assign_umi_groups(&mut templates, assigner.as_ref(), SamTag::RX, None, false)
            .expect("equal base counts must group");
        assert_eq!(templates[0].mi, templates[2].mi, "one edit within a layout");
        assert_ne!(templates[0].mi, templates[1].mi, "different layouts stay apart");
    }

    /// Groups `templates` and marks duplicates per family exactly as
    /// `process_position_group` does (assign, bucket by molecule id, then
    /// `mark_duplicates_in_family` per bucket), returning the number of templates
    /// flagged `0x400`.
    fn mark_and_count_duplicates(mut templates: Vec<Template>, no_umi: bool) -> usize {
        let assigner = IdentityUmiAssigner::new();
        assign_umi_groups(&mut templates, &assigner, SamTag::RX, None, no_umi)
            .expect("grouping should succeed");

        let mut by_family: AHashMap<Option<usize>, Vec<&mut Template>> = AHashMap::new();
        for template in &mut templates {
            by_family.entry(template.mi.to_vec_index()).or_default().push(template);
        }
        let mut metrics = DedupCounts::default();
        for (_mi, mut family) in by_family {
            mark_duplicates_in_family(&mut family, &mut metrics);
        }

        templates.iter().filter(|t| is_duplicate(t)).count()
    }

    #[rstest]
    // Three templates at one coordinate family: two F1R2 and one F2R1. The
    // independent oracle is Picard MarkDuplicates, which marks (family - 1) per
    // coordinate family regardless of strand.
    //
    // --no-umi: one coordinate family of 3 -> 2 marked, matching Picard.
    #[case::no_umi_marks_picard_count(true, 2)]
    // With UMIs the strand split makes two families -- F1R2 {2} and F2R1 {1} --
    // so only the F1R2 family contributes a duplicate: 1 marked total.
    #[case::with_umi_splits_then_marks(false, 1)]
    fn no_umi_marks_the_same_duplicate_count_as_picard(
        #[case] no_umi: bool,
        #[case] expected_marked: usize,
    ) {
        let umi = b"ACGT-TGCA";
        let templates = vec![
            template_with_strand_of_origin(b"f1r2_a", false, umi),
            template_with_strand_of_origin(b"f1r2_b", false, umi),
            template_with_strand_of_origin(b"f2r1", true, umi),
        ];
        assert_eq!(mark_and_count_duplicates(templates, no_umi), expected_marked);
    }

    // ========================================================================
    // is_r1_genomically_earlier tests
    // ========================================================================

    #[test]
    fn test_is_r1_earlier_true() {
        // R1 at position 100, R2 at position 200
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.build()
        };
        assert!(is_r1_genomically_earlier_raw(&r1, &r2));
    }

    #[test]
    fn test_is_r1_earlier_false() {
        // R1 at position 200, R2 at position 100
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.build()
        };
        assert!(!is_r1_genomically_earlier_raw(&r1, &r2));
    }

    #[test]
    fn test_is_r1_earlier_equal_position() {
        // Both mates share an unclipped 5' coordinate, so the tie breaks on
        // strand (mirroring fgbio): R1 is "earlier" iff it is on the forward
        // strand. A forward-strand R1 => true; a reverse-strand R1 => false.
        // Assert both halves so the strand-dependent tie-break stays pinned.
        let build_mate = |first_segment: bool, r1_reverse: bool| {
            let mut b = RawSamBuilder::new();
            let strand = if r1_reverse { flags::REVERSE } else { 0 };
            let segment = if first_segment { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .flags(flags::PAIRED | segment | strand);
            b.build()
        };

        // Forward-strand R1 at the tie => R1 is earlier.
        let r1_fwd = build_mate(true, false);
        let r2_fwd = build_mate(false, false);
        assert!(is_r1_genomically_earlier_raw(&r1_fwd, &r2_fwd));

        // Reverse-strand R1 at the same tie => R1 is NOT earlier. This is the
        // half the old `r1_pos <= r2_pos` tie-break got wrong.
        let r1_rev = build_mate(true, true);
        let r2_rev = build_mate(false, false);
        assert!(!is_r1_genomically_earlier_raw(&r1_rev, &r2_rev));
    }

    // ========================================================================
    // truncate_umis tests
    // ========================================================================

    #[test]
    fn test_truncate_umis_no_min_length() {
        let umis = vec!["ACGTACGT".to_string(), "TGCATGCA".to_string()];
        let result = truncate_umis(umis.clone(), None)
            .expect("truncation with no min length should not fail");
        assert_eq!(result, umis);
    }

    /// Like fgbio, UMIs are truncated to the shortest UMI's length, not to the option value.
    #[test]
    fn test_truncate_umis_truncates_to_shortest() {
        let umis = vec!["ACGTACGTAA".to_string(), "TGCATGCA".to_string()];
        let result =
            truncate_umis(umis, Some(4)).expect("truncation to the shortest UMI should not fail");
        assert_eq!(result, vec!["ACGTACGT".to_string(), "TGCATGCA".to_string()]);
    }

    #[test]
    fn test_truncate_umis_error_too_short() {
        let umis = vec!["ACG".to_string(), "TGCATGCA".to_string()];
        let result = truncate_umis(umis, Some(4));
        assert!(result.is_err());
        assert!(
            result
                .expect_err("should fail for too-short UMI")
                .to_string()
                .contains("shorter length than expected"),
            "Error message should mention UMI being too short"
        );
    }

    // ========================================================================
    // filter_template for paired reads tests
    // ========================================================================

    /// Helper to create a paired mapped template with UMI tag on both reads.
    fn create_paired_mapped_template_with_umi(
        name: &str,
        umi: &str,
        r1_mapq: u8,
        r2_mapq: u8,
    ) -> Template {
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(r1_mapq)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.add_string_tag(SamTag::RX, umi.as_bytes());
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(r2_mapq)
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.add_string_tag(SamTag::RX, umi.as_bytes());
            b.build()
        };
        Template::from_records(vec![r1, r2]).expect("test template construction should not fail")
    }

    #[test]
    fn test_filter_paired_template_accepts_valid() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        let template = create_paired_mapped_template_with_umi("q1", "ACGTACGT", 30, 30);

        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_paired_template_rejects_r2_low_mapq() {
        let config = default_filter_config(); // min_mapq = 20
        let mut metrics = TemplateFilterCounts::new();
        let template = create_paired_mapped_template_with_umi("q1", "ACGTACGT", 30, 10);

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::LowMappingQuality), 1);
    }

    #[test]
    fn test_filter_paired_template_rejects_r2_umi_with_n() {
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        // R1 has valid UMI, but R2 has N in UMI
        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.add_string_tag(SamTag::RX, b"ACGTACGT");
            b.build()
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"TGCA")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::LAST_SEGMENT);
            b.add_string_tag(SamTag::RX, b"ACNTACGT");
            b.build()
        };
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::NsInUmi), 1);
    }

    #[test]
    fn test_filter_paired_no_reads_rejected() {
        // Template with no primary reads (empty records list)
        let config = default_filter_config();
        let mut metrics = TemplateFilterCounts::new();
        let template = Template::new();

        assert!(!filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::NoPrimaryReads), 1);
    }

    // ========================================================================
    // DedupCounts tests
    // ========================================================================

    #[test]
    fn test_metrics_merge_all_fields() {
        let mut m1 = DedupCounts {
            total_templates: 10,
            duplicate_templates: 2,
            unique_templates: 8,
            total_reads: 20,
            duplicate_reads: 4,
            unique_reads: 16,
            secondary_reads: 3,
            supplementary_reads: 1,
            missing_tc_tag: 1,
            ..Default::default()
        };

        let m2 = DedupCounts {
            total_templates: 5,
            duplicate_templates: 1,
            unique_templates: 4,
            total_reads: 10,
            duplicate_reads: 2,
            unique_reads: 8,
            secondary_reads: 2,
            supplementary_reads: 3,
            missing_tc_tag: 2,
            ..Default::default()
        };

        m1.merge(&m2);
        assert_eq!(m1.total_templates, 15);
        assert_eq!(m1.duplicate_templates, 3);
        assert_eq!(m1.unique_templates, 12);
        assert_eq!(m1.total_reads, 30);
        assert_eq!(m1.duplicate_reads, 6);
        assert_eq!(m1.unique_reads, 24);
        assert_eq!(m1.secondary_reads, 5);
        assert_eq!(m1.supplementary_reads, 4);
        assert_eq!(m1.missing_tc_tag, 3);
    }

    #[test]
    fn test_duplicate_rate_all_duplicates() {
        let metrics =
            DedupCounts { total_templates: 50, duplicate_templates: 50, ..Default::default() };
        assert!((metrics.duplicate_rate() - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn test_metrics_default() {
        let metrics = DedupCounts::default();
        assert_eq!(metrics.total_templates, 0);
        assert_eq!(metrics.duplicate_templates, 0);
        assert_eq!(metrics.unique_templates, 0);
        assert_eq!(metrics.total_reads, 0);
        assert_eq!(metrics.duplicate_reads, 0);
        assert_eq!(metrics.unique_reads, 0);
        assert_eq!(metrics.secondary_reads, 0);
        assert_eq!(metrics.supplementary_reads, 0);
        assert_eq!(metrics.missing_tc_tag, 0);
    }

    /// The point of fgumi#739: every count the filter collects must survive the
    /// trip to the output struct. Distinct per-reason counts so a mis-wired field
    /// cannot pass by accident.
    #[test]
    fn dedup_metrics_output_carries_every_filter_reason() {
        let mut filter_counts = TemplateFilterCounts::new();
        for (offset, reason) in TemplateFilterReason::ALL.into_iter().enumerate() {
            for _ in 0..=offset {
                filter_counts.record_rejected(reason, 2);
            }
        }
        filter_counts.record_accepted(2);

        let counts = DedupCounts {
            total_templates: 100,
            duplicate_templates: 25,
            unique_templates: 75,
            total_reads: 200,
            duplicate_reads: 50,
            unique_reads: 150,
            secondary_reads: 10,
            supplementary_reads: 5,
            missing_tc_tag: 2,
            passthrough_unmapped: 3,
            passthrough_missing_umi: 4,
            passthrough_ns_in_umi: 5,
            passthrough_umi_too_short: 6,
            filter_counts,
            ..DedupCounts::default()
        };
        let output = to_deduplication_metrics("smpl".to_string(), "lib1".to_string(), &counts);

        assert_eq!(output.library, "lib1");
        assert_eq!(output.filtered_malformed_record, 1);
        assert_eq!(output.filtered_no_primary_reads, 2);
        assert_eq!(output.filtered_unmapped, 3);
        assert_eq!(output.filtered_not_passing_filter, 4);
        assert_eq!(output.filtered_low_mapping_quality, 5);
        assert_eq!(output.filtered_low_mate_mapping_quality, 6);
        assert_eq!(output.filtered_missing_umi, 7);
        assert_eq!(output.filtered_ns_in_umi, 8);
        assert_eq!(output.filtered_umi_too_short, 9);
        assert_eq!(output.filtered_templates, 45);
        assert_eq!(output.passthrough_unmapped, 3);
        assert_eq!(output.passthrough_missing_umi, 4);
        assert_eq!(output.passthrough_ns_in_umi, 5);
        assert_eq!(output.passthrough_umi_too_short, 6);
        assert_eq!(output.passthrough_templates, 18, "total of the per-reason pass-throughs");
        assert_eq!(output.total_templates, 100);
        assert_eq!(output.unique_templates, 75);
        assert_eq!(output.duplicate_templates, 25);
        assert!((output.duplicate_rate - 0.25).abs() < 0.001);
        assert_eq!(output.total_reads, 200);
        assert_eq!(output.unique_reads, 150);
        assert_eq!(output.duplicate_reads, 50);
        assert_eq!(output.secondary_reads, 10);
        assert_eq!(output.supplementary_reads, 5);
        assert_eq!(output.missing_tc_tag, 2);
    }

    #[test]
    fn test_library_display_name_unknown_bucket() {
        let library_index = LibraryIndex::default();
        assert_eq!(library_display_name(0, &library_index), "Unknown Library");
    }

    /// Nothing may vanish silently: everything read is either filtered or written, and
    /// every pass-through lands in exactly one per-reason column of the total.
    #[rstest]
    #[case::nothing_filtered(0, 10, &[])]
    #[case::everything_filtered(7, 0, &[])]
    #[case::mixed(3, 5, &[TemplateFilterReason::Unmapped, TemplateFilterReason::Unmapped])]
    #[case::every_passthrough_reason(2, 4, &[
        TemplateFilterReason::Unmapped,
        TemplateFilterReason::MissingUmi,
        TemplateFilterReason::NsInUmi,
        TemplateFilterReason::NsInUmi,
        TemplateFilterReason::UmiTooShort,
    ])]
    fn dedup_metrics_output_reconciles(
        #[case] rejected: u64,
        #[case] accepted: u64,
        #[case] passthrough_reasons: &[TemplateFilterReason],
    ) {
        let mut filter_counts = TemplateFilterCounts::new();
        for _ in 0..rejected {
            filter_counts.record_rejected(TemplateFilterReason::NsInUmi, 2);
        }
        for _ in 0..accepted {
            filter_counts.record_accepted(2);
        }

        let passthrough = passthrough_reasons.len() as u64;
        let mut counts = DedupCounts {
            total_templates: accepted + passthrough,
            filter_counts,
            ..DedupCounts::default()
        };
        for &reason in passthrough_reasons {
            counts.record_passthrough(reason);
        }
        let output = to_deduplication_metrics("smpl".to_string(), "lib1".to_string(), &counts);

        assert_eq!(
            output.filtered_templates + output.total_templates,
            rejected + accepted + passthrough
        );
        assert_eq!(output.passthrough_templates, passthrough);
        assert_eq!(
            output.passthrough_unmapped
                + output.passthrough_missing_umi
                + output.passthrough_ns_in_umi
                + output.passthrough_umi_too_short,
            output.passthrough_templates
        );
        // Each reason lands in its own column, so swapping two reasons' columns fails here.
        let count_of = |reason: TemplateFilterReason| {
            passthrough_reasons.iter().filter(|&&r| r == reason).count() as u64
        };
        assert_eq!(output.passthrough_unmapped, count_of(TemplateFilterReason::Unmapped));
        assert_eq!(output.passthrough_missing_umi, count_of(TemplateFilterReason::MissingUmi));
        assert_eq!(output.passthrough_ns_in_umi, count_of(TemplateFilterReason::NsInUmi));
        assert_eq!(output.passthrough_umi_too_short, count_of(TemplateFilterReason::UmiTooShort));
    }

    /// Only `Unmapped` and the three UMI reasons can be passed through; a pass-through
    /// recorded under any other reason is a routing bug and must not be silently dropped.
    #[test]
    #[should_panic(expected = "no pass-through flag routes")]
    fn record_passthrough_rejects_non_passthrough_reason() {
        DedupCounts::default().record_passthrough(TemplateFilterReason::LowMappingQuality);
    }

    /// `duplicate_rate` serializes through the fgbio-style float formatter, so a
    /// whole-number rate is written as `1`, not serde's raw `1.0`. Located by
    /// column name rather than position, so adding a column cannot silently
    /// invalidate this.
    #[test]
    fn test_dedup_counts_duplicate_rate_uses_float_formatter() -> Result<()> {
        let counts = DedupCounts {
            total_templates: 2,
            duplicate_templates: 2,
            unique_templates: 0,
            ..DedupCounts::default()
        };
        let mut per_library = AHashMap::new();
        per_library.insert(0u16, counts.clone());
        let library_index = LibraryIndex::default();

        let dir = tempfile::tempdir()?;
        let path = dir.path().join("dedup.metrics.txt");
        write_dedup_metrics(&per_library, &counts, &library_index, "test-sample", &path)?;

        let text = std::fs::read_to_string(&path)?;
        let header: Vec<&str> = text.lines().next().expect("header").split('\t').collect();
        let row: Vec<&str> = text.lines().nth(1).expect("data row").split('\t').collect();
        let index = header.iter().position(|&c| c == "duplicate_rate").expect("column");
        assert_eq!(row.get(index).copied(), Some("1"));
        Ok(())
    }

    /// An empty `--family-size-histogram` must still carry its header row: a 0-byte
    /// file is rejected by fgbio's `Metric.read` ("No header found") and by any
    /// header-keyed parser.
    #[test]
    fn test_family_size_histogram_empty_is_header_only() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("dedup.family_sizes.txt");
        write_family_size_histogram(&AHashMap::new(), &path)?;
        let text = std::fs::read_to_string(&path)?;
        assert_eq!(text, "family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n");
        Ok(())
    }

    /// An empty `--duplication-ladder` (no snapshots recorded) must still carry its
    /// header row, for the same reason as the family-size histogram.
    #[test]
    fn test_duplication_ladder_empty_is_header_only() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("dedup.ladder.txt");
        let recorder = DuplicationLadderRecorder::new(1000);
        write_duplication_ladder(&recorder, &LibraryIndex::default(), &path)?;
        let text = std::fs::read_to_string(&path)?;
        assert_eq!(
            text,
            "library\ttemplates_seen\tduplicate_fraction\twindow_templates\twindow_duplicate_fraction\n"
        );
        Ok(())
    }

    // ========================================================================
    // Bounds check panic tests for raw-byte pipeline
    // ========================================================================

    /// Helper to create a minimal raw BAM record bytes for testing.
    /// The record has mapq=30 so it passes the Phase 1 MAPQ check.
    fn make_raw_bam_record_truncated_aux() -> RawRecord {
        // Create a BAM record where aux_data_offset will be beyond the record length
        let mut rec = vec![0u8; 40]; // Small record

        // Set l_seq to a large value that will make aux_data_offset too big
        // aux_data_offset = 32 + l_read_name + n_cigar_op*4 + l_seq.div_ceil(2) + l_seq
        // With l_seq=1000: offset = 32 + 4 + 0 + 500 + 1000 = 1536 >> 40 (record length)
        rec[8] = 4; // l_read_name = 4 (3 chars + null)
        rec[9] = 30; // mapq = 30 (must be >= min_mapq to reach Phase 2 tag checks)
        rec[12..14].copy_from_slice(&0u16.to_le_bytes()); // n_cigar_op = 0
        rec[16..20].copy_from_slice(&1000u32.to_le_bytes()); // l_seq = 1000 (too large)
        rec[32..36].copy_from_slice(b"tst\0"); // read name

        RawRecord::from(rec)
    }

    #[test]
    fn test_filter_template_raw_record_truncated_no_panic() {
        // After fix: truncated records no longer panic -- they gracefully return false.
        // The aux block is truncated rather than the record itself, so the record
        // clears the minimum-length check and is rejected for the missing UMI tag.

        let raw = make_raw_bam_record_truncated_aux();
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");

        let config = TemplateFilterConfig { min_mapq: 20, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();

        // Should not panic; should reject gracefully due to missing UMI
        let result = filter_template(&template, &config, &mut metrics);
        assert!(!result, "Truncated record should be rejected");
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::MissingUmi), 1);
    }

    // Test that the raw-byte mode MQ tag issue actually occurs in filter_template
    #[test]
    fn test_filter_template_raw_record_mq_tag_type_mismatch() {
        // Build a BAM record with exact sizes so aux data is contiguous.
        // Header(32) + name(4) + cigar(4) + seq(2) + qual(4) = 46 bytes before aux
        let mut rec = vec![0u8; 46];

        rec[0..4].copy_from_slice(&0i32.to_le_bytes()); // ref_id = 0 (mapped)
        rec[4..8].copy_from_slice(&100i32.to_le_bytes()); // pos = 100
        rec[8] = 4; // l_read_name = 4
        rec[9] = 30; // mapq = 30 (passes the direct MAPQ check)
        rec[12..14].copy_from_slice(&1u16.to_le_bytes()); // n_cigar_op = 1
        // flags: PAIRED but NOT MATE_UNMAPPED (so mate MQ check triggers)
        rec[14..16].copy_from_slice(&(fgumi_raw_bam::flags::PAIRED).to_le_bytes());
        rec[16..20].copy_from_slice(&4u32.to_le_bytes()); // l_seq = 4
        rec[32..36].copy_from_slice(b"tst\0"); // read name
        rec[36..40].copy_from_slice(&(4u32 << 4).to_le_bytes()); // CIGAR: 4M

        // Aux data starts immediately at byte 46.
        // Add RX tag first (needed to pass UMI check)
        rec.extend_from_slice(b"RXZACGTACGT\x00"); // RX:Z:ACGTACGT

        // Add MQ tag as signed byte with low value (should trigger filtering)
        rec.extend_from_slice(b"MQc"); // tag=MQ, type=c (signed byte)
        rec.push(10); // MAPQ = 10 (< min_mapq of 20)

        let template = Template::from_records(vec![RawRecord::from(rec)])
            .expect("test template construction should not fail");

        let config = TemplateFilterConfig { min_mapq: 20, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();

        // After fix: filter_template now uses find_int_tag which handles all integer types.
        // The template should be REJECTED because mate MAPQ=10 < min_mapq=20.
        let result = filter_template(&template, &config, &mut metrics);

        assert!(!result, "Template with low mate MAPQ should be rejected");
        assert_eq!(metrics.accepted_templates(), 0);
        assert_eq!(metrics.rejected_templates(TemplateFilterReason::LowMateMappingQuality), 1);
    }

    // ========================================================================
    // Raw BAM record builder helper for dedup tests
    // ========================================================================

    /// Build a raw BAM record with specified qualities and UMI for testing.
    fn make_raw_bam_for_dedup(
        name: &[u8],
        flag: u16,
        mapq: u8,
        seq_len: usize,
        qualities: &[u8],
        umi: &[u8],
    ) -> RawRecord {
        use fgumi_raw_bam;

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

        // Write quality scores
        let qo = fgumi_raw_bam::qual_offset(&buf);
        let copy_len = std::cmp::min(qualities.len(), seq_len);
        buf[qo..qo + copy_len].copy_from_slice(&qualities[..copy_len]);

        // Append UMI tag: RX:Z:<umi>\0
        buf.extend_from_slice(b"RXZ");
        buf.extend_from_slice(umi);
        buf.push(0);

        RawRecord::from(buf)
    }

    /// Picard `computeDuplicateScore` caps each read's Q>=15 base-quality sum at
    /// `Short.MAX_VALUE / 2` (16383) before the two mates are summed. A single read
    /// whose sum exceeds the cap must contribute exactly the cap.
    #[test]
    fn test_score_template_picard_per_read_cap() {
        // 500 bases at Q40 -> raw sum 20000, capped to 16383.
        let raw = make_raw_bam_for_dedup(
            b"cap",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            60,
            500,
            &[40u8; 500],
            b"ACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        assert_eq!(score_template(&template), PICARD_MAX_SCORE_PER_READ);
    }

    /// Picard `computeDuplicateScore` subtracts `Short.MIN_VALUE / 2` (16384) from a
    /// QC-fail read so it is never preferred as the duplicate representative
    /// (reachable in fgumi only under `--include-non-pf`). An otherwise-identical
    /// QC-fail read must score strictly below the passing read.
    #[test]
    fn test_score_template_qc_fail_discount() {
        let base_flags = fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT;
        let passing = make_raw_bam_for_dedup(b"pass", base_flags, 60, 4, &[40u8; 4], b"ACGT");
        let qc_fail = make_raw_bam_for_dedup(
            b"nonpf",
            base_flags | fgumi_raw_bam::flags::QC_FAIL,
            60,
            4,
            &[40u8; 4],
            b"ACGT",
        );
        let pf_t = Template::from_records(vec![passing]).expect("template construction");
        let qc_t = Template::from_records(vec![qc_fail]).expect("template construction");
        // 4 * 40 = 160 for the passing read; QC-fail is discounted by 16384.
        assert_eq!(score_template(&pf_t), 160);
        assert_eq!(score_template(&qc_t), 160 + PICARD_QC_FAIL_DISCOUNT);
        assert!(score_template(&qc_t) < score_template(&pf_t), "QC-fail must score lower");
    }

    // ========================================================================
    // score_template_raw tests
    // ========================================================================

    #[test]
    fn test_score_template_raw_basic() {
        // 4 bases at quality 20 (all >= 15) → 4 * 20 = 80
        let raw = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            30,
            4,
            &[20, 20, 20, 20],
            b"ACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        assert_eq!(score_template(&template), 80);
    }

    #[test]
    fn test_score_template_raw_low_quality() {
        // 4 bases at quality 10 (all < 15) → excluded → 0
        let raw = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            30,
            4,
            &[10, 10, 10, 10],
            b"ACGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        assert_eq!(score_template(&template), 0);
    }

    #[test]
    fn test_score_template_raw_paired() {
        // Paired: R1 (4 bases * 20, all >= 15) + R2 (4 bases * 10, all < 15) = 80 + 0 = 80
        let r1 = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            30,
            4,
            &[20, 20, 20, 20],
            b"ACGT",
        );
        let r2 = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::LAST_SEGMENT,
            30,
            4,
            &[10, 10, 10, 10],
            b"ACGT",
        );
        let template = Template::from_records(vec![r1, r2])
            .expect("test template construction should not fail");
        assert_eq!(score_template(&template), 80);
    }

    #[test]
    fn test_score_template_raw_matches_recordbuf() {
        // Verify raw scoring matches RecordBuf scoring
        let qualities = &[20, 15, 10, 5];
        let template_rb = create_test_template("q1", qualities);
        let template_raw = {
            let raw = make_raw_bam_for_dedup(
                b"q01",
                fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
                30,
                4,
                qualities,
                b"ACGT",
            );
            Template::from_records(vec![raw]).expect("test template construction should not fail")
        };
        assert_eq!(score_template(&template_rb), score_template(&template_raw));
    }

    // ========================================================================
    // filter_template passing/rejecting tests
    // ========================================================================

    /// What an `rstest` case expects the filter to record: `None` for an accepted
    /// template, or the specific reason it was rejected for. This used to be a
    /// bespoke enum mirroring fgbio's four discard columns, which forced
    /// `rejects_low_mapq` and `rejects_unmapped` to share one `PoorAlignment`
    /// expectation; keying on `TemplateFilterReason` tells them apart.
    type FilterExpect = Option<TemplateFilterReason>;

    #[rstest]
    #[case::accepts_valid(
        fgumi_raw_bam::flags::PAIRED
            | fgumi_raw_bam::flags::FIRST_SEGMENT
            | fgumi_raw_bam::flags::MATE_UNMAPPED,
        30, b"ACGTACGT", 20, None, true, None
    )]
    #[case::rejects_low_mapq(
        fgumi_raw_bam::flags::PAIRED
            | fgumi_raw_bam::flags::FIRST_SEGMENT
            | fgumi_raw_bam::flags::MATE_UNMAPPED,
        10, b"ACGT", 20, None, false, Some(TemplateFilterReason::LowMappingQuality)
    )]
    #[case::rejects_qc_fail(
        fgumi_raw_bam::flags::PAIRED
            | fgumi_raw_bam::flags::FIRST_SEGMENT
            | fgumi_raw_bam::flags::MATE_UNMAPPED
            | fgumi_raw_bam::flags::QC_FAIL,
        30, b"ACGT", 0, None, false, Some(TemplateFilterReason::NotPassingFilter)
    )]
    #[case::rejects_umi_with_n(
        fgumi_raw_bam::flags::PAIRED
            | fgumi_raw_bam::flags::FIRST_SEGMENT
            | fgumi_raw_bam::flags::MATE_UNMAPPED,
        30, b"ANGT", 0, None, false, Some(TemplateFilterReason::NsInUmi)
    )]
    #[case::rejects_short_umi(
        fgumi_raw_bam::flags::PAIRED
            | fgumi_raw_bam::flags::FIRST_SEGMENT
            | fgumi_raw_bam::flags::MATE_UNMAPPED,
        30, b"AC", 0, Some(6), false, Some(TemplateFilterReason::UmiTooShort)
    )]
    #[case::rejects_unmapped(
        fgumi_raw_bam::flags::UNMAPPED
            | fgumi_raw_bam::flags::MATE_UNMAPPED,
        0, b"ACGT", 0, None, false, Some(TemplateFilterReason::Unmapped)
    )]
    fn test_filter_template(
        #[case] flags: u16,
        #[case] mapq: u8,
        #[case] umi: &'static [u8],
        #[case] min_mapq: u8,
        #[case] min_umi_length: Option<usize>,
        #[case] expect_pass: bool,
        #[case] expect: FilterExpect,
    ) {
        let raw = make_raw_bam_for_dedup(b"rea", flags, mapq, 4, &[20, 20, 20, 20], umi);
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        let config = TemplateFilterConfig {
            umi_tag: *SamTag::RX,
            min_mapq,
            include_non_pf: false,
            min_umi_length,
            no_umi: false,
            allow_unmapped: false,
        };
        let mut metrics = TemplateFilterCounts::new();
        assert_eq!(filter_template(&template, &config, &mut metrics), expect_pass);
        // Assert across every reason, not just the expected one, so a case cannot
        // pass while also incrementing a bucket it should not have touched.
        for reason in TemplateFilterReason::ALL {
            let expected = u64::from(expect == Some(reason));
            assert_eq!(metrics.rejected_templates(reason), expected, "{reason:?}");
        }
        assert_eq!(metrics.accepted_templates(), u64::from(expect.is_none()));
    }

    // ========================================================================
    // Duplicate flag manipulation on raw bytes
    // ========================================================================

    #[test]
    fn test_set_duplicate_flag_on_raw_record() {
        use fgumi_raw_bam;
        use fgumi_raw_bam::RawRecordView;

        let raw =
            make_raw_bam_for_dedup(b"rea", fgumi_raw_bam::flags::PAIRED, 30, 4, &[20; 4], b"ACGT");
        let mut rec = raw;
        let orig_flags = RawRecordView::new(&rec).flags();
        assert_eq!(orig_flags & fgumi_raw_bam::flags::DUPLICATE, 0);

        // Set duplicate flag
        fgumi_raw_bam::set_flags(&mut rec, orig_flags | fgumi_raw_bam::flags::DUPLICATE);
        assert_ne!(RawRecordView::new(&rec).flags() & fgumi_raw_bam::flags::DUPLICATE, 0);

        // Clear duplicate flag
        let flags_with_dup = RawRecordView::new(&rec).flags();
        fgumi_raw_bam::set_flags(&mut rec, flags_with_dup & !fgumi_raw_bam::flags::DUPLICATE);
        assert_eq!(RawRecordView::new(&rec).flags() & fgumi_raw_bam::flags::DUPLICATE, 0);
    }

    #[test]
    fn test_processed_dedup_group_memory_estimate() {
        let template = create_test_template("test", &[30, 30, 30, 30]);
        let mut templates = Vec::with_capacity(10);
        templates.push(template);

        let batch = ProcessedDedupGroup {
            templates,
            family_sizes: AHashMap::new(),
            dedup_counts: DedupCounts::default(),
            library_idx: 0,
            input_record_count: 1,
            distinct_mi_count: 0,
            order: None,
            group_key: GroupKey::default(),
            counts_deferred: false,
        };

        let estimate = batch.estimate_heap_size();
        // Should include Vec<Template> overhead for capacity * size_of::<Template>()
        let vec_overhead = 10 * std::mem::size_of::<Template>();
        assert!(
            estimate >= vec_overhead,
            "estimate {estimate} should include Vec<Template> overhead {vec_overhead}"
        );
    }

    // ========================================================================
    // no_umi mode tests
    // ========================================================================

    #[test]
    fn test_filter_template_accepts_missing_umi_when_no_umi_mode() {
        let mut config = default_filter_config();
        config.no_umi = true;
        let mut metrics = TemplateFilterCounts::new();

        // Create template without RX tag
        let record = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"q1")
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)])
                .mapq(30)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };
        let template = Template::from_records(vec![record])
            .expect("test template construction should not fail");

        // In no_umi mode, templates without UMI tags should be accepted
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_template_accepts_umi_with_n_when_no_umi_mode() {
        let mut config = default_filter_config();
        config.no_umi = true;
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACNTACGT", 30);

        // In no_umi mode, UMIs with N should be accepted (UMI validation is skipped)
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_template_accepts_short_umi_when_no_umi_mode() {
        let mut config = default_filter_config();
        config.min_umi_length = Some(8);
        config.no_umi = true;
        let mut metrics = TemplateFilterCounts::new();
        let template = create_mapped_template_with_umi("q1", "ACGT", 30);

        // In no_umi mode, short UMIs should be accepted (min_umi_length is not checked)
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    // ========================================================================
    // no_umi mode tests (raw path)
    // ========================================================================

    /// Creates a raw BAM record without any auxiliary tags (no UMI tag).
    fn make_raw_bam_for_dedup_no_tags(
        name: &[u8],
        flag: u16,
        mapq: u8,
        seq_len: usize,
        qualities: &[u8],
    ) -> RawRecord {
        use fgumi_raw_bam;

        let l_read_name = (name.len() + 1) as u8;
        let cigar_ops: &[u32] = if (flag & fgumi_raw_bam::flags::UNMAPPED) == 0 {
            &[(seq_len as u32) << 4]
        } else {
            &[]
        };
        let n_cigar_op = cigar_ops.len() as u16;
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

        let qo = fgumi_raw_bam::qual_offset(&buf);
        let copy_len = std::cmp::min(qualities.len(), seq_len);
        buf[qo..qo + copy_len].copy_from_slice(&qualities[..copy_len]);

        RawRecord::from(buf)
    }

    #[test]
    fn test_filter_template_raw_record_accepts_missing_umi_when_no_umi_mode() {
        let raw = make_raw_bam_for_dedup_no_tags(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            4,
            &[20, 20, 20, 20],
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        let config = TemplateFilterConfig { min_mapq: 20, no_umi: true, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();

        // In no_umi mode, templates without UMI tags should be accepted
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_template_raw_record_accepts_umi_with_n_when_no_umi_mode() {
        let raw = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            4,
            &[20, 20, 20, 20],
            b"ANGT",
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        let config = TemplateFilterConfig { no_umi: true, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();

        // In no_umi mode, UMIs with N should be accepted (UMI validation is skipped)
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    #[test]
    fn test_filter_template_raw_record_accepts_short_umi_when_no_umi_mode() {
        let raw = make_raw_bam_for_dedup(
            b"rea",
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::FIRST_SEGMENT
                | fgumi_raw_bam::flags::MATE_UNMAPPED,
            30,
            4,
            &[20, 20, 20, 20],
            b"AC",
        );
        let template =
            Template::from_records(vec![raw]).expect("test template construction should not fail");
        let config =
            TemplateFilterConfig { min_umi_length: Some(6), no_umi: true, ..Default::default() };
        let mut metrics = TemplateFilterCounts::new();

        // In no_umi mode, short UMIs should be accepted (min_umi_length is not checked)
        assert!(filter_template(&template, &config, &mut metrics));
        assert_eq!(metrics.accepted_templates(), 1);
    }

    // ========================================================================
    // UMI-position-cache reorder pin (#334)
    // ========================================================================

    /// Builds one raw BAM record carrying a decoy `ZZ:Z:POISONXX` tag
    /// immediately followed by the real `RX:Z:<umi>` tag, via
    /// [`RawSamBuilder`] rather than hand-rolled record bytes: `ZZ` is one of
    /// `xtask check-tag-literals`' allowlisted opaque test-fixture tags (it
    /// carries no SAM-tag semantics of its own -- see that scanner's
    /// `PAYLOAD_ALLOWLIST`), and `add_string_tag` appends aux tags in call
    /// order, so calling it for `ZZ` before `RX` deterministically places the
    /// decoy first without any manual offset arithmetic.
    ///
    /// Returns the record plus the record-relative byte offset of the decoy
    /// tag's *value* bytes (found the same way production decode finds a
    /// cached UMI position: [`fgumi_raw_bam::aux_data_offset_from_record`] +
    /// [`fgumi_raw_bam::find_string_tag_position`]). The decoy sits before
    /// `RX` at a layout fixed by `name`'s length, so two records built with
    /// same-length names place it at the same offset — which is what lets the
    /// test below poison both records' caches to one shared, identical,
    /// WRONG position.
    fn build_record_with_decoy_before_rx(name: &[u8], umi: &[u8]) -> (RawRecord, u32) {
        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .ref_id(0)
            .pos(100)
            .mapq(30)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT)
            .cigar_ops(&[encode_op(0, 4)])
            .sequence(b"ACGT")
            .add_string_tag(*b"ZZ", b"POISONXX")
            .add_string_tag(*SamTag::RX, umi);
        let raw = b.build();

        let aux_offset = fgumi_raw_bam::aux_data_offset_from_record(raw.as_ref())
            .expect("record has aux data past the fixed/name/cigar/seq/qual fields");
        let aux = fgumi_raw_bam::aux_data_slice(raw.as_ref());
        let (decoy_off_in_aux, decoy_len) = fgumi_raw_bam::find_string_tag_position(aux, *b"ZZ")
            .expect("decoy ZZ tag must be present in aux data");
        assert_eq!(decoy_len, 8, "decoy value POISONXX must be 8 bytes");
        let decoy_value_offset =
            u32::try_from(aux_offset + decoy_off_in_aux as usize).expect("offset fits in a u32");

        (raw, decoy_value_offset)
    }

    /// Pins the reorder in `process_position_group` itself, not merely its
    /// output. Two single-end templates share one position; their real `RX`
    /// aux tags carry two DISTINCT UMIs (`AAAAAAAA`, `CCCCCCCC`), but each
    /// record's `cached_umi_position` is deliberately poisoned (as a
    /// wrong-offset cache mis-slice would poison it) to point at a decoy
    /// region holding the SAME literal string (`POISONXX`) in both records.
    ///
    /// - Under the fixed ordering (`assign_umi_groups` before the
    ///   duplicate-flag-clearing `records_mut()` preamble), the poisoned cache
    ///   is still valid when `assign_umi_groups` reads it via
    ///   `Template::cached_umi()`: both templates resolve to the identical
    ///   decoy string, so `IdentityUmiAssigner` collapses them into ONE
    ///   molecule.
    /// - Under the pre-fix ordering (`records_mut()` before
    ///   `assign_umi_groups`), `records_mut()` unconditionally clears
    ///   `cached_umi_position`, so `assign_umi_groups` falls back to scanning
    ///   aux data for the real `RX` tag and correctly finds the two DISTINCT
    ///   UMI values, yielding TWO molecules.
    ///
    /// This test therefore fails under the pre-fix ordering and passes under
    /// the fix: unlike an output-correctness check (which the aux-scan
    /// fallback already satisfies on its own), it is a direct behavioral pin
    /// on "the cache is actually consulted, not silently bypassed".
    #[test]
    fn test_assign_umi_groups_reads_the_cache_not_a_rescan_after_reorder() {
        use fgumi_bam_io::{DecodedRecord, GroupKey};

        let (raw_a, decoy_offset_a) = build_record_with_decoy_before_rx(b"polyA1", b"AAAAAAAA");
        let (raw_b, decoy_offset_b) = build_record_with_decoy_before_rx(b"polyA2", b"CCCCCCCC");
        assert_eq!(
            decoy_offset_a, decoy_offset_b,
            "fixture invariant: the decoy value must sit at the same record-relative offset \
             in both records so poisoning both caches to it is an apples-to-apples test"
        );

        let mut decoded_a = DecodedRecord::from_raw_bytes(raw_a, GroupKey::default());
        decoded_a.set_cached_umi(decoy_offset_a, 8);
        let mut decoded_b = DecodedRecord::from_raw_bytes(raw_b, GroupKey::default());
        decoded_b.set_cached_umi(decoy_offset_b, 8);

        let group = RawPositionGroup {
            group_key: GroupKey::default(),
            records: vec![decoded_a, decoded_b],
        };

        let filter_config = TemplateFilterConfig::default();
        let assigner = IdentityUmiAssigner::new();
        let processed = process_position_group(
            group,
            &identity_settings(filter_config, DedupPassthrough::default()),
            &assigner,
            HalfMappedMode::Separate,
        )
        .expect("process_position_group should succeed on this well-formed fixture")
        .pop()
        .expect("one processed group without the half-mapped join");

        assert_eq!(
            processed.distinct_mi_count, 1,
            "assign_umi_groups must read the still-valid UMI-position cache (poisoned to an \
             identical decoy string on both templates) rather than falling back to an aux-data \
             rescan of the real, distinct RX values -- got {} distinct molecule(s), which means \
             the cache was NOT consulted at the point assign_umi_groups ran",
            processed.distinct_mi_count
        );
    }
}

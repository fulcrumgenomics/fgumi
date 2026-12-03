//! Chain builder for `Stage::Group`.
//!
//! Phase 2 (T2.17) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.7) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the group-specific types and step factories that the builder
//! imports: `GroupFinalizeHook` and the three step-factory functions used
//! by `ChainBuilder::add_group`.
//!
//! Mirrors the dedup (6423252), filter (8eead93), clip (8e95428) reference
//! migrations.

use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use anyhow::Result;

use crate::assigner::Strategy;
use crate::commands::group::{
    GroupMetricsAccumulator, ParallelMinTemplates, assign_umi_groups_impl, build_grouping_metrics,
    create_umi_assigner, should_use_parallel, write_metrics_for_chain,
};
use crate::grouper::{ProcessedPositionGroup, RawPositionGroup, build_templates_from_records};
use crate::half_mapped::window::{Closest, EndIndex, GroupEnds};
use crate::half_mapped::{
    EndReader, MappedEnd, StreamKey, attach, is_half_mapped, mapped_end, past, place_family,
    primary, split_off_placed, stream_key,
};
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::item::{HeapSize, Ordered};
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::steps::group::position::{
    BatchedProcessedPositionGroups, BatchedRawPositionGroups,
};
use crate::pipeline::steps::process::{ProcessOrdered, ProcessWithWorkerState, process_ordered};
use crate::pipeline::steps::serialize_processed::{
    SerializeState, build_serialize_processed_groups_step,
};
use crate::pipeline::steps::types::DecompressedBlock;
use crate::sam::SamTag;
use crate::template::Template;
use crate::template_filter::{TemplateFilterConfig, filter_template};
use fgumi_bam_io::{GroupKey, MemoryEstimate};
use fgumi_metrics::TemplateFilterCounts;
use fgumi_umi::{IndexThreshold, MoleculeId};

// ─────────────────────────────────────────────────────────────────────────────
// GroupFinalizeHook
// ─────────────────────────────────────────────────────────────────────────────

/// Post-pipeline finalize hook for group. Reduces per-thread metric
/// accumulators, writes the optional metrics files (family-size histogram,
/// grouping-metrics, position-group-size histogram, and `--metrics PREFIX`
/// outputs), logs the UMI grouping summary banner, and calls
/// `timer.log_completion`.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_group`.
pub(crate) struct GroupFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<GroupMetricsAccumulator>>,
    pub(crate) output_path: std::path::PathBuf,
    pub(crate) family_size_histogram: Option<std::path::PathBuf>,
    pub(crate) grouping_metrics: Option<std::path::PathBuf>,
    pub(crate) metrics_prefix: Option<std::path::PathBuf>,
    /// The half-mapped templates put into the molecules of fully mapped pairs.
    pub(crate) copies: Arc<parking_lot::Mutex<CopyCounts>>,
    pub(crate) timer: OperationTimer,
}

impl FinalizeHook for GroupFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        use crate::logging::log_umi_grouping_summary;
        use log::info;

        let GroupFinalizeHook {
            accumulators,
            output_path,
            family_size_histogram,
            grouping_metrics,
            metrics_prefix,
            copies,
            timer,
        } = *self;

        // Reduce per-thread accumulators.
        let mut family_size_counter: AHashMap<usize, u64> = AHashMap::new();
        let mut position_group_size_counter: AHashMap<usize, u64> = AHashMap::new();
        let mut total_filter_counts = TemplateFilterCounts::new();
        let mut too_long_to_correct = 0;
        for slot in accumulators.slots() {
            let acc = slot.lock();
            too_long_to_correct += acc.too_long_to_correct;
            for (&size, &count) in &acc.family_sizes {
                *family_size_counter.entry(size).or_insert(0) += count;
            }
            for (&size, &count) in &acc.position_group_sizes {
                *position_group_size_counter.entry(size).or_insert(0) += count;
            }
            total_filter_counts.merge(&acc.filter_counts);
        }
        let copies = std::mem::take(&mut *copies.lock());
        for (size, change) in copies.size_changes {
            let count = family_size_counter.entry(size).or_insert(0);
            *count = count.saturating_add_signed(change);
        }
        family_size_counter.retain(|_, count| *count > 0);
        if copies.joined > 0 {
            info!(
                "Half-mapped templates in the molecule of a fully mapped pair: {}",
                copies.joined
            );
        }
        if copies.late > 0 {
            info!("Half-mapped templates read after their pairs were written: {}", copies.late);
        }
        if copies.beyond_reach > 0 {
            log::warn!(
                "{} half-mapped templates are soft-clipped more than {CLIP_REACH} bases before \
                 their alignment start and joined no molecule; any copies among them were \
                 grouped on their own",
                copies.beyond_reach
            );
        }
        if copies.written_early > 0 {
            log::warn!(
                "{} position groups were written before the input passed their ends, to keep the \
                 groups held for half-mapped templates within memory",
                copies.written_early
            );
        }
        info!(
            "Most held for half-mapped templates: {} position groups, {} MiB",
            copies.max_held,
            copies.max_held_bytes.div_ceil(1 << 20)
        );

        let metrics = build_grouping_metrics(&total_filter_counts, &family_size_counter);

        // Log summary banner (verbatim from the original execute).
        log_umi_grouping_summary(&metrics);
        crate::umi::warn_too_long_to_correct(too_long_to_correct);

        // Write individual flag outputs and --metrics prefix outputs when any
        // output path was requested.
        if family_size_histogram.is_some() || grouping_metrics.is_some() || metrics_prefix.is_some()
        {
            write_metrics_for_chain(
                &metrics,
                &family_size_counter,
                &position_group_size_counter,
                family_size_histogram.as_deref(),
                grouping_metrics.as_deref(),
                metrics_prefix.as_deref(),
            )?;
        }

        timer.log_completion(metrics.accepted_records);

        info!("Wrote output to {}", output_path.display());
        info!("group completed successfully");
        info!("Records accepted by group: {}", metrics.accepted_records);

        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Step factories — extracted from build_group_chain (T3a.7).
//
// Each factory receives its captured state as plain arguments and returns the
// concrete step type. Returning `impl Step<...>` is blocked here because the
// closure types embed in opaque-return position and cannot name themselves, so
// we return the concrete `Process*` structs directly (the same pattern used by
// the dedup factories in `chains::commands::dedup`).
// ─────────────────────────────────────────────────────────────────────────────

/// Filters position groups and assigns their UMI groups, tracking per-thread family-size and
/// filter metrics.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
pub(crate) struct GroupProcessor {
    pub(crate) strategy: Strategy,
    pub(crate) effective_edits: u32,
    pub(crate) index_threshold: IndexThreshold,
    pub(crate) raw_tag: [u8; 2],
    pub(crate) parallel_group_min_templates: Option<ParallelMinTemplates>,
    pub(crate) num_threads: usize,
    pub(crate) filter_config: TemplateFilterConfig,
    pub(crate) accumulators: Arc<PerThreadAccumulator<GroupMetricsAccumulator>>,
    pub(crate) consensus_metrics:
        Option<Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>>,
    /// `Some` exactly when `consensus_metrics` is `Some` — both are built together
    /// in `add_group` only when a downstream consensus stage requested metrics.
    /// `None` on the default (metrics-off) path, so nothing is cloned or retained.
    pub(crate) header: Option<Arc<noodles::sam::Header>>,
    pub(crate) library_index: Option<Arc<fgumi_bam_io::LibraryIndex>>,
    /// `Some` exactly when `--realign-window` is set: the contig names of segment windows.
    /// `None` leaves every code path untouched.
    pub(crate) realign_contigs: Option<Arc<crate::realign::window_group::ContigNames>>,
}

/// A position group's templates that passed the filters.
#[derive(Debug)]
pub(crate) struct FilteredPositionGroup {
    key: GroupKey,
    templates: Vec<Template>,
    filter_counts: TemplateFilterCounts,
    input_record_count: u64,
    /// Whether it is a group of half-mapped templates, before any were filtered out.
    half_mapped: bool,
}

#[derive(Debug)]
pub(crate) enum PendingPositionGroup {
    /// A group of pairs, its key and an estimate of its memory.
    Processed(GroupKey, ProcessedPositionGroup, usize),
    /// Its half-mapped templates may be copies of earlier fully mapped pairs, so its UMI groups
    /// have not been assigned.
    HalfMapped(FilteredPositionGroup),
}

/// A batch of position groups.
pub(crate) struct BatchedPendingPositionGroups {
    batch_serial: u64,
    groups: Vec<PendingPositionGroup>,
}

impl HeapSize for BatchedPendingPositionGroups {
    fn heap_size(&self) -> usize {
        let group_size = |group: &PendingPositionGroup| match group {
            PendingPositionGroup::Processed(_, _, bytes) => *bytes,
            PendingPositionGroup::HalfMapped(group) => {
                group.templates.iter().map(MemoryEstimate::estimate_heap_size).sum()
            }
        };
        self.groups.iter().map(group_size).sum::<usize>()
            + self.groups.capacity() * std::mem::size_of::<PendingPositionGroup>()
    }
}

impl Ordered for BatchedPendingPositionGroups {
    fn ordinal(&self) -> u64 {
        self.batch_serial
    }
}

impl GroupProcessor {
    /// Uniform cases build one assigner for the whole batch and reuse it
    /// across every group (preserving the per-batch reuse):
    /// `--allow-unmapped` always goes parallel, and the no-threshold
    /// default always stays sequential. The per-group
    /// `--parallel-group-min-templates` threshold must decide per group
    /// (template counts vary), so it builds in [`Self::process`]. See
    /// `should_use_parallel` / `create_umi_assigner` in `commands::group`.
    fn batch_assigner(&self) -> Option<Box<dyn crate::assigner::UmiAssigner>> {
        let allow_unmapped = self.filter_config.allow_unmapped;
        (allow_unmapped || self.parallel_group_min_templates.is_none()).then(|| {
            create_umi_assigner(
                self.strategy,
                self.effective_edits,
                self.index_threshold,
                self.num_threads,
                allow_unmapped,
            )
        })
    }

    fn end_reader(&self) -> EndReader {
        let by_segment =
            self.strategy.new_assigner(self.effective_edits).split_templates_by_pair_orientation();
        let TemplateFilterConfig { no_umi, min_umi_length, .. } = self.filter_config;
        EndReader::new(self.raw_tag, no_umi, by_segment, min_umi_length)
    }

    fn filter(&self, group: RawPositionGroup) -> io::Result<FilteredPositionGroup> {
        let key = group.group_key;
        let mut filter_counts = TemplateFilterCounts::new();
        let all_templates =
            build_templates_from_records(group.records).map_err(io::Error::other)?;
        let input_record_count = all_templates.iter().map(|t| t.read_count() as u64).sum();
        let half_mapped = !key.has_mate_position() && all_templates.iter().any(is_half_mapped);
        let templates = all_templates
            .into_iter()
            .filter(|t| filter_template(t, &self.filter_config, &mut filter_counts))
            .collect();
        Ok(FilteredPositionGroup { key, templates, filter_counts, input_record_count, half_mapped })
    }

    /// Assigns a filtered group's UMI groups.
    #[allow(clippy::too_many_lines)]
    fn process(
        &self,
        group: FilteredPositionGroup,
        batch_assigner: Option<&dyn crate::assigner::UmiAssigner>,
        end_reader: EndReader,
    ) -> io::Result<ProcessedPositionGroup> {
        let FilteredPositionGroup { key, mut templates, filter_counts, input_record_count, .. } =
            group;

        if templates.is_empty() {
            self.accumulators.with_slot(|acc| {
                acc.record_group(AHashMap::new(), &filter_counts);
            });
            return Ok(ProcessedPositionGroup {
                templates: Vec::new(),
                family_sizes: AHashMap::new(),
                filter_counts,
                input_record_count,
                distinct_mi_count: 0,
                windows: None,
            });
        }

        // Pick the assigner for this group: reuse the batch-wide one for
        // the uniform cases, or build a per-group one when the threshold
        // flag is set (the decision depends on this group's size).
        let per_group_assigner;
        let assigner: &dyn crate::assigner::UmiAssigner = if let Some(batch) = batch_assigner {
            batch
        } else {
            let use_parallel = should_use_parallel(
                self.filter_config.allow_unmapped,
                templates.len(),
                self.strategy,
                self.parallel_group_min_templates.as_ref(),
            );
            per_group_assigner = create_umi_assigner(
                self.strategy,
                self.effective_edits,
                self.index_threshold,
                self.num_threads,
                use_parallel,
            );
            per_group_assigner.as_ref()
        };

        assigner.reset();

        let too_long_to_correct =
            self.assign(&mut templates, &key, assigner, end_reader).map_err(|e| {
                // A failed assignment means this position group's reads cannot be
                // grouped at all — an unparseable UMI for the chosen strategy, a
                // missing `RX` tag, mixed UMI lengths. Substituting an empty group
                // would silently drop every read in it and still exit 0, so fail
                // the run and let the user fix the input or the strategy. (Matches
                // the non-chain `Group::execute` path.)
                crate::umi::assign_umi_groups_error(&e)
            })?;

        let distinct_mi_count: u64 =
            templates.iter().filter_map(|t| t.mi.id()).max().map_or(0, |max_id| max_id + 1);

        templates.sort_by(|a, b| {
            let a_idx = a.mi.to_vec_index();
            let b_idx = b.mi.to_vec_index();
            a_idx.cmp(&b_idx).then_with(|| a.name().cmp(b.name()))
        });

        let windows = self.windows(&templates)?;

        let mut family_sizes: AHashMap<usize, u64> = AHashMap::with_capacity(50);
        if !templates.is_empty() {
            let mut current_mi = templates[0].mi.to_vec_index();
            let mut current_count = 1usize;
            for template in templates.iter().skip(1) {
                let mi = template.mi.to_vec_index();
                if mi == current_mi {
                    current_count += 1;
                } else {
                    if current_mi.is_some() {
                        *family_sizes.entry(current_count).or_insert(0) += 1;
                    }
                    current_mi = mi;
                    current_count = 1;
                }
            }
            if current_mi.is_some() {
                *family_sizes.entry(current_count).or_insert(0) += 1;
            }
        }
        self.accumulators.with_slot(|acc| {
            acc.record_group(family_sizes.clone(), &filter_counts);
            acc.record_too_long_to_correct(too_long_to_correct);
        });

        self.record_inline_metrics(&templates)?;

        Ok(ProcessedPositionGroup {
            templates,
            family_sizes,
            filter_counts,
            input_record_count,
            distinct_mi_count,
            windows,
        })
    }

    /// The `--realign-window` windows of the segments of `templates`, if requested.
    fn windows(
        &self,
        templates: &[Template],
    ) -> io::Result<Option<crate::realign::window_group::SegmentWindows>> {
        self.realign_contigs
            .as_ref()
            .map(|c| crate::realign::window_group::compute_segment_windows(templates, c))
            .transpose()
            .map_err(io::Error::other)
    }

    /// Records a position group's templates for the metrics of a consensus stage downstream in
    /// this chain, if it asked for them, reusing the decoded templates.
    fn record_inline_metrics(&self, templates: &[Template]) -> io::Result<()> {
        if let (Some(consensus_metrics), Some(header), Some(library_index)) =
            (&self.consensus_metrics, &self.header, &self.library_index)
        {
            let infos = crate::inline_metrics_collector::coordinate_group_from_processed_position(
                templates,
                header,
                library_index,
            )
            .map_err(io::Error::other)?;
            consensus_metrics
                .accumulator
                .with_slot(|slot| {
                    slot.acc.record_coordinate_group(&infos, &consensus_metrics.intervals)
                })
                .map_err(io::Error::other)?;
        }
        Ok(())
    }

    /// Assigns the molecules of half-mapped templates that copy no pair and share an end, and
    /// records their families. Returns their number of molecule ids.
    fn assign_copies(
        &self,
        templates: &mut [Template],
        assigner: Option<&dyn crate::assigner::UmiAssigner>,
    ) -> io::Result<u64> {
        let built;
        let assigner = if let Some(assigner) = assigner {
            assigner
        } else {
            built = create_umi_assigner(
                self.strategy,
                self.effective_edits,
                self.index_threshold,
                self.num_threads,
                false,
            );
            built.as_ref()
        };
        assigner.reset();
        let TemplateFilterConfig { no_umi, min_umi_length, .. } = self.filter_config;
        let too_long =
            assign_umi_groups_impl(templates, assigner, self.raw_tag, min_umi_length, no_umi)
                .map_err(|e| crate::umi::assign_umi_groups_error(&e))?;
        let mut families: AHashMap<usize, usize> = AHashMap::new();
        for index in templates.iter().filter_map(|template| template.mi.to_vec_index()) {
            *families.entry(index).or_insert(0) += 1;
        }
        let mut family_sizes: AHashMap<usize, u64> = AHashMap::new();
        for size in families.into_values() {
            *family_sizes.entry(size).or_insert(0) += 1;
        }
        self.accumulators.with_slot(|acc| {
            acc.record_group(family_sizes, &TemplateFilterCounts::new());
            acc.record_too_long_to_correct(too_long);
        });
        Ok(templates.iter().filter_map(|t| t.mi.id()).max().map_or(0, |max_id| max_id + 1))
    }

    /// Assigns UMI groups among the templates other than the half-mapped ones sorted with a pair
    /// (`tc`), which then join the closest of them, or are grouped among themselves.
    fn assign(
        &self,
        templates: &mut Vec<Template>,
        key: &GroupKey,
        assigner: &dyn crate::assigner::UmiAssigner,
        end_reader: EndReader,
    ) -> Result<u64> {
        let TemplateFilterConfig { no_umi, min_umi_length, .. } = self.filter_config;
        let assign = |templates: &mut [Template]| {
            assign_umi_groups_impl(templates, assigner, self.raw_tag, min_umi_length, no_umi)
        };
        let mut placed = split_off_placed(templates, key);
        let mut too_long_to_correct = assign(templates)?;
        if placed.is_empty() {
            return Ok(too_long_to_correct);
        }
        let placements = attach(templates, &mut placed, key, end_reader, self.effective_edits);
        let mut attached = placements.into_iter().map(|placement| placement.attached);
        let (mut joined, mut alone): (Vec<_>, Vec<_>) =
            placed.into_iter().partition(|_| attached.next().unwrap_or(false));
        too_long_to_correct += assign(&mut alone)?;
        templates.append(&mut joined);
        templates.append(&mut alone);
        Ok(too_long_to_correct)
    }
}

/// Build the `GroupProcess` step: parallel, `ByItemOrdinal`. Filters
/// templates, assigns UMI groups, and tracks per-thread family-size and filter
/// metrics, except in position groups of half-mapped templates.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_process_step(
    limit_bytes: u64,
    processor: Arc<GroupProcessor>,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedPendingPositionGroups,
    impl Fn(BatchedRawPositionGroups) -> io::Result<BatchedPendingPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    let end_reader = processor.end_reader();
    process_ordered::<BatchedRawPositionGroups, BatchedPendingPositionGroups, _>(
        "GroupProcess",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> io::Result<BatchedPendingPositionGroups> {
            let BatchedRawPositionGroups { batch_serial, groups } = item;
            let batch_assigner = processor.batch_assigner();
            let mut pending = Vec::with_capacity(groups.len());
            for group in groups {
                let group = processor.filter(group)?;
                let key = group.key;
                if group.half_mapped {
                    pending.push(PendingPositionGroup::HalfMapped(group));
                    continue;
                }
                let group = processor.process(group, batch_assigner.as_deref(), end_reader)?;
                let bytes = group.estimate_heap_size();
                pending.push(PendingPositionGroup::Processed(key, group, bytes));
            }
            Ok(BatchedPendingPositionGroups { batch_serial, groups: pending })
        },
    )
}

/// How far before its alignment start a half-mapped template's read can be soft-clipped for the
/// template to join its molecule, or a family of other half-mapped templates.
const CLIP_REACH: i32 = 1_000;

/// Templates written in one batch, unless one position group has more.
const BATCH_TEMPLATES: usize = 2_000;

/// The half-mapped templates that `group` put into molecules or left on their own.
#[derive(Debug, Default)]
pub(crate) struct CopyCounts {
    /// Put into the molecule of a fully mapped pair.
    pub(crate) joined: u64,
    /// Read after the pairs they may copy were written, so left on their own.
    pub(crate) late: u64,
    /// Soft-clipped more than [`CLIP_REACH`] bases before their alignment start, and in no
    /// molecule of a fully mapped pair.
    pub(crate) beyond_reach: u64,
    /// Position groups written before the input passed their ends, to bound memory.
    pub(crate) written_early: u64,
    /// The change in the number of families of each size from joining copies.
    pub(crate) size_changes: AHashMap<usize, i64>,
    /// The most position groups held at once.
    pub(crate) max_held: usize,
    /// The most memory held at once, in bytes.
    pub(crate) max_held_bytes: usize,
}

/// Half-mapped templates are put into families with the others of their end.
type BucketKey = MappedEnd;

/// Half-mapped templates with one end that joined no molecule, from any group, with the group
/// each is written in.
#[derive(Debug, Default)]
struct Bucket {
    templates: Vec<Template>,
    groups: Vec<u64>,
}

/// A group of half-mapped templates whose templates are being matched or put into families.
#[derive(Debug)]
struct Copies {
    group: FilteredPositionGroup,
    /// The templates waiting for the input to pass their end, by index.
    waiting: Vec<Option<Template>>,
    /// The templates not yet written in this group or in a molecule.
    outstanding: usize,
    done: Vec<Template>,
}

#[derive(Debug)]
enum HeldGroup {
    Done(ProcessedPositionGroup),
    Copies(Copies),
}

#[derive(Debug)]
struct Held {
    seq: u64,
    key: GroupKey,
    /// Where the group is in the input.
    at: StreamKey,
    group: HeldGroup,
    /// The group is written once the input is past this.
    release: StreamKey,
    ends: Option<GroupEnds>,
    /// The size of each family, by [`MoleculeId::to_vec_index`], once a template has joined one.
    sizes: Option<Box<AHashMap<usize, usize>>>,
    bytes: usize,
}

/// Assigns global molecule ids to groups and writes them in order, holding back the groups whose
/// molecules may yet get a half-mapped template. Such a template sorts by the alignment start of
/// its mapped read, so the molecules with an end where it is mapped are read before it or shortly
/// after; it is matched once the input has passed that end, and put into its molecule. One that
/// joins no molecule is put into a family with the others of its end (library, cell barcode,
/// contig, unclipped 5' position and strand), whatever their alignment start.
///
/// A group of pairs on one contig is held until the input is past its molecules' upper end, or
/// only their lower end for molecules longer than `max_span`, plus [`CLIP_REACH`]. Pairs on two
/// contigs are not held, and so are joined by no half-mapped template. Once the held groups take
/// more than `max_bytes`, the oldest are written early, and the half-mapped templates that would
/// have joined them are counted as late.
pub(crate) struct JoinCopies {
    processor: Arc<GroupProcessor>,
    end_reader: EndReader,
    max_span: i32,
    max_bytes: usize,
    next_mi: u64,
    next_seq: u64,
    stream: StreamKey,
    held: std::collections::VecDeque<Held>,
    held_bytes: usize,
    index: EndIndex,
    /// Half-mapped templates waiting for the input to pass their end: when, their group, and their
    /// index in it.
    pending: std::collections::BTreeSet<(StreamKey, u64, usize)>,
    buckets: AHashMap<BucketKey, Bucket>,
    /// The buckets of templates read in order, by when no more templates can join them.
    closing: std::collections::BTreeSet<(StreamKey, u64, BucketKey)>,
    next_bucket: u64,
    /// The buckets of templates read after their pairs, as other tools sort them, which are full
    /// once another end is reached.
    late_buckets: Vec<BucketKey>,
    late_end: Option<(i32, i32, bool)>,
    /// The joinable ends of groups written early, until the input is past them.
    early: AHashMap<MappedEnd, StreamKey>,
    assigner: Option<Box<dyn crate::assigner::UmiAssigner>>,
    counts: Arc<parking_lot::Mutex<CopyCounts>>,
    batch: Vec<ProcessedPositionGroup>,
    batch_templates: usize,
    ready: std::collections::VecDeque<BatchedProcessedPositionGroups>,
    max_held: usize,
    max_held_bytes: usize,
    finished: bool,
    next_ordinal: u64,
    unpushed: HeldSlot<Unpushed<BatchedProcessedPositionGroups>>,
    limit_bytes: u64,
}

impl JoinCopies {
    pub(crate) fn new(
        processor: Arc<GroupProcessor>,
        max_span: u32,
        max_bytes: u64,
        counts: Arc<parking_lot::Mutex<CopyCounts>>,
        limit_bytes: u64,
    ) -> Self {
        Self {
            end_reader: processor.end_reader(),
            assigner: processor.batch_assigner(),
            processor,
            max_span: i32::try_from(max_span).unwrap_or(i32::MAX),
            max_bytes: usize::try_from(max_bytes).unwrap_or(usize::MAX),
            next_mi: 0,
            next_seq: 0,
            stream: (0, false),
            held: std::collections::VecDeque::new(),
            held_bytes: 0,
            index: EndIndex::default(),
            pending: std::collections::BTreeSet::new(),
            buckets: AHashMap::new(),
            closing: std::collections::BTreeSet::new(),
            next_bucket: 0,
            late_buckets: Vec::new(),
            late_end: None,
            early: AHashMap::new(),
            counts,
            batch: Vec::new(),
            batch_templates: 0,
            ready: std::collections::VecDeque::new(),
            max_held: 0,
            max_held_bytes: 0,
            finished: false,
            next_ordinal: 0,
            unpushed: HeldSlot::new(),
            limit_bytes,
        }
    }

    fn add_batch(&mut self, item: BatchedPendingPositionGroups) -> io::Result<()> {
        for group in item.groups {
            match group {
                PendingPositionGroup::Processed(key, group, bytes) => {
                    self.add_pairs(key, group, bytes)?;
                }
                PendingPositionGroup::HalfMapped(group) => self.add_copies(group)?,
            }
            self.resolve(false)?;
            self.close_buckets(false)?;
            self.release()?;
        }
        self.seal_batch();
        Ok(())
    }

    fn add_pairs(
        &mut self,
        key: GroupKey,
        mut group: ProcessedPositionGroup,
        bytes: usize,
    ) -> io::Result<()> {
        self.close_late_buckets()?;
        assign_mi_offset(&mut self.next_mi, &mut group)?;
        self.stream = self.stream.max(stream_key(&key, false));
        let seq = self.next_seq;
        let intra = key.has_mate_position() && key.ref_id1 == key.ref_id2;
        let upper = intra && key.pos2.saturating_sub(key.pos1) <= self.max_span;
        let (ends, release) = if intra && !group.templates.is_empty() {
            let end = if upper { key.pos2 } else { key.pos1 };
            let ends = GroupEnds::new(key, upper);
            if let Some(end) = ends.upper() {
                self.index.insert(end, seq);
            }
            (Some(ends), past(key.ref_id1, end, CLIP_REACH))
        } else {
            (None, (0, false))
        };
        let held = HeldGroup::Done(group);
        let at = stream_key(&key, false);
        self.push(Held { seq, key, at, group: held, release, ends, sizes: None, bytes });
        Ok(())
    }

    fn add_copies(&mut self, mut group: FilteredPositionGroup) -> io::Result<()> {
        let key = group.key;
        let at = stream_key(&key, true);
        let late = at < self.stream;
        if late {
            self.note_late(&group);
        } else {
            self.close_late_buckets()?;
            self.stream = at;
        }
        let seq = self.next_seq;
        let templates = std::mem::take(&mut group.templates);
        let mut waiting = Vec::with_capacity(templates.len());
        let mut alone = Bucket::default();
        let mut buckets = Vec::new();
        for template in templates {
            let end = is_half_mapped(&template).then(|| mapped_end(&template, &key)).flatten();
            match end {
                None => {
                    alone.templates.push(template);
                    alone.groups.push(seq);
                }
                Some(((lane0, lane1, contig, pos, reverse), _)) if late => {
                    let end = (contig, pos, reverse);
                    if self.late_end.is_some_and(|known| known != end) {
                        self.close_late_buckets()?;
                    }
                    self.late_end = Some(end);
                    buckets.push(((lane0, lane1, contig, pos, reverse), template));
                }
                Some(((.., contig, pos, _), start)) => {
                    self.pending.insert((past(contig, pos.max(start), 0), seq, waiting.len()));
                    waiting.push(Some(template));
                }
            }
        }
        let outstanding = waiting.len() + alone.templates.len() + buckets.len();
        let copies = Copies { group, waiting, outstanding, done: Vec::new() };
        let held = HeldGroup::Copies(copies);
        let (release, bytes) = ((0, false), 0);
        self.push(Held { seq, key, at, group: held, release, ends: None, sizes: None, bytes });
        for (bucket, template) in buckets {
            if !self.buckets.contains_key(&bucket) {
                self.late_buckets.push(bucket);
            }
            self.add_to_bucket(bucket, None, template, seq);
        }
        self.assign_bucket(alone)?;
        self.finish_if_done(seq)?;
        Ok(())
    }

    fn push(&mut self, held: Held) {
        self.next_seq += 1;
        self.held_bytes += held.bytes;
        self.held.push_back(held);
        self.max_held = self.max_held.max(self.held.len());
        self.max_held_bytes = self.max_held_bytes.max(self.held_bytes);
    }

    /// The index in `held` of the group numbered `seq`.
    fn position(&self, seq: u64) -> usize {
        let first = self.held.front().map_or(seq, |held| held.seq);
        usize::try_from(seq - first).expect("a held group")
    }

    fn note_late(&mut self, group: &FilteredPositionGroup) {
        let late = group.templates.iter().filter(|template| is_half_mapped(template)).count();
        let mut counts = self.counts.lock();
        if counts.late == 0 && late > 0 {
            log::warn!(
                "Half-mapped templates are sorted after the fully mapped pairs they may copy, so \
                 they are grouped on their own. Sort the input with this version of `fgumi sort \
                 --order template-coordinate` to put them into their molecules."
            );
        }
        counts.late += late as u64;
    }

    /// Matches the half-mapped templates whose ends the input has passed, or all of them at the
    /// end of the input.
    fn resolve(&mut self, all: bool) -> io::Result<()> {
        while let Some(&(at, seq, index)) = self.pending.first() {
            if !all && self.stream <= at {
                break;
            }
            self.pending.pop_first();
            self.resolve_one(seq, index)?;
        }
        Ok(())
    }

    fn resolve_one(&mut self, seq: u64, index: usize) -> io::Result<()> {
        let position = self.position(seq);
        let key = self.held[position].key;
        let HeldGroup::Copies(copies) = &mut self.held[position].group else {
            unreachable!("a held group of half-mapped templates");
        };
        let template = copies.waiting[index].take().expect("a waiting template");
        let Some((end, start)) = mapped_end(&template, &key) else {
            unreachable!("waiting templates have a mapped end");
        };
        let reader = self.end_reader;
        let mut found = Closest::default();
        if let Some(half) = reader.read_half(&template, &key) {
            let first = self.held.front().map_or(0, |held| held.seq);
            let edits = self.processor.effective_edits;
            let (.., contig, pos, _) = end;
            let lower = primary(contig, contig, pos);
            let start = self.held.partition_point(|held| held.at.0 < lower);
            let lowers = (start..self.held.len()).take_while(|&at| self.held[at].at.0 == lower);
            let uppers =
                self.index.get(&end).map(|seq| usize::try_from(seq - first).expect("held"));
            let candidates: Vec<usize> = lowers.chain(uppers).collect();
            for at in candidates {
                let held = &mut self.held[at];
                let (HeldGroup::Done(group), Some(ends)) = (&held.group, held.ends.as_mut()) else {
                    continue;
                };
                ends.offer(&half, &group.templates, reader, edits, at, &mut found);
            }
        }
        let found = found.get();
        if let Some((at, molecule)) = found {
            self.join(template, at, molecule);
            let HeldGroup::Copies(copies) = &mut self.held[position].group else {
                unreachable!("a held group of half-mapped templates");
            };
            copies.outstanding -= 1;
            return self.finish_if_done(seq);
        }
        let (.., contig, pos, reverse) = end;
        if self.early.contains_key(&end) {
            self.counts.lock().late += 1;
        } else if !reverse && start.saturating_sub(pos) > CLIP_REACH {
            self.counts.lock().beyond_reach += 1;
        }
        let close = past(contig, pos, CLIP_REACH);
        self.add_to_bucket(end, Some(close), template, seq);
        Ok(())
    }

    fn add_to_bucket(
        &mut self,
        key: BucketKey,
        close: Option<StreamKey>,
        template: Template,
        seq: u64,
    ) {
        let bucket = self.buckets.entry(key).or_insert_with(|| {
            if let Some(close) = close {
                self.closing.insert((close, self.next_bucket, key));
                self.next_bucket += 1;
            }
            Bucket::default()
        });
        bucket.templates.push(template);
        bucket.groups.push(seq);
    }

    /// Puts the half-mapped templates of the buckets no more templates can join into families.
    fn close_buckets(&mut self, all: bool) -> io::Result<()> {
        while let Some(&(close, _, key)) = self.closing.first() {
            if !all && self.stream <= close {
                break;
            }
            self.closing.pop_first();
            let bucket = self.buckets.remove(&key).expect("a bucket being closed");
            self.assign_bucket(bucket)?;
        }
        Ok(())
    }

    fn close_late_buckets(&mut self) -> io::Result<()> {
        self.late_end = None;
        for key in std::mem::take(&mut self.late_buckets) {
            if let Some(bucket) = self.buckets.remove(&key) {
                self.assign_bucket(bucket)?;
            }
        }
        Ok(())
    }

    /// Assigns the molecules of a bucket's templates and hands each back to its group.
    fn assign_bucket(&mut self, bucket: Bucket) -> io::Result<()> {
        let Bucket { mut templates, groups } = bucket;
        if templates.is_empty() {
            return Ok(());
        }
        let count = self.processor.assign_copies(&mut templates, self.assigner.as_deref())?;
        let base = self.next_mi;
        self.next_mi = base.checked_add(count).ok_or_else(|| {
            io::Error::other("MoleculeId offset overflow: cumulative MI counter exceeded u64::MAX")
        })?;
        let mut first: AHashMap<u64, (u64, bool)> = AHashMap::new();
        for (template, &seq) in templates.iter().zip(&groups) {
            if let Some(id) = template.mi.id() {
                let (known, apart) = first.entry(id).or_insert((seq, false));
                *apart |= *known != seq;
                *known = (*known).min(seq);
            }
        }
        let mut finished = Vec::new();
        for (mut template, seq) in templates.into_iter().zip(groups) {
            let family = template.mi.id().and_then(|id| first.get(&id)).copied();
            template.mi = template.mi.with_offset(base);
            let target = match family {
                Some((target, true)) => {
                    let key = self.held[self.position(target)].key;
                    place_family(&mut template, &key);
                    target
                }
                _ => seq,
            };
            let at = self.position(seq);
            let HeldGroup::Copies(origin) = &mut self.held[at].group else {
                unreachable!("a held group of half-mapped templates");
            };
            origin.outstanding -= 1;
            if origin.outstanding == 0 {
                finished.push(seq);
            }
            let at = self.position(target);
            let HeldGroup::Copies(copies) = &mut self.held[at].group else {
                unreachable!("a held group of half-mapped templates");
            };
            copies.done.push(template);
        }
        for seq in finished {
            self.finish_if_done(seq)?;
        }
        Ok(())
    }

    /// Turns a held group of half-mapped templates whose templates have all been placed into a
    /// group to write.
    fn finish_if_done(&mut self, seq: u64) -> io::Result<()> {
        let position = self.position(seq);
        let held = &mut self.held[position];
        let HeldGroup::Copies(copies) = &mut held.group else { return Ok(()) };
        if copies.outstanding > 0 {
            return Ok(());
        }
        let mut templates = std::mem::take(&mut copies.done);
        templates.sort_by(|a, b| {
            a.mi.to_vec_index().cmp(&b.mi.to_vec_index()).then_with(|| a.name().cmp(b.name()))
        });
        let FilteredPositionGroup { filter_counts, input_record_count, .. } =
            std::mem::replace(&mut copies.group, empty_group(held.key));
        self.processor.accumulators.with_slot(|acc| {
            acc.record_group(AHashMap::new(), &filter_counts);
        });
        self.processor.record_inline_metrics(&templates)?;
        let windows = self.processor.windows(&templates)?;
        let group = ProcessedPositionGroup {
            templates,
            family_sizes: AHashMap::new(),
            filter_counts,
            input_record_count,
            distinct_mi_count: 0,
            windows,
        };
        let bytes = group.estimate_heap_size();
        held.bytes = bytes;
        held.group = HeldGroup::Done(group);
        self.held_bytes += bytes;
        self.max_held_bytes = self.max_held_bytes.max(self.held_bytes);
        Ok(())
    }

    /// Puts `template` into `molecule`, with its molecule id and template coordinate.
    fn join(&mut self, mut template: Template, at: usize, molecule: MoleculeId) {
        let held = &mut self.held[at];
        let HeldGroup::Done(group) = &mut held.group else {
            unreachable!("molecules are in groups of pairs");
        };
        template.mi = molecule;
        let key = held.key;
        let tc = [
            key.ref_id1,
            key.pos1,
            i32::from(key.strand1),
            key.ref_id2,
            key.pos2,
            i32::from(key.strand2),
        ];
        for record in template.records_mut() {
            let record = record.as_mut_vec();
            fgumi_raw_bam::remove_tag(record, SamTag::TC);
            fgumi_raw_bam::append_i32_array_tag(record, SamTag::TC, &tc);
        }
        let sizes = held.sizes.get_or_insert_with(|| {
            let mut sizes = AHashMap::new();
            for index in group.templates.iter().filter_map(|t| t.mi.to_vec_index()) {
                *sizes.entry(index).or_insert(0) += 1;
            }
            Box::new(sizes)
        });
        let size = sizes.entry(molecule.to_vec_index().unwrap_or(0)).or_insert(0);
        let mut counts = self.counts.lock();
        counts.joined += 1;
        if *size > 0 {
            *counts.size_changes.entry(*size).or_insert(0) -= 1;
            *counts.size_changes.entry(*size + 1).or_insert(0) += 1;
        }
        *size += 1;
        drop(counts);
        let bytes = template.estimate_heap_size();
        held.bytes += bytes;
        self.held_bytes += bytes;
        self.max_held_bytes = self.max_held_bytes.max(self.held_bytes);
        let family = template.mi.to_vec_index();
        let at = (group.templates).partition_point(|known| {
            (known.mi.to_vec_index(), known.name()) <= (family, template.name())
        });
        group.templates.insert(at, template);
    }

    /// Writes the groups at the front that can no longer get a half-mapped template, and the
    /// oldest groups while the held groups take more than `max_bytes`.
    fn release(&mut self) -> io::Result<()> {
        while let Some(front) = self.held.front() {
            let ready = matches!(front.group, HeldGroup::Done(_)) && front.release < self.stream;
            if ready {
                self.release_front();
            } else if self.held_bytes > self.max_bytes {
                self.release_early()?;
            } else {
                break;
            }
        }
        Ok(())
    }

    /// Writes the oldest group before the input has passed its ends.
    fn release_early(&mut self) -> io::Result<()> {
        let Some(front) = self.held.front() else { return Ok(()) };
        let seq = front.seq;
        if let HeldGroup::Copies(_) = front.group {
            let waiting: Vec<_> = self.pending.iter().filter(|e| e.1 == seq).copied().collect();
            for entry in waiting {
                self.pending.remove(&entry);
                self.resolve_one(seq, entry.2)?;
            }
            let buckets: Vec<_> = (self.closing.iter())
                .filter(|(_, _, key)| self.buckets[key].groups.contains(&seq))
                .copied()
                .collect();
            for entry in buckets {
                self.closing.remove(&entry);
                let bucket = self.buckets.remove(&entry.2).expect("a bucket being closed");
                self.assign_bucket(bucket)?;
            }
            self.close_late_buckets()?;
        }
        let front = self.held.front().expect("a held group");
        if front.ends.is_some() {
            let ends: Vec<_> = front.ends.iter().flat_map(GroupEnds::joinable).collect();
            for end in ends {
                self.early.insert(end, front.release);
            }
            self.counts.lock().written_early += 1;
        }
        self.release_front();
        if self.early.len() > 1 << 16 {
            let stream = self.stream;
            self.early.retain(|_, release| *release >= stream);
        }
        Ok(())
    }

    fn release_front(&mut self) {
        let Some(held) = self.held.pop_front() else { return };
        let HeldGroup::Done(group) = held.group else {
            unreachable!("half-mapped templates are matched before they are written");
        };
        if let Some(end) = held.ends.as_ref().and_then(GroupEnds::upper) {
            self.index.remove(&end, held.seq);
        }
        self.held_bytes -= held.bytes;
        self.batch_templates += group.templates.len();
        self.batch.push(group);
        if self.batch_templates >= BATCH_TEMPLATES {
            self.seal_batch();
        }
    }

    /// Makes the groups written so far a batch.
    fn seal_batch(&mut self) {
        if self.batch.is_empty() {
            return;
        }
        let groups = std::mem::replace(&mut self.batch, Vec::with_capacity(BATCH_TEMPLATES / 4));
        self.batch_templates = 0;
        let ordinal = self.next_ordinal;
        self.next_ordinal += 1;
        self.ready.push_back(BatchedProcessedPositionGroups::new(ordinal, groups));
    }

    fn finish(&mut self) -> io::Result<()> {
        self.stream = (u64::MAX, true);
        self.resolve(true)?;
        self.close_buckets(true)?;
        self.close_late_buckets()?;
        while !self.held.is_empty() {
            self.release_front();
        }
        self.seal_batch();
        let mut counts = self.counts.lock();
        counts.max_held = counts.max_held.max(self.max_held);
        counts.max_held_bytes = counts.max_held_bytes.max(self.max_held_bytes);
        Ok(())
    }
}

fn empty_group(key: GroupKey) -> FilteredPositionGroup {
    let filter_counts = TemplateFilterCounts::new();
    let input_record_count = 0;
    FilteredPositionGroup {
        key,
        templates: Vec::new(),
        filter_counts,
        input_record_count,
        half_mapped: true,
    }
}

impl Step for JoinCopies {
    type Input = BatchedPendingPositionGroups;
    type Outputs = OrderedBytesSingle<BatchedProcessedPositionGroups>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "JoinHalfMappedGroups",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.unpushed.take()
            && let Err(again) = ctx.outputs.retry(unpushed)
        {
            self.unpushed.put(again);
            return Ok(StepOutcome::Contention);
        }
        if self.ready.is_empty() {
            if let Some(item) = ctx.input.pop() {
                self.add_batch(item)?;
            } else if ctx.input.is_drained() {
                if !self.finished {
                    self.finish()?;
                    self.finished = true;
                }
                if self.ready.is_empty() {
                    return Ok(StepOutcome::Finished);
                }
            } else {
                return Ok(StepOutcome::NoProgress);
            }
        }
        if let Some(batch) = self.ready.pop_front()
            && let Err(unpushed) = ctx.outputs.push(batch)
        {
            self.unpushed.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

/// Assign global `MoleculeId` offsets to every template in `processed`, advancing
/// the running `next_mi` counter by the group's `distinct_mi_count`.
///
/// The group reserves a contiguous block `[base, base + distinct_mi_count)`
/// from the global counter and shifts its templates' local MI ids by `base`.
///
/// # Errors
///
/// Returns an [`io::Error`] if the cumulative MI counter would exceed
/// [`u64::MAX`].
fn assign_mi_offset(next_mi: &mut u64, processed: &mut ProcessedPositionGroup) -> io::Result<()> {
    let count = processed.distinct_mi_count;
    let base = *next_mi;
    *next_mi = next_mi.checked_add(count).ok_or_else(|| {
        io::Error::other(
            "MoleculeId offset overflow: cumulative MI counter \
             exceeded u64::MAX",
        )
    })?;
    for template in &mut processed.templates {
        template.mi = template.mi.with_offset(base);
    }
    if let Some(windows) = &mut processed.windows {
        windows.rebase(base);
    }
    Ok(())
}

/// Build the `SerializeGroups` step for group: parallel, `ByItemOrdinal`.
/// Serializes each [`BatchedProcessedPositionGroups`] to raw BAM bytes
/// ([`DecompressedBlock`]).
///
/// Delegates to the shared
/// [`build_serialize_processed_groups_step`][`crate::pipeline::steps::serialize_processed::build_serialize_processed_groups_step`]
/// used by both the standalone `fgumi group` chain and the runall
/// `--stop-after group` fused path.
///
/// Only included in the chain when the stage is
/// [`StagePosition::Terminal`][`crate::pipeline::chains::builder::StagePosition`];
/// for `Intermediate` the chain tail stays as [`BatchedProcessedPositionGroups`]
/// for the next stage's input.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_serialize_step(
    limit_bytes: u64,
    assign_tag_bytes: [u8; 2],
    progress_counter: Arc<std::sync::atomic::AtomicU64>,
) -> ProcessWithWorkerState<
    BatchedProcessedPositionGroups,
    DecompressedBlock,
    impl Fn(&mut SerializeState, BatchedProcessedPositionGroups) -> io::Result<DecompressedBlock>
    + Send
    + Sync
    + 'static,
    SerializeState,
    impl Fn() -> SerializeState + Send + Sync + 'static,
> {
    build_serialize_processed_groups_step(limit_bytes, assign_tag_bytes, progress_counter)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grouper::ProcessedPositionGroup;

    /// Build a [`ProcessedPositionGroup`] carrying `distinct_mi_count` and the
    /// given local-id templates (each as a `MoleculeId::Single`).
    fn make_group(distinct_mi_count: u64, local_ids: &[u64]) -> ProcessedPositionGroup {
        let templates = local_ids
            .iter()
            .map(|&id| {
                let mut template = Template::new();
                template.mi = MoleculeId::Single(id);
                template
            })
            .collect();
        ProcessedPositionGroup {
            templates,
            family_sizes: AHashMap::default(),
            filter_counts: TemplateFilterCounts::default(),
            input_record_count: 0,
            distinct_mi_count,
            windows: None,
        }
    }

    #[test]
    fn assign_mi_offset_advances_counter_and_shifts_local_ids() {
        // Two groups; the second must be offset past the first's block.
        let mut item = BatchedProcessedPositionGroups::new(
            0,
            vec![make_group(2, &[0, 1]), make_group(3, &[0, 1, 2])],
        );
        let mut next_mi = 10;

        for group in &mut item.groups {
            assign_mi_offset(&mut next_mi, group).expect("no overflow");
        }

        // Counter advanced by 2 + 3 over the starting value of 10.
        assert_eq!(next_mi, 15);
        // First group offset by base 10.
        assert_eq!(item.groups[0].templates[0].mi, MoleculeId::Single(10));
        assert_eq!(item.groups[0].templates[1].mi, MoleculeId::Single(11));
        // Second group offset by base 12 (10 + first group's count of 2).
        assert_eq!(item.groups[1].templates[0].mi, MoleculeId::Single(12));
        assert_eq!(item.groups[1].templates[2].mi, MoleculeId::Single(14));
    }

    #[test]
    fn assign_mi_offset_errors_on_counter_overflow() {
        // A non-zero starting counter plus a u64::MAX block overflows.
        let mut next_mi = 1;

        let err = assign_mi_offset(&mut next_mi, &mut make_group(u64::MAX, &[]))
            .expect_err("cumulative MI counter should overflow");
        assert_eq!(err.kind(), io::ErrorKind::Other);
        assert!(err.to_string().contains("MoleculeId offset overflow"));
    }
}

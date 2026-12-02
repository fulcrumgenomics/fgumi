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
use crate::half_mapped::window::{GroupEnds, Molecule, closest};
use crate::half_mapped::{EndReader, attach, is_half_mapped, split_off_placed};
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
use fgumi_raw_bam::RawRecord;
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
        for (from, to) in copies.size_changes {
            if let Some(count) = family_size_counter.get_mut(&from) {
                *count -= 1;
            }
            *family_size_counter.entry(to).or_insert(0) += 1;
        }
        family_size_counter.retain(|_, count| *count > 0);
        if copies.joined > 0 {
            info!(
                "Half-mapped templates in the molecule of a fully mapped pair: {}",
                copies.joined
            );
        }
        if copies.late > 0 {
            info!("Half-mapped templates sorted after their window: {}", copies.late);
        }
        info!("Most position groups held for half-mapped templates: {}", copies.max_held);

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
    Processed(GroupKey, ProcessedPositionGroup),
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
            PendingPositionGroup::Processed(_, group) => group.estimate_heap_size(),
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

        let windows = self
            .realign_contigs
            .as_ref()
            .map(|c| crate::realign::window_group::compute_segment_windows(&templates, c))
            .transpose()
            .map_err(io::Error::other)?;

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

        // T1 fused inline-metrics tap: when a downstream consensus
        // stage in this chain requested `--metrics`, record this
        // position group's templates into the shared accumulator now,
        // reusing the already-decoded `Template`s (no second BAM read).
        // `header`/`library_index` are `Some` exactly when
        // `consensus_metrics` is (built together in `add_group`), so the
        // three-way match both drives the tap and unwraps the metrics
        // header/library index without a separate expect.
        if let (Some(consensus_metrics), Some(header), Some(library_index)) =
            (&self.consensus_metrics, &self.header, &self.library_index)
        {
            let infos = crate::inline_metrics_collector::coordinate_group_from_processed_position(
                &templates,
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

        Ok(ProcessedPositionGroup {
            templates,
            family_sizes,
            filter_counts,
            input_record_count,
            distinct_mi_count,
            windows,
        })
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
                pending.push(PendingPositionGroup::Processed(key, group));
            }
            Ok(BatchedPendingPositionGroups { batch_serial, groups: pending })
        },
    )
}

/// How far past its end the alignment start of a half-mapped template's read can be, from soft
/// clipping, for the template to join the molecule.
const CLIP_REACH: i32 = 1_000;

/// The half-mapped templates that `group` put into molecules or left on their own.
#[derive(Debug, Default)]
pub(crate) struct CopyCounts {
    /// Put into the molecule of a fully mapped pair.
    pub(crate) joined: u64,
    /// Sorted after the pairs they may copy were written, so left on their own.
    pub(crate) late: u64,
    /// Each family that grew, from one size to the next.
    pub(crate) size_changes: Vec<(usize, usize)>,
    /// The most position groups held at once.
    pub(crate) max_held: usize,
}

/// Where the input is, in template-coordinate order: the first lane of the sort key (contigs and
/// lower position), and whether the half-mapped templates there have been reached.
type StreamKey = (u64, bool);

/// The first lane of the template-coordinate sort key of `key`'s position, whose contigs keep
/// their low 16 bits.
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
fn primary(tid1: i32, tid2: i32, pos: i32) -> u64 {
    let rank =
        |tid: i32| if tid == GroupKey::UNKNOWN_REF { 0xFFFF } else { u64::from(tid.max(0) as u16) };
    rank(tid1) << 48 | rank(tid2) << 32 | u64::from((pos as u32) ^ 0x8000_0000)
}

/// Where a group is in the input.
fn stream_key(key: &GroupKey, copies: bool) -> StreamKey {
    if key.ref_id1 == GroupKey::UNKNOWN_REF {
        (u64::MAX, true)
    } else if copies {
        (primary(key.ref_id1, key.ref_id1, key.pos1), true)
    } else {
        (primary(key.ref_id1, key.ref_id2, key.pos1), false)
    }
}

enum HeldGroup {
    Done(ProcessedPositionGroup),
    /// Half-mapped templates to be matched once the input has passed their ends.
    Copies(FilteredPositionGroup),
}

struct Held {
    seq: u64,
    key: GroupKey,
    group: HeldGroup,
    /// The group is written once the input is past this.
    release: StreamKey,
    ends: Option<GroupEnds>,
    joined: bool,
}

/// Assigns global molecule ids to groups and writes them in order, holding back the groups whose
/// molecules may yet get a half-mapped template. Such a template sorts by the alignment start of
/// its mapped read, so the molecules with an end where it is mapped are read before it or shortly
/// after; it is matched once the input has passed that end, and put into its molecule.
///
/// A group is held until the input is past its molecules' upper end (or only their lower end,
/// for molecules longer than `max_span` or on two contigs), plus [`CLIP_REACH`].
pub(crate) struct JoinCopies {
    processor: Arc<GroupProcessor>,
    end_reader: EndReader,
    max_span: i32,
    next_mi: u64,
    next_seq: u64,
    stream: StreamKey,
    held: std::collections::VecDeque<Held>,
    /// The held groups of half-mapped templates, by when they can be matched.
    pending: std::collections::BTreeSet<(StreamKey, u64)>,
    assigner: Option<Box<dyn crate::assigner::UmiAssigner>>,
    counts: Arc<parking_lot::Mutex<CopyCounts>>,
    released: Vec<ProcessedPositionGroup>,
    max_held: usize,
    next_ordinal: u64,
    unpushed: HeldSlot<Unpushed<BatchedProcessedPositionGroups>>,
    limit_bytes: u64,
}

impl JoinCopies {
    pub(crate) fn new(
        processor: Arc<GroupProcessor>,
        max_span: u32,
        counts: Arc<parking_lot::Mutex<CopyCounts>>,
        limit_bytes: u64,
    ) -> Self {
        Self {
            end_reader: processor.end_reader(),
            assigner: processor.batch_assigner(),
            processor,
            max_span: i32::try_from(max_span).unwrap_or(i32::MAX),
            next_mi: 0,
            next_seq: 0,
            stream: (0, false),
            held: std::collections::VecDeque::new(),
            pending: std::collections::BTreeSet::new(),
            counts,
            released: Vec::new(),
            max_held: 0,
            next_ordinal: 0,
            unpushed: HeldSlot::new(),
            limit_bytes,
        }
    }

    fn add_batch(&mut self, item: BatchedPendingPositionGroups) -> io::Result<()> {
        for group in item.groups {
            match group {
                PendingPositionGroup::Processed(key, group) => self.add_pairs(key, group)?,
                PendingPositionGroup::HalfMapped(group) => self.add_copies(group)?,
            }
            self.resolve(false)?;
            self.release();
        }
        Ok(())
    }

    fn add_pairs(&mut self, key: GroupKey, mut group: ProcessedPositionGroup) -> io::Result<()> {
        assign_mi_offset(&mut self.next_mi, &mut group)?;
        self.stream = self.stream.max(stream_key(&key, false));
        let seq = self.next_seq;
        let intra = key.has_mate_position() && key.ref_id1 == key.ref_id2;
        let upper = intra && key.pos2.saturating_sub(key.pos1) <= self.max_span;
        let (ends, release) = if intra && !group.templates.is_empty() {
            let end = if upper { key.pos2 } else { key.pos1 };
            let release = (primary(key.ref_id1, key.ref_id1, end.saturating_add(CLIP_REACH)), true);
            (Some(GroupEnds::new(key, upper)), release)
        } else {
            (None, (0, false))
        };
        self.push(Held { seq, key, group: HeldGroup::Done(group), release, ends, joined: false });
        Ok(())
    }

    fn add_copies(&mut self, group: FilteredPositionGroup) -> io::Result<()> {
        let at = stream_key(&group.key, true);
        let key = group.key;
        if at < self.stream {
            self.note_late(&group);
            let group = self.alone(group)?;
            let held = HeldGroup::Done(group);
            let release = (0, false);
            let seq = self.next_seq;
            self.push(Held { seq, key, group: held, release, ends: None, joined: false });
            return Ok(());
        }
        self.stream = at;
        let last_end = group
            .templates
            .iter()
            .filter_map(|template| self.end_reader.read_half(template, 0, &key))
            .map(|half| half.pos())
            .fold(key.pos1, i32::max);
        let resolve = (primary(key.ref_id1, key.ref_id1, last_end), true);
        let seq = self.next_seq;
        self.pending.insert((resolve, seq));
        let held = HeldGroup::Copies(group);
        self.push(Held { seq, key, group: held, release: (0, false), ends: None, joined: false });
        Ok(())
    }

    fn push(&mut self, held: Held) {
        self.next_seq += 1;
        self.held.push_back(held);
        self.max_held = self.max_held.max(self.held.len());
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

    /// Matches the held half-mapped templates whose ends the input has passed, or all of them at
    /// the end of the input.
    fn resolve(&mut self, all: bool) -> io::Result<()> {
        while let Some(&(at, seq)) = self.pending.first() {
            if !all && self.stream < at {
                break;
            }
            self.pending.pop_first();
            let first = self.held.front().map_or(seq, |held| held.seq);
            let index = usize::try_from(seq - first).expect("a held group");
            let placeholder = HeldGroup::Copies(empty_group(self.held[index].key));
            let HeldGroup::Copies(mut group) =
                std::mem::replace(&mut self.held[index].group, placeholder)
            else {
                unreachable!("a held group of half-mapped templates");
            };
            let key = group.key;
            let templates = std::mem::take(&mut group.templates);
            for template in templates {
                let reader = self.end_reader;
                let found = reader.read_half(&template, 0, &key).and_then(|half| {
                    let groups = self.held.iter_mut().enumerate().filter_map(|(at, held)| {
                        let HeldGroup::Done(group) = &held.group else { return None };
                        Some((at, held.ends.as_mut()?, group.templates.as_slice()))
                    });
                    closest(groups, &half, reader, self.processor.effective_edits)
                });
                match found {
                    Some((at, molecule)) => self.join(template, at, molecule),
                    None => group.templates.push(template),
                }
            }
            self.held[index].group = HeldGroup::Done(self.alone(group)?);
        }
        Ok(())
    }

    /// Assigns the molecules of half-mapped templates that copy no pair.
    fn alone(&mut self, group: FilteredPositionGroup) -> io::Result<ProcessedPositionGroup> {
        let assigner = self.assigner.as_deref();
        let mut group = self.processor.process(group, assigner, self.end_reader)?;
        assign_mi_offset(&mut self.next_mi, &mut group)?;
        Ok(group)
    }

    /// Puts `template` into `molecule`, with its molecule id and template coordinate.
    fn join(&mut self, mut template: Template, at: usize, molecule: Molecule) {
        let held = &mut self.held[at];
        let HeldGroup::Done(group) = &mut held.group else {
            unreachable!("molecules are in groups of pairs");
        };
        let is_r2 = template.r1().is_none_or(RawRecord::is_unmapped);
        template.mi = match (self.processor.strategy, is_r2 == molecule.second) {
            (Strategy::Paired, true) => MoleculeId::PairedA(molecule.id),
            (Strategy::Paired, false) => MoleculeId::PairedB(molecule.id),
            _ => MoleculeId::Single(molecule.id),
        };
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
        let family = template.mi.to_vec_index();
        let size = group.templates.iter().filter(|known| known.mi.to_vec_index() == family).count();
        let mut counts = self.counts.lock();
        counts.joined += 1;
        counts.size_changes.push((size, size + 1));
        drop(counts);
        group.templates.push(template);
        held.joined = true;
    }

    /// Writes the groups at the front that can no longer get a half-mapped template.
    fn release(&mut self) {
        while let Some(front) = self.held.front() {
            let ready = match &front.group {
                HeldGroup::Done(_) => front.release < self.stream,
                HeldGroup::Copies(_) => false,
            };
            if !ready {
                break;
            }
            self.release_front();
        }
    }

    fn release_front(&mut self) {
        let Some(held) = self.held.pop_front() else { return };
        let HeldGroup::Done(mut group) = held.group else {
            unreachable!("half-mapped templates are matched before they are written");
        };
        if held.joined {
            group.templates.sort_by(|a, b| {
                a.mi.to_vec_index().cmp(&b.mi.to_vec_index()).then_with(|| a.name().cmp(b.name()))
            });
        }
        self.released.push(group);
    }

    fn finish(&mut self) -> io::Result<()> {
        self.stream = (u64::MAX, true);
        self.resolve(true)?;
        while !self.held.is_empty() {
            self.release_front();
        }
        let mut counts = self.counts.lock();
        counts.max_held = counts.max_held.max(self.max_held);
        Ok(())
    }

    fn take_released(&mut self) -> Option<BatchedProcessedPositionGroups> {
        if self.released.is_empty() {
            return None;
        }
        let groups = std::mem::take(&mut self.released);
        let ordinal = self.next_ordinal;
        self.next_ordinal += 1;
        Some(BatchedProcessedPositionGroups::new(ordinal, groups))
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
        if let Some(item) = ctx.input.pop() {
            self.add_batch(item)?;
        } else if ctx.input.is_drained() {
            self.finish()?;
            if self.released.is_empty() {
                return Ok(StepOutcome::Finished);
            }
        } else {
            return Ok(StepOutcome::NoProgress);
        }
        if let Some(batch) = self.take_released()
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

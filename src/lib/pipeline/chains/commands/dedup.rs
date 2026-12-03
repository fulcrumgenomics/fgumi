//! Chain builder for `Stage::Dedup`.
//!
//! Phase 2 (T2.12) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.3) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the dedup-specific types and step factories that the builder
//! imports: `DedupSerializeState`, `DedupFinalizeHook`, and the three
//! step-factory functions used by `ChainBuilder::add_dedup`.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use ahash::AHashMap;
use anyhow::{Result, bail};

use crate::commands::dedup::{
    BatchedProcessedDedupGroups, CollectedDedupMetrics, DedupCounts, DedupPassthrough,
    DuplicationLadderRecorder, ProcessedDedupGroup, process_position_group, write_dedup_metrics,
    write_duplication_ladder, write_family_size_histogram,
};
use crate::half_mapped::pair_ends::{PairEndBuffer, PairEnds};
use crate::half_mapped::{
    EndReader, MappedEnd, StreamKey, is_half_mapped, mapped_end, past, place_family, stream_key,
};
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::steps::group::position::BatchedRawPositionGroups;
use crate::pipeline::steps::process::{
    ProcessOrdered, ProcessWithWorkerState, process_ordered, process_with_worker_state,
};
use crate::pipeline::steps::types::DecompressedBlock;
use crate::sam::SamTag;
use crate::template::Template;
use crate::template_filter::TemplateFilterConfig;
use fgumi_bam_io::GroupKey;
use fgumi_bam_io::LibraryIndex;
use fgumi_raw_bam::RawRecordView;

/// Serialize worker state for the dedup pipeline's output step.
///
/// Defined at module level (not inside a function body) to avoid the
/// `clippy::items_after_statements` lint that fires when a struct is defined
/// after executable statements in a function body.
///
/// `pub(crate)` so `ChainBuilder` can reference it when constructing the
/// dedup step sequence in `add_dedup`.
pub(crate) struct DedupSerializeState {
    scratch: Vec<u8>,
    mi_buf: String,
}

impl DedupSerializeState {
    pub(crate) fn new() -> Self {
        Self { scratch: Vec::with_capacity(512), mi_buf: String::with_capacity(16) }
    }

    pub(crate) fn mi_buf_mut(&mut self) -> &mut String {
        &mut self.mi_buf
    }

    /// Load `raw` into scratch, update the MI tag in-place, and return the
    /// resulting bytes. Encapsulates the split-borrow needed to update both
    /// `scratch` and use `mi_buf` as the new tag value.
    pub(crate) fn apply_mi_tag(&mut self, raw: &[u8], assign_tag_bytes: [u8; 2]) -> &[u8] {
        self.scratch.clear();
        self.scratch.extend_from_slice(raw);
        fgumi_raw_bam::update_string_tag(
            &mut self.scratch,
            assign_tag_bytes,
            self.mi_buf.as_bytes(),
        );
        &self.scratch
    }
}

impl crate::pipeline::core::item::HeapSize for DedupSerializeState {}

/// Post-pipeline finalize hook for dedup. Reduces per-thread metrics,
/// writes the optional metrics file and family-size histogram, logs the
/// summary banner, checks for missing `tc` tags, and calls
/// `timer.log_completion`.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_dedup`.
pub(crate) struct DedupFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    pub(crate) metrics_path: Option<std::path::PathBuf>,
    pub(crate) family_size_histogram_path: Option<std::path::PathBuf>,
    /// `--duplication-ladder` output path paired with the recorder accumulated
    /// by the serial MI-assign step; `Some` exactly when the flag is set. A
    /// single `Option<(path, recorder)>` (rather than two coupled `Option`s)
    /// makes the "both or neither" invariant unrepresentable-when-broken, so
    /// finalize needs no runtime assert. The recorder is held behind an `Arc`
    /// shared with the MI-assign step, so the ladder is read here **through the
    /// lock** rather than by `Arc::try_unwrap` — the step's clone may still be
    /// alive when finalize hooks run.
    pub(crate) duplication_ladder:
        Option<(std::path::PathBuf, Arc<parking_lot::Mutex<DuplicationLadderRecorder>>)>,
    /// Library index resolved from the input header, needed for the per-library
    /// metrics rows.
    pub(crate) library_index: LibraryIndex,
    /// Metrics `sample` value (resolved from `--sample` or the read groups of
    /// the header the chain was built with).
    pub(crate) sample: String,
    /// On a fused align chain, resolve the library index and sample from the
    /// same completed header used to decode the per-record library IDs.
    pub(crate) runtime_header: Option<RuntimeHeader>,
    /// The ends of fully mapped pairs kept to find half-mapped copies, unless that is turned off.
    pub(crate) pair_ends: Option<Arc<parking_lot::Mutex<PairEnds>>>,
    pub(crate) timer: OperationTimer,
}

/// The run-time output header a [`DedupFinalizeHook`] consults to resolve
/// library IDs in the same order as decode and to resolve the metrics sample.
pub(crate) struct RuntimeHeader {
    pub(crate) handle: crate::pipeline::core::header::HeaderHandle,
    /// `--dedup::sample`, which wins over the read groups.
    pub(crate) sample_override: Option<String>,
}

impl RuntimeHeader {
    /// The metrics `sample` from the resolved run-time header (`fallback` if
    /// it never resolved).
    fn resolve_sample(&self, fallback: String) -> String {
        let Some(Ok(header)) = self.handle.try_get() else {
            return fallback;
        };
        crate::commands::dedup::resolve_sample(header, self.sample_override.as_deref())
    }
}

impl FinalizeHook for DedupFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let DedupFinalizeHook {
            accumulators,
            metrics_path,
            family_size_histogram_path,
            duplication_ladder,
            library_index,
            sample,
            runtime_header,
            pair_ends,
            timer,
        } = *self;
        let library_index = match runtime_header.as_ref().and_then(|h| h.handle.try_get()) {
            Some(header) => LibraryIndex::from_header(header?)?,
            None => library_index,
        };
        let sample = match &runtime_header {
            Some(runtime) => runtime.resolve_sample(sample),
            None => sample,
        };

        // Reduce per-thread accumulators into per-library counts + a grand total.
        let mut final_counts_by_library: AHashMap<u16, DedupCounts> = AHashMap::new();
        let mut final_family_sizes: AHashMap<usize, u64> = AHashMap::new();
        for slot in accumulators.slots() {
            let acc = slot.lock();
            for (&library_idx, counts) in &acc.dedup_counts_by_library {
                final_counts_by_library.entry(library_idx).or_default().merge(counts);
            }
            for (&size, &count) in &acc.family_sizes {
                *final_family_sizes.entry(size).or_insert(0) += count;
            }
        }

        // Total across all libraries: the summary log, the `tc`-tag check, and
        // the metrics file's aggregate "All Reads" row.
        let mut final_counts = DedupCounts::default();
        for library_counts in final_counts_by_library.values() {
            final_counts.merge(library_counts);
        }

        // Write metrics file if requested (per-library rows + aggregate).
        if let Some(ref path) = metrics_path {
            write_dedup_metrics(
                &final_counts_by_library,
                &final_counts,
                &library_index,
                &sample,
                path,
            )?;
        }

        // Write family-size histogram if requested.
        if let Some(ref path) = family_size_histogram_path {
            write_family_size_histogram(&final_family_sizes, path)?;
        }

        // Write the duplication ladder if requested. Accessed through
        // the lock (not `Arc::try_unwrap`): the serial MI-assign step holds a
        // clone of this `Arc` that may still be alive here.
        if let Some((path, recorder)) = duplication_ladder {
            let mut guard = recorder.lock();
            guard.finish();
            write_duplication_ladder(&guard, &library_index, &path)?;
        }

        // Log summary banner (verbatim from the original execute).
        log::info!(
            "Deduplication complete: {} templates ({} unique, {} duplicates, {:.2}% duplicate rate)",
            final_counts.total_templates,
            final_counts.unique_templates,
            final_counts.duplicate_templates,
            final_counts.duplicate_rate() * 100.0
        );
        crate::umi::warn_too_long_to_correct(final_counts.too_long_to_correct);

        // Check for missing tc tags (bail verbatim from the original execute).
        if final_counts.missing_tc_tag > 0 {
            bail!(
                "{} secondary/supplementary reads are missing the `tc` tag.\n\n\
                The `tc` tag is required for correct UMI-aware deduplication of \
                secondary and supplementary alignments. This tag is added by \
                `fgumi zipper` during the merge of unmapped and mapped BAMs.\n\n\
                To fix this, re-run your pipeline starting from `fgumi zipper`:\n  \
                fgumi zipper -i aligned.bam --unmapped unmapped.bam -r reference.fa -o merged.bam\n  \
                fgumi sort -i merged.bam -o sorted.bam --order template-coordinate\n  \
                fgumi dedup -i sorted.bam -o deduped.bam",
                final_counts.missing_tc_tag
            );
        }

        // Report filtered templates identically to the non-chain path (shared
        // helper, so the two paths cannot drift).
        crate::commands::dedup::log_filtered_templates(&final_counts.filter_counts);
        crate::commands::dedup::log_passthrough_templates(&final_counts);
        if let Some(pair_ends) = pair_ends {
            let pair_ends = pair_ends.lock();
            log::info!(
                "Most memory held for the ends of fully mapped pairs: {} MiB",
                pair_ends.peak_heap_size().div_ceil(1 << 20)
            );
            if pair_ends.dropped() > 0 {
                log::warn!(
                    "{} ends of fully mapped pairs could not be kept, so their half-mapped copies \
                     were not marked",
                    pair_ends.dropped()
                );
            }
        }

        timer.log_completion(final_counts.total_reads);

        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Step factories — extracted from ChainBuilder::add_dedup (T3a.3 review M2).
//
// Each factory receives its captured state as plain arguments and returns the
// concrete step type (via the constructor's return type). Returning
// `impl Step<...>` is blocked here because the closure types embed in
// opaque-return position and cannot name themselves, so we return the concrete
// `Process*` structs directly (the same pattern used by the correct-step
// factories in `steps::correct`).
// ─────────────────────────────────────────────────────────────────────────────

/// Build the `DedupProcess` step: parallel, `ByItemOrdinal`, processes each
/// position group through [`process_position_group`] and accumulates per-thread
/// metrics, except those of groups with half-mapped templates left to resolve.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_dedup`.
#[allow(clippy::type_complexity, clippy::too_many_arguments)]
pub(crate) fn build_process_step(
    limit_bytes: u64,
    filter_config: TemplateFilterConfig,
    effective_strategy: crate::assigner::Strategy,
    effective_edits: u32,
    index_threshold: fgumi_umi::IndexThreshold,
    raw_tag: SamTag,
    min_umi_length: Option<usize>,
    no_umi: bool,
    passthrough: DedupPassthrough,
    half_mapped_copies: bool,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedProcessedDedupGroups,
    impl Fn(BatchedRawPositionGroups) -> std::io::Result<BatchedProcessedDedupGroups>
    + Send
    + Sync
    + 'static,
> {
    process_ordered::<BatchedRawPositionGroups, BatchedProcessedDedupGroups, _>(
        "DedupProcess",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> std::io::Result<BatchedProcessedDedupGroups> {
            let BatchedRawPositionGroups { batch_serial, groups } = item;
            let mut processed_batch: Vec<ProcessedDedupGroup> = Vec::with_capacity(groups.len());
            let assigner =
                effective_strategy.new_assigner_full(effective_edits, 1, index_threshold);
            let mut pair_ends = PairEndBuffer::default();
            let last_contig = groups.last().map(|group| group.group_key.ref_id1);
            for (index, group) in groups.into_iter().enumerate() {
                assigner.reset();
                let processed = process_position_group(
                    group,
                    &filter_config,
                    assigner.as_ref(),
                    effective_edits,
                    raw_tag,
                    min_umi_length,
                    no_umi,
                    passthrough,
                    half_mapped_copies.then_some(&mut pair_ends),
                    index,
                )?;
                processed_batch.push(processed);
            }
            Ok(BatchedProcessedDedupGroups {
                batch_serial,
                groups: processed_batch,
                pair_ends,
                last_contig,
            })
        },
    )
}

/// How far before its alignment start a half-mapped template's read can be soft-clipped and still
/// be deduplicated with the others of its end.
const CLIP_REACH: i32 = 1_000;

/// Half-mapped templates of one end, from any group, with where each is written: the batch and
/// the group in it.
type Bucket = Vec<((u64, usize), Template)>;

/// A half-mapped template waiting for the input to pass its end, with where it is written and its
/// end.
type Waiting = ((u64, usize), MappedEnd, Template);

/// A batch whose groups wait for their half-mapped templates.
struct HeldBatch {
    batch: BatchedProcessedDedupGroups,
    outstanding: usize,
}

/// The serial `DedupHalfMapped` step: assigns monotonically increasing MI offsets to each batch,
/// and deduplicates the half-mapped templates sorted apart from any pair with the others of their
/// end (library, cell barcode, contig, unclipped 5' position and strand), whatever their alignment
/// start, marking those that copy a fully mapped pair.
///
/// Such a template sorts by the alignment start of its mapped read, so the others of its end and
/// the pairs it may copy are read before it or soon after: its batch is held until the input has
/// passed its end by [`CLIP_REACH`]. In the order of other tools, where half-mapped templates come
/// after every pair of their contig, the templates of one end are read one after another.
///
/// The `--duplication-ladder` is recorded here, per position group in input order, as is the
/// memory held for the ends of fully mapped pairs.
pub(crate) struct DedupHalfMapped {
    edits: u32,
    end_reader: EndReader,
    assigner: Box<dyn crate::assigner::UmiAssigner>,
    raw_tag: SamTag,
    min_umi_length: Option<usize>,
    no_umi: bool,
    pair_ends: Option<Arc<parking_lot::Mutex<PairEnds>>>,
    max_memory: u64,
    warned: bool,
    accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    ladder_recorder: Option<Arc<parking_lot::Mutex<DuplicationLadderRecorder>>>,
    next_mi: u64,
    /// Ids that tell the molecules of the ends of fully mapped pairs apart.
    next_end_id: u64,
    stream: StreamKey,
    held: std::collections::VecDeque<HeldBatch>,
    /// Templates waiting for the input to pass their end: when, a number to keep them apart,
    /// where they are written, and their end.
    pending: std::collections::BTreeMap<(StreamKey, u64), Waiting>,
    next_pending: u64,
    buckets: AHashMap<MappedEnd, Bucket>,
    /// The buckets of templates read in order, by when no more templates can join them.
    closing: std::collections::BTreeSet<(StreamKey, u64, MappedEnd)>,
    next_bucket: u64,
    /// The bucket of templates read after the pairs of their contig, full once another end is read.
    late: Option<MappedEnd>,
    ready: std::collections::VecDeque<BatchedProcessedDedupGroups>,
    finished: bool,
    unpushed: HeldSlot<Unpushed<BatchedProcessedDedupGroups>>,
    limit_bytes: u64,
}

impl DedupHalfMapped {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        limit_bytes: u64,
        strategy: crate::assigner::Strategy,
        edits: u32,
        index_threshold: fgumi_umi::IndexThreshold,
        raw_tag: SamTag,
        min_umi_length: Option<usize>,
        no_umi: bool,
        pair_ends: Option<Arc<parking_lot::Mutex<PairEnds>>>,
        max_memory: u64,
        accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
        ladder_recorder: Option<Arc<parking_lot::Mutex<DuplicationLadderRecorder>>>,
    ) -> Self {
        Self {
            edits,
            end_reader: EndReader::new(*raw_tag, no_umi, !no_umi, min_umi_length),
            assigner: strategy.new_assigner_full(edits, 1, index_threshold),
            raw_tag,
            min_umi_length,
            no_umi,
            pair_ends,
            max_memory,
            warned: false,
            accumulators,
            ladder_recorder,
            next_mi: 0,
            next_end_id: 0,
            stream: (0, false),
            held: std::collections::VecDeque::new(),
            pending: std::collections::BTreeMap::new(),
            next_pending: 0,
            buckets: AHashMap::new(),
            closing: std::collections::BTreeSet::new(),
            next_bucket: 0,
            late: None,
            ready: std::collections::VecDeque::new(),
            finished: false,
            unpushed: HeldSlot::new(),
            limit_bytes,
        }
    }

    fn add_batch(&mut self, mut item: BatchedProcessedDedupGroups) -> std::io::Result<()> {
        let buffer = std::mem::take(&mut item.pair_ends);
        if let Some(pair_ends) = &self.pair_ends {
            let mut bases = Vec::with_capacity(item.groups.len());
            for group in &item.groups {
                bases.push(self.next_end_id);
                self.next_end_id += group.distinct_mi_count;
            }
            pair_ends.lock().add(&buffer.reader(), |group| bases[group]);
        }
        let serial = item.batch_serial;
        let last_contig = item.last_contig;
        let mut pending: Vec<Vec<Template>> =
            item.groups.iter_mut().map(|group| std::mem::take(&mut group.pending)).collect();
        let outstanding = pending.iter().map(Vec::len).sum();
        self.held.push_back(HeldBatch { batch: item, outstanding });
        for (index, templates) in pending.iter_mut().enumerate() {
            let group = &mut self.held.back_mut().expect("the batch just held").batch.groups[index];
            assign_mi_offset(&mut self.next_mi, group)?;
            let key = group.key;
            let copies = !key.has_mate_position();
            let at = stream_key(&key, copies);
            let late = copies && at < self.stream;
            if !late {
                self.stream = self.stream.max(at);
            }
            if !copies {
                self.close_late()?;
            }
            for template in std::mem::take(templates) {
                let Some((end, start)) = mapped_end(&template, &key) else {
                    unreachable!("half-mapped templates have a mapped end");
                };
                if late {
                    if self.late.is_some_and(|known| known != end) {
                        self.close_late()?;
                    }
                    self.late = Some(end);
                    self.buckets.entry(end).or_default().push(((serial, index), template));
                } else {
                    let (.., contig, pos, _) = end;
                    let at = past(contig, pos.max(start), 0);
                    self.pending.insert((at, self.next_pending), ((serial, index), end, template));
                    self.next_pending += 1;
                }
            }
            self.resolve(false);
            self.close_buckets(false)?;
        }
        if let Some(pair_ends) = &self.pair_ends {
            let mut pair_ends = pair_ends.lock();
            pair_ends.release(last_contig);
            let held = pair_ends.heap_size() as u64;
            if held > self.max_memory && !self.warned {
                self.warned = true;
                log::warn!(
                    "The ends of fully mapped pairs kept to find their half-mapped copies take \
                     {} MiB, more than --max-memory ({} MiB); --no-half-mapped-copies keeps none",
                    held >> 20,
                    self.max_memory >> 20,
                );
            }
        }
        self.release();
        Ok(())
    }

    /// Puts the templates whose ends the input has passed into the bucket of their end.
    fn resolve(&mut self, all: bool) {
        while let Some(entry) = self.pending.first_entry() {
            if !all && self.stream <= entry.key().0 {
                break;
            }
            let (origin, end, template) = entry.remove();
            let bucket = self.buckets.entry(end).or_insert_with(|| {
                self.closing.insert((past(end.2, end.3, CLIP_REACH), self.next_bucket, end));
                self.next_bucket += 1;
                Vec::new()
            });
            bucket.push((origin, template));
        }
    }

    fn close_buckets(&mut self, all: bool) -> std::io::Result<()> {
        while let Some(&(close, _, end)) = self.closing.first() {
            if !all && self.stream <= close {
                break;
            }
            self.closing.pop_first();
            if let Some(bucket) = self.buckets.remove(&end) {
                self.dedup_bucket(end, bucket)?;
            }
        }
        Ok(())
    }

    fn close_late(&mut self) -> std::io::Result<()> {
        if let Some(end) = self.late.take()
            && let Some(bucket) = self.buckets.remove(&end)
        {
            self.dedup_bucket(end, bucket)?;
        }
        Ok(())
    }

    /// Deduplicates the templates of one end and hands each back to its group.
    fn dedup_bucket(&mut self, end: MappedEnd, bucket: Bucket) -> std::io::Result<()> {
        let (library, cell, contig, pos, reverse) = end;
        let key = GroupKey::single(contig, pos, u8::from(reverse), library, cell, 0);
        let reader = self.end_reader;
        let edits = self.edits;
        let mut pair_ends = self.pair_ends.as_ref().map(|pair_ends| pair_ends.lock());
        let is_copy = |template: &Template| match (&mut pair_ends, reader.read_half(template, &key))
        {
            (Some(known), Some(half)) => known.is_copy(&half, edits),
            _ => false,
        };
        let (items, counts, family_sizes, ids) = crate::commands::dedup::dedup_half_mapped(
            bucket,
            self.assigner.as_ref(),
            self.raw_tag,
            self.min_umi_length,
            self.no_umi,
            is_copy,
        )?;
        drop(pair_ends);
        let base = self.next_mi;
        self.next_mi = base.checked_add(ids).ok_or_else(|| {
            std::io::Error::other(
                "MoleculeId offset overflow: cumulative MI counter exceeded u64::MAX",
            )
        })?;
        let first = self.held.front().map_or(0, |held| held.batch.batch_serial);
        let position = |serial: u64| usize::try_from(serial - first).expect("a held batch");
        let mut families: AHashMap<u64, ((u64, usize), bool)> = AHashMap::new();
        for (origin, template) in &items {
            if let Some(id) = template.mi.id() {
                let (known, apart) = families.entry(id).or_insert((*origin, false));
                *apart |= known != origin;
                *known = (*known).min(*origin);
            }
        }
        let mut counted = false;
        for ((serial, index), mut template) in items {
            let family = template.mi.id().and_then(|id| families.get(&id)).copied();
            template.mi = template.mi.with_offset(base);
            self.held[position(serial)].outstanding -= 1;
            let (serial, index) = match family {
                Some((target, true)) => {
                    let key = self.held[position(target.0)].batch.groups[target.1].key;
                    place_family(&mut template, &key);
                    target
                }
                _ => (serial, index),
            };
            let held = &mut self.held[position(serial)];
            let group = &mut held.batch.groups[index];
            if !counted {
                group.dedup_counts.merge(&counts);
                for (&size, &count) in &family_sizes {
                    *group.family_sizes.entry(size).or_insert(0) += count;
                }
                counted = true;
            }
            group.templates.push(template);
        }
        Ok(())
    }

    /// Writes the batches at the front whose half-mapped templates have all been deduplicated.
    fn release(&mut self) {
        while self.held.front().is_some_and(|held| held.outstanding == 0) {
            let HeldBatch { mut batch, .. } = self.held.pop_front().expect("a held batch");
            for group in &mut batch.groups {
                if group.templates.iter().any(is_half_mapped) {
                    group.templates.sort_by(|a, b| {
                        let key =
                            |t: &Template| (t.mi.to_vec_index().is_none(), t.mi.to_vec_index());
                        key(a).cmp(&key(b)).then_with(|| a.name().cmp(b.name()))
                    });
                }
            }
            self.accumulators.with_slot(|acc| {
                for group in &batch.groups {
                    acc.record(group);
                }
            });
            if let Some(recorder) = &self.ladder_recorder {
                let mut guard = recorder.lock();
                for group in &batch.groups {
                    guard.record(group.library_idx, &group.dedup_counts);
                }
            }
            self.ready.push_back(batch);
        }
    }

    fn finish(&mut self) -> std::io::Result<()> {
        self.stream = (u64::MAX, true);
        self.close_late()?;
        self.resolve(true);
        self.close_buckets(true)?;
        self.release();
        Ok(())
    }
}

impl Step for DedupHalfMapped {
    type Input = BatchedProcessedDedupGroups;
    type Outputs = OrderedBytesSingle<BatchedProcessedDedupGroups>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "DedupHalfMapped",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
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

/// Assign global `MoleculeId` offsets to the templates of `processed`, advancing the running
/// `next_mi` counter by its `distinct_mi_count`: the group reserves `[base, base + count)`.
///
/// # Errors
///
/// Returns an `io::Error` if the cumulative MI counter would exceed [`u64::MAX`].
fn assign_mi_offset(next_mi: &mut u64, processed: &mut ProcessedDedupGroup) -> std::io::Result<()> {
    let base = *next_mi;
    *next_mi = next_mi.checked_add(processed.distinct_mi_count).ok_or_else(|| {
        std::io::Error::other("MoleculeId offset overflow: cumulative MI counter exceeded u64::MAX")
    })?;
    for template in &mut processed.templates {
        template.mi = template.mi.with_offset(base);
    }
    Ok(())
}

/// Build the `DedupSerialize` step: parallel, `ByItemOrdinal`, serializes
/// each processed batch to raw BAM bytes with MI tags applied. Only included
/// in the chain when the stage is `StagePosition::Terminal`; for
/// `StagePosition::Intermediate` the chain tail stays as
/// [`BatchedProcessedDedupGroups`] for the next stage's input.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_dedup`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_serialize_step(
    limit_bytes: u64,
    remove_duplicates: bool,
    assign_tag_bytes: [u8; 2],
    progress: Arc<AtomicU64>,
) -> ProcessWithWorkerState<
    BatchedProcessedDedupGroups,
    DecompressedBlock,
    impl Fn(&mut DedupSerializeState, BatchedProcessedDedupGroups) -> std::io::Result<DecompressedBlock>
    + Send
    + Sync
    + 'static,
    DedupSerializeState,
    fn() -> DedupSerializeState,
> {
    use crate::commands::dedup::DUPLICATE_FLAG;

    process_with_worker_state::<
        BatchedProcessedDedupGroups,
        DecompressedBlock,
        _,
        DedupSerializeState,
        _,
    >(
        "DedupSerialize",
        limit_bytes,
        DedupSerializeState::new,
        move |state: &mut DedupSerializeState,
              item: BatchedProcessedDedupGroups|
              -> std::io::Result<DecompressedBlock> {
            let BatchedProcessedDedupGroups { batch_serial, groups, .. } = item;
            let total_records: usize = groups
                .iter()
                .map(|g| g.templates.iter().map(|t| t.records().len()).sum::<usize>())
                .sum();
            let mut output = Vec::with_capacity(total_records * 800);
            let mut total_input_records: u64 = 0;
            for processed in &groups {
                total_input_records += processed.input_record_count;
                for template in &processed.templates {
                    let mi = template.mi;
                    let has_mi = mi.is_assigned();
                    if has_mi {
                        mi.write_with_offset(0, state.mi_buf_mut());
                    }
                    for raw in template.records() {
                        if remove_duplicates
                            && (RawRecordView::new(raw).flags() & DUPLICATE_FLAG) != 0
                        {
                            continue;
                        }
                        if has_mi {
                            // `apply_mi_tag` clears scratch, writes raw,
                            // and applies the MI tag — encapsulates the
                            // split-borrow needed for scratch + mi_buf.
                            let tagged = state.apply_mi_tag(raw, assign_tag_bytes);
                            fgumi_raw_bam::write_framed_record(&mut output, tagged)?;
                        } else {
                            fgumi_raw_bam::write_framed_record(&mut output, raw)?;
                        }
                    }
                }
            }

            let prev = progress.fetch_add(total_input_records, Ordering::Relaxed);
            if (prev + total_input_records) / 1_000_000 > prev / 1_000_000 {
                log::info!("Processed {} records", prev + total_input_records);
            }

            Ok(DecompressedBlock { batch_serial, bytes: output })
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::template::Template;
    use fgumi_umi::MoleculeId;

    /// A header with one `@RG` per `(id, sample)`.
    fn header_with_read_groups(groups: &[(&str, &str)]) -> noodles::sam::Header {
        use noodles::sam::header::record::value::map::read_group::tag;
        use noodles::sam::header::record::value::{Map, map::ReadGroup};
        groups
            .iter()
            .fold(noodles::sam::Header::builder(), |b, (id, sample)| {
                let rg = Map::<ReadGroup>::builder()
                    .insert(tag::SAMPLE, *sample)
                    .build()
                    .expect("read group");
                b.add_read_group(*id, rg)
            })
            .build()
    }

    /// The metrics sample comes from the run-time header once it resolves
    /// (`--dedup::sample` still wins), and from the build-time fallback while
    /// it has not.
    #[rstest::rstest]
    #[case::resolved_runtime_header(true, None, "S2")]
    #[case::override_wins(true, Some("mine"), "mine")]
    #[case::unresolved_keeps_fallback(false, None, "fallback")]
    fn runtime_header_resolves_the_sample(
        #[case] resolved: bool,
        #[case] sample_override: Option<&str>,
        #[case] expected: &str,
    ) {
        let handle = crate::pipeline::core::header::HeaderHandle::new();
        if resolved {
            handle.set(header_with_read_groups(&[("rg2", "S2")])).expect("set once");
        }
        let runtime =
            RuntimeHeader { handle, sample_override: sample_override.map(str::to_string) };
        assert_eq!(runtime.resolve_sample("fallback".to_string()), expected);
    }

    /// Build a [`ProcessedDedupGroup`] carrying `distinct_mi_count` and the
    /// given local-id templates (each as a `MoleculeId::Single`).
    fn make_group(distinct_mi_count: u64, local_ids: &[u64]) -> ProcessedDedupGroup {
        let templates = local_ids
            .iter()
            .map(|&id| {
                let mut template = Template::new();
                template.mi = MoleculeId::Single(id);
                template
            })
            .collect();
        ProcessedDedupGroup {
            templates,
            family_sizes: AHashMap::default(),
            dedup_counts: DedupCounts::default(),
            library_idx: 0,
            input_record_count: 0,
            distinct_mi_count,
            key: GroupKey::default(),
            pending: Vec::new(),
        }
    }

    #[test]
    fn assign_mi_offset_advances_counter_and_shifts_local_ids() {
        // Two groups; the second must be offset past the first's block.
        let mut item = BatchedProcessedDedupGroups {
            batch_serial: 0,
            groups: vec![make_group(2, &[0, 1]), make_group(3, &[0, 1, 2])],
            pair_ends: PairEndBuffer::default(),
            last_contig: None,
        };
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
        let mut item = BatchedProcessedDedupGroups {
            batch_serial: 0,
            groups: vec![make_group(u64::MAX, &[])],
            pair_ends: PairEndBuffer::default(),
            last_contig: None,
        };
        let mut next_mi = 1;

        let err = assign_mi_offset(&mut next_mi, &mut item.groups[0])
            .expect_err("cumulative MI counter should overflow");
        assert_eq!(err.kind(), std::io::ErrorKind::Other);
        assert!(err.to_string().contains("MoleculeId offset overflow"));
    }
}

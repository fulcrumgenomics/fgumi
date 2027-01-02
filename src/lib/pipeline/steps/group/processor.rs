//! [`GroupProcessor`]: what `fgumi group` does with each position group, in the parallel process
//! step, or, with the half-mapped join, split around the serial join step (assign, join, finish).

use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;
use fgumi_metrics::TemplateFilterCounts;
use fgumi_umi::{AssignerPool, IndexThreshold};

use crate::assigner::Strategy;
use crate::commands::group::{GroupMetricsAccumulator, assign_umi_groups_impl};
use crate::grouper::{ProcessedPositionGroup, RawPositionGroup, build_templates_from_records};
use crate::half_mapped::{EndReader, HalfMappedMode, attach, is_half_mapped, split_off_placed};
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::commands::dedup_order::OrderKeys;
use crate::template::Template;
use crate::template_filter::{TemplateFilterConfig, filter_template};

/// Filters a position group's templates and assigns their molecules ([`Self::assign`]), then
/// finishes the group for output ([`Self::finish`]): orders its templates, computes its family
/// sizes, molecule count, realign windows and inline consensus metrics, and records its metrics.
///
/// The two halves are separate so the half-mapped join can move half-mapped templates between
/// groups after assignment, in the serial [`JoinHalfMapped`](super::join::JoinHalfMapped) step,
/// and finish each group after that, in a parallel step of its own. Without it, the process step
/// calls both in turn, exactly as one step did before.
///
/// `pub(crate)` — built by `ChainBuilder::add_group`.
pub(crate) struct GroupProcessor {
    pub(crate) strategy: Strategy,
    pub(crate) effective_edits: u32,
    pub(crate) index_threshold: IndexThreshold,
    pub(crate) raw_tag: [u8; 2],
    pub(crate) no_umi: bool,
    pub(crate) assigner_pool: AssignerPool,
    /// Records every assignment pass, including reassignment after the half-mapped join.
    pub(crate) assign_census: bool,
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
    /// `Some` when the stage writes grouped records from template-coordinate input,
    /// whose order the output must keep.
    pub(crate) order_keys: Option<Arc<OrderKeys>>,
    /// From `--no-half-mapped-join`: whether a half-mapped template found in a group of pairs (by
    /// a joined `tc`) is matched to their molecules again or given molecules of its own.
    pub(crate) half_mapped: HalfMappedMode,
    /// Reads the ends and UMIs of half-mapped templates.
    pub(crate) end_reader: EndReader,
}

/// A position group's templates that passed the filters, with their molecules assigned (local
/// ids), not yet finished for output.
#[derive(Debug)]
pub(crate) struct FilteredPositionGroup {
    pub(crate) key: GroupKey,
    pub(crate) templates: Vec<Template>,
    pub(crate) filter_counts: TemplateFilterCounts,
    pub(crate) input_record_count: u64,
    /// Templates whose UMI was too long to error-correct, from the last assignment.
    pub(crate) too_long_to_correct: u64,
    /// The first global molecule id of the group's molecules, when it was reserved as the group
    /// was read (the half-mapped join reserves it in input order, so it does not depend on when
    /// the group is written); `None` leaves it to the molecule-id step, in output order.
    pub(crate) mi_base: Option<u64>,
    /// Whether its records have different sort keys, so that writing them needs [`OrderKeys`].
    pub(crate) mixed_order: bool,
    /// [`RawPositionGroup::gathered`]. Never set with the half-mapped join.
    pub(crate) gathered: bool,
}

impl FilteredPositionGroup {
    /// An estimate of the bytes the group's templates take.
    pub(crate) fn heap_size(&self) -> usize {
        self.templates.iter().map(Template::heap_size).sum::<usize>()
            + self.templates.capacity() * std::mem::size_of::<Template>()
    }
}

impl GroupProcessor {
    /// Builds the assigner reused by a whole batch, on the run's shared pool.
    pub(crate) fn batch_assigner(&self) -> Box<dyn crate::assigner::UmiAssigner> {
        self.strategy.new_assigner_with_pool(
            self.effective_edits,
            self.index_threshold,
            self.assigner_pool.clone(),
        )
    }

    /// Filters `group`'s templates and assigns their molecules, with `batch_assigner` if given
    /// (see [`Self::batch_assigner`]) or else a new assigner on the same shared pool.
    ///
    /// # Errors
    ///
    /// Returns an error if the records do not form templates or the UMIs cannot be assigned.
    pub(crate) fn assign(
        &self,
        group: RawPositionGroup,
        batch_assigner: Option<&dyn crate::assigner::UmiAssigner>,
    ) -> io::Result<FilteredPositionGroup> {
        let mut filter_counts = TemplateFilterCounts::new();
        let mixed_order = match &self.order_keys {
            Some(keys) => !keys.shares_prefix(&group.records)?,
            None => false,
        };
        let all_templates =
            build_templates_from_records(group.records).map_err(io::Error::other)?;
        let input_record_count: u64 = all_templates.iter().map(|t| t.read_count() as u64).sum();
        let templates: Vec<Template> = all_templates
            .into_iter()
            .filter(|t| filter_template(t, &self.filter_config, &mut filter_counts))
            .collect();
        let mut group = FilteredPositionGroup {
            key: group.group_key,
            templates,
            filter_counts,
            input_record_count,
            too_long_to_correct: 0,
            mi_base: None,
            mixed_order,
            gathered: group.gathered,
        };
        if !group.templates.is_empty() {
            self.assign_molecules(&mut group, batch_assigner)?;
        }
        Ok(group)
    }

    /// Assigns the molecules of `group`'s templates again, from scratch.
    ///
    /// # Errors
    ///
    /// Returns an error if the UMIs cannot be assigned.
    pub(crate) fn assign_molecules(
        &self,
        group: &mut FilteredPositionGroup,
        batch_assigner: Option<&dyn crate::assigner::UmiAssigner>,
    ) -> io::Result<()> {
        let census_start = self.assign_census.then(std::time::Instant::now);
        let mut census_calls = Vec::new();
        let per_group_assigner;
        let assigner: &dyn crate::assigner::UmiAssigner = if let Some(batch) = batch_assigner {
            batch
        } else {
            per_group_assigner = self.batch_assigner();
            per_group_assigner.as_ref()
        };
        assigner.reset();

        // A failed assignment means this position group's reads cannot be
        // grouped at all — an unparseable UMI for the chosen strategy, a
        // missing `RX` tag, mixed UMI lengths. Substituting an empty group
        // would silently drop every read in it and still exit 0, so fail
        // the run and let the user fix the input or the strategy. (Matches
        // the non-chain `Group::execute` path.)
        let mut assign = |templates: &mut [Template]| {
            assign_umi_groups_impl(
                templates,
                assigner,
                self.raw_tag,
                self.filter_config.min_umi_length,
                self.no_umi,
                self.assign_census.then_some(&mut census_calls),
            )
            .map_err(|e| crate::umi::assign_umi_groups_error(&e))
        };

        // Half-mapped templates in a group of pairs (put there by an earlier join's `tc`) never
        // take part in the pairs' assignment. With `join` they are matched to the pairs'
        // molecules again; the rest get molecules of their own, numbered after the pairs' (the
        // assigner's counter carries on).
        let placed = split_off_placed(&mut group.templates, &group.key);
        let mut too_long_to_correct = assign(&mut group.templates)?;
        if !placed.is_empty() {
            let mut alone = if self.half_mapped == HalfMappedMode::Join {
                let (joined, alone) = attach(&group.templates, placed, &group.key, self.end_reader);
                group.templates.extend(joined);
                alone
            } else {
                placed
            };
            too_long_to_correct += assign(&mut alone)?;
            group.templates.append(&mut alone);
        }
        group.too_long_to_correct = too_long_to_correct;
        if let Some(start) = census_start {
            self.accumulators.with_slot(|acc| {
                acc.census.record_group(group.templates.len(), &census_calls, start.elapsed());
            });
        }
        Ok(())
    }

    /// Finishes `group` for output: sorts its templates by molecule then name, and computes and
    /// records its family sizes, molecule count, realign windows and inline consensus metrics.
    ///
    /// # Errors
    ///
    /// Returns an error if the realign windows or inline metrics cannot be computed.
    pub(crate) fn finish(
        &self,
        group: FilteredPositionGroup,
    ) -> io::Result<ProcessedPositionGroup> {
        let FilteredPositionGroup {
            mut templates,
            filter_counts,
            input_record_count,
            too_long_to_correct,
            mi_base,
            mixed_order,
            gathered,
            ..
        } = group;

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
                mi_base,
                windows: None,
                order_keys: None,
                gathered,
            });
        }

        // A half-mapped template the join moved here is keyed by its `tc`, as the check at
        // assignment, before the join, did not see.
        let order_keys = self
            .order_keys
            .as_ref()
            .filter(|_| mixed_order || templates.iter().any(is_half_mapped))
            .map(Arc::clone);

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
            mi_base,
            windows,
            order_keys,
            gathered,
        })
    }
}

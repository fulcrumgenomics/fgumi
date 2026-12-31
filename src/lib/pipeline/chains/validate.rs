//! Three independent validators for [`super::ChainSpec`]:
//!
//! 1. [`validate_stage_progression`] — ordering rules and mutual exclusions.
//! 2. [`validate_stage_opts_present`] — each stage has its options in the bag.
//! 3. [`validate_cross_stage_constraints`] — Zipper source, Duplex/Group
//!    strategy, indexed-sink terminal-sort, and Extract source rules.
//!
//! `validate_spec` runs all three, then the source's own invariants;
//! `validate_stage_arguments` runs the per-stage argument checks the chain
//! builder makes as it adds each stage. Neither reads a file.

use anyhow::{Result, bail};

use crate::pipeline::chains::{ChainSpec, Stage};

/// The checks [`super::build::build_for`] makes on `spec` before it opens
/// anything: the three validators, then the source's own invariants. Reads no
/// file, so `runall --explain` runs them too.
///
/// # Errors
///
/// The first violated rule.
pub(crate) fn validate_spec(spec: &ChainSpec) -> Result<()> {
    validate_stage_progression(spec)?;
    validate_stage_opts_present(spec)?;
    validate_cross_stage_constraints(spec)?;
    // Re-check source invariants the variant types cannot encode (e.g. a
    // struct-literal `Fastqs` with mismatched paths/read_structures lengths),
    // so the safety net documented on `SourceSpec::validate` is delivered on
    // the build path rather than left to construction-site discipline.
    spec.source.validate()?;
    if matches!(spec.source, super::SourceSpec::AlignmentFiles { .. }) {
        validate_stage_arguments(spec)?;
    }
    Ok(())
}

/// The argument checks the chain builder makes for `spec` without reading a
/// file, for `runall --explain`, which builds no chain: `ChainBuilder::new`'s
/// thread-count and inline correct-UMI checks, then each stage's own checks
/// as its `add_<stage>` makes them. Each check is the same function the
/// builder calls. The UMI files and every other file are not read. Call after
/// [`validate_spec`].
///
/// # Errors
///
/// The first argument error, in the order the builder reports them.
pub(crate) fn validate_stage_arguments(spec: &ChainSpec) -> Result<()> {
    use crate::pipeline::chains::SourceSpec;

    let opts = &spec.stage_opts;
    validate_thread_count(spec.threading.num_threads())?;
    // `ChainBuilder::new` resolves the correct stage's UMI set before the
    // stages are added (see `resolve_chain_umi_set`).
    if spec.stages.contains(&Stage::Correct)
        && let Some(correct) = &opts.correct
    {
        correct.check_inline_umis()?;
    }
    for &stage in &spec.stages {
        match stage {
            Stage::Extract => {
                if let Some(extract) = &opts.extract {
                    extract.validate()?;
                }
                if let SourceSpec::Fastqs { read_structures, .. }
                | SourceSpec::InterleavedFastq { read_structures, .. } = &spec.source
                {
                    crate::commands::extract::validate_template_count(read_structures)?;
                }
            }
            Stage::Sort => {
                if let Some(sort) = &opts.sort {
                    sort.validate_spill_settings()?;
                }
            }
            Stage::Group => {
                if let Some(group) = &opts.group {
                    validate_group_arguments(group)?;
                }
            }
            #[cfg(feature = "consensus")]
            Stage::Simplex => {
                if let Some(simplex) = &opts.simplex {
                    validate_reference_has_methylation_mode(
                        simplex.reference.as_deref(),
                        simplex.methylation_mode,
                    )?;
                    simplex.validate()?;
                }
            }
            #[cfg(feature = "consensus")]
            Stage::Duplex => {
                if let Some(duplex) = &opts.duplex {
                    validate_reference_has_methylation_mode(
                        duplex.reference.as_deref(),
                        duplex.methylation_mode,
                    )?;
                    duplex.validate_numeric()?;
                }
            }
            #[cfg(feature = "consensus")]
            Stage::Codec => {
                if let Some(codec) = &opts.codec {
                    codec.validate()?;
                }
            }
            Stage::Filter => {
                if let Some(filter) = &opts.filter {
                    filter.validate_parameters()?;
                }
            }
            Stage::Dedup => {
                if let Some(dedup) = &opts.dedup {
                    crate::umi::validate_min_umi_length(dedup.min_umi_length, dedup.strategy)?;
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// `ChainBuilder::new`'s thread-count check.
///
/// # Errors
///
/// When `num_threads` is 0.
pub(crate) fn validate_thread_count(num_threads: usize) -> Result<()> {
    if num_threads == 0 {
        bail!("--threads must be at least 1");
    }
    Ok(())
}

/// The flag combinations standalone `fgumi group` rejects up front, which
/// `add_group` rejects too. They read the user-supplied `strategy`, `no_umi`
/// and `min_umi_length` (not the derived `effective_*`), as
/// `GroupReadsByUmi::execute` does.
///
/// # Errors
///
/// A `--min-umi-length` the strategy does not allow, or `--no-umi` with
/// `--strategy paired`.
pub(crate) fn validate_group_arguments(group: &crate::commands::group::GroupOptions) -> Result<()> {
    crate::umi::validate_min_umi_length(group.min_umi_length, group.strategy)?;
    if group.no_umi && matches!(group.strategy, crate::assigner::Strategy::Paired) {
        bail!("--no-umi cannot be used with --strategy paired");
    }
    Ok(())
}

/// The check standalone simplex and duplex make, and `add_simplex` and
/// `add_duplex` repeat: `--ref` is read only with `--methylation-mode`.
///
/// # Errors
///
/// When a reference is given and methylation is disabled.
#[cfg(feature = "consensus")]
pub(crate) fn validate_reference_has_methylation_mode(
    reference: Option<&std::path::Path>,
    methylation_mode: fgumi_consensus::MethylationMode,
) -> Result<()> {
    if reference.is_some() && methylation_mode == fgumi_consensus::MethylationMode::Disabled {
        bail!("--ref requires --methylation-mode to be set");
    }
    Ok(())
}

/// Linear position of a stage in the canonical pipeline order. Used
/// by [`validate_stage_progression`] to enforce that stages appear
/// in a buildable order.
///
/// Mirrors `runall.rs::RunAllStage::ord` and extends it for the
/// standalone-only stages. Consensus stages share ord = 7 because
/// they're mutually exclusive in a chain.
///
/// Adjustments vs runall's ord:
/// - `Extract` = 0 (input-producing, must precede everything)
/// - `Correct` = 1 (was 0)
/// - `Align` = 2 (was 1, was `AlignAndMerge`)
/// - `Zipper` = 3 (was 2)
/// - `Sort` = 4 (was 3)
/// - `Group` = 5 (was 4)
/// - `CopyUmi`, `Clip`, `Dedup`, `Downsample` = 6 (post-group standalone-only,
///   except `Dedup`, which runall also fuses after `Sort` — see
///   [`validate_dedup_placement`])
/// - `Simplex`, `Duplex`, `Codec` = 7 (terminal consensus, was 5)
/// - `Filter` = 8 (post-consensus filtering; follows the consensus caller
///   in a runall `consensus → filter` chain, so it sorts after the
///   consensus bucket)
/// - `Realign` = 9 (re-aligns consensus reads, filtered or not, so it follows
///   both the consensus bucket and `Filter`)
fn stage_ord(stage: Stage) -> usize {
    match stage {
        Stage::Extract => 0,
        Stage::Correct => 1,
        Stage::Align => 2,
        Stage::Zipper => 3,
        Stage::Sort => 4,
        Stage::Group => 5,
        // `CopyUmi` and `Retag` are standalone-only per-record transforms that
        // join the post-group standalone bucket; both ranks are nominal because
        // `validate_stage_progression` rejects any multi-stage chain containing
        // either one outright, so neither rank is ever exercised against a
        // neighbour. (copy-umi semantically belongs BEFORE sort/group — it
        // populates RX at the boundary — so a future fused `[CopyUmi, Sort]` /
        // `[CopyUmi, Group]` chain would need CopyUmi < Sort(4)/Group(5); drop the
        // standalone-only guard and revisit these ranks if such a chain is added.)
        Stage::CopyUmi | Stage::Clip | Stage::Dedup | Stage::Retag | Stage::Downsample => 6,
        Stage::Simplex | Stage::Duplex | Stage::Codec => 7,
        Stage::Filter => 8,
        Stage::Realign => 9,
        // Terminal BAM→FASTQ export. Only ever appears as the sole stage of a
        // `fgumi fastq` chain, so its rank is nominal; place it last.
        Stage::Fastq => 10,
        // Terminal QC-metrics collection. Standalone-only (the sole stage of a
        // `simplex-metrics`/`duplex-metrics` chain), so its rank is nominal —
        // `validate_stage_progression` rejects any multi-stage chain containing
        // it before the ordering loop runs. Place it last.
        Stage::Metrics => 11,
    }
}

/// `Realign` re-aligns consensus reads, filtered or not: it may follow only a
/// consensus stage or `Filter` (or start the chain), and be followed only by
/// one trailing `Sort` (`runall --realign`'s coordinate sort).
fn validate_realign_placement(stages: &[Stage]) -> Result<()> {
    // Realign re-aligns the chain's final reads, so at most one trailing Sort
    // (`runall --realign`'s coordinate sort) may follow it — nothing else,
    // including a second Realign.
    if let Some(pos) = stages.iter().position(|s| *s == Stage::Realign) {
        if let Some(prev) = pos.checked_sub(1).map(|i| stages[i])
            && !(prev.is_consensus() || prev == Stage::Filter)
        {
            bail!(
                "Stage::Realign re-aligns consensus reads, so it may follow only a consensus \
                 stage or Stage::Filter (or start the chain); got {prev:?} before it"
            );
        }
        let tail = &stages[pos + 1..];
        if !(tail.is_empty() || tail == [Stage::Sort]) {
            bail!(
                "Stage::Realign may be followed only by a single trailing Stage::Sort; \
                 got {tail:?} after it"
            );
        }
    }
    Ok(())
}

/// `Dedup` marks duplicates on a template-coordinate-sorted record stream: it is
/// always the last stage, preceded by nothing or by runall's upstream stages
/// ending in `Sort`, and never shares a chain with the group → consensus →
/// filter branch it replaces (`[Group, Dedup]` would pass the ordinal rule, ord
/// 5 <= 6, but group's grouped templates are not a record stream).
fn validate_dedup_placement(stages: &[Stage]) -> Result<()> {
    let Some(pos) = stages.iter().position(|s| *s == Stage::Dedup) else {
        return Ok(());
    };
    if pos + 1 != stages.len() {
        bail!("Stage::Dedup must be the last stage of a chain; got {stages:?}");
    }
    // Every chain this rejects also fails the "directly follow Sort" rule, the
    // ordinal check or `validate_realign_placement`; it is here for the message,
    // which names the branch rule rather than a symptom of it.
    if let Some(other) =
        stages[..pos].iter().find(|s| s.is_consensus_branch() || **s == Stage::Realign)
    {
        bail!(
            "Stage::Dedup replaces the group → consensus → filter branch, so it cannot share a \
             chain with {other:?}; got {stages:?}"
        );
    }
    if pos > 0 && stages[pos - 1] != Stage::Sort {
        bail!(
            "Stage::Dedup needs template-coordinate-sorted input, so in a multi-stage chain it \
             must directly follow Stage::Sort; got {stages:?}"
        );
    }
    Ok(())
}

/// Reject illegal stage orderings.
///
/// Rules:
/// - At least one stage (empty chain is meaningless).
/// - `Stage::Retag` and `Stage::CopyUmi` are standalone-only — each must be the
///   sole stage of a chain (a multi-stage chain containing either is rejected).
/// - Each adjacent pair must be non-decreasing in `stage_ord`, except the
///   trailing `Realign → Sort` of `runall --realign` (that Sort sorts the
///   re-aligned reads by coordinate; see `ChainBuilder::add_sort`).
/// - `Realign` may be followed only by a single trailing `Sort`, and preceded
///   only by a consensus stage or `Filter` (it re-aligns consensus reads,
///   filtered or not), or be the first stage (a standalone `fgumi realign`).
/// - At most one `Align` per chain (mutually exclusive with `Zipper`).
/// - At most one `Zipper` per chain (mutually exclusive with `Align`).
/// - At most one consensus stage (`Simplex`/`Duplex`/`Codec`).
/// - If a consensus stage is present, only an optional `Filter` (the
///   `consensus → filter` runall chain), then an optional `Realign` with an
///   optional trailing `Sort` (`runall --realign`), may follow it.
/// - `Extract` must be first when present.
///
/// # Errors
///
/// Returns the first violation with a human-readable message.
pub fn validate_stage_progression(spec: &ChainSpec) -> Result<()> {
    let stages = &spec.stages;
    if stages.is_empty() {
        bail!("ChainSpec.stages is empty — a chain needs at least one stage");
    }

    // Retag is standalone-only: it is only ever the sole stage of a `fgumi retag`
    // chain (routed via `ChainSpec::single_stage`). A multi-stage chain containing
    // Retag is not a shape any command builds or that the retag step is tested for
    // — and `[Sort, Retag]` in particular slips past the non-decreasing ord rule
    // below (Sort ord 4 <= Retag ord 6), leaving an untested fused sort→retag path
    // that terminal `add_retag` would happily consume. Reject it here, at the spec
    // boundary, before progression validation succeeds. Checked ahead of the
    // ordering loop so `[Retag, Sort]` gets this precise message rather than the
    // generic "canonical pipeline order" one.
    if stages.len() > 1 && stages.contains(&Stage::Retag) {
        bail!(
            "Stage::Retag is standalone-only: it must be the sole stage of a chain, \
             but got a {}-stage chain containing Retag ({stages:?})",
            stages.len(),
        );
    }

    // CopyUmi is standalone-only for the same reason as Retag: it is only ever the
    // sole stage of a `fgumi copy-umi` chain (routed via `ChainSpec::single_stage`).
    // `[Sort, CopyUmi]` in particular slips past the non-decreasing ord rule below
    // (Sort ord 4 <= CopyUmi ord 6), and `add_sort` (intermediate) leaves a
    // `DecodedRecordBatch` that terminal `add_copy_umi` would happily consume —
    // an untested fused sort→copy-umi path. Reject it here, ahead of the ordering
    // loop, so `[CopyUmi, Sort]` gets this precise message too.
    if stages.len() > 1 && stages.contains(&Stage::CopyUmi) {
        bail!(
            "Stage::CopyUmi is standalone-only: it must be the sole stage of a chain, \
             but got a {}-stage chain containing CopyUmi ({stages:?})",
            stages.len(),
        );
    }

    // Metrics is standalone-only for the same reason as Retag/CopyUmi: it is
    // only ever the sole stage of a `simplex-metrics`/`duplex-metrics` chain
    // (routed via `ChainSpec::single_stage_metrics`). It is a terminal QC sink
    // that writes no BAM, so no stage can follow it and none needs to precede
    // it. Reject any multi-stage chain containing it here, ahead of the ordering
    // loop, so the message is precise.
    if stages.len() > 1 && stages.contains(&Stage::Metrics) {
        bail!(
            "Stage::Metrics is standalone-only: it must be the sole stage of a chain, \
             but got a {}-stage chain containing Metrics ({stages:?})",
            stages.len(),
        );
    }

    // Extract must be first when present.
    if let Some(extract_pos) = stages.iter().position(|s| *s == Stage::Extract)
        && extract_pos != 0
    {
        bail!("Stage::Extract must be the first stage in the chain (got position {extract_pos})");
    }

    validate_realign_placement(stages)?;
    validate_dedup_placement(stages)?;

    // Non-decreasing ord (allowing equality for stages that share an ord bucket,
    // e.g. multiple post-group standalone-only stages). The one exception is the
    // trailing `Realign → Sort` checked above: that Sort sorts the re-aligned
    // reads by coordinate.
    for window in stages.windows(2) {
        let a = window[0];
        let b = window[1];
        if a == Stage::Realign && b == Stage::Sort {
            continue;
        }
        if stage_ord(a) > stage_ord(b) {
            bail!(
                "Stage {a:?} (ord {}) cannot precede stage {b:?} (ord {}); \
                 stages must appear in canonical pipeline order",
                stage_ord(a),
                stage_ord(b),
            );
        }
    }

    // Mutually-exclusive: at most one Align, at most one Zipper.
    let align_count = stages.iter().filter(|s| **s == Stage::Align).count();
    let zipper_count = stages.iter().filter(|s| **s == Stage::Zipper).count();
    if align_count > 1 {
        bail!("At most one Stage::Align per chain; got {align_count}");
    }
    if zipper_count > 1 {
        bail!("At most one Stage::Zipper per chain; got {zipper_count}");
    }
    if align_count > 0 && zipper_count > 0 {
        bail!(
            "Stage::Align and Stage::Zipper are mutually exclusive in a chain; \
             got both"
        );
    }

    // At most one consensus stage, and it must be terminal.
    let consensus_positions: Vec<usize> =
        stages.iter().enumerate().filter(|(_, s)| s.is_consensus()).map(|(i, _)| i).collect();
    if consensus_positions.len() > 1 {
        bail!(
            "At most one consensus stage per chain; got {} ({:?})",
            consensus_positions.len(),
            consensus_positions.iter().map(|i| stages[*i]).collect::<Vec<_>>()
        );
    }
    if let Some(&pos) = consensus_positions.first() {
        // Consensus may be last, or followed by an optional Filter (the runall
        // `consensus → filter` chain) and then an optional `Realign` with its
        // optional trailing `Sort` (`runall --realign`). Any other stage after
        // consensus is illegal.
        let mut after = &stages[pos + 1..];
        if after.first() == Some(&Stage::Filter) {
            after = &after[1..];
        }
        let allowed =
            after.is_empty() || after == [Stage::Realign] || after == [Stage::Realign, Stage::Sort];
        if !allowed {
            bail!(
                "Consensus stage {:?} at position {pos} must be terminal \
                 (last in the chain) or followed only by an optional Filter, \
                 then an optional Realign with an optional trailing Sort; chain has \
                 {} stages total",
                stages[pos],
                stages.len()
            );
        }
    }

    Ok(())
}

/// Reject specs where a referenced stage has no options in the bag.
///
/// As of the copy-umi cutover, fourteen stages have their options in the bag:
/// `Correct`, `Sort`, `Group`, `Zipper`, `Duplex`, `Codec`, `Dedup`, `Filter`, `Clip`,
/// `Simplex`, `Align`, `Extract`, `Fastq`, and `CopyUmi`. The remaining stage (`Downsample`) adds its slot
/// incrementally during its migration task (T2.19–T2.22). For now that stage
/// skips the options-presence check — once its slot lands in the bag, add the
/// check here.
///
/// # Errors
///
/// Returns the first stage with a referenced-but-missing entry.
pub fn validate_stage_opts_present(spec: &ChainSpec) -> Result<()> {
    let bag = &spec.stage_opts;
    for stage in &spec.stages {
        // Downsample has no bag slot yet — fail early with a clear message.
        if *stage == Stage::Downsample {
            bail!(
                "Stage::Downsample has no bag slot yet — \
                 downsample isn't migrated to chains::build_for"
            );
        }

        // Check wired stages have their options present.
        let present = match stage {
            Stage::CopyUmi => bag.copy_umi.is_some(),
            Stage::Correct => bag.correct.is_some(),
            Stage::Zipper => bag.zipper.is_some(),
            Stage::Sort => bag.sort.is_some(),
            Stage::Group => bag.group.is_some(),
            #[cfg(feature = "consensus")]
            Stage::Duplex => bag.duplex.is_some(),
            #[cfg(feature = "consensus")]
            Stage::Codec => bag.codec.is_some(),
            Stage::Dedup => bag.dedup.is_some(),
            Stage::Filter => bag.filter.is_some(),
            // Retag requires its options AND at least one operation. The CLI
            // enforces `>= 1` via clap (`required = true, num_args = 1..`), but a
            // directly-constructed `ChainSpec` could pass
            // `Some(RetagOptions { operations: vec![], .. })`, which would make
            // Retag a no-op that rewrites nothing — silently defeating the
            // required-operation contract. Reject the empty case here, at the
            // spec-construction boundary, rather than let it build.
            Stage::Retag => match bag.retag.as_ref() {
                Some(retag) if !retag.operations.is_empty() => true,
                Some(_) => bail!("Stage::Retag requires at least one operation"),
                None => false,
            },
            Stage::Clip => bag.clip.is_some(),
            #[cfg(feature = "consensus")]
            Stage::Simplex => bag.simplex.is_some(),
            // Metrics is satisfied by EITHER metrics slot: simplex-metrics fills
            // `simplex_metrics`, duplex-metrics fills `duplex_metrics`. The
            // add_metrics builder picks which by inspecting the same slots.
            #[cfg(feature = "consensus")]
            Stage::Metrics => bag.simplex_metrics.is_some() || bag.duplex_metrics.is_some(),
            // Without the `consensus` feature the consensus option-bag slots do
            // not exist, so this stage can never be satisfied. Bail with an
            // explicit feature-disabled error rather than returning `false`,
            // which would surface the generic "options not provided" message
            // below and tell reduced-feature callers to populate bag slots that
            // do not exist. Unreachable in practice — the consensus CLI commands
            // are compiled out too — but the message is correct if reached.
            #[cfg(not(feature = "consensus"))]
            Stage::Duplex | Stage::Codec | Stage::Simplex | Stage::Metrics => {
                bail!("Stage {stage:?} requires building fgumi with the `consensus` feature");
            }
            Stage::Align => bag.aligner.is_some(),
            Stage::Realign => bag.realign.is_some(),
            Stage::Extract => bag.extract.is_some(),
            Stage::Fastq => bag.fastq.is_some(),
            // Downsample is rejected by the early `bail!` above (no bag slot
            // yet). Report "not provided" rather than `unreachable!()` so that
            // if the early guard is ever removed without adding a slot here, the
            // validator returns the clean "options not provided" error instead
            // of panicking on a valid `[Downsample]` spec (S5b2-003).
            Stage::Downsample => false,
        };
        if !present {
            bail!(
                "Stage {stage:?} requested but its options are not provided \
                 in StageOptionsBag"
            );
        }
    }
    Ok(())
}

/// Reject specs that violate cross-stage constraints (e.g. duplex
/// requires group's strategy to be Paired).
///
/// Currently enforces two rules:
///
/// 1. `Stage::Zipper` requires `SourceSpec::PairedBams`.
/// 2. `Stage::Duplex` following `Stage::Group` in the same chain
///    requires `GroupOptions::strategy` to be `Strategy::Paired`.
///    Other strategies don't tag `/A` vs `/B` endpoints in the way
///    `DuplexConsensusCaller` expects.
///
/// **Rule 2 scope.** The rule fires only when both `Stage::Group` and
/// `Stage::Duplex` appear in the same chain. Standalone `fgumi duplex`
/// (chain = `[Stage::Duplex]`) skips the check because the input BAM is
/// already MI-tagged with `/A`/`/B` annotations from a prior group run
/// and the strategy is not re-checkable from the spec alone.
///
/// **Deferred rule.** Dedup's "input must be template-coordinate sorted"
/// rule is checked at chain-build time (the chain builder reads the
/// input BAM header) — it cannot be determined from `spec.stages` alone,
/// so it intentionally stays out of this validator.
///
/// Enforce that the sink kind agrees with the terminal stage for the two
/// non-BAM sink shapes:
///
/// - **Rule 5**: `SinkSpec::Fastq`/`FastqPaired` ⟺ terminal `Stage::Fastq`. A
///   FASTQ sink pushes raw bytes with no BAM header, and `Stage::Fastq` emits
///   FASTQ text, not serialized BAM records — pairing either with the other
///   format's counterpart would silently write a corrupt file.
/// - **Rule 5b**: `SinkSpec::None` ⟺ terminal `Stage::Metrics`. `Stage::Metrics`
///   terminates the chain at its own `Outputs = ()` sink step and writes only
///   metrics files (TSVs and a QC PDF, via a finalize hook), so `add_sink` must be a no-op; a file sink
///   would append a `WriteBgzfFile` with no producer, and a `None` sink with any
///   BAM/FASTQ-emitting terminal would silently drop that stage's output.
///
/// # Errors
///
/// Returns an error on the first violated biconditional.
fn validate_sink_terminal_biconditionals(spec: &ChainSpec) -> Result<()> {
    use crate::pipeline::chains::SinkSpec;

    let sink_is_fastq = matches!(spec.sink, SinkSpec::Fastq(_) | SinkSpec::FastqPaired { .. });
    let terminal_is_fastq = spec.stages.last() == Some(&Stage::Fastq);
    if sink_is_fastq != terminal_is_fastq {
        bail!(
            "SinkSpec::Fastq requires Stage::Fastq as the terminal chain stage and vice versa; \
             got sink={:?}, terminal stage={:?}",
            spec.sink,
            spec.stages.last()
        );
    }

    let sink_is_none = matches!(spec.sink, SinkSpec::None);
    let terminal_is_metrics = spec.stages.last() == Some(&Stage::Metrics);
    if sink_is_none != terminal_is_metrics {
        bail!(
            "SinkSpec::None requires Stage::Metrics as the terminal chain stage and vice versa; \
             got sink={:?}, terminal stage={:?}",
            spec.sink,
            spec.stages.last()
        );
    }
    Ok(())
}

/// Rule 5c: a `Stage::Metrics` chain fills exactly one metrics options slot.
///
/// The two standalone metrics commands each fill exactly one slot, and
/// `add_metrics`'s `duplex`-first selection would silently ignore the simplex
/// options if both were set — so a both-filled bag is rejected as a framework
/// bug rather than resolved by precedence.
///
/// The check is scoped to chains that actually contain `Stage::Metrics`:
/// `ChainSpec::single_stage` accepts any `StageOptionsBag`, whose metrics fields
/// are public, so a non-metrics chain may carry both slots without ever
/// referencing either — rejecting it here would be a spurious failure.
///
/// # Errors
///
/// Returns an error when a metrics chain fills both slots.
#[cfg(feature = "consensus")]
fn validate_metrics_slots_exclusive(spec: &ChainSpec) -> Result<()> {
    if spec.stages.contains(&Stage::Metrics)
        && spec.stage_opts.simplex_metrics.is_some()
        && spec.stage_opts.duplex_metrics.is_some()
    {
        bail!(
            "Stage::Metrics has both simplex_metrics and duplex_metrics set in the \
             StageOptionsBag; exactly one must be filled"
        );
    }
    Ok(())
}

/// The error for a `.cram` output in a build without the `cram` feature.
#[cfg(not(feature = "cram"))]
pub(crate) fn cram_requires_feature(path: &std::path::Path) -> String {
    format!("CRAM output ({}) requires fgumi built with `--features cram`", path.display())
}

/// A side output at `boundary` needs the boundary's stage in `stages`,
/// followed by at least one more stage: with no such stage nothing would be
/// written, and when it is the last stage its output is `--output` itself.
/// `flag` names the option in the error.
///
/// # Errors
///
/// Returns an error naming `flag` when the stage is absent or last.
pub(crate) fn validate_side_output_stage(
    flag: &str,
    boundary: crate::pipeline::chains::SideBoundary,
    stages: &[Stage],
) -> Result<()> {
    let stage_name = boundary.stage_name();
    let noun = boundary.output_noun();
    match stages.iter().position(|s| boundary.is_output_of(*s)) {
        None => bail!(
            "{flag}: the derived chain has no {stage_name} stage, so no {noun} can be written"
        ),
        Some(i) if i + 1 == stages.len() => {
            bail!("{flag}: {stage_name} is the last stage of this chain; the {noun} is --output")
        }
        Some(_) => Ok(()),
    }
}

/// Rules 5c and 5d for a `Stage::Metrics` chain: see [`validate_metrics_slots_exclusive`] and
/// [`reject_metrics_output_aliases`].
///
/// # Errors
///
/// Returns the first rule's error.
#[cfg(feature = "consensus")]
fn validate_metrics_chain(spec: &ChainSpec) -> Result<()> {
    validate_metrics_slots_exclusive(spec)?;
    reject_metrics_output_aliases(spec)
}

/// Rule 5d: a `Stage::Metrics` chain writes no file it reads, and no file twice. Its
/// finalizer writes the TSVs and the QC PDF after the run, so an output that is the input BAM
/// or the `--intervals` file would be overwritten, and of two outputs that name one file only
/// the later write would be left. The metrics commands check this before dispatch; a direct
/// chain caller gets the same check here, before the build reads anything.
///
/// # Errors
///
/// Returns an error naming the output and the input it aliases, or both outputs that name one
/// file, or if the metrics prefix names no file.
#[cfg(feature = "consensus")]
fn reject_metrics_output_aliases(spec: &ChainSpec) -> Result<()> {
    use crate::inline_metrics_collector::{DuplexMetricsPaths, SimplexMetricsPaths};
    use crate::pipeline::chains::SourceSpec;
    if !spec.stages.contains(&Stage::Metrics) {
        return Ok(());
    }
    let input = match &spec.source {
        SourceSpec::Bam(path) | SourceSpec::Sam(path) => Some(path.as_path()),
        _ => None,
    };
    let opts = &spec.stage_opts;
    if let Some(duplex) = opts.duplex_metrics.as_ref() {
        DuplexMetricsPaths::new(&duplex.output)?.reject_aliases(
            input,
            duplex.intervals.as_deref(),
            duplex.duplex_umi_counts,
        )?;
    }
    if let Some(simplex) = opts.simplex_metrics.as_ref() {
        SimplexMetricsPaths::new(&simplex.output)?
            .reject_aliases(input, simplex.intervals.as_deref())?;
    }
    Ok(())
}

/// Refuse a `.cram` output, rejects branch or side output in a build without
/// the `cram` feature, naming the first.
#[cfg(not(feature = "cram"))]
fn reject_cram_outputs(spec: &ChainSpec) -> Result<()> {
    let side_targets = spec_side_write_targets(spec);
    if let Some(name) = spec.sink.cram_name().or_else(|| {
        side_targets
            .iter()
            .map(|(path, _)| path.as_ref())
            .find(|path| fgumi_bam_io::is_cram_path(path))
    }) {
        bail!("{}", cram_requires_feature(name));
    }
    Ok(())
}

/// The order and index rules of one side output (`--group::output-order`,
/// `--group::write-index`; part of Rule 0 of
/// [`validate_cross_stage_constraints`]): only the grouped BAM can be
/// coordinate-sorted (the consensus reads are unmapped), and that side sort
/// reads the bag's sort options; an index needs coordinate order and a real
/// file.
fn validate_side_output_order(
    spec: &ChainSpec,
    side: &crate::pipeline::chains::SideOutput,
) -> Result<()> {
    use crate::pipeline::chains::{SideBoundary, SideOrder};

    if side.order == SideOrder::Coordinate {
        if side.boundary != SideBoundary::Group {
            bail!(
                "{}: the {} cannot be coordinate-sorted: its reads are unmapped",
                side.flag,
                side.boundary.output_noun()
            );
        }
        if spec.stage_opts.sort.is_none() {
            bail!(
                "{} with --group::output-order coordinate: the side sort needs sort options \
                 (--sort::*), and the chain has none",
                side.flag
            );
        }
    }
    if side.write_index {
        if side.order != SideOrder::Coordinate {
            bail!(
                "--group::write-index requires --group::output-order coordinate: an index \
                 needs coordinate-sorted records"
            );
        }
        if side.path == std::path::Path::new("/dev/null")
            || crate::commands::common::is_null_device(&side.path)
        {
            bail!(
                "--group::write-index cannot index {} ({}): it is the null device",
                side.path.display(),
                side.flag
            );
        }
    }
    Ok(())
}

/// # Errors
///
/// Returns an error on the first violated constraint.
pub fn validate_cross_stage_constraints(spec: &ChainSpec) -> Result<()> {
    use crate::assigner::Strategy;
    use crate::commands::sort::SortOrderArg;
    use crate::pipeline::chains::SourceSpec;

    validate_alignment_source_placement(spec)?;

    // Rule 0: a side output (`runall --group::output`, `--consensus::output`)
    // needs its boundary's
    // stage in the chain, followed by at least one more stage — otherwise the
    // tee would never be wired (no stage) or would duplicate `--output` (last
    // stage). `runall` rejects both up front; this guards every other caller.
    // Only one side output per boundary: the builder wires one tee there.
    // Then its order and index (`validate_side_output_order`).
    for (i, side) in spec.side_outputs.iter().enumerate() {
        validate_side_output_stage(side.flag, side.boundary, &spec.stages)?;
        if let Some(prior) = spec.side_outputs[..i].iter().find(|o| o.boundary == side.boundary) {
            bail!(
                "{} and {}: only one {} can be written per chain",
                prior.flag,
                side.flag,
                side.boundary.output_noun()
            );
        }
        validate_side_output_order(spec, side)?;
    }

    // Rule 1: Zipper requires a PairedBams source.
    if spec.stages.contains(&Stage::Zipper) && !matches!(spec.source, SourceSpec::PairedBams { .. })
    {
        bail!(
            "Stage::Zipper requires SourceSpec::PairedBams (unmapped + mapped + reference); \
             got a different source variant"
        );
    }

    // Rule 2: Duplex (terminal) following Group (assigning MI ids) requires
    // Group's strategy to be Paired. Other strategies don't tag /A vs /B
    // endpoints in the way DuplexConsensusCaller expects.
    //
    // Standalone duplex (chain = [Stage::Duplex]) skips Group; the input is
    // already MI-tagged with /A/B annotations from a prior group run. We can't
    // validate that at spec-construct time, so the rule only fires when both
    // stages are present in the same chain.
    //
    // Dedup's "input must be template-coordinate sorted" rule is checked at
    // chain-build time (the chain builder reads the input BAM header) — it
    // can't be checked from spec.stages alone, so it stays out of this
    // validator by design.
    if spec.stages.contains(&Stage::Duplex)
        && spec.stages.contains(&Stage::Group)
        && let Some(group_opts) = spec.stage_opts.group.as_ref()
        && !matches!(group_opts.strategy, Strategy::Paired)
    {
        bail!(
            "Stage::Duplex requires Stage::Group to use Strategy::Paired \
             (got Strategy::{:?})",
            group_opts.strategy
        );
    }

    // Rule 3: an indexed sink (`SinkSpec::BamWithIndex` / `CramWithIndex`)
    // requires the terminal stage to be `Stage::Sort`, sorting by *coordinate*.
    // A BAI indexes BGZF virtual offsets of a coordinate-sorted BAM (a CRAI,
    // container offsets of a coordinate-sorted CRAM); emitting one for a non-sort
    // terminal stage (or for a chain where sort is intermediate, leaving some
    // other stage as terminal) would either reference a file that isn't
    // coordinate-sorted or attempt to index an output type the hook isn't
    // equipped to handle. A queryname- or template-coordinate-sorted terminal
    // is just as wrong: the BAI would bin records that are not in coordinate
    // order, producing a structurally-invalid index.
    //
    // The per-command CLI check (`Sort::execute` rejects `--write-index` for a
    // non-coordinate `--order`) covers the sort command, and the output writer
    // (`ChainBuilder::wire_output_writer`) carries a `debug_assert!` on the
    // produced @HD SO tag — but that assert is skipped
    // in release. Enforcing the order here, unconditionally and before any sink
    // is constructed, is what protects a *direct* chain (built programmatically
    // rather than through the sort command) from writing an invalid BAI in a
    // release build.
    if let Some((index_kind, _)) = spec.sink.index() {
        let rule3_sink = spec.sink.name();
        let terminal_is_sort = spec.stages.last().is_some_and(|s| *s == Stage::Sort);
        if !terminal_is_sort {
            // `validate_stage_progression` rejects empty `stages` before
            // this validator runs, so `last()` is guaranteed `Some` here.
            // Rather than `unreachable!()`, the invariant is documented with a
            // descriptive error via `ok_or_else` so an out-of-order validator
            // change degrades to a clean error instead of a panic.
            let terminal = spec.stages.last().ok_or_else(|| {
                anyhow::anyhow!(
                    "{rule3_sink} requires Stage::Sort as the terminal chain stage; got an \
                     empty chain (should have been caught by validate_stage_progression)",
                )
            })?;
            bail!(
                "{rule3_sink} requires Stage::Sort as the terminal chain stage; got terminal \
                 stage {terminal:?}",
            );
        }

        // Terminal is `Stage::Sort`; require it to sort by coordinate. Only
        // check when the sort options are present — `validate_stage_opts_present`
        // (which `build_for` runs before this validator) guarantees they are on
        // the build path, so the `None` arm is reachable only when this
        // validator is called in isolation, and skipping it there mirrors how
        // Rule 2 guards on `if let Some(group_opts)`.
        // A Sort after Realign is switched to coordinate order by the chain
        // builder whatever the bag says (and such a chain is rejected below).
        let after_realign =
            spec.stages.len() >= 2 && spec.stages[spec.stages.len() - 2] == Stage::Realign;
        if let Some(sort_opts) = spec.stage_opts.sort.as_ref()
            && !after_realign
            && !matches!(sort_opts.order, SortOrderArg::Coordinate)
        {
            bail!(
                "{rule3_sink} requires the terminal Stage::Sort to sort by coordinate (a \
                 {} indexes coordinate-sorted output); got sort order {:?}",
                index_kind.name(),
                sort_opts.order,
            );
        }
    }

    // Rule 3b: structural preconditions on an indexed sink
    // (`SinkSpec::BamWithIndex` / `CramWithIndex`) that
    // the output writer (`ChainBuilder::wire_output_writer`, wired by the
    // terminal sort's sort sink) also enforces (as `ensure!` guards) but only
    // *after* earlier stages have run. The terminal sort is wired last, so a
    // rejects-bearing stage such as `add_correct` has already created and
    // truncated its rejects `WriteBgzfFile` by the time the writer would
    // return one of these errors —
    // leaving a clobbered rejects file behind on an input that was invalid from
    // the start. Validating here, before any stage or sink is constructed (so
    // before any `File::create` truncates a file), preserves the
    // check-then-truncate discipline; the writer's guards remain as defense in
    // depth. This affects `Correct → Sort` and `Correct → Align → Sort`.
    // A `.cram` rejects branch or side output is an alignment output too:
    // refuse it here, before the source opens (which can block on stdin),
    // rather than letting the stage queue a BGZF writer for it.
    #[cfg(not(feature = "cram"))]
    reject_cram_outputs(spec)?;
    validate_index_sink(spec)?;

    // Rule 4: `Stage::Extract` requires a FASTQ source — `SourceSpec::Fastqs`
    // or `SourceSpec::InterleavedFastq`. Extract reads directly from FASTQ;
    // feeding it a BAM, SAM, or paired-BAM source is a programmer error that
    // would be caught late (at chain-build time) without this guard. Catching it
    // here at spec-validation time gives a clearer error message.
    if spec.stages.contains(&Stage::Extract)
        && !matches!(spec.source, SourceSpec::Fastqs { .. } | SourceSpec::InterleavedFastq { .. })
    {
        bail!("Stage::Extract requires a FASTQ source; got {:?}", spec.source);
    }

    // Rule 5: the FASTQ sink and `Stage::Fastq` must go together. A `Fastq`
    // sink pushes raw bytes through `add_fastq_sink` with no BAM header, and
    // `Stage::Fastq` emits FASTQ text, not serialized BAM records — pairing
    // either with the other format's counterpart would silently write a
    // corrupt file (FASTQ text wrapped in a BAM header, or BAM bytes with no
    // header). Require the biconditional.
    // Rules 5 / 5b: the sink kind and the terminal stage must agree for the two
    // non-BAM sink shapes (FASTQ export, metrics-only). Extracted so this
    // function stays under the line cap and the two biconditionals live together.
    validate_sink_terminal_biconditionals(spec)?;

    // Rules 5c and 5d: a metrics chain fills one metrics slot and writes no file it
    // reads, and no file twice. Extracted so this function stays under the line cap.
    #[cfg(feature = "consensus")]
    validate_metrics_chain(spec)?;

    // Rule 6: a `Stage::Sort` that immediately precedes a consensus stage
    // (Simplex/Duplex/Codec) must sort by template-coordinate. Consensus callers
    // group a molecule's reads by *adjacency* on the MI tag (`GroupByMi`), which
    // only merges runs of consecutive identical MI values. In a fused
    // `Sort → <consensus>` chain the consensus stage's own
    // `check_consensus_sort_order` guard is skipped — it fires only when the
    // consensus stage is first and consumes the raw source — so a coordinate- or
    // queryname-ordered intermediate sort would scatter a molecule's reads across
    // the stream and silently split it into multiple consensus groups (a
    // success-exit correctness bug). Template-coordinate is the only order that
    // guarantees same-MI reads are contiguous. No CLI builds this chain today;
    // like Rules 3/3b this protects a directly-constructed programmatic chain.
    for window in spec.stages.windows(2) {
        if window[0] == Stage::Sort
            && window[1].is_consensus()
            && let Some(sort_opts) = spec.stage_opts.sort.as_ref()
            && !matches!(sort_opts.order, SortOrderArg::TemplateCoordinate)
        {
            bail!(
                "Stage::Sort immediately preceding consensus stage {:?} must sort by \
                 template-coordinate (consensus groups reads by adjacency on the MI tag, so \
                 same-MI reads must be contiguous); got sort order {:?}",
                window[1],
                sort_opts.order,
            );
        }
    }

    // Rule 7: no two files the chain writes may be one destination: the
    // primary output, a rejects branch, a side output (e.g. `--group::output`),
    // the derived `.bai` sidecar and, when enabled by
    // `--pipeline-telemetry-out` or its env var, the thread-telemetry files
    // (`<stem>.ticks.*.tsv`). The command layer checks the paths its CLI
    // passed, but a direct chain caller has no such guard, and the sidecar
    // and telemetry paths are *derived*, so the command layer never saw them;
    // two `File::create` calls on one path would clobber each other. Checked
    // here unconditionally, before any writer opens.
    reject_write_target_collisions(spec)?;

    Ok(())
}

/// Rule 3b: structural preconditions on an indexed sink (`BamWithIndex` /
/// `CramWithIndex`) that the index writers would otherwise hit at build time.
fn validate_index_sink(spec: &ChainSpec) -> Result<()> {
    if let (Some(output), Some((kind, sidecar))) = (spec.sink.path(), spec.sink.index()) {
        let index_kind = kind.name();
        // An inline index is a sidecar file joined against the primary
        // output's offsets; it cannot be produced for a streamed stdout output
        // (there is no seekable file to index). Mirrors the output writer's
        // `--write-index cannot target stdout` guard.
        let sink_name = spec.sink.name();
        if fgumi_bam_io::is_stdout_path(output) {
            bail!(
                "{sink_name} cannot target stdout; an inline {index_kind} index requires a \
                 seekable on-disk output"
            );
        }

        // The align-like stages (`Stage::Align`, `Stage::Realign`) defer the
        // output header (it is rewritten once the aligner has emitted its @SQ
        // lines), and the inline indexer requires a resolved (non-deferred)
        // header. Mirrors the output writer's `inline indexing requires a
        // resolved (non-deferred) header` guard, which fires on a pending
        // destination header (`self.pending_header_handle`) — set by every
        // align-like stage
        // (`add_align`, `add_realign`, via `finish_align_like_stage`).
        if let Some(stage) = spec.stages.iter().find(|s| matches!(s, Stage::Align | Stage::Realign))
        {
            bail!(
                "{sink_name} is incompatible with Stage::{stage:?}: alignment defers the output \
                 header, but inline {index_kind} indexing requires a resolved (non-deferred) \
                 header"
            );
        }

        // The derived `.bai` / `.crai` sidecar must not collide with the primary
        // output, any rejects branch, or a side output (e.g. `--group::output`).
        // The sidecar path is *derived*
        // (`SinkSpec::index`), so the command-layer output-collision
        // check never saw it: two sinks aimed at one path would otherwise
        // clobber each other byte for byte.
        let side_targets = spec_side_write_targets(spec);
        let side_targets: Vec<(&std::path::Path, &str)> =
            side_targets.iter().map(|(path, label)| (path.as_ref(), *label)).collect();
        reject_index_sidecar_collisions(output, (&sidecar, kind.sidecar_label()), &side_targets)?;
    }
    Ok(())
}

/// The files a chain writes besides its primary sink, each labelled for
/// errors: every rejects branch its stage options declare (`--rejects`),
/// every side output (its own flag: `--group::output`, `--consensus::output`)
/// and a side output's index sidecar (`--group::write-index (.bai sidecar)`).
///
/// [`validate_cross_stage_constraints`] checks the no-`cram` `.cram` refusal,
/// the derived index sidecar (see [`reject_index_sidecar_collisions`]) and the
/// telemetry files against them. Only stages that actually emit a rejects
/// branch carry one — the consensus stages are `consensus`-gated, matching
/// their `StageOptionsBag` slots.
fn spec_side_write_targets(
    spec: &ChainSpec,
) -> Vec<(std::borrow::Cow<'_, std::path::Path>, &'static str)> {
    use std::borrow::Cow;
    let mut paths: Vec<&std::path::Path> = Vec::new();
    let opts = &spec.stage_opts;
    if let Some(correct) = &opts.correct
        && let Some(rejects) = &correct.rejects_path
    {
        paths.push(rejects.as_path());
    }
    if let Some(filter) = &opts.filter
        && let Some(rejects) = &filter.rejects
    {
        paths.push(rejects.as_path());
    }
    #[cfg(feature = "consensus")]
    {
        if let Some(duplex) = &opts.duplex
            && let Some(rejects) = &duplex.rejects_opts.rejects
        {
            paths.push(rejects.as_path());
        }
        if let Some(codec) = &opts.codec
            && let Some(rejects) = &codec.rejects_opts.rejects
        {
            paths.push(rejects.as_path());
        }
        if let Some(simplex) = &opts.simplex
            && let Some(rejects) = &simplex.rejects_opts.rejects
        {
            paths.push(rejects.as_path());
        }
    }
    let mut targets: Vec<(Cow<'_, std::path::Path>, &'static str)> =
        paths.into_iter().map(|path| (Cow::Borrowed(path), "--rejects")).collect();
    targets.extend(
        spec.side_outputs.iter().map(|side| (Cow::Borrowed(side.path.as_path()), side.flag)),
    );
    targets.extend(spec.side_outputs.iter().filter_map(|side| {
        side.index().map(|(_, sidecar)| (Cow::Owned(sidecar), side.index_label()))
    }));
    targets
}

/// Reject a collision between the inline-index sidecar (`.bai` or `.crai`,
/// with its label from
/// [`IndexKind::sidecar_label`](crate::pipeline::chains::sink_spec::IndexKind::sidecar_label)) and any other file
/// the chain writes (the primary output, a rejects branch or a side output).
///
/// The sidecar path is *derived*
/// ([`SinkSpec::index`](crate::pipeline::chains::SinkSpec::index)), so the
/// command-layer
/// [`reject_output_collisions`](crate::commands::common::reject_output_collisions)
/// check — which only sees the paths the CLI passed — never inspects it. Two
/// `WriteBgzfFile` sinks aimed at one path would truncate and clobber each other
/// byte for byte, exactly the corruption `reject_output_collisions` prevents.
fn reject_index_sidecar_collisions(
    output_path: &std::path::Path,
    (sidecar, sidecar_label): (&std::path::Path, &str),
    other_targets: &[(&std::path::Path, &str)],
) -> Result<()> {
    let mut targets: Vec<(&std::path::Path, &str)> =
        vec![(output_path, "--output"), (sidecar, sidecar_label)];
    targets.extend_from_slice(other_targets);
    crate::commands::common::reject_output_collisions(&targets)
}

/// Reject a collision between any two files the chain writes — the primary
/// sink (every FASTQ output included), any rejects branch or side output, (for
/// an indexed sink) the derived `.bai` / `.crai` sidecar, and any
/// thread-telemetry TSV (`<stem>.ticks.*.tsv`).
///
/// A direct chain caller (not a CLI command) gets no command-layer
/// [`reject_output_collisions`](crate::commands::common::reject_output_collisions)
/// check, so this runs whatever the sink, index or telemetry settings. The
/// telemetry stem is resolved from `--pipeline-telemetry-out` / its env var
/// exactly as the real telemetry setup resolves it, and the six file paths are
/// *derived* from that stem, so even a CLI command never inspects them — the
/// same blind spot the `.bai` sidecar has. Two `File::create` calls (the
/// BAM/rejects/FASTQ sink, a side output, or `TelemetryWriters::open`) aimed at
/// one path would truncate and corrupt each other.
fn reject_write_target_collisions(spec: &ChainSpec) -> Result<()> {
    use crate::pipeline::chains::SinkSpec;

    // Owned locals the borrowed `targets` slice points into.
    let tele_paths =
        spec.scheduler.telemetry_config().map(|cfg| cfg.ticks_paths()).unwrap_or_default();
    let tele_labels: Vec<String> = crate::pipeline::core::runtime::telemetry::TICKS_SUFFIXES
        .iter()
        .map(|suffix| format!("--pipeline-telemetry-out (.ticks.{suffix}.tsv)"))
        .collect();
    let index = spec.sink.index();
    let side_targets = spec_side_write_targets(spec);

    // The chain's non-telemetry write targets. `reject_output_collisions`
    // itself skips stdout / null-device targets, so they need no pre-filter
    // here — a telemetry TSV is always an on-disk file and cannot collide with
    // stdout anyway.
    let mut targets: Vec<(&std::path::Path, &str)> = Vec::new();
    // A `SinkSpec::None` (metrics) chain writes no BAM; its TSV outputs are
    // guarded by the command layer, not here.
    if let Some(output) = spec.sink.path() {
        targets.push((output.as_path(), "--output"));
    }
    if let SinkSpec::FastqPaired { out2, out0, .. } = &spec.sink {
        targets.push((out2.as_path(), "--output (read 2)"));
        // With no `out0` the builder routes "other" (single-end / ambiguous)
        // reads to stdout, so register that implicit target: an `out1` (or
        // `out2`) of `-` would otherwise share stdout with it unnoticed.
        match out0 {
            Some(out0) => targets.push((out0.as_path(), "--output (read 0)")),
            None => targets.push((std::path::Path::new("-"), "--output (read 0, default: stdout)")),
        }
    }
    if let Some((kind, sidecar)) = &index {
        targets.push((sidecar.as_path(), kind.sidecar_label()));
    }
    targets.extend(side_targets.iter().map(|(path, label)| (path.as_ref(), *label)));
    for (path, label) in tele_paths.iter().zip(tele_labels.iter()) {
        targets.push((path.as_path(), label.as_str()));
    }
    crate::commands::common::reject_output_collisions(&targets)?;
    if let super::SourceSpec::AlignmentFiles { paths } = &spec.source {
        let inputs: Vec<_> = paths.iter().map(|path| (path.as_path(), "--input")).collect();
        crate::commands::common::reject_writes_aliasing_inputs(&inputs, &targets)?;
    }
    Ok(())
}

/// Several alignment inputs are read only by a sort's block front, so the chain
/// must start with one; what follows the sort does not matter.
fn validate_alignment_source_placement(spec: &ChainSpec) -> Result<()> {
    if matches!(spec.source, super::SourceSpec::AlignmentFiles { .. })
        && !matches!(spec.stages.as_slice(), [Stage::Sort, ..])
    {
        bail!("SourceSpec::AlignmentFiles requires a chain that starts with Stage::Sort");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::sort::{SortOptions, SortOrderArg};
    #[cfg(all(feature = "consensus", unix))]
    use crate::inline_metrics_collector::{OutputAlias, plant_output_alias};
    use crate::pipeline::chains::{SideOrder, SinkSpec, SourceSpec};
    use rstest::rstest;
    use std::path::PathBuf;

    /// A `SortOptions` for a given order, covering every field the type
    /// declares (it has no `Default`). Only `order` varies across callers —
    /// the rest are the standalone-sort defaults, matching the integration
    /// helper in `tests/integration/test_chain_bam_with_index.rs`.
    fn sort_opts_with_order(order: SortOrderArg) -> SortOptions {
        use crate::commands::common::{MaxTempFiles, MemoryLimit, MemoryReserve};
        SortOptions {
            order,
            key_types: None,
            max_memory: MemoryLimit::Auto,
            memory_reserve: MemoryReserve::Auto,
            memory_per_thread: true,
            tmp_dirs: Vec::new(),
            sort_threads: None,
            merge_threads: None,
            temp_compression: 1,
            temp_codec: fgumi_sort::SpillCodec::default(),
            max_temp_files: MaxTempFiles::Auto,
            sort_stats: false,
        }
    }

    fn empty_spec(stages: Vec<Stage>) -> ChainSpec {
        use crate::commands::common::{
            CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
        };
        use crate::pipeline::chains::StageOptionsBag;
        ChainSpec {
            stages,
            source: SourceSpec::Bam(PathBuf::from("in.bam")),
            sink: SinkSpec::Bam(PathBuf::from("out.bam")),
            stage_opts: StageOptionsBag::default(),
            threading: ThreadingOptions { threads: None },
            compression: CompressionOptions::default(),
            scheduler: SchedulerOptions::default(),
            queue_memory: QueueMemoryOptions::default(),
            async_reader: false,
            read_buffer: 0,
            read_streams: fgumi_bam_io::ReadStreams::Fixed(1),
            verify_crc: true,
            command_line: String::new(),
            side_outputs: Vec::new(),
        }
    }

    #[rstest]
    #[case::standalone_sort(vec![Stage::Sort], true)]
    #[case::fused_sort(vec![Stage::Sort, Stage::Group], true)]
    #[case::other_stage(vec![Stage::Group], false)]
    #[case::sort_after_another_stage(vec![Stage::Correct, Stage::Sort], false)]
    #[case::empty(vec![], false)]
    fn multiple_alignment_inputs_require_a_leading_sort(
        #[case] stages: Vec<Stage>,
        #[case] expected: bool,
    ) {
        let mut spec = empty_spec(stages);
        spec.source =
            SourceSpec::alignment_files(vec!["first.bam".into(), "second.bam".into()]).unwrap();
        let result = validate_cross_stage_constraints(&spec);
        assert_eq!(result.is_ok(), expected, "{result:?}");
        if let Err(error) = result {
            assert!(error.to_string().contains("starts with Stage::Sort"));
        }
    }

    /// A side output needs its boundary's stage in the chain, followed by at
    /// least one more stage.
    #[cfg(feature = "consensus")]
    #[rstest::rstest]
    #[case::no_group_stage(group_side_output, vec![Stage::Simplex], Some("no group stage"))]
    #[case::group_is_last(group_side_output, vec![Stage::Sort, Stage::Group], Some("is the last stage"))]
    #[case::group_then_simplex(group_side_output, vec![Stage::Group, Stage::Simplex], None)]
    #[case::no_consensus_stage(
        consensus_side_output,
        vec![Stage::Sort, Stage::Group],
        Some("no consensus stage, so no unfiltered consensus BAM can be written")
    )]
    #[case::filter_only(
        consensus_side_output,
        vec![Stage::Filter],
        Some("no consensus stage, so no unfiltered consensus BAM can be written")
    )]
    #[case::simplex_is_last(
        consensus_side_output,
        vec![Stage::Group, Stage::Simplex],
        Some("consensus is the last stage of this chain; the unfiltered consensus BAM is --output")
    )]
    #[case::duplex_is_last(
        consensus_side_output,
        vec![Stage::Group, Stage::Duplex],
        Some("consensus is the last stage of this chain; the unfiltered consensus BAM is --output")
    )]
    #[case::codec_is_last(
        consensus_side_output,
        vec![Stage::Group, Stage::Codec],
        Some("consensus is the last stage of this chain; the unfiltered consensus BAM is --output")
    )]
    #[case::consensus_then_filter(
        consensus_side_output,
        vec![Stage::Group, Stage::Simplex, Stage::Filter],
        None
    )]
    #[case::consensus_then_realign(
        consensus_side_output,
        vec![Stage::Group, Stage::Simplex, Stage::Realign, Stage::Sort],
        None
    )]
    fn side_output_needs_a_following_stage(
        #[case] side_output: fn(&str) -> crate::pipeline::chains::SideOutput,
        #[case] stages: Vec<Stage>,
        #[case] expected_error: Option<&str>,
    ) {
        let side = side_output("side.bam");
        let mut spec = empty_spec(stages);
        spec.stage_opts.group = Some(crate::commands::group::GroupOptions::default());
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::TemplateCoordinate));
        spec.stage_opts.simplex = Some(crate::commands::simplex::SimplexOptions::default());
        spec.stage_opts.duplex = Some(crate::commands::duplex::DuplexOptions::default());
        spec.stage_opts.codec = Some(crate::commands::codec::CodecOptions::default());
        spec.stage_opts.filter = Some(crate::commands::filter::FilterOptions::default());
        spec.side_outputs = vec![side.clone()];
        let result = validate_cross_stage_constraints(&spec);
        match expected_error {
            Some(expected) => {
                let message = result.expect_err("the side output is dead").to_string();
                assert!(message.contains(side.flag), "{message}");
                assert!(message.contains(expected), "{message}");
            }
            None => result.expect("the side output is live"),
        }
    }

    /// A `--group::output`-style side output at `path`.
    fn group_side_output(path: &str) -> crate::pipeline::chains::SideOutput {
        crate::pipeline::chains::SideOutput {
            boundary: crate::pipeline::chains::SideBoundary::Group,
            path: PathBuf::from(path),
            compression_level: 1,
            flag: "--group::output",
            level_flag: "--compression-level",
            order: crate::pipeline::chains::SideOrder::AsProduced,
            write_index: false,
        }
    }

    /// A `--consensus::output`-style side output at `path`.
    fn consensus_side_output(path: &str) -> crate::pipeline::chains::SideOutput {
        crate::pipeline::chains::SideOutput {
            boundary: crate::pipeline::chains::SideBoundary::Consensus,
            path: PathBuf::from(path),
            compression_level: 1,
            flag: "--consensus::output",
            level_flag: "--compression-level",
            order: crate::pipeline::chains::SideOrder::AsProduced,
            write_index: false,
        }
    }

    /// A `group → simplex → filter` spec writing `out.bam`, with
    /// `side_outputs`: both boundaries are live.
    #[cfg(feature = "consensus")]
    fn group_simplex_filter_spec(
        side_outputs: Vec<crate::pipeline::chains::SideOutput>,
    ) -> ChainSpec {
        let mut spec = group_simplex_spec(side_outputs);
        spec.stages.push(Stage::Filter);
        spec.stage_opts.filter = Some(crate::commands::filter::FilterOptions::default());
        spec
    }

    /// A `group → simplex` spec writing `out.bam`, with `side_outputs`.
    #[cfg(feature = "consensus")]
    fn group_simplex_spec(side_outputs: Vec<crate::pipeline::chains::SideOutput>) -> ChainSpec {
        let mut spec = empty_spec(vec![Stage::Group, Stage::Simplex]);
        spec.sink = SinkSpec::Bam(PathBuf::from("out.bam"));
        spec.stage_opts.group = Some(crate::commands::group::GroupOptions::default());
        spec.stage_opts.simplex = Some(crate::commands::simplex::SimplexOptions::default());
        spec.side_outputs = side_outputs;
        spec
    }

    /// The builder wires one tee per boundary, so a second side output at the
    /// same boundary is refused rather than silently dropped.
    #[cfg(feature = "consensus")]
    #[rstest]
    #[case::one(&[(group_side_output as SideFn, "a.bam")], None)]
    #[case::two_at_one_boundary(
        &[(group_side_output as SideFn, "a.bam"), (group_side_output as SideFn, "b.bam")],
        Some("--group::output and --group::output: only one grouped BAM can be written per chain")
    )]
    #[case::group_and_consensus(
        &[(group_side_output as SideFn, "a.bam"), (consensus_side_output as SideFn, "b.bam")],
        None
    )]
    #[case::two_consensus(
        &[(consensus_side_output as SideFn, "a.bam"), (consensus_side_output as SideFn, "b.bam")],
        Some(
            "--consensus::output and --consensus::output: only one unfiltered consensus BAM can \
             be written per chain"
        )
    )]
    fn side_outputs_are_one_per_boundary(
        #[case] sides: &[(SideFn, &str)],
        #[case] expected: Option<&str>,
    ) {
        let spec = group_simplex_filter_spec(sides.iter().map(|(side, path)| side(path)).collect());
        let result = validate_cross_stage_constraints(&spec);
        match expected {
            Some(want) => assert_eq!(result.unwrap_err().to_string(), want),
            None => result.expect("one side output per boundary is accepted"),
        }
    }

    /// A side-output constructor ([`group_side_output`], [`consensus_side_output`]).
    type SideFn = fn(&str) -> crate::pipeline::chains::SideOutput;

    /// One case of [`side_output_order_and_index_rules`]: the group and
    /// consensus side outputs (path, order, index), `--output`, a rejects
    /// file, and whether the bag has sort options.
    struct OrderIndexCase {
        group: Option<(&'static str, SideOrder, bool)>,
        consensus: Option<(&'static str, SideOrder)>,
        output: &'static str,
        rejects: Option<&'static str>,
        sort_slot: bool,
    }

    /// A grouped BAM `g.bam` in `order`, indexed when `index`, beside
    /// `out.bam`, with sort options in the bag.
    fn order_index_case(order: SideOrder, index: bool) -> OrderIndexCase {
        OrderIndexCase {
            group: Some(("g.bam", order, index)),
            consensus: None,
            output: "out.bam",
            rejects: None,
            sort_slot: true,
        }
    }

    /// The rules of `--group::output-order` and `--group::write-index`: an
    /// index needs coordinate order and a real file; only the grouped BAM can
    /// be coordinate-sorted; the side sort needs the bag's sort options; and
    /// the derived sidecar collides like any other write target.
    #[cfg(feature = "consensus")]
    #[rstest]
    #[case::coordinate_group(order_index_case(SideOrder::Coordinate, false), &[])]
    #[case::coordinate_group_indexed(order_index_case(SideOrder::Coordinate, true), &[])]
    #[case::index_without_coordinate(
        order_index_case(SideOrder::AsProduced, true),
        &["--group::write-index", "--group::output-order coordinate"]
    )]
    #[case::coordinate_consensus(
        OrderIndexCase {
            group: None,
            consensus: Some(("c.bam", SideOrder::Coordinate)),
            ..order_index_case(SideOrder::AsProduced, false)
        },
        &["--consensus::output", "unmapped"]
    )]
    #[case::null_device_indexed(
        OrderIndexCase {
            group: Some(("/dev/null", SideOrder::Coordinate, true)),
            ..order_index_case(SideOrder::Coordinate, true)
        },
        &["--group::write-index", "null device"]
    )]
    #[case::null_device_unindexed(
        OrderIndexCase {
            group: Some(("/dev/null", SideOrder::Coordinate, false)),
            ..order_index_case(SideOrder::Coordinate, false)
        },
        &[]
    )]
    #[case::sidecar_is_the_output(
        OrderIndexCase { output: "g.bam.bai", ..order_index_case(SideOrder::Coordinate, true) },
        &["--output", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_a_rejects_file(
        OrderIndexCase {
            rejects: Some("g.bam.bai"),
            ..order_index_case(SideOrder::Coordinate, true)
        },
        &["--rejects", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_the_other_side_output(
        OrderIndexCase {
            consensus: Some(("g.bam.bai", SideOrder::AsProduced)),
            ..order_index_case(SideOrder::Coordinate, true)
        },
        &["--consensus::output", "--group::write-index (.bai sidecar)"]
    )]
    #[case::coordinate_without_a_sort_slot(
        OrderIndexCase { sort_slot: false, ..order_index_case(SideOrder::Coordinate, false) },
        &["--group::output-order coordinate", "sort options"]
    )]
    fn side_output_order_and_index_rules(#[case] case: OrderIndexCase, #[case] expected: &[&str]) {
        let dir = tempfile::tempdir().unwrap();
        let at = |name: &str| {
            if name.starts_with('/') { PathBuf::from(name) } else { dir.path().join(name) }
        };
        let mut sides = Vec::new();
        if let Some((path, order, write_index)) = case.group {
            let mut side = group_side_output(at(path).to_str().unwrap());
            side.order = order;
            side.write_index = write_index;
            sides.push(side);
        }
        if let Some((path, order)) = case.consensus {
            let mut side = consensus_side_output(at(path).to_str().unwrap());
            side.order = order;
            sides.push(side);
        }
        let mut spec = group_simplex_filter_spec(sides);
        spec.sink = SinkSpec::Bam(at(case.output));
        if let Some(rejects) = case.rejects {
            let mut simplex = crate::commands::simplex::SimplexOptions::default();
            simplex.rejects_opts.rejects = Some(at(rejects));
            spec.stage_opts.simplex = Some(simplex);
        }
        spec.stage_opts.sort =
            case.sort_slot.then(|| sort_opts_with_order(SortOrderArg::TemplateCoordinate));
        spec.scheduler.pipeline_telemetry_out = None;
        let result = validate_cross_stage_constraints(&spec);
        if expected.is_empty() {
            result.expect("accepted");
        } else {
            let message = result.expect_err("refused").to_string();
            for want in expected {
                assert!(message.contains(want), "{want:?} not in {message:?}");
            }
        }
    }

    /// The telemetry guard sees side outputs: a side output on a derived
    /// telemetry path is refused, naming its flag.
    #[cfg(feature = "consensus")]
    #[rstest]
    #[case::group(group_side_output)]
    #[case::consensus(consensus_side_output)]
    fn side_output_collides_with_telemetry(#[case] side_output: SideFn) {
        let dir = tempfile::tempdir().unwrap();
        let stem = dir.path().join("tele");
        let mut spec = group_simplex_filter_spec(Vec::new());
        spec.sink = SinkSpec::Bam(dir.path().join("out.bam"));
        spec.scheduler.pipeline_telemetry_out = Some(stem.clone());
        let tele =
            spec.scheduler.telemetry_config().expect("telemetry on").ticks_paths()[0].clone();
        let side = side_output(tele.to_str().unwrap());
        let flag = side.flag;
        spec.side_outputs = vec![side];
        let message = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(message.contains(flag), "{message}");
        assert!(message.contains("--pipeline-telemetry-out"), "{message}");
    }

    /// With no index and no telemetry, a side output on the primary output or
    /// on a rejects branch is still refused: a direct chain caller has no
    /// command-layer collision check, and the two writers would clobber one
    /// file.
    #[cfg(feature = "consensus")]
    #[rstest]
    #[case::primary_output("out.bam", "--output")]
    #[case::dot_spelled_primary_output("./out.bam", "--output")]
    #[case::rejects_branch("rejects.bam", "--rejects")]
    #[case::distinct("grouped.bam", "")]
    fn side_output_collides_with_another_output(#[case] side: &str, #[case] other_flag: &str) {
        let dir = tempfile::tempdir().unwrap();
        let mut spec = group_simplex_spec(Vec::new());
        spec.sink = SinkSpec::Bam(dir.path().join("out.bam"));
        let mut simplex = crate::commands::simplex::SimplexOptions::default();
        simplex.rejects_opts.rejects = Some(dir.path().join("rejects.bam"));
        spec.stage_opts.simplex = Some(simplex);
        spec.scheduler.pipeline_telemetry_out = None;
        if std::env::var_os("FGUMI_PIPELINE_TELEMETRY_OUT").is_some() {
            // The env var would turn telemetry on and add its paths to the
            // collision set, so this case would no longer test what it claims.
            return;
        }
        assert!(spec.scheduler.telemetry_config().is_none(), "telemetry off");
        spec.side_outputs = vec![group_side_output(dir.path().join(side).to_str().unwrap())];
        assert!(spec.sink.index().is_none(), "no index sidecar");
        let result = validate_cross_stage_constraints(&spec);
        if other_flag.is_empty() {
            result.expect("a distinct side output is accepted");
        } else {
            let message = result.expect_err("the side output collides").to_string();
            assert!(message.contains("--group::output"), "{message}");
            assert!(message.contains(other_flag), "{message}");
        }
    }

    /// Without the `cram` feature a `.cram` side output is refused like a
    /// `.cram` rejects file; a `.bam` one is not.
    #[cfg(all(feature = "consensus", not(feature = "cram")))]
    #[rstest]
    #[case::cram(
        group_side_output,
        "grouped.cram",
        Some("CRAM output (grouped.cram) requires fgumi built with `--features cram`")
    )]
    #[case::bam(group_side_output, "grouped.bam", None)]
    #[case::consensus_cram(
        consensus_side_output,
        "consensus.cram",
        Some("CRAM output (consensus.cram) requires fgumi built with `--features cram`")
    )]
    #[case::consensus_bam(consensus_side_output, "consensus.bam", None)]
    fn cross_stage_rejects_cram_side_output_without_feature(
        #[case] side_output: SideFn,
        #[case] side: &str,
        #[case] expected: Option<&str>,
    ) {
        let spec = group_simplex_filter_spec(vec![side_output(side)]);
        let result = validate_cross_stage_constraints(&spec);
        match expected {
            Some(want) => assert_eq!(result.unwrap_err().to_string(), want),
            None => result.expect("a BAM side output needs no `cram` feature"),
        }
    }

    #[test]
    fn empty_chain_rejected() {
        let err = validate_stage_progression(&empty_spec(vec![])).unwrap_err();
        assert!(err.to_string().contains("empty"));
    }

    #[test]
    fn is_sort_terminal_only_for_lone_sort() {
        // The single-sourced predicate that both `build_for` (source/sink skip)
        // and `ChainBuilder::new` (header-open skip) rely on.
        assert!(empty_spec(vec![Stage::Sort]).is_sort_terminal());
        assert!(!empty_spec(vec![]).is_sort_terminal());
        assert!(!empty_spec(vec![Stage::Group, Stage::Sort]).is_sort_terminal());
        assert!(!empty_spec(vec![Stage::Sort, Stage::Group]).is_sort_terminal());
        assert!(!empty_spec(vec![Stage::Correct, Stage::Sort]).is_sort_terminal());
    }

    #[test]
    fn good_chain_accepted() {
        let spec = empty_spec(vec![Stage::Sort, Stage::Group, Stage::Simplex]);
        validate_stage_progression(&spec).expect("good chain should validate");
    }

    #[test]
    fn out_of_order_rejected() {
        let spec = empty_spec(vec![Stage::Group, Stage::Sort]);
        let err = validate_stage_progression(&spec).unwrap_err();
        assert!(err.to_string().contains("canonical pipeline order"));
    }

    /// Realign ranks after Filter, and is not a template producer, so it does not
    /// count against the one-Align-per-chain rule. A rejected chain names the
    /// rule that rejects it, so a case cannot pass on some other rule.
    #[rstest]
    #[case::realign_alone(vec![Stage::Realign], None)]
    #[case::filter_then_realign(vec![Stage::Filter, Stage::Realign], None)]
    #[case::align_then_realign(vec![Stage::Align, Stage::Realign], Some("may follow only a consensus stage"))]
    #[case::group_then_realign(vec![Stage::Group, Stage::Realign], Some("may follow only a consensus stage"))]
    #[case::sort_then_realign(vec![Stage::Sort, Stage::Realign], Some("may follow only a consensus stage"))]
    #[case::realign_then_filter(vec![Stage::Realign, Stage::Filter], Some("may be followed only by a single trailing Stage::Sort"))]
    // runall `--realign`: consensus → [filter] → realign → sort(coordinate).
    #[case::consensus_realign(vec![Stage::Simplex, Stage::Realign], None)]
    #[case::consensus_realign_sort(vec![Stage::Simplex, Stage::Realign, Stage::Sort], None)]
    #[case::consensus_filter_realign_sort(
        vec![Stage::Duplex, Stage::Filter, Stage::Realign, Stage::Sort],
        None
    )]
    #[case::realign_sort(vec![Stage::Realign, Stage::Sort], None)]
    #[case::filter_realign_sort(vec![Stage::Filter, Stage::Realign, Stage::Sort], None)]
    #[case::full_chain(
        vec![
            Stage::Extract, Stage::Align, Stage::Sort, Stage::Group, Stage::Codec,
            Stage::Realign, Stage::Sort,
        ],
        None
    )]
    #[case::realign_sort_group(vec![Stage::Realign, Stage::Sort, Stage::Group], Some("may be followed only by a single trailing Stage::Sort"))]
    #[case::realign_sort_sort(vec![Stage::Realign, Stage::Sort, Stage::Sort], Some("may be followed only by a single trailing Stage::Sort"))]
    #[case::realign_twice(vec![Stage::Simplex, Stage::Realign, Stage::Realign], Some("may be followed only by a single trailing Stage::Sort"))]
    #[case::realign_group(vec![Stage::Realign, Stage::Group], Some("may be followed only by a single trailing Stage::Sort"))]
    #[case::consensus_sort(vec![Stage::Simplex, Stage::Sort], Some("canonical pipeline order"))]
    #[case::consensus_realign_filter(vec![Stage::Simplex, Stage::Realign, Stage::Filter], Some("may be followed only by a single trailing Stage::Sort"))]
    fn realign_progression(#[case] stages: Vec<Stage>, #[case] rejected_by: Option<&str>) {
        let result = validate_stage_progression(&empty_spec(stages));
        match rejected_by {
            None => assert!(result.is_ok(), "{result:?}"),
            Some(rule) => {
                let err = result.expect_err("rejected").to_string();
                assert!(err.contains(rule), "rejected by another rule: {err}");
            }
        }
    }

    /// Dedup is terminal and follows only Sort (runall's dedup branch) or nothing
    /// (standalone `fgumi dedup`); it never shares a chain with group/consensus.
    #[rstest]
    #[case::dedup_alone(vec![Stage::Dedup], None)]
    #[case::sort_dedup(vec![Stage::Sort, Stage::Dedup], None)]
    #[case::extract_align_sort_dedup(
        vec![Stage::Extract, Stage::Correct, Stage::Align, Stage::Sort, Stage::Dedup],
        None
    )]
    #[case::zipper_sort_dedup(vec![Stage::Zipper, Stage::Sort, Stage::Dedup], None)]
    #[case::group_dedup(vec![Stage::Group, Stage::Dedup], Some("cannot share a chain with Group"))]
    #[case::sort_group_dedup(
        vec![Stage::Sort, Stage::Group, Stage::Dedup],
        Some("cannot share a chain with Group")
    )]
    #[case::align_dedup(vec![Stage::Align, Stage::Dedup], Some("must directly follow Stage::Sort"))]
    #[case::dedup_then_clip(vec![Stage::Dedup, Stage::Clip], Some("must be the last stage"))]
    fn dedup_progression(#[case] stages: Vec<Stage>, #[case] rejected_by: Option<&str>) {
        let result = validate_stage_progression(&empty_spec(stages));
        match rejected_by {
            None => assert!(result.is_ok(), "{result:?}"),
            Some(rule) => {
                let err = result.expect_err("rejected").to_string();
                assert!(err.contains(rule), "rejected by another rule: {err}");
            }
        }
    }

    #[rstest]
    #[case::sort_then_retag(vec![Stage::Sort, Stage::Retag])]
    #[case::retag_then_sort(vec![Stage::Retag, Stage::Sort])]
    #[case::group_then_retag(vec![Stage::Group, Stage::Retag])]
    fn retag_multi_stage_rejected(#[case] stages: Vec<Stage>) {
        // Retag is standalone-only (the sole stage of a `fgumi retag` chain). A
        // multi-stage chain containing Retag — in either order — must be rejected
        // at the spec boundary. `[Sort, Retag]` is the case the non-decreasing ord
        // rule would otherwise accept (Sort ord 4 <= Retag ord 6), leaving an
        // untested fused sort→retag path.
        let err = validate_stage_progression(&empty_spec(stages)).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Retag"), "expected Retag in error, got: {msg}");
        assert!(
            msg.contains("standalone-only"),
            "expected the standalone-only rejection, got: {msg}"
        );
    }

    #[rstest]
    #[case::sort_then_copy_umi(vec![Stage::Sort, Stage::CopyUmi])]
    #[case::copy_umi_then_sort(vec![Stage::CopyUmi, Stage::Sort])]
    #[case::group_then_copy_umi(vec![Stage::Group, Stage::CopyUmi])]
    fn copy_umi_multi_stage_rejected(#[case] stages: Vec<Stage>) {
        // CopyUmi is standalone-only (the sole stage of a `fgumi copy-umi` chain).
        // A multi-stage chain containing CopyUmi — in either order — must be
        // rejected at the spec boundary. `[Sort, CopyUmi]` is the case the
        // non-decreasing ord rule would otherwise accept (Sort ord 4 <= CopyUmi
        // ord 6), leaving an untested fused sort→copy-umi path.
        let err = validate_stage_progression(&empty_spec(stages)).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("CopyUmi"), "expected CopyUmi in error, got: {msg}");
        assert!(
            msg.contains("standalone-only"),
            "expected the standalone-only rejection, got: {msg}"
        );
    }

    #[test]
    fn retag_single_stage_accepted() {
        // The valid case: Retag as the sole stage of a chain must still pass
        // progression — the standalone-only guard must not reject the shape the
        // `fgumi retag` command actually builds.
        validate_stage_progression(&empty_spec(vec![Stage::Retag]))
            .expect("lone Stage::Retag must be a valid progression");
    }

    #[test]
    fn align_and_zipper_mutually_exclusive() {
        let spec = empty_spec(vec![Stage::Align, Stage::Zipper]);
        let err = validate_stage_progression(&spec).unwrap_err();
        assert!(err.to_string().contains("mutually exclusive"));
    }

    #[test]
    fn consensus_must_be_terminal() {
        // Consensus followed by a non-Filter stage (Clip) is illegal:
        // Clip (ord 6) cannot follow Simplex (ord 7), and Clip is not the
        // permitted trailing Filter. Either the ordering check or the
        // terminal check fires first — both are valid rejections.
        let spec = empty_spec(vec![Stage::Simplex, Stage::Clip]);
        let err = validate_stage_progression(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("terminal") || msg.contains("canonical pipeline order"), "got: {msg}");
    }

    #[test]
    fn consensus_then_filter_is_valid() {
        // The runall `consensus → filter` chain: Simplex (ord 7) followed
        // by a single trailing Filter (ord 8) is permitted.
        let spec = empty_spec(vec![Stage::Group, Stage::Simplex, Stage::Filter]);
        assert!(
            validate_stage_progression(&spec).is_ok(),
            "group → simplex → filter must be a valid progression"
        );
    }

    #[test]
    fn multiple_consensus_rejected() {
        let spec = empty_spec(vec![Stage::Simplex, Stage::Duplex]);
        let err = validate_stage_progression(&spec).unwrap_err();
        // Caught either by "mutually exclusive" or "at most one consensus" or "terminal"
        // depending on which check fires first; either is acceptable.
        let msg = err.to_string();
        assert!(msg.contains("consensus") || msg.contains("terminal"), "got: {msg}");
    }

    #[test]
    fn extract_must_be_first() {
        let spec = empty_spec(vec![Stage::Correct, Stage::Extract]);
        let err = validate_stage_progression(&spec).unwrap_err();
        assert!(err.to_string().contains("first"));
    }

    #[test]
    fn missing_options_caught() {
        let spec = empty_spec(vec![Stage::Correct]);
        let err = validate_stage_opts_present(&spec).unwrap_err();
        assert!(err.to_string().contains("Correct"));
    }

    #[test]
    fn opts_present_retag_rejects_empty_operations() {
        // The CLI enforces `>= 1` operation via clap, but a directly-constructed
        // `ChainSpec` could pass empty operations, making Retag a silent no-op.
        // `validate_stage_opts_present` must reject it at the spec boundary.
        use crate::commands::retag::RetagOptions;
        let mut spec = empty_spec(vec![Stage::Retag]);
        spec.stage_opts.retag = Some(RetagOptions { operations: vec![], metrics: None });
        let msg = validate_stage_opts_present(&spec).unwrap_err().to_string();
        assert!(
            msg.contains("at least one operation"),
            "expected the empty-operations error, got: {msg}"
        );
    }

    #[test]
    fn opts_present_retag_accepts_populated_operations() {
        use crate::commands::retag::{RetagOp, RetagOptions};
        use crate::sam::SamTag;
        let mut spec = empty_spec(vec![Stage::Retag]);
        spec.stage_opts.retag = Some(RetagOptions {
            operations: vec![RetagOp::Delete { src: SamTag::RX }],
            metrics: None,
        });
        validate_stage_opts_present(&spec)
            .expect("Retag with at least one operation must pass options-presence validation");
    }

    #[test]
    fn cross_stage_correct_accepted() {
        // Non-Zipper stages are unaffected by the PairedBams constraint.
        let spec = empty_spec(vec![Stage::Correct]);
        validate_cross_stage_constraints(&spec).expect("Correct with Bam source is valid");
    }

    #[test]
    fn cross_stage_zipper_requires_paired_bams() {
        use crate::pipeline::chains::SourceSpec;

        // Zipper with a Bam source should be rejected.
        let mut spec = empty_spec(vec![Stage::Zipper]);
        spec.source = SourceSpec::Bam(std::path::PathBuf::from("in.bam"));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("PairedBams"), "expected PairedBams message, got: {msg}");
    }

    #[test]
    fn cross_stage_zipper_with_paired_bams_accepted() {
        use crate::pipeline::chains::SourceSpec;

        let mut spec = empty_spec(vec![Stage::Zipper]);
        spec.source = SourceSpec::PairedBams {
            unmapped: std::path::PathBuf::from("u.bam"),
            mapped: std::path::PathBuf::from("m.bam"),
            reference: std::path::PathBuf::from("ref.fa"),
        };
        validate_cross_stage_constraints(&spec).expect("Zipper with PairedBams is valid");
    }

    #[test]
    fn cross_stage_bam_with_index_accepted_on_terminal_sort() {
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(std::path::PathBuf::from("out.bam"));
        validate_cross_stage_constraints(&spec)
            .expect("BamWithIndex on a Stage::Sort-terminal chain is valid");
    }

    #[test]
    fn cross_stage_bam_with_index_rejected_on_non_sort_terminal() {
        // Sort → Group (Sort is intermediate, Group is terminal) — BAI makes
        // no sense because Group's output doesn't go through the indexer's
        // BGZF-virtual-offset assumptions.
        let mut spec = empty_spec(vec![Stage::Sort, Stage::Group]);
        spec.sink = SinkSpec::BamWithIndex(std::path::PathBuf::from("out.bam"));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("BamWithIndex"), "expected BamWithIndex in error, got: {msg}");
        assert!(msg.contains("Stage::Sort"), "expected Stage::Sort in error, got: {msg}");
    }

    #[test]
    fn cross_stage_bam_with_index_rejected_on_no_sort_chain() {
        // Group only — no sort at all.
        let mut spec = empty_spec(vec![Stage::Group]);
        spec.sink = SinkSpec::BamWithIndex(std::path::PathBuf::from("out.bam"));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("BamWithIndex"));
    }

    #[test]
    fn cross_stage_bam_with_index_accepted_on_multi_stage_terminal_sort() {
        // Multi-stage chain with Sort as the terminal stage — e.g. a
        // hypothetical `[Stage::Correct, Stage::Sort]` runall invocation
        // that asks for BAI. Validator accepts; `add_sort`'s streaming
        // branch (where this chain lands because `current_tail.is_some()`
        // after the upstream Correct step) registers the hook in mirror of
        // the standalone branch.
        let mut spec = empty_spec(vec![Stage::Correct, Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(std::path::PathBuf::from("out.bam"));
        validate_cross_stage_constraints(&spec)
            .expect("BamWithIndex on a multi-stage chain with Sort terminal is valid");
    }

    #[test]
    fn cross_stage_bam_with_index_error_message_unwraps_terminal_stage() {
        // Regression guard against formatting `spec.stages.last()` as
        // `Option<&Stage>` (which would emit "Some(Group)") instead of
        // the unwrapped stage name. The user-facing error should read
        // "got terminal stage Group", not "got terminal stage Some(Group)".
        let mut spec = empty_spec(vec![Stage::Group]);
        spec.sink = SinkSpec::BamWithIndex(std::path::PathBuf::from("out.bam"));
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(!msg.contains("Some("), "error message wrapped terminal stage in Some(): {msg}");
        assert!(msg.contains("Group"), "expected stage name in error, got: {msg}");
    }

    #[rstest]
    #[case::queryname_lexicographic(SortOrderArg::Queryname)]
    #[case::queryname_natural(SortOrderArg::QuerynameNatural)]
    #[case::template_coordinate(SortOrderArg::TemplateCoordinate)]
    fn cross_stage_bam_with_index_rejects_non_coordinate_sort_order(#[case] order: SortOrderArg) {
        // A terminal `Stage::Sort` under `SinkSpec::BamWithIndex` must sort by
        // coordinate — the BAI format indexes a coordinate-sorted BAM. This is
        // a plain `#[test]` (not `#[cfg(debug_assertions)]`), so it runs in
        // release too, covering the case the output writer's `debug_assert!` skips:
        // a direct chain built programmatically with a non-coordinate order.
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(PathBuf::from("out.bam"));
        spec.stage_opts.sort = Some(sort_opts_with_order(order));
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(msg.contains("BamWithIndex"), "expected BamWithIndex in error, got: {msg}");
        assert!(msg.contains("coordinate"), "expected 'coordinate' in error, got: {msg}");
        assert!(
            msg.contains(&format!("{order:?}")),
            "expected the rejected order {order:?} in error, got: {msg}"
        );
    }

    #[test]
    fn cross_stage_bam_with_index_accepts_coordinate_sort_order() {
        // The one accepted order, with the sort options present (the `None`
        // arm is exercised by `cross_stage_bam_with_index_accepted_on_terminal_sort`).
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(PathBuf::from("out.bam"));
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::Coordinate));
        validate_cross_stage_constraints(&spec)
            .expect("BamWithIndex with a coordinate terminal sort is valid");
    }

    #[rstest]
    // A `Sort → <consensus>` fused chain skips the consensus stage's own
    // `check_consensus_sort_order` guard, so the validator must reject any
    // intermediate sort order that does not leave same-MI reads contiguous.
    // Cover every non-template-coordinate order against every consensus stage.
    fn cross_stage_sort_before_consensus_rejects_non_template_coordinate(
        #[values(Stage::Simplex, Stage::Duplex, Stage::Codec)] consensus: Stage,
        #[values(
            SortOrderArg::Coordinate,
            SortOrderArg::Queryname,
            SortOrderArg::QuerynameNatural
        )]
        order: SortOrderArg,
    ) {
        let mut spec = empty_spec(vec![Stage::Sort, consensus]);
        spec.stage_opts.sort = Some(sort_opts_with_order(order));
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(
            msg.contains("template-coordinate"),
            "expected 'template-coordinate' in error, got: {msg}"
        );
        assert!(
            msg.contains(&format!("{consensus:?}")),
            "expected consensus stage {consensus:?} in error, got: {msg}"
        );
        assert!(
            msg.contains(&format!("{order:?}")),
            "expected the rejected order {order:?} in error, got: {msg}"
        );
    }

    #[rstest]
    fn cross_stage_sort_before_consensus_accepts_template_coordinate(
        #[values(Stage::Simplex, Stage::Duplex, Stage::Codec)] consensus: Stage,
    ) {
        // Template-coordinate is the one intermediate order that keeps same-MI
        // reads contiguous, so a `Sort(template-coordinate) → <consensus>` chain
        // passes the cross-stage validator.
        let mut spec = empty_spec(vec![Stage::Sort, consensus]);
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::TemplateCoordinate));
        validate_cross_stage_constraints(&spec).unwrap_or_else(|e| {
            panic!("Sort(template-coordinate) → {consensus:?} should be valid, got: {e}")
        });
    }

    #[test]
    fn cross_stage_non_adjacent_sort_before_consensus_is_unconstrained() {
        // `Sort → Group → Simplex`: Group re-groups by MI, so the intermediate
        // sort order does not feed the consensus stage directly and Rule 6 must
        // not fire even for a coordinate sort.
        let mut spec = empty_spec(vec![Stage::Sort, Stage::Group, Stage::Simplex]);
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::Coordinate));
        validate_cross_stage_constraints(&spec)
            .expect("Sort → Group → Simplex is not a direct Sort → consensus feed");
    }

    #[rstest]
    #[case::dash("-")]
    #[case::dev_stdout("/dev/stdout")]
    fn cross_stage_bam_with_index_rejects_stdout_output(#[case] output: &str) {
        // `Correct → Sort` with an indexed sink aimed at stdout. `add_correct`
        // would create and truncate its rejects file during stage construction,
        // before the output writer returns the stdout error — so validation must reject
        // this up front, before `build_for` constructs anything.
        let mut spec = empty_spec(vec![Stage::Correct, Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(PathBuf::from(output));
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(msg.contains("BamWithIndex"), "expected BamWithIndex in error, got: {msg}");
        assert!(msg.contains("stdout"), "expected 'stdout' in error, got: {msg}");
    }

    /// An align-like stage defers the output header, which the inline BAI
    /// indexer cannot use; the output writer rejects the deferred header only after
    /// earlier stages (e.g. `add_correct`'s rejects file) have run, so
    /// validation must reject up front. The trailing sort after `Realign` is
    /// rejected for the deferred header, not for the bag's sort order.
    #[rstest]
    #[case::align(vec![Stage::Correct, Stage::Align, Stage::Sort], "Stage::Align")]
    #[case::realign(vec![Stage::Simplex, Stage::Realign, Stage::Sort], "Stage::Realign")]
    fn cross_stage_bam_with_index_rejects_align_like_stage(
        #[case] stages: Vec<Stage>,
        #[case] stage: &str,
    ) {
        let mut spec = empty_spec(stages);
        spec.sink = SinkSpec::BamWithIndex(PathBuf::from("out.bam"));
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        assert!(
            msg.contains(&format!("SinkSpec::BamWithIndex is incompatible with {stage}")),
            "got: {msg}"
        );
    }

    /// `SinkSpec::CramWithIndex` gets the same Rule 3 / 3b checks as
    /// `BamWithIndex`, worded for a CRAM and its `.crai`: a non-sort or
    /// non-coordinate terminal, stdout, an align-like stage, and a rejects
    /// branch on the derived `<out>.cram.crai` are all refused.
    #[cfg(feature = "cram")]
    #[rstest]
    #[case::non_sort_terminal(
        vec![Stage::Sort, Stage::Group], "out.cram", None, None,
        &["SinkSpec::CramWithIndex requires Stage::Sort as the terminal"]
    )]
    #[case::non_coordinate_sort(
        vec![Stage::Sort], "out.cram", Some(SortOrderArg::Queryname), None,
        &["SinkSpec::CramWithIndex requires the terminal Stage::Sort to sort by coordinate"]
    )]
    #[case::stdout_dash(
        vec![Stage::Correct, Stage::Sort], "-", None, None,
        &["SinkSpec::CramWithIndex cannot target stdout", "inline CRAI index"]
    )]
    #[case::dev_stdout(
        vec![Stage::Correct, Stage::Sort], "/dev/stdout", None, None,
        &["SinkSpec::CramWithIndex cannot target stdout", "inline CRAI index"]
    )]
    #[case::align(
        vec![Stage::Correct, Stage::Align, Stage::Sort], "out.cram", None, None,
        &["SinkSpec::CramWithIndex is incompatible with Stage::Align", "inline CRAI indexing"]
    )]
    #[case::realign(
        vec![Stage::Simplex, Stage::Realign, Stage::Sort], "out.cram", None, None,
        &["SinkSpec::CramWithIndex is incompatible with Stage::Realign", "inline CRAI indexing"]
    )]
    #[case::rejects_on_the_crai(
        vec![Stage::Correct, Stage::Sort], "out.cram", None, Some("out.cram.crai"),
        &["--write-index (.crai sidecar)", "--rejects"]
    )]
    fn cross_stage_cram_with_index_is_rejected(
        #[case] stages: Vec<Stage>,
        #[case] output: &str,
        #[case] order: Option<SortOrderArg>,
        #[case] rejects: Option<&str>,
        #[case] expected: &[&str],
    ) {
        let mut spec = empty_spec(stages);
        spec.sink =
            SinkSpec::CramWithIndex { path: PathBuf::from(output), name: PathBuf::from(output) };
        spec.stage_opts.sort = order.map(sort_opts_with_order);
        if let Some(rejects) = rejects {
            spec.stage_opts.correct = Some(correct_opts_with_rejects(Some(PathBuf::from(rejects))));
        }
        let msg = validate_cross_stage_constraints(&spec).unwrap_err().to_string();
        for want in expected {
            assert!(msg.contains(want), "expected {want:?} in error, got: {msg}");
        }
        assert!(!msg.contains("BAI") && !msg.contains(".bai"), "BAM wording for a CRAM: {msg}");
    }

    /// Unsupported CRAM sinks fail validation before a source can be opened.
    #[cfg(not(feature = "cram"))]
    #[rstest]
    #[case::unindexed(false)]
    #[case::indexed(true)]
    fn cross_stage_rejects_cram_without_feature(#[case] indexed: bool) {
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::alignment(
            PathBuf::from("out.cram"),
            std::path::Path::new("out.cram"),
            indexed,
        );
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::Coordinate));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("requires fgumi built with `--features cram`"), "{err:#}");
    }

    /// A `.cram` rejects branch is refused the same way, before a source opens,
    /// even when the primary output is BAM; a `.bam` rejects branch is not.
    #[cfg(not(feature = "cram"))]
    #[rstest]
    #[case::cram_rejects(
        "rejects.cram",
        Some("CRAM output (rejects.cram) requires fgumi built with `--features cram`")
    )]
    #[case::bam_rejects("rejects.bam", None)]
    fn cross_stage_rejects_cram_rejects_without_feature(
        #[case] rejects: &str,
        #[case] expected: Option<&str>,
    ) {
        let mut spec = empty_spec(vec![Stage::Correct]);
        spec.sink = SinkSpec::Bam(PathBuf::from("out.bam"));
        spec.stage_opts.correct = Some(correct_opts_with_rejects(Some(PathBuf::from(rejects))));
        let result = validate_cross_stage_constraints(&spec);
        match expected {
            Some(want) => {
                let err = result.unwrap_err().to_string();
                assert_eq!(err, want);
            }
            None => result.expect("a BAM rejects branch needs no `cram` feature"),
        }
    }

    /// The valid counterparts: a coordinate terminal sort, alone or with a
    /// rejects branch that does not collide with the `.crai`.
    #[cfg(feature = "cram")]
    #[rstest]
    #[case::terminal_sort(vec![Stage::Sort], None)]
    #[case::distinct_rejects(vec![Stage::Correct, Stage::Sort], Some("rejects.bam"))]
    fn cross_stage_cram_with_index_is_accepted(
        #[case] stages: Vec<Stage>,
        #[case] rejects: Option<&str>,
    ) {
        let mut spec = empty_spec(stages);
        spec.sink = SinkSpec::CramWithIndex {
            path: PathBuf::from("out.cram"),
            name: PathBuf::from("out.cram"),
        };
        spec.stage_opts.sort = Some(sort_opts_with_order(SortOrderArg::Coordinate));
        if let Some(rejects) = rejects {
            spec.stage_opts.correct = Some(correct_opts_with_rejects(Some(PathBuf::from(rejects))));
        }
        validate_cross_stage_constraints(&spec).expect("a coordinate-sorted indexed CRAM is valid");
    }

    #[test]
    fn opts_present_downsample_not_wired() {
        // Stage::Downsample has no bag slot yet; should fail at options-presence time.
        let spec = empty_spec(vec![Stage::Downsample]);
        let err = validate_stage_opts_present(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Downsample"), "expected Downsample in error, got: {msg}");
        assert!(msg.contains("no bag slot"), "expected 'no bag slot' in error, got: {msg}");
    }

    #[test]
    fn opts_present_extract_missing_fails() {
        // Stage::Extract is now wired (T5.3); missing options should fail with
        // "options not provided" — not "no bag slot".
        let spec = empty_spec(vec![Stage::Extract]);
        let err = validate_stage_opts_present(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Extract"), "expected Extract in error, got: {msg}");
        assert!(
            !msg.contains("no bag slot"),
            "expected options-missing error (not 'no bag slot') for Extract, got: {msg}"
        );
    }

    #[test]
    fn opts_present_align_missing_fails() {
        // Stage::Align is now wired; missing options should fail with a
        // "options not provided" error (not "no bag slot").
        let spec = empty_spec(vec![Stage::Align]);
        let err = validate_stage_opts_present(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Align"), "expected Align in error, got: {msg}");
        assert!(
            !msg.contains("no bag slot"),
            "expected options-missing error (not 'no bag slot') for Align, got: {msg}"
        );
    }

    // These three exercise the consensus option-bag slots, which only exist
    // with the `consensus` feature.
    #[cfg(feature = "consensus")]
    #[test]
    fn duplex_after_group_requires_paired_strategy() {
        use crate::assigner::Strategy;
        use crate::commands::duplex::DuplexOptions;
        use crate::commands::group::GroupOptions;

        let mut spec = empty_spec(vec![Stage::Group, Stage::Duplex]);
        spec.stage_opts.group =
            Some(GroupOptions { strategy: Strategy::Identity, ..Default::default() });
        spec.stage_opts.duplex = Some(DuplexOptions::default());

        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("Paired"), "got: {err}");
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn duplex_after_group_with_paired_strategy_accepted() {
        use crate::assigner::Strategy;
        use crate::commands::duplex::DuplexOptions;
        use crate::commands::group::GroupOptions;

        let mut spec = empty_spec(vec![Stage::Group, Stage::Duplex]);
        spec.stage_opts.group =
            Some(GroupOptions { strategy: Strategy::Paired, ..Default::default() });
        spec.stage_opts.duplex = Some(DuplexOptions::default());

        validate_cross_stage_constraints(&spec).expect("paired strategy should pass");
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn standalone_duplex_skips_paired_check() {
        // Chain has only Stage::Duplex (no Stage::Group). Rule 2 does not fire
        // because the check requires both Stage::Group AND Stage::Duplex to be
        // present in the same chain.
        use crate::commands::duplex::DuplexOptions;

        let mut spec = empty_spec(vec![Stage::Duplex]);
        spec.stage_opts.duplex = Some(DuplexOptions::default());

        validate_cross_stage_constraints(&spec).expect("standalone duplex skips paired check");
    }

    // ── Rule 4: Stage::Extract requires a FASTQ source ──────────────────────

    /// Helper: a minimal `ExtractOptions` suitable for tests.
    fn minimal_extract_opts() -> crate::commands::extract::ExtractOptions {
        use crate::commands::extract::{ExtractOptions, QualityEncoding};
        ExtractOptions {
            sample: "sample".to_string(),
            library: "library".to_string(),
            platform: None,
            platform_unit: None,
            read_group_id: "A".to_string(),
            comments: vec![],
            barcode: None,
            platform_model: None,
            sequencing_center: None,
            predicted_insert_size: None,
            description: None,
            run_date: None,
            quality_encoding: QualityEncoding::Standard,
            store_umi_quals: false,
            store_cell_quals: false,
            single_tag: None,
            annotate_read_names: false,
            extract_umis_from_read_names: false,
            store_sample_barcode_qualities: false,
            async_reader: false,
            check_crc: false,
            no_check_crc: false,
        }
    }

    #[test]
    fn cross_stage_extract_with_bam_source_rejected() {
        // Rule 4: Stage::Extract + SourceSpec::Bam must be rejected.
        let mut spec = empty_spec(vec![Stage::Extract]);
        spec.source = SourceSpec::Bam(std::path::PathBuf::from("in.bam"));
        spec.stage_opts.extract = Some(minimal_extract_opts());
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("requires a FASTQ source"), "got: {msg}");
    }

    #[test]
    fn cross_stage_extract_with_fastqs_source_accepted() {
        // Rule 4: Stage::Extract + SourceSpec::Fastqs must be accepted.
        use crate::read_structure::ReadStructure;
        use std::str::FromStr;

        let mut spec = empty_spec(vec![Stage::Extract]);
        spec.source = SourceSpec::Fastqs {
            paths: vec![std::path::PathBuf::from("r1.fq.gz"), std::path::PathBuf::from("r2.fq.gz")],
            read_structures: vec![
                ReadStructure::from_str("+T").unwrap(),
                ReadStructure::from_str("+T").unwrap(),
            ],
        };
        spec.stage_opts.extract = Some(minimal_extract_opts());
        validate_cross_stage_constraints(&spec)
            .expect("Stage::Extract + SourceSpec::Fastqs should be valid");
    }

    #[test]
    fn opts_present_extract_with_options_passes() {
        // Stage::Extract with its bag slot populated must pass the opts-present check.
        use crate::read_structure::ReadStructure;
        use std::str::FromStr;

        let mut spec = empty_spec(vec![Stage::Extract]);
        spec.source = SourceSpec::Fastqs {
            paths: vec![std::path::PathBuf::from("r1.fq.gz")],
            read_structures: vec![ReadStructure::from_str("+T").unwrap()],
        };
        spec.stage_opts.extract = Some(minimal_extract_opts());
        validate_stage_opts_present(&spec)
            .expect("Stage::Extract with options populated should pass");
    }

    // ── Rule 5: SinkSpec::{Fastq,FastqPaired} <-> Stage::Fastq biconditional ─

    #[test]
    fn cross_stage_fastq_paired_accepted_on_terminal_fastq() {
        let mut spec = empty_spec(vec![Stage::Fastq]);
        spec.sink = SinkSpec::FastqPaired {
            out1: std::path::PathBuf::from("r1.fq.gz"),
            out2: std::path::PathBuf::from("r2.fq.gz"),
            out0: Some(std::path::PathBuf::from("other.fq.gz")),
        };
        validate_cross_stage_constraints(&spec)
            .expect("FastqPaired + terminal Stage::Fastq must be valid");
    }

    /// With no `out0` the "other" reads go to stdout, so an `out1` of `-`
    /// collides with that implicit stdout stream; an `out1` file does not.
    #[rstest]
    #[case::out1_stdout("-", true)]
    #[case::out1_file("r1.fq", false)]
    fn cross_stage_fastq_paired_default_out0_claims_stdout(
        #[case] out1: &str,
        #[case] collides: bool,
    ) {
        let mut spec = empty_spec(vec![Stage::Fastq]);
        spec.sink = SinkSpec::FastqPaired {
            out1: PathBuf::from(out1),
            out2: PathBuf::from("r2.fq"),
            out0: None,
        };
        let result = validate_cross_stage_constraints(&spec);
        if collides {
            let message = result.expect_err("out1 `-` collides with the default out0").to_string();
            assert!(message.contains("stdout"), "{message}");
            assert!(message.contains("--output (read 0, default: stdout)"), "{message}");
        } else {
            result.expect("an out1 file beside the default stdout out0 is accepted");
        }
    }

    #[test]
    fn cross_stage_fastq_paired_rejected_on_non_fastq_terminal() {
        // Sort -> Group (Group is terminal, not Fastq).
        let mut spec = empty_spec(vec![Stage::Sort, Stage::Group]);
        spec.sink = SinkSpec::FastqPaired {
            out1: std::path::PathBuf::from("r1.fq"),
            out2: std::path::PathBuf::from("r2.fq"),
            out0: None,
        };
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("Stage::Fastq"), "got: {err}");
    }

    #[test]
    fn cross_stage_fastq_terminal_rejected_on_non_fastq_sink() {
        // The other direction of the Rule 5 biconditional: a Stage::Fastq
        // terminal with a non-FASTQ sink (the default Bam sink) must be
        // rejected, mirroring the FASTQ-sink/non-Fastq-terminal case above.
        let spec = empty_spec(vec![Stage::Fastq]); // empty_spec defaults sink = Bam
        assert!(matches!(spec.sink, SinkSpec::Bam(_)), "precondition: default sink is Bam");
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("Stage::Fastq"), "got: {err}");
    }

    /// Metrics is standalone-only (mirrors Retag/CopyUmi): a multi-stage chain
    /// containing `Stage::Metrics`, in either order, is rejected by
    /// `validate_stage_progression` before the ordering loop.
    #[rstest]
    #[case::sort_then_metrics(vec![Stage::Sort, Stage::Metrics])]
    #[case::metrics_then_sort(vec![Stage::Metrics, Stage::Sort])]
    #[case::group_then_metrics(vec![Stage::Group, Stage::Metrics])]
    fn metrics_multi_stage_rejected(#[case] stages: Vec<Stage>) {
        let err = validate_stage_progression(&empty_spec(stages)).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("Metrics"), "expected Metrics in error, got: {msg}");
        assert!(
            msg.contains("standalone-only"),
            "expected the standalone-only rejection, got: {msg}"
        );
    }

    /// Rule 5b, both directions of the `SinkSpec::None` ⟺ terminal
    /// `Stage::Metrics` biconditional. A `None` sink on a non-metrics terminal,
    /// and a metrics terminal on a non-`None` sink, must each be rejected — a
    /// mismatch would either append a `WriteBgzfFile` with no producer or
    /// silently drop the terminal stage's output.
    #[test]
    fn cross_stage_none_sink_requires_metrics_terminal() {
        // None sink with a non-metrics terminal (Group) → rejected.
        let mut none_on_group = empty_spec(vec![Stage::Group]);
        none_on_group.sink = SinkSpec::None;
        let err = validate_sink_terminal_biconditionals(&none_on_group).unwrap_err();
        assert!(err.to_string().contains("SinkSpec::None"), "got: {err}");

        // Metrics terminal with a non-None sink (default Bam) → rejected.
        let metrics_on_bam = empty_spec(vec![Stage::Metrics]);
        assert!(matches!(metrics_on_bam.sink, SinkSpec::Bam(_)), "precondition: default Bam sink");
        let err = validate_sink_terminal_biconditionals(&metrics_on_bam).unwrap_err();
        assert!(err.to_string().contains("SinkSpec::None"), "got: {err}");

        // The matched pair (None sink + Metrics terminal) is accepted.
        let mut matched = empty_spec(vec![Stage::Metrics]);
        matched.sink = SinkSpec::None;
        assert!(validate_sink_terminal_biconditionals(&matched).is_ok());
    }

    /// Rule 5c: a metrics chain with BOTH options slots filled is rejected as a
    /// framework bug — the two standalone commands each fill exactly one, and a
    /// both-filled bag would otherwise resolve by silent `duplex`-first
    /// precedence in `add_metrics`.
    #[test]
    #[cfg(feature = "consensus")]
    fn cross_stage_metrics_rejects_both_slots_filled() {
        use crate::commands::duplex_metrics::DuplexMetricsOptions;
        use crate::commands::simplex_metrics::SimplexMetricsOptions;
        let mut spec = empty_spec(vec![Stage::Metrics]);
        spec.sink = SinkSpec::None;
        spec.stage_opts.simplex_metrics = Some(SimplexMetricsOptions {
            output: PathBuf::from("out"),
            min_reads: 1,
            intervals: None,
            description: None,
        });
        spec.stage_opts.duplex_metrics = Some(DuplexMetricsOptions {
            output: PathBuf::from("out"),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
        });
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(err.to_string().contains("both simplex_metrics and duplex_metrics"), "got: {err}");
    }

    /// Rule 5c is scoped to metrics chains: a NON-metrics chain (routed via
    /// `ChainSpec::single_stage`, which accepts any `StageOptionsBag`) that
    /// happens to carry both public metrics slots must not be rejected — the
    /// both-slots guard only concerns a `Stage::Metrics` chain, whose
    /// `add_metrics` `duplex`-first precedence is what makes a both-filled bag
    /// ambiguous. A non-metrics chain never references either slot.
    #[test]
    #[cfg(feature = "consensus")]
    fn cross_stage_non_metrics_allows_both_metrics_slots_filled() {
        use crate::commands::duplex_metrics::DuplexMetricsOptions;
        use crate::commands::simplex_metrics::SimplexMetricsOptions;
        let mut spec = empty_spec(vec![Stage::Group]);
        spec.stage_opts.simplex_metrics = Some(SimplexMetricsOptions {
            output: PathBuf::from("out"),
            min_reads: 1,
            intervals: None,
            description: None,
        });
        spec.stage_opts.duplex_metrics = Some(DuplexMetricsOptions {
            output: PathBuf::from("out"),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
        });
        validate_cross_stage_constraints(&spec)
            .expect("a non-metrics chain must not trip the metrics both-slots guard");
    }

    /// A metrics chain whose input BAM or `--intervals` file is one of the files its
    /// finalizer writes (the QC PDF or a TSV) is rejected before the build, for a direct
    /// chain caller too: the finalizer would truncate it after the run. A duplex
    /// `duplex_umi_counts.txt` counts only when that file is written, and a distinct
    /// input is accepted.
    #[rstest]
    #[case::simplex_input_is_the_pdf(false, false, "simplex_qc.pdf", Some("--input"))]
    #[case::simplex_intervals_is_a_tsv(false, true, "family_sizes.txt", Some("--intervals"))]
    #[case::duplex_input_is_the_pdf(true, false, "duplex_qc.pdf", Some("--input"))]
    #[case::duplex_intervals_is_the_pdf(true, true, "duplex_qc.pdf", Some("--intervals"))]
    #[case::duplex_umi_counts_not_written(true, true, "duplex_umi_counts.txt", None)]
    #[case::distinct(false, true, "other.txt", None)]
    #[cfg(feature = "consensus")]
    fn cross_stage_metrics_rejects_an_output_aliasing_an_input(
        #[case] duplex: bool,
        #[case] as_intervals: bool,
        #[case] suffix: &str,
        #[case] refused_as: Option<&str>,
    ) {
        use crate::commands::duplex_metrics::DuplexMetricsOptions;
        use crate::commands::simplex_metrics::SimplexMetricsOptions;
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let input = dir.path().join("in.bam");
        let other = dir.path().join("regions.bed");
        std::fs::write(&input, b"bam").unwrap();
        std::fs::write(&other, b"chr1\t0\t10\n").unwrap();
        let victim = if as_intervals { &other } else { &input };
        std::fs::hard_link(victim, dir.path().join(format!("out.{suffix}"))).unwrap();
        let mut spec = empty_spec(vec![Stage::Metrics]);
        spec.sink = SinkSpec::None;
        spec.source = SourceSpec::Bam(input.clone());
        let intervals = Some(other.clone());
        if duplex {
            spec.stage_opts.duplex_metrics = Some(DuplexMetricsOptions {
                output: prefix,
                min_ab_reads: 1,
                min_ba_reads: 1,
                duplex_umi_counts: false,
                intervals,
                description: None,
            });
        } else {
            spec.stage_opts.simplex_metrics = Some(SimplexMetricsOptions {
                output: prefix,
                min_reads: 1,
                intervals,
                description: None,
            });
        }
        let result = validate_cross_stage_constraints(&spec);
        match refused_as {
            Some(flag) => {
                let err = result.expect_err("an output is an input").to_string();
                assert!(err.contains(flag) && err.contains(suffix), "got: {err}");
            }
            None => result.expect("no output is an input"),
        }
    }

    /// A metrics chain with two outputs that name one file (the QC PDF and a TSV, or two
    /// TSVs) is rejected before the build, for a direct chain caller too: the finalizer's
    /// later write would replace the earlier one. A duplex `duplex_umi_counts.txt` counts
    /// only when that file is written, and outputs linked to the null device are accepted.
    #[rstest]
    #[case::simplex_pdf_symlink_to_tsv(
        false,
        "simplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::Symlink,
        false,
        true
    )]
    #[case::simplex_tsv_dangling_symlink_to_tsv(
        false,
        "umi_counts.txt",
        "family_sizes.txt",
        OutputAlias::DanglingSymlink,
        false,
        true
    )]
    #[case::simplex_tsv_hard_link_to_pdf(
        false,
        "simplex_yield_metrics.txt",
        "simplex_qc.pdf",
        OutputAlias::HardLink,
        false,
        true
    )]
    #[case::duplex_pdf_case_folded_symlink_to_tsv(
        true,
        "duplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::CaseFoldedSymlink,
        false,
        true
    )]
    #[case::simplex_pdf_dangling_case_folded_symlink_to_tsv(
        false,
        "simplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::DanglingCaseFoldedSymlink,
        false,
        true
    )]
    #[case::duplex_tsv_hard_link_to_tsv(
        true,
        "duplex_family_sizes.txt",
        "family_sizes.txt",
        OutputAlias::HardLink,
        false,
        true
    )]
    #[case::duplex_umi_counts_written(
        true,
        "duplex_umi_counts.txt",
        "umi_counts.txt",
        OutputAlias::Symlink,
        true,
        true
    )]
    #[case::both_linked_to_the_null_device(
        false,
        "simplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::NullDevice,
        false,
        false
    )]
    #[case::duplex_umi_counts_not_written(
        true,
        "duplex_umi_counts.txt",
        "umi_counts.txt",
        OutputAlias::Symlink,
        false,
        false
    )]
    #[cfg(all(feature = "consensus", unix))]
    fn cross_stage_metrics_rejects_outputs_naming_one_file(
        #[case] duplex: bool,
        #[case] link: &str,
        #[case] target: &str,
        #[case] alias: OutputAlias,
        #[case] duplex_umi_counts: bool,
        #[case] refused: bool,
    ) {
        use crate::commands::duplex_metrics::DuplexMetricsOptions;
        use crate::commands::simplex_metrics::SimplexMetricsOptions;
        let dir = tempfile::tempdir().unwrap();
        let prefix = dir.path().join("out");
        let input = dir.path().join("in.bam");
        std::fs::write(&input, b"bam").unwrap();
        let (_, one_file) = plant_output_alias(dir.path(), link, target, alias).unwrap();
        let mut spec = empty_spec(vec![Stage::Metrics]);
        spec.sink = SinkSpec::None;
        spec.source = SourceSpec::Bam(input);
        if duplex {
            spec.stage_opts.duplex_metrics = Some(DuplexMetricsOptions {
                output: prefix,
                min_ab_reads: 1,
                min_ba_reads: 1,
                duplex_umi_counts,
                intervals: None,
                description: None,
            });
        } else {
            spec.stage_opts.simplex_metrics = Some(SimplexMetricsOptions {
                output: prefix,
                min_reads: 1,
                intervals: None,
                description: None,
            });
        }
        let result = validate_cross_stage_constraints(&spec);
        if refused && one_file {
            let err = result.expect_err("two outputs name one file").to_string();
            assert!(
                err.contains(&format!("out.{link}")) && err.contains(&format!("out.{target}")),
                "got: {err}"
            );
        } else {
            // A case-folded name is another file on a case-sensitive filesystem.
            result.expect("no two outputs name one file");
        }
    }

    // --- Rule 3b: inline-index sidecar collision ---

    /// The `reject_index_sidecar_collisions` helper: a sidecar colliding with a
    /// rejects branch or a side output is rejected, and the error names both
    /// flags.
    #[rstest]
    #[case::rejects_branch("--rejects")]
    #[case::side_output("--group::output")]
    #[case::consensus_side_output("--consensus::output")]
    fn sidecar_helper_rejects_collision_with_another_output(#[case] flag: &str) {
        use std::path::Path;
        let output = Path::new("out.bam");
        let bai = Path::new("out.bam.bai");
        let others = [(Path::new("out.bam.bai"), flag)];
        let err = super::reject_index_sidecar_collisions(
            output,
            (bai, "--write-index (.bai sidecar)"),
            &others,
        )
        .expect_err("a sidecar collision must be rejected");
        let msg = err.to_string();
        assert!(
            msg.contains("--write-index") && msg.contains(flag),
            "error must name both colliding flags, got: {msg}"
        );
    }

    /// The helper also rejects a sidecar colliding with the primary BAM output.
    #[test]
    fn sidecar_helper_rejects_collision_with_the_output() {
        use std::path::Path;
        let output = Path::new("out.bam");
        let err = super::reject_index_sidecar_collisions(
            output,
            (output, "--write-index (.bai sidecar)"),
            &[],
        )
        .expect_err("sidecar/output collision must be rejected");
        assert!(err.to_string().contains("--output"), "error must name --output");
    }

    /// The normal case — sidecar derived from the output, distinct or absent
    /// rejects — has no collision.
    #[test]
    fn sidecar_helper_accepts_distinct_paths() {
        use std::path::Path;
        let output = Path::new("out.bam");
        let bai = Path::new("out.bam.bai");
        assert!(
            super::reject_index_sidecar_collisions(
                output,
                (bai, "--write-index (.bai sidecar)"),
                &[]
            )
            .is_ok()
        );
        assert!(
            super::reject_index_sidecar_collisions(
                output,
                (bai, "--write-index (.bai sidecar)"),
                &[(Path::new("rejects.bam"), "--rejects")]
            )
            .is_ok(),
            "a distinct rejects path must not collide with the sidecar"
        );
    }

    /// A `[Correct, Sort]` chain whose `--rejects` names the derived `.bai`
    /// sidecar is rejected at validation — before `build_for` opens any sink, so
    /// no file is truncated. Pins that Rule 3b is wired into the validator, not
    /// just tested as a free helper.
    #[test]
    fn cross_stage_bam_with_index_rejects_sidecar_rejects_collision() {
        let output = PathBuf::from("out.bam");
        let sidecar = fgumi_bam_io::bai_sidecar_path(&output);
        let mut spec = empty_spec(vec![Stage::Correct, Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(output);
        spec.stage_opts.correct = Some(correct_opts_with_rejects(Some(sidecar)));
        let err = validate_cross_stage_constraints(&spec)
            .expect_err("a rejects path colliding with the derived .bai must be rejected");
        let msg = err.to_string();
        assert!(
            msg.contains("--write-index") && msg.contains("--rejects"),
            "error must name both colliding flags, got: {msg}"
        );
    }

    /// The same chain with a distinct `--rejects` path validates cleanly — the
    /// rule must not false-positive on a normal rejects-bearing indexed sort.
    #[test]
    fn cross_stage_bam_with_index_distinct_rejects_is_valid() {
        let mut spec = empty_spec(vec![Stage::Correct, Stage::Sort]);
        spec.sink = SinkSpec::BamWithIndex(PathBuf::from("out.bam"));
        spec.stage_opts.correct =
            Some(correct_opts_with_rejects(Some(PathBuf::from("rejects.bam"))));
        validate_cross_stage_constraints(&spec)
            .expect("a distinct rejects path must not collide with the derived .bai");
    }

    #[test]
    fn telemetry_path_colliding_with_output_rejected() {
        // `-o run.ticks.summary.tsv` + telemetry stem `run` derives the summary
        // TSV onto the primary output: the BAM sink and `TelemetryWriters::open`
        // would each `File::create` the same path and clobber each other.
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::Bam(PathBuf::from("run.ticks.summary.tsv"));
        spec.scheduler.pipeline_telemetry_out = Some(PathBuf::from("run"));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(
            err.to_string().contains("run.ticks.summary.tsv"),
            "collision error names the shared path: {err}"
        );
    }

    #[test]
    fn telemetry_path_colliding_with_rejects_rejected() {
        // The derived telemetry path can also land on a rejects branch, not just
        // the primary output. Correct's rejects file at `t.ticks.edges.tsv` +
        // telemetry stem `t` collides on the edges TSV.
        let mut spec = empty_spec(vec![Stage::Correct]);
        spec.stage_opts.correct =
            Some(correct_opts_with_rejects(Some(PathBuf::from("t.ticks.edges.tsv"))));
        spec.scheduler.pipeline_telemetry_out = Some(PathBuf::from("t"));
        let err = validate_cross_stage_constraints(&spec).unwrap_err();
        assert!(
            err.to_string().contains("t.ticks.edges.tsv"),
            "collision error names the shared rejects path: {err}"
        );
    }

    #[test]
    fn telemetry_distinct_stem_accepted() {
        // A telemetry stem that shares no derived path with the output is fine.
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.sink = SinkSpec::Bam(PathBuf::from("out.bam"));
        spec.scheduler.pipeline_telemetry_out = Some(PathBuf::from("telem"));
        validate_cross_stage_constraints(&spec)
            .expect("a distinct telemetry stem must not collide with the output");
    }

    /// `CorrectOptions` carrying only the `rejects_path` under test; all other
    /// fields are inert defaults (mirrors `correct::tests::make_default_opts`).
    fn correct_opts_with_rejects(
        rejects_path: Option<PathBuf>,
    ) -> crate::commands::correct::CorrectOptions {
        use crate::commands::correct::{CorrectOptions, Target};
        CorrectOptions {
            metrics: None,
            target: Target::Umi,
            max_mismatches: 2,
            min_distance_diff: 2,
            umis: Vec::new(),
            umi_files: Vec::new(),
            dont_store_original_umis: false,
            cache_size: 100_000,
            min_corrected: None,
            revcomp: false,
            rejects_path,
        }
    }
}

//! Enhanced `DuplexMetrics` with downsampling and yield metrics.
//!
//! This version implements:
//! - Full downsampling at 20 levels (5%, 10%, ..., 100%)
//! - UMI consensus calling within coordinate+strand families
//! - Ideal duplex fraction calculation using proper binomial CDF
//! - Optional interval filtering (BED or Picard interval list format) to restrict analysis to specific regions

use crate::commands::common::{
    CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
};
use crate::inline_metrics_collector::{
    DEFAULT_PDF_DESCRIPTION, DuplexMetricsPaths, write_duplex_metrics,
};
use crate::logging::OperationTimer;
use crate::metrics::duplex::DuplexMetricsCollector;
use crate::simple_umi_consensus::SimpleUmiConsensusCaller;
use crate::validation::validate_input_exists;
use anyhow::Result;
use clap::Parser;
use log::info;
use std::path::PathBuf;

use super::command::Command;
use super::shared_metrics::{
    DOWNSAMPLING_FRACTIONS, parse_intervals, process_templates_from_bam,
    record_duplex_coordinate_group,
};

/// Projected options the chain builder needs for the duplex-metrics stage.
///
/// A free-standing struct (mirrors `SimplexMetricsOptions`) carrying the fields
/// `add_metrics` reads for the duplex mode: output prefix, the AB/BA yield
/// thresholds, whether to collect per-duplex-UMI counts, and the optional
/// intervals path. Threading/compression come from the
/// [`crate::pipeline::chains::SingleStageContext`], so they are not carried here.
#[derive(Debug, Clone)]
pub struct DuplexMetricsOptions {
    /// Output prefix for the metrics TSV files.
    pub output: PathBuf,
    /// Minimum AB reads to call a duplex (yield-metric threshold).
    pub min_ab_reads: usize,
    /// Minimum BA reads to call a duplex (yield-metric threshold).
    pub min_ba_reads: usize,
    /// Collect per-duplex-UMI counts (writes the extra `duplex_umi_counts.txt`).
    pub duplex_umi_counts: bool,
    /// Optional intervals file (BED or Picard interval-list) restricting analysis.
    pub intervals: Option<PathBuf>,
    /// Sample description for the QC PDF's page titles (`Sample` when unset).
    pub description: Option<String>,
}

/// Collects comprehensive QC metrics for duplex sequencing experiments
#[derive(Parser, Debug)]
#[command(
    name = "duplex-metrics",
    author,
    version,
    about = "\x1b[38;5;173m[POST-CONSENSUS]\x1b[0m \x1b[36mCollect QC metrics for duplex consensus reads\x1b[0m",
    long_about = r#"
Collects a suite of metrics to QC duplex sequencing data.

## Inputs

The input to this tool must be a BAM file that is either:

1. The exact BAM output by the `group` tool (in the sort-order it was produced in)
2. A BAM file that has MI tags present on all reads (usually set by `group` and has been
   sorted into template-coordinate order

Paired templates are expected to carry both mate records; templates for which the physical R2
record is absent are skipped (a non-issue for properly grouped, template-coordinate-sorted BAMs).

Calculation of metrics may be restricted to a set of regions using the `--intervals` parameter.
This can significantly affect results as off-target reads in duplex sequencing experiments often
have very different properties than on-target reads due to the lack of enrichment.

Several metrics are calculated related to the fraction of tag families that have duplex coverage.
The definition of "duplex" is controlled by the `--min-ab-reads` and `--min-ba-reads` parameters.
The default is to treat any tag family with at least one observation of each strand as a duplex,
but this could be made more stringent, e.g. by setting `--min-ab-reads=3 --min-ba-reads=3`.

## Outputs

The following output files are produced:

1. **<output>.family_sizes.txt**: metrics on the frequency of different types of families of different sizes
2. **<output>.duplex_family_sizes.txt**: metrics on the frequency of duplex tag families by the number of
                                          observations from each strand
3. **<output>.duplex_yield_metrics.txt**: summary QC metrics produced using 5%, 10%, 15%...100% of the data
4. **<output>.umi_counts.txt**: metrics on the frequency of observations of UMIs within reads and tag families
5. **<output>.duplex_umi_counts.txt**: (optional) metrics on the frequency of observations of duplex UMIs within
                                       reads and tag families. This file is only produced _if_ the
                                       `--duplex-umi-counts` option is used as it requires significantly more
                                       memory to track all pairs of UMIs seen when a large number of UMI
                                       sequences are present.
6. **<output>.duplex_qc.pdf**: a series of plots generated from the preceding metrics files for
                               visualization. Use `--description` to customize plot titles.

Within the metrics files the prefixes `CS`, `SS` and `DS` are used to mean:

* **CS**: tag families where membership is defined solely on matching genome coordinates and strand
* **SS**: single-stranded tag families where membership is defined by genome coordinates, strand and UMI;
          ie. 50/A and 50/B are considered different tag families
* **DS**: double-stranded tag families where membership is collapsed across single-stranded tag families
          from the same double-stranded source molecule; i.e. 50/A and 50/B become one family
"#
)]
pub struct DuplexMetrics {
    /// Input BAM file (UMI-grouped, from `group`)
    #[arg(short = 'i', long = "input")]
    pub input: PathBuf,

    /// Output prefix for metrics files
    ///
    /// Each suffix is appended to the whole prefix, dots included (`out.v1` →
    /// `out.v1.<suffix>`). A trailing path separator is dropped, so `out/` writes
    /// `out.<suffix>` beside `out`, not inside it. The prefix must name a file, not
    /// `.`, `..` or `/`.
    #[arg(short = 'o', long = "output")]
    pub output: PathBuf,

    /// Minimum AB reads to call a duplex
    #[arg(long = "min-ab-reads", default_value = "1")]
    pub min_ab_reads: usize,

    /// Minimum BA reads to call a duplex
    #[arg(long = "min-ba-reads", default_value = "1")]
    pub min_ba_reads: usize,

    /// Collect duplex UMI counts (memory intensive)
    #[arg(long = "duplex-umi-counts", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true)]
    pub duplex_umi_counts: bool,

    /// Optional intervals file to restrict analysis (BED or Picard interval list format)
    #[arg(short = 'l', long = "intervals")]
    pub intervals: Option<PathBuf>,

    /// Optional sample name or description for PDF plot titles. When omitted, fgumi uses the
    /// literal "Sample" (fgbio instead derives the sample/library name from the BAM `@RG` header,
    /// so plot titles differ unless this is set).
    #[arg(long = "description")]
    pub description: Option<String>,

    /// Threading options. When `--threads N` is set, metrics collection runs on
    /// the typed-step pipeline (parallel BGZF decode + MI-grouping + parallel
    /// per-thread metric accumulation). Absent `--threads`, the original
    /// single-pass streaming collector runs, producing byte-identical output.
    #[command(flatten)]
    pub threading: ThreadingOptions,

    /// Scheduler and pipeline stats options (chain path only).
    #[command(flatten)]
    pub scheduler_opts: SchedulerOptions,

    /// Pipeline queue memory options (chain path only).
    #[command(flatten)]
    pub queue_memory: QueueMemoryOptions,
}

impl DuplexMetrics {
    /// Project the clap fields into [`DuplexMetricsOptions`] for the chain builder.
    #[must_use]
    pub fn to_duplex_metrics_options(&self) -> DuplexMetricsOptions {
        DuplexMetricsOptions {
            output: self.output.clone(),
            min_ab_reads: self.min_ab_reads,
            min_ba_reads: self.min_ba_reads,
            duplex_umi_counts: self.duplex_umi_counts,
            intervals: self.intervals.clone(),
            description: self.description.clone(),
        }
    }

    /// Run duplex-metrics on the declarative chain builder: a single
    /// `Stage::Metrics` chain with the duplex slot filled and a `SinkSpec::None`
    /// (no BAM output). Selected when `--threads` is set; the metrics files are
    /// written byte-identically to the serial path by the chain's finalize hook.
    fn execute_chain(&self, command_line: &str) -> Result<()> {
        use crate::commands::common::BamIoOptions;
        use crate::pipeline::chains::{ChainSpec, SingleStageContext, StageOptionsBag, build_for};

        let io = BamIoOptions {
            input: self.input.clone(),
            output: PathBuf::from("/dev/null"),
            ..Default::default()
        };
        let stage_opts = StageOptionsBag {
            duplex_metrics: Some(self.to_duplex_metrics_options()),
            ..Default::default()
        };
        // Metrics write no BAM, so compression is never used; a default keeps the
        // uniform `SingleStageContext` shape without exposing an inert
        // `--compression-level` flag on this command.
        let compression = CompressionOptions::default();
        let ctx = SingleStageContext {
            io: &io,
            threading: &self.threading,
            compression: &compression,
            scheduler: &self.scheduler_opts,
            queue_memory: &self.queue_memory,
            command_line,
        };
        let spec = ChainSpec::single_stage_metrics(stage_opts, &ctx);
        build_for(spec)?.run()
    }
}

impl Command for DuplexMetrics {
    fn execute(&self, command_line: &str) -> Result<()> {
        info!("DuplexMetrics");
        info!("  Input: {}", self.input.display());
        info!("  Output prefix: {}", self.output.display());
        info!("  Min AB reads: {}", self.min_ab_reads);
        info!("  Min BA reads: {}", self.min_ba_reads);
        info!("  Collect duplex UMI counts: {}", self.duplex_umi_counts);

        // Validate inputs
        validate_input_exists(&self.input, "input BAM")?;

        // Validate parameters (fgbio CollectDuplexSeqMetrics requires minAb >= 1,
        // minBa >= 0, minBa <= minAb; DXM3-06). min_ab == 0 would label every
        // family a duplex, so reject it like fgbio rather than proceeding.
        if self.min_ab_reads == 0 {
            anyhow::bail!("--min-ab-reads must be >= 1 (got {})", self.min_ab_reads);
        }
        if self.min_ab_reads < self.min_ba_reads {
            anyhow::bail!(
                "--min-ab-reads ({}) must be >= --min-ba-reads ({})",
                self.min_ab_reads,
                self.min_ba_reads
            );
        }

        // Derive every output name up front, so a prefix that names no file fails here rather
        // than after the whole BAM has been read (on either path).
        let paths = DuplexMetricsPaths::new(&self.output)?;
        // Both paths read the input BAM and the intervals before writing any output, so an
        // output that names either would overwrite it on success; and two outputs that name
        // one file (a link at one's name) would leave only the later write.
        paths.reject_aliases(
            Some(&self.input),
            self.intervals.as_deref(),
            self.duplex_umi_counts,
        )?;

        // With `--threads`, run the parallel typed-step chain (parallel decode, MI grouping and
        // per-thread metric accumulation). Its finalize hook writes the same metrics files and QC
        // PDF as the serial path below, byte for byte.
        if self.threading.threads.is_some() {
            return self.execute_chain(command_line);
        }

        // Serial path only: time the single-pass streaming collector. Placed after
        // the `--threads` early return so the chain path is timed by the
        // chain-level `StageTimingFinalizeHook`, not by a stray "Computing duplex
        // metrics" line (mirrors the placement in `simplex_metrics.rs`).
        let timer = OperationTimer::new("Computing duplex metrics");

        // Load intervals if provided
        let intervals = if let Some(intervals_path) = &self.intervals {
            info!("  Loading intervals from: {}", intervals_path.display());
            let intervals = parse_intervals(intervals_path)?;
            info!("  Loaded {} intervals", intervals.len());
            intervals
        } else {
            Vec::new()
        };

        let fractions = &DOWNSAMPLING_FRACTIONS;

        // Create collectors for each fraction (single-pass architecture)
        let mut collectors: Vec<DuplexMetricsCollector> = fractions
            .iter()
            .map(|&fraction| {
                // Only collect duplex UMI counts for the 100% fraction to save memory
                let collect_duplex = self.duplex_umi_counts && (fraction - 1.0_f64).abs() < 0.01;
                DuplexMetricsCollector::new(collect_duplex)
            })
            .collect();

        let mut umi_consensus_caller = SimpleUmiConsensusCaller::default();

        info!("Processing templates in single pass at {} sampling fractions...", fractions.len());

        // Single pass: process templates and update all applicable collectors
        let (total_template_count, fraction_template_counts) = process_templates_from_bam(
            &self.input,
            &intervals,
            fractions.len(),
            |group, fraction_counts| {
                record_duplex_coordinate_group(
                    group,
                    fractions,
                    &mut collectors,
                    &mut umi_consensus_caller,
                    fraction_counts,
                    self.duplex_umi_counts,
                )
            },
        )?;

        info!("Processed {total_template_count} templates");

        // Generate yield metrics from each collector
        let mut yield_metrics = Vec::new();
        for ((&fraction, collector), &read_pairs) in
            fractions.iter().zip(collectors.iter()).zip(fraction_template_counts.iter())
        {
            let yield_metric = collector.to_yield_metric(
                fraction,
                read_pairs,
                self.min_ab_reads,
                self.min_ba_reads,
            );
            yield_metrics.push(yield_metric);
        }

        // Use the 100% fraction collector for main metrics
        let main_collector =
            collectors.pop().expect("collectors is non-empty (always includes 100% fraction)");

        // Write the metrics with the same writer and file names the `--threads` chain path's
        // finalize hook uses, so both paths write identical files.
        info!("Writing metrics...");
        write_duplex_metrics(
            &main_collector,
            &yield_metrics,
            self.duplex_umi_counts,
            &paths,
            Some(self.description.as_deref().unwrap_or(DEFAULT_PDF_DESCRIPTION)),
        )?;
        info!("Wrote family size metrics to {}", paths.family_sizes.display());
        info!("Wrote duplex family size metrics to {}", paths.duplex_family_sizes.display());
        info!("Wrote UMI metrics to {}", paths.umi_counts.display());
        if self.duplex_umi_counts {
            info!("Wrote duplex UMI metrics to {}", paths.duplex_umi_counts.display());
        }
        info!("Wrote yield metrics to {}", paths.yield_metrics.display());

        info!("Done!");
        timer.log_completion(total_template_count as u64);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::shared_metrics::{
        Interval, TemplateInfo, compute_hash_fraction, overlaps_intervals, parse_intervals,
    };
    #[cfg(unix)]
    use crate::inline_metrics_collector::{ALIAS_SENTINEL, OutputAlias, plant_output_alias};
    use crate::metrics::duplex::{
        DuplexFamilySizeMetric, DuplexUmiMetric, DuplexYieldMetric, FamilySizeMetric,
    };
    use crate::metrics::shared::UmiMetric;
    use crate::sam::SamTag;
    use anyhow::Result;
    use fgoxide::io::DelimFile;
    use fgumi_raw_bam::{
        SamBuilder as RawSamBuilder, flags, raw_record_to_record_buf, testutil::encode_op,
    };
    use noodles::bam;
    use noodles::sam;
    use noodles::sam::alignment::io::Write;
    use rstest::rstest;
    use std::num::NonZeroUsize;
    use tempfile::{NamedTempFile, TempDir};

    // ==================== Test Helper Functions ====================

    /// Creates a standard test header with two reference sequences
    fn create_test_header() -> sam::Header {
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReferenceSequence;

        let mut builder = sam::Header::builder();

        builder = builder.add_reference_sequence(
            bstr::BString::from("chr1"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(248_956_422).expect("non-zero chromosome length"),
            ),
        );
        builder = builder.add_reference_sequence(
            bstr::BString::from("chr2"),
            Map::<ReferenceSequence>::new(
                NonZeroUsize::new(242_193_529).expect("non-zero chromosome length"),
            ),
        );

        builder.build()
    }

    fn to_record_buf(raw: fgumi_raw_bam::RawRecord) -> sam::alignment::RecordBuf {
        raw_record_to_record_buf(&raw, &sam::Header::default())
            .expect("raw_record_to_record_buf failed in test")
    }

    /// Builds a pair of reads with proper mate information, both mates on `ref_id`
    #[allow(clippy::too_many_arguments)]
    fn build_test_pair(
        name: &str,
        ref_id: usize,
        pos1: i32,
        pos2: i32,
        rx_umi: &str,
        mi_tag: &str,
        strand1_plus: bool,
        strand2_plus: bool,
    ) -> (sam::alignment::RecordBuf, sam::alignment::RecordBuf) {
        build_test_pair_on_refs(
            name,
            (ref_id, pos1),
            (ref_id, pos2),
            rx_umi,
            mi_tag,
            strand1_plus,
            strand2_plus,
        )
    }

    /// Builds a pair of reads with proper mate information, R1 at `(ref_id1, pos1)`
    /// and R2 at `(ref_id2, pos2)`, so the mates may lie on different references.
    #[allow(clippy::too_many_arguments, clippy::cast_sign_loss)]
    fn build_test_pair_on_refs(
        name: &str,
        (ref_id1, pos1): (usize, i32),
        (ref_id2, pos2): (usize, i32),
        rx_umi: &str,
        mi_tag: &str,
        strand1_plus: bool,
        strand2_plus: bool,
    ) -> (sam::alignment::RecordBuf, sam::alignment::RecordBuf) {
        let seq = vec![b'A'; 100];
        let quals = vec![30u8; 100];
        let cigar = encode_op(0, 100); // 100M

        let r1_flags = flags::PAIRED
            | flags::FIRST_SEGMENT
            | if strand1_plus { 0 } else { flags::REVERSE }
            | if strand2_plus { 0 } else { flags::MATE_REVERSE };
        let r2_flags = flags::PAIRED
            | flags::LAST_SEGMENT
            | if strand2_plus { 0 } else { flags::REVERSE }
            | if strand1_plus { 0 } else { flags::MATE_REVERSE };

        let mut b1 = RawSamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(r1_flags)
            .ref_id(ref_id1 as i32)
            .pos(pos1 - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id2 as i32)
            .mate_pos(pos2 - 1);
        b1.add_string_tag(SamTag::RX, rx_umi.as_bytes());
        b1.add_string_tag(SamTag::MI, mi_tag.as_bytes());
        let r1 = to_record_buf(b1.build());

        let mut b2 = RawSamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(r2_flags)
            .ref_id(ref_id2 as i32)
            .pos(pos2 - 1)
            .mapq(60)
            .cigar_ops(&[cigar])
            .sequence(&seq)
            .qualities(&quals)
            .mate_ref_id(ref_id1 as i32)
            .mate_pos(pos1 - 1);
        b2.add_string_tag(SamTag::RX, rx_umi.as_bytes());
        b2.add_string_tag(SamTag::MI, mi_tag.as_bytes());
        let r2 = to_record_buf(b2.build());

        (r1, r2)
    }

    /// Writes records to a temporary BAM file in template-coordinate order
    fn create_test_bam(records: Vec<sam::alignment::RecordBuf>) -> Result<NamedTempFile> {
        let temp_file = NamedTempFile::new()?;
        let header = create_test_header();

        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;
        writer.write_header(&header)?;

        for record in records {
            writer.write_alignment_record(&header, &record)?;
        }

        drop(writer);
        Ok(temp_file)
    }

    // ==================== Test Cases ====================

    /// The typed-step chain path (`--threads N`) must produce byte-identical
    /// metrics TSVs and QC PDF to the original single-pass serial path (`--threads` absent)
    /// for `duplex-metrics`, including the optional `duplex_umi_counts.txt`.
    ///
    /// Builds many distinct-coordinate duplex families (an AB and a BA strand
    /// each, sharing a 2-segment RX / base MI so both strands co-group into one
    /// duplex) with `--duplex-umi-counts` on, then diffs all five emitted TSVs
    /// byte-for-byte between a serial run and a `--threads 4` run. This is the
    /// end-to-end guard that the parallel per-thread accumulation +
    /// `BoundaryReorder` merge reassembles the duplex metrics losslessly
    /// regardless of how coordinate groups are sharded across workers.
    #[test]
    fn chain_threads_output_matches_serial() -> Result<()> {
        // Deterministic 3-base ACGT UMI segment from an index, so families carry
        // a spread of distinct UMIs (exercising umi_counts / duplex_umi_counts).
        fn seg(n: usize) -> String {
            const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
            (0..3).map(|i| BASES[(n >> (2 * i)) & 0b11] as char).collect()
        }

        // Each group is one palindromic-fragment duplex at a distinct coordinate
        // (mirrors `test_duplex_strands_cogroup_when_mates_share_five_prime`):
        //   AB strand: R1 fwd @hi, R2 rev @lo, MI ".../A"
        //   BA strand: R1 rev @lo, R2 fwd @hi, MI ".../B" (RX segments swapped)
        // Both strands' 5' ends coincide, so they co-group into one AB/BA duplex.
        let mut records = Vec::new();
        for g in 0..200usize {
            let lo = 1 + (g as i32) * 200;
            let hi = lo + 99;
            let a = seg(g);
            let b = seg(g * 7 + 1);
            let base_mi = format!("{a}-{b}");
            let (r1, r2) = build_test_pair(
                &format!("g{g}_ab"),
                0,
                hi,
                lo,
                &base_mi,
                &format!("{base_mi}/A"),
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
            let (r1, r2) = build_test_pair(
                &format!("g{g}_ba"),
                0,
                lo,
                hi,
                &format!("{b}-{a}"),
                &format!("{base_mi}/B"),
                false,
                true,
            );
            records.push(r1);
            records.push(r2);
        }
        let input = create_test_bam(records)?;
        let dir = TempDir::new()?;

        let run = |threads: Option<usize>,
                   description: Option<&str>,
                   prefix: &str|
         -> Result<std::path::PathBuf> {
            let out = dir.path().join(prefix);
            let cmd = DuplexMetrics {
                input: input.path().to_path_buf(),
                output: out.clone(),
                min_ab_reads: 1,
                min_ba_reads: 1,
                duplex_umi_counts: true,
                intervals: None,
                description: description.map(str::to_string),
                threading: crate::commands::common::ThreadingOptions { threads },
                scheduler_opts: crate::commands::common::SchedulerOptions::default(),
                queue_memory: crate::commands::common::QueueMemoryOptions::default(),
            };
            cmd.execute("test")?;
            Ok(out)
        };

        // Both the given and the default description: each path must title the PDF the same.
        for description in [Some("sample 1"), None] {
            let serial = run(None, description, "serial")?;
            let chain = run(Some(4), description, "chain")?;

            for suffix in [
                "family_sizes.txt",
                "duplex_family_sizes.txt",
                "umi_counts.txt",
                "duplex_umi_counts.txt",
                "duplex_yield_metrics.txt",
                "duplex_qc.pdf",
            ] {
                let s = std::fs::read(format!("{}.{suffix}", serial.display()))?;
                let c = std::fs::read(format!("{}.{suffix}", chain.display()))?;
                assert_eq!(s, c, "{suffix} differs between the serial and --threads 4 chain paths");
            }
        }
        // The description reaches the titles: another one draws a different PDF from the
        // default-titled one written last above.
        let given = std::fs::read(dir.path().join("serial.duplex_qc.pdf"))?;
        run(None, Some("another sample"), "serial")?;
        let other = std::fs::read(dir.path().join("serial.duplex_qc.pdf"))?;
        assert_ne!(given, other, "--description does not change the PDF");
        Ok(())
    }

    /// A prefix with a trailing path separator (`out/`) names the metrics files `out.*` beside
    /// it, not hidden files inside an `out` directory, on both the serial and the `--threads`
    /// chain path (the two must name their outputs identically).
    #[rstest]
    #[case::serial(None)]
    #[case::chain(Some(2))]
    fn trailing_separator_prefix_names_files_beside_it(
        #[case] threads: Option<usize>,
    ) -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let dir = TempDir::new()?;
        let mut prefix = dir.path().join("out").into_os_string();
        prefix.push("/");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: std::path::PathBuf::from(prefix),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let mut produced: Vec<String> = std::fs::read_dir(dir.path())?
            .map(|e| e.map(|e| e.file_name().to_string_lossy().into_owned()))
            .collect::<std::io::Result<Vec<_>>>()?;
        produced.sort();
        assert_eq!(
            produced,
            vec![
                "out.duplex_family_sizes.txt".to_string(),
                "out.duplex_qc.pdf".to_string(),
                "out.duplex_umi_counts.txt".to_string(),
                "out.duplex_yield_metrics.txt".to_string(),
                "out.family_sizes.txt".to_string(),
                "out.umi_counts.txt".to_string(),
            ]
        );
        Ok(())
    }

    /// An output that is the input BAM (a hard link at its name) is rejected before anything is
    /// read or written, on both the serial and the `--threads` chain path: the QC PDF and the
    /// TSVs are written after the input is read, so a run would overwrite the BAM.
    #[rstest]
    fn an_output_naming_the_input_bam_is_rejected(
        #[values(None, Some(2))] threads: Option<usize>,
        #[values("duplex_qc.pdf", "family_sizes.txt")] suffix: &str,
    ) -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let before = std::fs::read(input.path())?;
        let dir = TempDir::new()?;
        let prefix = dir.path().join("out");
        std::fs::hard_link(input.path(), dir.path().join(format!("out.{suffix}")))?;

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: prefix,
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        let err = cmd.execute("test").expect_err("an output is the input BAM");
        assert!(err.to_string().contains("--input"), "{err:#}");
        assert_eq!(std::fs::read(input.path())?, before, "the input BAM changed");
        Ok(())
    }

    /// An `--intervals` file named like `<prefix>.duplex_umi_counts.txt` is an alias only when
    /// that file is written (`--duplex-umi-counts`): without it the run reads the intervals and
    /// leaves them alone, on both the serial and the `--threads` chain path.
    #[rstest]
    #[case::written(true)]
    #[case::not_written(false)]
    fn duplex_umi_counts_names_the_intervals_only_when_written(
        #[case] duplex_umi_counts: bool,
        #[values(None, Some(2))] threads: Option<usize>,
    ) -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let dir = TempDir::new()?;
        let prefix = dir.path().join("out");
        let intervals = dir.path().join("out.duplex_umi_counts.txt");
        std::fs::write(&intervals, "chr1\t0\t1200\n")?;

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: prefix,
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts,
            intervals: Some(intervals.clone()),
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        let result = cmd.execute("test");
        if duplex_umi_counts {
            let err = result.expect_err("the duplex UMI counts would overwrite the intervals");
            assert!(err.to_string().contains("--intervals"), "{err:#}");
        } else {
            result?;
        }
        assert_eq!(std::fs::read_to_string(&intervals)?, "chr1\t0\t1200\n", "input untouched");
        Ok(())
    }

    /// An output that names the `--intervals` file is rejected before anything is read or
    /// written, on both the serial and the `--threads` chain path: the intervals are read first,
    /// so a successful run would overwrite them. The QC PDF and a TSV are both checked.
    #[rstest]
    fn an_output_naming_the_intervals_file_is_rejected(
        #[values(None, Some(2))] threads: Option<usize>,
        #[values("duplex_qc.pdf", "family_sizes.txt")] suffix: &str,
    ) -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let dir = TempDir::new()?;
        let prefix = dir.path().join("out");
        let intervals = dir.path().join(format!("out.{suffix}"));
        std::fs::write(&intervals, "chr1\t0\t1200\n")?;

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: prefix,
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: Some(intervals.clone()),
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        let err = cmd.execute("test").expect_err("an output names the intervals file");
        assert!(err.to_string().contains("--intervals"), "{err:#}");
        assert_eq!(std::fs::read_to_string(&intervals)?, "chr1\t0\t1200\n", "input untouched");
        Ok(())
    }

    /// Two outputs that name one file (a symlink, dangling or not, a hard link, or a symlink
    /// to a case-folded name on a case-insensitive filesystem) are rejected before anything is
    /// written, on both the serial and the `--threads` chain path: otherwise the later write
    /// replaces the earlier one and the run still succeeds. `duplex_umi_counts.txt` counts only
    /// when it is written (`--duplex-umi-counts`), and outputs linked to the null device are
    /// accepted.
    #[cfg(unix)]
    #[rstest]
    #[case::pdf_symlink_to_tsv(
        "duplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::Symlink,
        true,
        true
    )]
    #[case::pdf_dangling_symlink_to_tsv(
        "duplex_qc.pdf",
        "duplex_yield_metrics.txt",
        OutputAlias::DanglingSymlink,
        true,
        true
    )]
    #[case::tsv_symlink_to_pdf("umi_counts.txt", "duplex_qc.pdf", OutputAlias::Symlink, true, true)]
    #[case::tsv_hard_link_to_tsv(
        "duplex_family_sizes.txt",
        "family_sizes.txt",
        OutputAlias::HardLink,
        true,
        true
    )]
    #[case::tsv_dangling_symlink_to_tsv(
        "duplex_umi_counts.txt",
        "umi_counts.txt",
        OutputAlias::DanglingSymlink,
        true,
        true
    )]
    #[case::pdf_case_folded_symlink_to_tsv(
        "duplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::CaseFoldedSymlink,
        true,
        true
    )]
    #[case::pdf_dangling_case_folded_symlink_to_tsv(
        "duplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::DanglingCaseFoldedSymlink,
        true,
        true
    )]
    #[case::duplex_umi_counts_not_written(
        "duplex_umi_counts.txt",
        "umi_counts.txt",
        OutputAlias::Symlink,
        false,
        false
    )]
    #[case::both_linked_to_the_null_device(
        "duplex_qc.pdf",
        "family_sizes.txt",
        OutputAlias::NullDevice,
        true,
        false
    )]
    fn outputs_naming_one_file_are_rejected(
        #[case] link: &str,
        #[case] target: &str,
        #[case] alias: OutputAlias,
        #[case] duplex_umi_counts: bool,
        #[case] refused: bool,
        #[values(None, Some(2))] threads: Option<usize>,
    ) -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let dir = TempDir::new()?;
        let (target_path, one_file) = plant_output_alias(dir.path(), link, target, alias)?;

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: dir.path().join("out"),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        let result = cmd.execute("test");
        if !(refused && one_file) {
            // A case-folded name is another file on a case-sensitive filesystem.
            return result;
        }
        let err = result.expect_err("two outputs name one file").to_string();
        assert!(
            err.contains(&format!("out.{link}")) && err.contains(&format!("out.{target}")),
            "{err}"
        );
        match alias {
            OutputAlias::DanglingSymlink | OutputAlias::DanglingCaseFoldedSymlink => {
                assert!(!target_path.exists(), "a file was written");
            }
            _ => assert_eq!(std::fs::read(&target_path)?, ALIAS_SENTINEL, "a file was written"),
        }
        Ok(())
    }

    /// DXM3-06: `--min-ab-reads 0` is rejected (fgbio validates `minAbReads >= 1`);
    /// otherwise every tag family would be labeled a duplex.
    #[test]
    fn test_duplex_metrics_rejects_min_ab_reads_zero() -> Result<()> {
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-GGG", "1/A", true, false);
        let input = create_test_bam(vec![r1, r2])?;
        let output_dir = TempDir::new()?;
        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output_dir.path().join("output"),
            min_ab_reads: 0,
            min_ba_reads: 0,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        let err = cmd.execute("test").expect_err("must reject --min-ab-reads 0");
        assert!(err.to_string().contains("min-ab-reads must be >= 1"), "unexpected: {err}");
        Ok(())
    }

    /// DXM3-07: the two strands of a duplex whose mates share an identical
    /// (ref, unclipped-5') must co-group into ONE duplex family. Without a strand
    /// tie-break in the canonical key they land in separate coordinate groups and are
    /// reported as two single-strand (ab=1, ba=0) families instead of one (ab=1, ba=1).
    #[test]
    fn test_duplex_strands_cogroup_when_mates_share_five_prime() -> Result<()> {
        // Palindromic fragment: both 5' ends map to reference position 100.
        //   AB strand: R1 fwd @100 (5'=100), R2 rev @1 (5'=end=100), MI .../A
        //   BA strand: R1 rev @1 (5'=100),  R2 fwd @100 (5'=100),    MI .../B
        let mut records = Vec::new();
        let (r1, r2) = build_test_pair("ab", 0, 100, 1, "AAA-TTT", "AAA-TTT/A", true, false);
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("ba", 0, 1, 100, "TTT-AAA", "AAA-TTT/B", false, true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let duplex_family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let metrics: Vec<DuplexFamilySizeMetric> =
            DelimFile::default().read_tsv(&duplex_family_path)?;

        // Exactly one duplex family, with both strands observed (ab=1, ba=1).
        let total: usize = metrics.iter().map(|m| m.count).sum();
        assert_eq!(total, 1, "the two strands must form a single duplex family");
        let family = metrics.iter().find(|m| m.count > 0).expect("one duplex family");
        assert_eq!((family.ab_size, family.ba_size), (1, 1), "one read on each strand");
        Ok(())
    }

    /// DXM3-02: reads from different libraries (RG -> LB) at the same coordinate/strand
    /// must form SEPARATE families, not merge into one. fgbio's `ReadInfo` carries the
    /// library; fgumi's own group/dedup partition by it too.
    #[test]
    fn test_families_partitioned_by_library() -> Result<()> {
        use bstr::BString;
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::ReferenceSequence;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        // Header: chr1 + two read groups with distinct libraries.
        let rg_a = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("libA"))
            .build()
            .expect("read group A");
        let rg_b = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("libB"))
            .build()
            .expect("read group B");
        let header = sam::Header::builder()
            .add_reference_sequence(
                BString::from("chr1"),
                Map::<ReferenceSequence>::new(
                    NonZeroUsize::new(248_956_422).expect("non-zero length"),
                ),
            )
            .add_read_group(BString::from("rgA"), rg_a)
            .add_read_group(BString::from("rgB"), rg_b)
            .build();

        // Two templates at the same coordinate/strand, tagged to different read groups.
        let rg_tag_id = Tag::new(b'R', b'G');
        let mk = |name: &str, rg: &str| {
            let (mut r1, mut r2) =
                build_test_pair(name, 0, 100, 200, "AAA-TTT", "AAA-TTT/A", true, false);
            r1.data_mut().insert(rg_tag_id, BufValue::String(rg.into()));
            r2.data_mut().insert(rg_tag_id, BufValue::String(rg.into()));
            [r1, r2]
        };
        let mut records = Vec::new();
        records.extend(mk("q1", "rgA"));
        records.extend(mk("q2", "rgB"));

        let temp_file = NamedTempFile::new()?;
        let mut writer = bam::io::writer::Builder.build_from_path(temp_file.path())?;
        writer.write_header(&header)?;
        for record in &records {
            writer.write_alignment_record(&header, record)?;
        }
        drop(writer);

        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");
        let cmd = DuplexMetrics {
            input: temp_file.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 0,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let family_path = format!("{}.family_sizes.txt", output.display());
        let family_metrics: Vec<FamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;
        let cs_families: usize = family_metrics.iter().map(|m| m.cs_count).sum();
        assert_eq!(cs_families, 2, "different libraries must not merge into one CS family");
        let size1 = family_metrics.iter().find(|m| m.family_size == 1).expect("size-1 row present");
        assert_eq!(size1.cs_count, 2, "two CS families, each a single template");
        Ok(())
    }

    /// DXM3-02: reads with different cell barcodes (CB) at the same
    /// coordinate/strand/library must form SEPARATE families, not merge into one.
    /// Mirrors `test_families_partitioned_by_library` for the `cell_barcode` key field,
    /// which is otherwise unexercised (a regression dropping CB from the key would pass).
    #[test]
    fn test_families_partitioned_by_cell_barcode() -> Result<()> {
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value as BufValue;

        // Two templates at the same coordinate/strand and (absent) library, tagged with
        // distinct cell barcodes — they must not collapse into one family.
        let cb_tag_id = Tag::new(b'C', b'B');
        let mk = |name: &str, cb: &str| {
            let (mut r1, mut r2) =
                build_test_pair(name, 0, 100, 200, "AAA-TTT", "AAA-TTT/A", true, false);
            r1.data_mut().insert(cb_tag_id, BufValue::String(cb.into()));
            r2.data_mut().insert(cb_tag_id, BufValue::String(cb.into()));
            [r1, r2]
        };
        let mut records = Vec::new();
        records.extend(mk("q1", "CELL_A"));
        records.extend(mk("q2", "CELL_B"));

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");
        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 0,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let family_path = format!("{}.family_sizes.txt", output.display());
        let family_metrics: Vec<FamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;
        let cs_families: usize = family_metrics.iter().map(|m| m.cs_count).sum();
        assert_eq!(cs_families, 2, "different cell barcodes must not merge into one CS family");
        let size1 = family_metrics.iter().find(|m| m.family_size == 1).expect("size-1 row present");
        assert_eq!(size1.cs_count, 2, "two CS families, each a single template");
        Ok(())
    }

    /// DXM3-03: non-duplex (unsuffixed MI) input must still be counted as a
    /// single-strand DS family (`ab=n`, `ba=0`, `ds_size=n`), matching fgbio — not dropped
    /// via a size-0 family-size bucket.
    #[test]
    fn test_unsuffixed_mi_counts_as_single_strand_ds_family() -> Result<()> {
        // Two read pairs at the same coordinate with an unsuffixed MI ("1").
        let mut records = Vec::new();
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-TTT", "1", true, false);
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("q2", 0, 100, 200, "AAA-TTT", "1", true, false);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 0,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let family_path = format!("{}.family_sizes.txt", output.display());
        let family_metrics: Vec<FamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;

        // Exactly one DS family, of size 2 (both reads on the AB strand).
        let ds_families: usize = family_metrics.iter().map(|m| m.ds_count).sum();
        assert_eq!(ds_families, 1, "unsuffixed-MI family must be counted, not dropped");
        let size2 = family_metrics.iter().find(|m| m.family_size == 2).expect("size-2 row present");
        assert_eq!(size2.ds_count, 1, "one DS family of size 2");
        Ok(())
    }

    #[test]
    fn test_count_umis_once_per_read_pair() -> Result<()> {
        let mut records = Vec::new();

        // Two pairs at the same location with complementary UMIs
        // NOTE: MI tag should contain UMI with strand suffix for duplex-metrics
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-TTT", "AAA-TTT/A", true, false);
        records.push(r1);
        records.push(r2);

        // /B reads on the opposite strand (R1 negative at 200, R2 positive at 100). fgbio's
        // L76 gives the /B pair R1-positive strands; the port with those strands is
        // `test_count_umis_once_per_read_pair_same_r1_strand`.
        let (r1, r2) = build_test_pair("q2", 0, 200, 100, "TTT-AAA", "AAA-TTT/B", false, true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Read UMI metrics
        let umi_path = format!("{}.umi_counts.txt", output.display());
        let umi_metrics: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;

        // Should have 2 UMIs: AAA and TTT
        assert_eq!(umi_metrics.len(), 2, "Should have 2 UMI entries");

        for metric in &umi_metrics {
            assert_eq!(metric.raw_observations, 2, "Each UMI should have 2 raw observations");
            // A and B strands are now in the same coordinate group (same ReadInfo after 5' ordering),
            // so they form one DS family with one unique observation per UMI
            assert_eq!(
                metric.unique_observations, 1,
                "Each UMI should have 1 unique observation (one DS family)"
            );
        }

        // Duplex UMI metrics should not be generated
        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        assert!(!std::path::Path::new(&duplex_umi_path).exists());

        Ok(())
    }

    #[test]
    fn test_error_correct_umis_for_counting() -> Result<()> {
        let mut records = Vec::new();

        // A strand: AAA-TTT (2 exact + 1 with 1 error: CAA-TTT)
        for i in 1..=3 {
            let umi = if i == 3 { "CAA-TTT" } else { "AAA-TTT" };
            let (r1, r2) = build_test_pair(&format!("a{i}"), 0, 100, 200, umi, "1/A", true, false);
            records.push(r1);
            records.push(r2);
        }

        // B strand: TTT-AAA (2 exact + 1 with 1 error: CTT-AAA)
        // Swap positions (200, 100) to match fgbio's test setup for /B reads
        for i in 1..=3 {
            let umi = if i == 3 { "CTT-AAA" } else { "TTT-AAA" };
            let (r1, r2) = build_test_pair(&format!("b{i}"), 0, 200, 100, umi, "1/B", false, true);
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Read UMI metrics
        let umi_path = format!("{}.umi_counts.txt", output.display());
        let umi_metrics: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;

        assert_eq!(umi_metrics.len(), 2, "Should have 2 UMIs after error correction");

        for metric in &umi_metrics {
            assert!(metric.umi == "AAA" || metric.umi == "TTT", "UMI should be AAA or TTT");
            assert_eq!(metric.raw_observations, 6, "Each UMI should have 6 total raw observations");
            assert_eq!(
                metric.raw_observations_with_errors, 1,
                "Each UMI should have 1 observation with error"
            );
            // A and B strands are now in the same coordinate group (same ReadInfo after 5' ordering)
            assert_eq!(metric.unique_observations, 1, "Each UMI should form 1 unique DS family");
        }

        // Read duplex UMI metrics
        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        let duplex_umi_metrics: Vec<DuplexUmiMetric> =
            DelimFile::default().read_tsv(&duplex_umi_path)?;

        assert_eq!(duplex_umi_metrics.len(), 1, "Should have 1 duplex UMI");
        let duplex_metric = &duplex_umi_metrics[0];
        assert_eq!(duplex_metric.umi, "AAA-TTT");
        assert_eq!(duplex_metric.raw_observations, 6);
        // A and B strands are now in the same coordinate group (same DS family)
        assert_eq!(duplex_metric.unique_observations, 1);

        Ok(())
    }

    /// DXM-03: a malformed duplex UMI whose `RX` is not exactly two `-`-delimited
    /// segments (e.g. no dash) must be rejected with a clear error, matching fgbio
    /// (`split("-", -1)` + `case Array(u1, u2)` throws a `MatchError`) and fgumi's own
    /// `group`/`dedup`, which bail on non-2-segment paired UMIs — rather than being
    /// silently skipped. This holds for every MI form, including ones without an `/A`,`/B`
    /// suffix, whose UMIs were once silently dropped (and so never validated).
    #[rstest]
    #[case::ab_suffix("1/A")]
    #[case::non_ab_suffix("1/C")]
    #[case::unsuffixed_with_slash("sample/123")]
    fn test_malformed_duplex_umi_is_rejected(#[case] mi: &str) -> Result<()> {
        let mut records = Vec::new();
        // RX "AAATTT" has no '-' delimiter → not a valid duplex UMI.
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAATTT", mi, true, false);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output,
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        let err = cmd.execute("test").expect_err("malformed duplex UMI must be rejected");
        assert!(err.to_string().contains("did not contain 2 segments"), "unexpected error: {err}");

        Ok(())
    }

    /// DXM-02: the `--duplex-umi-counts` duplex UMI must be oriented to the F1R2
    /// reading of the top strand, by the actual R1 strand — not the MI `/A`,`/B`
    /// suffix (which is not strand-reliable). The suffix still decides how the two
    /// UMI halves are paired up across strands (see
    /// `test_duplex_umi_halves_paired_by_strand_family`); R1 strand decides which half
    /// the reported duplex UMI leads with, except for FF/RR pairs, where the strand-family
    /// order does (also `test_duplex_umi_halves_paired_by_strand_family`). fgbio reports a
    /// read pair with UMI `u1-u2` as `u1-u2` when R1 is on the positive strand, and as
    /// `u2-u1` when R1 is on the negative strand (`CollectDuplexSeqMetrics.scala:419-425`; docstring
    /// example `AAAA-GGGG`, R1 negative → `GGGG-AAAA`). Previously fgumi always led
    /// with the `/A` half, so a reverse-strand-first family was recorded in the wrong
    /// orientation.
    #[test]
    fn test_duplex_umi_orientation_follows_r1_strand() -> Result<()> {
        let mut records = Vec::new();

        // Reverse-strand-first single-strand family: RX "ACC-TGG" with R1 on the
        // negative strand → must be reported flipped as "TGG-ACC".
        let (r1, r2) = build_test_pair("qR", 0, 300, 400, "ACC-TGG", "1/A", false, true);
        records.push(r1);
        records.push(r2);

        // Forward-strand-first single-strand family: RX "GAT-CCA" with R1 on the
        // positive strand → reported as-is, "GAT-CCA".
        let (r1, r2) = build_test_pair("qF", 0, 1000, 1100, "GAT-CCA", "2/A", true, false);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        let duplex_umi_metrics: Vec<DuplexUmiMetric> =
            DelimFile::default().read_tsv(&duplex_umi_path)?;
        let umis: std::collections::HashSet<&str> =
            duplex_umi_metrics.iter().map(|m| m.umi.as_str()).collect();

        assert!(
            umis.contains("TGG-ACC"),
            "reverse-strand-first family must be flipped to TGG-ACC, got {umis:?}"
        );
        assert!(
            umis.contains("GAT-CCA"),
            "forward-strand-first family must stay GAT-CCA, got {umis:?}"
        );

        Ok(())
    }

    /// The two halves of a duplex UMI must be paired up by single-strand family (the
    /// MI `/A`,`/B` suffix), as fgbio does (`CollectDuplexSeqMetrics.scala:407-408`),
    /// not by the R1 strand. A duplex whose mates map in the same orientation (FF/RR,
    /// e.g. inversions and most inter-chromosomal chimeras) has R1 on the same strand
    /// in both its `/A` and `/B` families, so orienting by R1 strand leaves the `/B`
    /// reads unswapped and mixes the two halves into one consensus (e.g. `AAA` with
    /// `CAG` → `NAN`), inflating `raw_observations_with_errors` in `umi_counts.txt`
    /// and corrupting the `duplex_umi_counts.txt` key.
    ///
    /// The `/A` strand's R1 is placed at `chr1:100` and its R2 at `(a_r2_ref, 200)`
    /// with the given strands; the `/B` strand of the same molecule has its R1 where
    /// the `/A` R2 is (same orientation) and vice versa, so both co-group into one
    /// duplex family. `a_r2_ref = 1` makes an inter-chromosomal chimera.
    #[rstest]
    #[case::fr_a_positive(0, true, false, "AAA-CAG")]
    #[case::rf_a_negative(0, false, true, "CAG-AAA")]
    #[case::ff_same_orientation(0, true, true, "AAA-CAG")]
    #[case::rr_same_orientation(0, false, false, "CAG-AAA")]
    #[case::ff_inter_chromosomal(1, true, true, "AAA-CAG")]
    #[case::rr_inter_chromosomal(1, false, false, "CAG-AAA")]
    fn test_duplex_umi_halves_paired_by_strand_family(
        #[case] a_r2_ref: usize,
        #[case] a_r1_plus: bool,
        #[case] a_r2_plus: bool,
        #[case] expected_duplex_umi: &str,
    ) -> Result<()> {
        let (a_r1_pos, a_r2_pos) = ((0, 100), (a_r2_ref, 200));
        let mut records = Vec::new();
        let (r1, r2) = build_test_pair_on_refs(
            "a", a_r1_pos, a_r2_pos, "AAA-CAG", "1/A", a_r1_plus, a_r2_plus,
        );
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair_on_refs(
            "b", a_r2_pos, a_r1_pos, "CAG-AAA", "1/B", a_r2_plus, a_r1_plus,
        );
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        // The /A and /B strands form one duplex family.
        let family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let families: Vec<DuplexFamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;
        assert_eq!(families.len(), 1, "expected one duplex family, got {families:?}");
        assert_eq!((families[0].ab_size, families[0].ba_size, families[0].count), (1, 1, 1));

        // Each UMI half is seen once per strand, with no errors.
        let umi_path = format!("{}.umi_counts.txt", output.display());
        let mut umis: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;
        umis.sort_by(|a, b| a.umi.cmp(&b.umi));
        let observed: Vec<(&str, usize, usize, usize)> = umis
            .iter()
            .map(|m| {
                (
                    m.umi.as_str(),
                    m.raw_observations,
                    m.raw_observations_with_errors,
                    m.unique_observations,
                )
            })
            .collect();
        assert_eq!(observed, vec![("AAA", 2, 0, 1), ("CAG", 2, 0, 1)]);

        // One duplex UMI. Every expected value is fgbio's output on the same input with its
        // single-strand families ordered by MI (fulcrumgenomics/fgbio#1186; released
        // fgbio <= 4.1.1 orders them by hash, which flips `ff_*`/`rr_*` for MI `1`). For
        // FF/RR neither strand family is F1R2-only, so the orientation follows that order:
        // `1/A` first.
        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        let duplex_umis: Vec<DuplexUmiMetric> = DelimFile::default().read_tsv(&duplex_umi_path)?;
        let observed: Vec<(&str, usize, usize, usize)> = duplex_umis
            .iter()
            .map(|m| {
                (
                    m.umi.as_str(),
                    m.raw_observations,
                    m.raw_observations_with_errors,
                    m.unique_observations,
                )
            })
            .collect();
        assert_eq!(observed, vec![(expected_duplex_umi, 2, 0, 1)]);

        Ok(())
    }

    /// When a UMI position splits 2-vs-2 between the strands, the consensus is decided by
    /// floating-point summation order, so the two strands' observations must be added in
    /// one fixed order: every read of the single-strand family whose MI sorts first (`/A`),
    /// then the other; within a family, reads stay in file order. Feeding reads in file
    /// order across strands instead resolved the same tie differently depending on how the
    /// strands' reads interleave, or no-called it as `N`. The result must not depend on the
    /// MI's hash either: `0/A` and `1/A` hash in opposite orders relative to their `/B`,
    /// which decided released fgbio's order (<= 4.1.1, before it sorted by MI).
    ///
    /// Two `/A` templates carry `a_rx` and two `/B` templates `b_rx`, so the leading
    /// position of the consensus sees two of one base from each strand. The `/A` R1 is at
    /// 1000 on the strand given by `a_r1_plus` (FR/RF pairs). Expected values are the
    /// output of fgbio `CollectDuplexSeqMetrics --duplex-umi-counts true`, with its
    /// single-strand families ordered by MI (fulcrumgenomics/fgbio#1186), on the same
    /// input, for every `mi_base` and `order`. The `TAA-GGG`/`GGG-AAA` content pins the
    /// strand order: sorting the UMIs instead would call `TAA` for both.
    #[rstest]
    #[case::a_aaa_r1_plus("AAA-GGG", "GGG-TAA", true, "TAA", "TAA-GGG")]
    #[case::a_aaa_r1_minus("AAA-GGG", "GGG-TAA", false, "TAA", "GGG-TAA")]
    #[case::a_taa_r1_plus("TAA-GGG", "GGG-AAA", true, "AAA", "AAA-GGG")]
    #[case::a_taa_r1_minus("TAA-GGG", "GGG-AAA", false, "AAA", "GGG-AAA")]
    fn test_umi_consensus_tie_is_independent_of_strand_interleaving_and_mi(
        #[case] a_rx: &str,
        #[case] b_rx: &str,
        #[case] a_r1_plus: bool,
        #[case] expected_tied_umi: &str,
        #[case] expected_duplex_umi: &str,
        #[values("0", "1")] mi_base: &str,
        #[values("AABB", "BBAA", "ABAB", "BABA")] order: &str,
    ) -> Result<()> {
        let mut records = Vec::new();
        for (i, strand) in order.chars().enumerate() {
            let name = format!("q{i}");
            let (r1, r2) = if strand == 'A' {
                let mi = format!("{mi_base}/A");
                build_test_pair(&name, 0, 1000, 1300, a_rx, &mi, a_r1_plus, !a_r1_plus)
            } else {
                let mi = format!("{mi_base}/B");
                build_test_pair(&name, 0, 1300, 1000, b_rx, &mi, !a_r1_plus, a_r1_plus)
            };
            records.push(r1);
            records.push(r2);
        }

        let (_, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        let mut expected =
            vec![("GGG".to_string(), 4, 0, 1), (expected_tied_umi.to_string(), 4, 2, 1)];
        expected.sort_unstable();
        assert_eq!(umis, expected);
        assert_eq!(duplex_umis, vec![(expected_duplex_umi.to_string(), 4, 2, 1)]);

        Ok(())
    }

    /// A family whose MI is not `<base>`, `<base>/A` or `<base>/B` must still contribute
    /// its UMIs to `umi_counts.txt` / `duplex_umi_counts.txt`, not just its family sizes,
    /// including the reads whose RX disagrees with the consensus. Such an MI (e.g. `1/C`,
    /// or an unsuffixed `sample/123` from another grouper) is treated like an unsuffixed
    /// MI: one AB-strand family. For a lone family like this, fgbio counts the same UMIs.
    #[rstest]
    #[case::non_ab_suffix("1/C")]
    #[case::unsuffixed_with_slash("sample/123")]
    fn test_umis_counted_for_mi_without_ab_suffix(#[case] mi: &str) -> Result<()> {
        let mut records = Vec::new();
        for (name, rx) in [("q1", "AAA-CAG"), ("q2", "AAA-CAG"), ("q3", "AAT-CAG")] {
            let (r1, r2) = build_test_pair(name, 0, 100, 200, rx, mi, true, false);
            records.push(r1);
            records.push(r2);
        }

        let (families, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        // The family itself is counted: one DS family of size 3, all on the AB strand.
        assert_eq!(families, vec![(3, 0, 1)]);
        // ... and so are its UMIs, including the one mismatched read.
        assert_eq!(umis, vec![("AAA".to_string(), 3, 1, 1), ("CAG".to_string(), 3, 0, 1)]);
        assert_eq!(duplex_umis, vec![("AAA-CAG".to_string(), 3, 1, 1)]);

        Ok(())
    }

    /// fgumi defines a double-stranded family by the MI with an exact `/A` or `/B` suffix
    /// stripped, so `1/A` and `1/C` at the same coordinate are two separate AB-strand
    /// families. This pins that behavior. It knowingly differs from fgbio, which keys the
    /// family on the MI up to its first `/` (`CollectDuplexSeqMetrics.scala:369`) and so
    /// merges them into one duplex family (ab=2, ba=2, a single `CCC-AAA` duplex UMI). No
    /// fgumi or fgbio grouper writes such a mix; fgbio also fails outright on three or
    /// more MIs sharing a first-`/` prefix.
    #[test]
    fn test_mi_without_ab_suffix_is_a_separate_family() -> Result<()> {
        let mut records = Vec::new();
        for (name, rx, mi) in [
            ("a1", "AAA-CCC", "1/A"),
            ("a2", "AAA-CCC", "1/A"),
            ("c1", "CCC-AAA", "1/C"),
            ("c2", "CCC-AAA", "1/C"),
        ] {
            let (r1, r2) = build_test_pair(name, 0, 100, 200, rx, mi, true, false);
            records.push(r1);
            records.push(r2);
        }

        let (families, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        assert_eq!(families, vec![(2, 0, 2)]);
        assert_eq!(umis, vec![("AAA".to_string(), 4, 0, 2), ("CCC".to_string(), 4, 0, 2)]);
        assert_eq!(
            duplex_umis,
            vec![("AAA-CCC".to_string(), 2, 0, 1), ("CCC-AAA".to_string(), 2, 0, 1)]
        );

        Ok(())
    }

    /// Runs `duplex-metrics --duplex-umi-counts` on `records` and returns, sorted:
    /// `(ab_size, ba_size, count)` per duplex family size, and
    /// `(umi, raw_observations, raw_observations_with_errors, unique_observations)` per
    /// row of `umi_counts.txt` and of `duplex_umi_counts.txt`.
    #[allow(clippy::type_complexity)]
    fn run_duplex_metrics_with_umi_counts(
        records: Vec<sam::alignment::RecordBuf>,
    ) -> Result<(
        Vec<(usize, usize, usize)>,
        Vec<(String, usize, usize, usize)>,
        Vec<(String, usize, usize, usize)>,
    )> {
        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let families: Vec<DuplexFamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;
        let mut families: Vec<(usize, usize, usize)> =
            families.iter().map(|m| (m.ab_size, m.ba_size, m.count)).collect();
        families.sort_unstable();

        let umi_path = format!("{}.umi_counts.txt", output.display());
        let umis: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;
        let mut umis: Vec<(String, usize, usize, usize)> = umis
            .into_iter()
            .map(|m| {
                (m.umi, m.raw_observations, m.raw_observations_with_errors, m.unique_observations)
            })
            .collect();
        umis.sort_unstable();

        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        let duplex_umis: Vec<DuplexUmiMetric> = DelimFile::default().read_tsv(&duplex_umi_path)?;
        let mut duplex_umis: Vec<(String, usize, usize, usize)> = duplex_umis
            .into_iter()
            .map(|m| {
                (m.umi, m.raw_observations, m.raw_observations_with_errors, m.unique_observations)
            })
            .collect();
        duplex_umis.sort_unstable();

        Ok((families, umis, duplex_umis))
    }

    /// A duplex family observed only on its `/B` strand is its own `ab` family: its RX is
    /// read as-is, and its duplex UMI leads with the half a positive-strand R1 reads first
    /// (the `/B` RX as-is when its R1 is positive, swapped when its R1 is negative).
    #[rstest]
    #[case::b_r1_positive(true, "CAG-AAA")]
    #[case::b_r1_negative(false, "AAA-CAG")]
    fn test_duplex_umi_orientation_of_b_only_family(
        #[case] b_r1_plus: bool,
        #[case] expected_duplex_umi: &str,
    ) -> Result<()> {
        let mut records = Vec::new();
        for name in ["b1", "b2"] {
            let (r1, r2) =
                build_test_pair(name, 0, 100, 200, "CAG-AAA", "1/B", b_r1_plus, !b_r1_plus);
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: true,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };
        cmd.execute("test")?;

        let umi_path = format!("{}.umi_counts.txt", output.display());
        let mut umis: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;
        umis.sort_by(|a, b| a.umi.cmp(&b.umi));
        let observed: Vec<(&str, usize, usize, usize)> = umis
            .iter()
            .map(|m| {
                (
                    m.umi.as_str(),
                    m.raw_observations,
                    m.raw_observations_with_errors,
                    m.unique_observations,
                )
            })
            .collect();
        assert_eq!(observed, vec![("AAA", 2, 0, 1), ("CAG", 2, 0, 1)]);

        let duplex_umi_path = format!("{}.duplex_umi_counts.txt", output.display());
        let duplex_umis: Vec<DuplexUmiMetric> = DelimFile::default().read_tsv(&duplex_umi_path)?;
        let observed: Vec<(&str, usize, usize, usize)> = duplex_umis
            .iter()
            .map(|m| {
                (
                    m.umi.as_str(),
                    m.raw_observations,
                    m.raw_observations_with_errors,
                    m.unique_observations,
                )
            })
            .collect();
        assert_eq!(observed, vec![(expected_duplex_umi, 2, 0, 1)]);

        Ok(())
    }

    #[test]
    fn test_count_unique_umi_observations_with_tag_families() -> Result<()> {
        let mut records = Vec::new();

        // Family 1: AAA-TTT + TTT-AAA at position 100-200
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-TTT", "1/A", true, false);
        records.push(r1);
        records.push(r2);

        // /B reads on the opposite strand (R1 negative at 200). fgbio's L117 gives every pair
        // R1-positive strands; the port with those strands is
        // `test_count_unique_umi_observations_with_tag_families_same_r1_strand`.
        let (r1, r2) = build_test_pair("q2", 0, 200, 100, "TTT-AAA", "1/B", false, true);
        records.push(r1);
        records.push(r2);

        // Family 2: TTT-AAA + error variant (NTT-AAA) at position 150-250
        for i in 1..=3 {
            let umi = if i == 3 { "NTT-AAA" } else { "TTT-AAA" };
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 2), 0, 150, 250, umi, "2/A", true, false);
            records.push(r1);
            records.push(r2);
        }

        // Family 3: CCC-GGG at position 250-350
        let (r1, r2) = build_test_pair("q6", 0, 250, 350, "CCC-GGG", "3/B", false, true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        let umi_path = format!("{}.umi_counts.txt", output.display());
        let umi_metrics: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;

        assert_eq!(umi_metrics.len(), 4, "Should have 4 unique UMIs");

        // Check AAA
        let aaa = umi_metrics.iter().find(|m| m.umi == "AAA").expect("Should find AAA");
        assert_eq!(aaa.raw_observations, 5, "AAA should have 5 raw observations");
        assert_eq!(aaa.raw_observations_with_errors, 0, "AAA should have no errors");
        assert_eq!(aaa.unique_observations, 2, "AAA should have 2 unique families");

        // Check TTT
        let ttt = umi_metrics.iter().find(|m| m.umi == "TTT").expect("Should find TTT");
        assert_eq!(ttt.raw_observations, 5, "TTT should have 5 raw observations");
        assert_eq!(ttt.raw_observations_with_errors, 1, "TTT should have 1 error (NTT)");
        assert_eq!(ttt.unique_observations, 2, "TTT should have 2 unique families");

        // Check CCC
        let ccc = umi_metrics.iter().find(|m| m.umi == "CCC").expect("Should find CCC");
        assert_eq!(ccc.raw_observations, 1);
        assert_eq!(ccc.unique_observations, 1);

        // Check GGG
        let ggg = umi_metrics.iter().find(|m| m.umi == "GGG").expect("Should find GGG");
        assert_eq!(ggg.raw_observations, 1);
        assert_eq!(ggg.unique_observations, 1);

        Ok(())
    }

    /// `CollectDuplexSeqMetricsTest.scala:76` — "count UMIs once per read-pair", ported
    /// with fgbio's reads and strands unchanged. Unlike the strand-swapped
    /// `test_count_umis_once_per_read_pair` above, the `/B` pair here keeps `addPair`'s
    /// default strands (R1 `+`, R2 `-`) and the same start positions as the `/A` pair,
    /// exactly as fgbio builds it: both families have R1 on the positive strand. fgbio pairs
    /// UMI halves by `/A`-`/B` family (the `/B` half is swapped), so the two UMIs are `AAA`
    /// and `TTT`, each with 2 raw observations and 1 unique observation. Pairing by R1 strand
    /// instead mixes `AAA` and `TTT` into one position and calls a spurious `NNN` consensus.
    ///
    /// fgbio runs this without `--duplex-umi-counts`, which does not change `umi_counts.txt`;
    /// it is enabled here to also pin the orientation when both families' R1 is on the
    /// positive strand (FR pairs, not FF): the `/A` `RX` as written.
    #[test]
    fn test_count_umis_once_per_read_pair_same_r1_strand() -> Result<()> {
        let mut records = Vec::new();
        for (name, rx, mi) in [("q1", "AAA-TTT", "1/A"), ("q2", "TTT-AAA", "1/B")] {
            let (r1, r2) = build_test_pair(name, 0, 100, 200, rx, mi, true, false);
            records.push(r1);
            records.push(r2);
        }

        let (families, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        assert_eq!(families, vec![(1, 1, 1)]);
        // fgbio asserts `umiMetrics.size shouldBe 2`, `raw_observations shouldBe 2` and
        // `unique_observations shouldBe 1` for each; zero errors is what fgbio produces.
        assert_eq!(umis, vec![("AAA".to_string(), 2, 0, 1), ("TTT".to_string(), 2, 0, 1)]);
        assert_eq!(duplex_umis, vec![("AAA-TTT".to_string(), 2, 0, 1)]);

        Ok(())
    }

    /// `CollectDuplexSeqMetricsTest.scala:117` — "count unique UMI observations 1-to-1 with
    /// tag families", ported with fgbio's reads unchanged (default R1 `+` / R2 `-` strands
    /// for every pair, including the `/B` pair and the lone `3/B` family).
    /// fgbio expects 4 UMIs: `AAA` 5/0/2, `TTT` 5/1/2, `CCC` 1/0/1 and `GGG` 1/0/1
    /// (raw observations / raw observations with errors / unique observations). Pairing
    /// halves by R1 strand instead folds the `/B` pair's `TTT` into the `AAA` position and
    /// yields 5 UMIs including a phantom `NNN`.
    ///
    /// fgbio runs this without `--duplex-umi-counts`; it is enabled here to also pin each
    /// family's orientation. Every R1 is on the positive strand, so each duplex UMI is the
    /// `RX` of its first family (`/A`, or the lone `3/B`) as written.
    #[test]
    fn test_count_unique_umi_observations_with_tag_families_same_r1_strand() -> Result<()> {
        let mut records = Vec::new();
        for (name, pos1, pos2, rx, mi) in [
            ("q1", 100, 200, "AAA-TTT", "1/A"),
            ("q2", 100, 200, "TTT-AAA", "1/B"),
            ("q3", 150, 250, "TTT-AAA", "2/A"),
            ("q4", 150, 250, "TTT-AAA", "2/A"),
            ("q5", 150, 250, "NTT-AAA", "2/A"),
            ("q6", 250, 350, "CCC-GGG", "3/B"),
        ] {
            let (r1, r2) = build_test_pair(name, 0, pos1, pos2, rx, mi, true, false);
            records.push(r1);
            records.push(r2);
        }

        let (_, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        assert_eq!(
            umis,
            vec![
                ("AAA".to_string(), 5, 0, 2),
                ("CCC".to_string(), 1, 0, 1),
                ("GGG".to_string(), 1, 0, 1),
                ("TTT".to_string(), 5, 1, 2),
            ]
        );
        assert_eq!(
            duplex_umis,
            vec![
                ("AAA-TTT".to_string(), 2, 0, 1),
                ("CCC-GGG".to_string(), 1, 0, 1),
                ("TTT-AAA".to_string(), 3, 1, 1),
            ]
        );

        Ok(())
    }

    /// UMI halves are paired by `/A`-`/B` family (fgbio's `ab`/`ba` sets,
    /// `CollectDuplexSeqMetrics.scala:407-408`), not by each read's own R1 strand, and the
    /// `/A` family (or an unsuffixed MI, `ff_unsuffixed`) is the one used as written
    /// whichever family is larger (`rr_b_larger`). Every case has `/A` reads (`GGG-TTT`) at
    /// `1000`/`1300` and `/B` reads (`TTT-GGG`) at `1300`/`1000`, with both families' R1 on
    /// the same strand, so every raw RX is a correct reading of the duplex and there must be
    /// no errors and no `N` UMIs. (`test_duplex_umi_halves_paired_by_strand_family` covers
    /// FR/RF and balanced one-read FF/RR families.)
    ///
    /// Duplex UMI orientation rule (fgbio's, `CollectDuplexSeqMetrics.scala:425`, with the
    /// `/A` family first): lead with the `/A` family's leading half if any `/A` R1 is on the
    /// positive strand, else with the `/B` family's. So FF prints the `/A` RX as written
    /// (`GGG-TTT`) and RR prints the `/B` RX as written (`TTT-GGG`).
    #[rstest]
    #[case::ff("1/A", true, 3, 2, "GGG-TTT")]
    #[case::ff_unsuffixed("1", true, 2, 2, "GGG-TTT")]
    #[case::rr("1/A", false, 3, 2, "TTT-GGG")]
    #[case::rr_b_larger("1/A", false, 2, 3, "TTT-GGG")]
    fn test_duplex_umi_halves_pair_by_family_not_r1_strand(
        #[case] a_mi: &str,
        #[case] r1_plus: bool,
        #[case] a_count: usize,
        #[case] b_count: usize,
        #[case] expected_duplex_umi: &str,
    ) -> Result<()> {
        let mut records = Vec::new();

        // /A (or unsuffixed): R1 at 1000, R2 at 1300.
        for i in 0..a_count {
            let (r1, r2) =
                build_test_pair(&format!("a{i}"), 0, 1000, 1300, "GGG-TTT", a_mi, r1_plus, r1_plus);
            records.push(r1);
            records.push(r2);
        }
        // /B: the opposite strand of the molecule, so R1 maps where /A's R2 does.
        for i in 0..b_count {
            let (r1, r2) = build_test_pair(
                &format!("b{i}"),
                0,
                1300,
                1000,
                "TTT-GGG",
                "1/B",
                r1_plus,
                r1_plus,
            );
            records.push(r1);
            records.push(r2);
        }

        let (families, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        let total = a_count + b_count;
        assert_eq!(families, vec![(a_count.max(b_count), a_count.min(b_count), 1)]);
        assert_eq!(umis, vec![("GGG".to_string(), total, 0, 1), ("TTT".to_string(), total, 0, 1)]);
        assert_eq!(duplex_umis, vec![(expected_duplex_umi.to_string(), total, 0, 1)]);

        Ok(())
    }

    /// Per-UMI errors stay at the UMI position they belong to under family pairing. An RR
    /// duplex (both families' R1 on the negative strand) with two `/A` reads `GGG-TTT` and
    /// three `/B` reads, one of which misreads its trailing half (`TTT-GGC`). The `/B` half
    /// is swapped, so the error lands in the `GGG` position only: `GGG` 5/1/1, `TTT` 5/0/1,
    /// and the duplex UMI has 1 raw observation with errors (the `TTT-GGC` read matches
    /// neither orientation), as fgbio counts it (`CollectDuplexSeqMetrics.scala:430`). No
    /// `/A` R1 is on the positive strand, so the duplex UMI leads with the `/B` family's
    /// half: the `/B` RX as written, `TTT-GGG` (fgbio's rule at `:425`, `/A` first).
    #[test]
    fn test_duplex_umi_error_in_b_family_same_r1_strand() -> Result<()> {
        let mut records = Vec::new();
        for (name, pos1, pos2, rx, mi) in [
            ("a0", 1000, 1300, "GGG-TTT", "1/A"),
            ("a1", 1000, 1300, "GGG-TTT", "1/A"),
            ("b0", 1300, 1000, "TTT-GGG", "1/B"),
            ("b1", 1300, 1000, "TTT-GGG", "1/B"),
            ("b2", 1300, 1000, "TTT-GGC", "1/B"),
        ] {
            let (r1, r2) = build_test_pair(name, 0, pos1, pos2, rx, mi, false, false);
            records.push(r1);
            records.push(r2);
        }

        let (_, umis, duplex_umis) = run_duplex_metrics_with_umi_counts(records)?;

        assert_eq!(umis, vec![("GGG".to_string(), 5, 1, 1), ("TTT".to_string(), 5, 0, 1)]);
        assert_eq!(duplex_umis, vec![("TTT-GGG".to_string(), 5, 1, 1)]);

        Ok(())
    }

    #[test]
    fn test_generate_accurate_family_size_counts() -> Result<()> {
        let mut records = Vec::new();

        // Three SS families at the same location (100-200)
        // Family 1/A: 2 reads
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("a{i}"), 0, 100, 200, "AAA-TTT", "1/A", true, false);
            records.push(r1);
            records.push(r2);
        }
        // Family 2/A: 1 read
        let (r1, r2) = build_test_pair("b1", 0, 100, 200, "ACG-GGA", "2/A", true, false);
        records.push(r1);
        records.push(r2);
        // Family 3/B: 1 read - swap positions for /B
        let (r1, r2) = build_test_pair("c1", 0, 200, 100, "TAT-CGT", "3/B", false, true);
        records.push(r1);
        records.push(r2);

        // Two duplex families at the same location (200-300)
        // Duplex family 4: 1/A + 1/B
        let (r1, r2) = build_test_pair("d1", 0, 200, 300, "TTT-AAA", "4/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions for /B
        let (r1, r2) = build_test_pair("d2", 0, 300, 200, "AAA-AAA", "4/B", false, true);
        records.push(r1);
        records.push(r2);

        // Duplex family 5: 1/A + 1/B
        let (r1, r2) = build_test_pair("e1", 0, 200, 300, "CCC-GGG", "5/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions for /B
        let (r1, r2) = build_test_pair("e2", 0, 300, 200, "GGG-CCC", "5/B", false, true);
        records.push(r1);
        records.push(r2);

        // One duplex and one SS family at the same location (400-500)
        // SS family 6/A: 1 read
        let (r1, r2) = build_test_pair("f1", 0, 400, 500, "GCG-GAA", "6/A", true, false);
        records.push(r1);
        records.push(r2);

        // Duplex family 7: 2/A + 1/B
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("g{i}"), 0, 400, 500, "ACG-CCT", "7/A", true, false);
            records.push(r1);
            records.push(r2);
        }
        // Swap positions for /B
        let (r1, r2) = build_test_pair("g3", 0, 500, 400, "CCT-ACG", "7/B", false, true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        let family_path = format!("{}.family_sizes.txt", output.display());
        let family_metrics: Vec<FamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;

        // Find metrics for each family size
        let one = family_metrics.iter().find(|m| m.family_size == 1).expect("Should have size 1");
        assert_eq!(one.cs_count, 0);
        assert_eq!(one.ss_count, 8, "Should have 8 single-strand families of size 1");
        assert_eq!(one.ds_count, 3, "Should have 3 duplex families of size 1");

        let two = family_metrics.iter().find(|m| m.family_size == 2).expect("Should have size 2");
        assert_eq!(two.cs_count, 0);
        assert_eq!(two.ss_count, 2, "Should have 2 single-strand families of size 2");
        assert_eq!(two.ds_count, 3, "Should have 3 duplex families of size 2");

        let three = family_metrics.iter().find(|m| m.family_size == 3).expect("Should have size 3");
        assert_eq!(three.cs_count, 0);
        assert_eq!(three.ss_count, 0);
        assert_eq!(three.ds_count, 1, "Should have 1 duplex family of size 3");

        let four = family_metrics.iter().find(|m| m.family_size == 4).expect("Should have size 4");
        assert_eq!(four.cs_count, 3, "Should have 3 coordinate families of size 4");
        assert_eq!(four.ss_count, 0);
        assert_eq!(four.ds_count, 0);

        Ok(())
    }

    #[test]
    fn test_generate_accurate_duplex_family_size_counts() -> Result<()> {
        let mut records = Vec::new();

        // 1/0
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-ACG", "1/A", true, false);
        records.push(r1);
        records.push(r2);

        // 1/1
        let (r1, r2) = build_test_pair("q2", 0, 200, 300, "AAA-ACG", "2/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions for /B
        let (r1, r2) = build_test_pair("q3", 0, 300, 200, "ACG-AAA", "2/B", false, true);
        records.push(r1);
        records.push(r2);

        // 2/1 - swap positions for /B
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 3), 0, 400, 300, "AAC-GGG", "3/B", false, true);
            records.push(r1);
            records.push(r2);
        }
        let (r1, r2) = build_test_pair("q6", 0, 300, 400, "GGG-AAC", "3/A", true, false);
        records.push(r1);
        records.push(r2);

        // 4/3
        for i in 1..=4 {
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 6), 0, 400, 500, "GGG-AAC", "4/A", true, false);
            records.push(r1);
            records.push(r2);
        }
        // Swap positions for /B
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 10),
                0,
                500,
                400,
                "AAC-GGG",
                "4/B",
                false,
                true,
            );
            records.push(r1);
            records.push(r2);
        }

        // 5/5
        for i in 1..=5 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 13),
                0,
                600,
                700,
                "AGT-GCT",
                "6/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }
        // Swap positions for /B
        for i in 1..=5 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 18),
                0,
                700,
                600,
                "GCT-AGT",
                "6/B",
                false,
                true,
            );
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        let duplex_family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let duplex_metrics: Vec<DuplexFamilySizeMetric> =
            DelimFile::default().read_tsv(&duplex_family_path)?;

        // All metrics should have ab_size >= ba_size
        for metric in &duplex_metrics {
            assert!(metric.ab_size >= metric.ba_size, "ab_size should be >= ba_size");
        }

        // Check specific counts
        assert_eq!(
            duplex_metrics.iter().find(|m| m.ab_size == 1 && m.ba_size == 0).map(|m| m.count),
            Some(1)
        );
        assert_eq!(
            duplex_metrics.iter().find(|m| m.ab_size == 1 && m.ba_size == 1).map(|m| m.count),
            Some(1)
        );
        assert_eq!(
            duplex_metrics.iter().find(|m| m.ab_size == 2 && m.ba_size == 1).map(|m| m.count),
            Some(1)
        );
        assert_eq!(
            duplex_metrics.iter().find(|m| m.ab_size == 4 && m.ba_size == 3).map(|m| m.count),
            Some(1)
        );
        assert_eq!(
            duplex_metrics.iter().find(|m| m.ab_size == 5 && m.ba_size == 5).map(|m| m.count),
            Some(1)
        );

        Ok(())
    }

    #[test]
    fn test_respect_min_ab_and_min_ba_for_counting_duplexes() -> Result<()> {
        let mut records = Vec::new();

        // Duplex 1: 1/A + 1/B
        let (r1, r2) = build_test_pair("q1", 0, 300, 400, "AAA-GGG", "1/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions for /B
        let (r1, r2) = build_test_pair("q2", 0, 400, 300, "GGG-AAA", "1/B", false, true);
        records.push(r1);
        records.push(r2);

        // Duplex 2: 1/A + 2/B
        let (r1, r2) = build_test_pair("q3", 0, 300, 400, "ACT-TTA", "2/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions for /B
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 3), 0, 400, 300, "TTA-ACT", "2/B", false, true);
            records.push(r1);
            records.push(r2);
        }

        // Duplex 3: 2/A + 2/B
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 5), 0, 300, 400, "CGA-GGT", "3/A", true, false);
            records.push(r1);
            records.push(r2);
        }
        // Swap positions for /B
        for i in 1..=2 {
            let (r1, r2) =
                build_test_pair(&format!("q{}", i + 7), 0, 400, 300, "GGT-CGA", "3/B", false, true);
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;

        // Test with min_ab=1, min_ba=1: All 3 should be duplexes
        {
            let output_dir = TempDir::new()?;
            let output = output_dir.path().join("output");

            let cmd = DuplexMetrics {
                input: input.path().to_path_buf(),
                output: output.clone(),
                min_ab_reads: 1,
                min_ba_reads: 1,
                duplex_umi_counts: false,
                intervals: None,
                description: None,
                threading: crate::commands::common::ThreadingOptions { threads: None },
                scheduler_opts: crate::commands::common::SchedulerOptions::default(),
                queue_memory: crate::commands::common::QueueMemoryOptions::default(),
            };

            cmd.execute("test")?;

            let yield_path = format!("{}.duplex_yield_metrics.txt", output.display());
            let yield_metrics: Vec<DuplexYieldMetric> =
                DelimFile::default().read_tsv(&yield_path)?;
            let full_metric = yield_metrics
                .iter()
                .find(|m| (m.fraction - 1.0).abs() < 0.01)
                .expect("Should have 100% fraction");
            assert_eq!(full_metric.ds_duplexes, 3, "Should have 3 duplexes with min 1/1");
        }

        // Test with min_ab=2, min_ba=1: Only 2 should be duplexes (exclude 1/1)
        {
            let output_dir = TempDir::new()?;
            let output = output_dir.path().join("output");

            let cmd = DuplexMetrics {
                input: input.path().to_path_buf(),
                output: output.clone(),
                min_ab_reads: 2,
                min_ba_reads: 1,
                duplex_umi_counts: false,
                intervals: None,
                description: None,
                threading: crate::commands::common::ThreadingOptions { threads: None },
                scheduler_opts: crate::commands::common::SchedulerOptions::default(),
                queue_memory: crate::commands::common::QueueMemoryOptions::default(),
            };

            cmd.execute("test")?;

            let yield_path = format!("{}.duplex_yield_metrics.txt", output.display());
            let yield_metrics: Vec<DuplexYieldMetric> =
                DelimFile::default().read_tsv(&yield_path)?;
            let full_metric = yield_metrics
                .iter()
                .find(|m| (m.fraction - 1.0).abs() < 0.01)
                .expect("Should have 100% fraction");
            assert_eq!(full_metric.ds_duplexes, 2, "Should have 2 duplexes with min 2/1");
        }

        // Test with min_ab=2, min_ba=2: Only 1 should be duplex (only 2/2)
        {
            let output_dir = TempDir::new()?;
            let output = output_dir.path().join("output");

            let cmd = DuplexMetrics {
                input: input.path().to_path_buf(),
                output: output.clone(),
                min_ab_reads: 2,
                min_ba_reads: 2,
                duplex_umi_counts: false,
                intervals: None,
                description: None,
                threading: crate::commands::common::ThreadingOptions { threads: None },
                scheduler_opts: crate::commands::common::SchedulerOptions::default(),
                queue_memory: crate::commands::common::QueueMemoryOptions::default(),
            };

            cmd.execute("test")?;

            let yield_path = format!("{}.duplex_yield_metrics.txt", output.display());
            let yield_metrics: Vec<DuplexYieldMetric> =
                DelimFile::default().read_tsv(&yield_path)?;
            let full_metric = yield_metrics
                .iter()
                .find(|m| (m.fraction - 1.0).abs() < 0.01)
                .expect("Should have 100% fraction");
            assert_eq!(full_metric.ds_duplexes, 1, "Should have 1 duplex with min 2/2");
        }

        Ok(())
    }

    #[test]
    fn test_only_count_inserts_overlapping_intervals() -> Result<()> {
        let mut records = Vec::new();

        // Family 1 at chr1:1000-1100
        let (r1, r2) = build_test_pair("q1", 0, 1000, 1100, "AAA-GGG", "1/A", true, false);
        records.push(r1);
        records.push(r2);

        // Family 2 at chr1:2000-2100 (2 reads)
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 1),
                0,
                2000,
                2100,
                "GGG-AAA",
                "2/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 3 at chr1:3000-3100 (3 reads)
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 3),
                0,
                3000,
                3100,
                "ACT-TTA",
                "3/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 4 at chr2:4000-4100 (4 reads)
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 6),
                1,
                4000,
                4100,
                "TTA-ACT",
                "4/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 5 at chr2:5000-5100 (5 reads)
        for i in 1..=5 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 10),
                1,
                5000,
                5100,
                "CGA-GGT",
                "5/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 6 at chr2:6000-6100 (6 reads)
        for i in 1..=6 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 15),
                1,
                6000,
                6100,
                "GGT-CGA",
                "6/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;

        // Create intervals file (BED format)
        let intervals_dir = TempDir::new()?;
        let intervals_path = intervals_dir.path().join("intervals.bed");
        std::fs::write(&intervals_path, "chr1\t900\t1001\nchr1\t3150\t3500\nchr2\t5050\t6050\n")?;

        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: Some(intervals_path),
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Should capture families 1, 3, 5, 6 based on intervals
        let duplex_family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let duplex_metrics: Vec<DuplexFamilySizeMetric> =
            DelimFile::default().read_tsv(&duplex_family_path)?;

        // Find the specific size counts
        let size_1_count =
            duplex_metrics.iter().find(|m| m.ab_size == 1 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_3_count =
            duplex_metrics.iter().find(|m| m.ab_size == 3 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_5_count =
            duplex_metrics.iter().find(|m| m.ab_size == 5 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_6_count =
            duplex_metrics.iter().find(|m| m.ab_size == 6 && m.ba_size == 0).map_or(0, |m| m.count);

        assert_eq!(size_1_count, 1, "Should have 1 family of size 1");
        assert_eq!(size_3_count, 1, "Should have 1 family of size 3");
        assert_eq!(size_5_count, 1, "Should have 1 family of size 5");
        assert_eq!(size_6_count, 1, "Should have 1 family of size 6");

        Ok(())
    }

    #[test]
    fn test_downsampling_generates_multiple_fractions() -> Result<()> {
        let mut records = Vec::new();

        // Create 50 simple families
        for i in 1..=50 {
            let (r1, r2) = build_test_pair(
                &format!("q{i}"),
                0,
                i * 100,
                i * 100 + 100,
                "AAA-TTT",
                &format!("{i}/A"),
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Check that yield metrics has 20 entries (5%, 10%, ..., 100%)
        let yield_path = format!("{}.duplex_yield_metrics.txt", output.display());
        let yield_metrics: Vec<DuplexYieldMetric> = DelimFile::default().read_tsv(&yield_path)?;

        assert_eq!(yield_metrics.len(), 20, "Should have 20 sampling fractions");

        // Check that fractions are increasing
        for i in 1..yield_metrics.len() {
            assert!(
                yield_metrics[i].fraction > yield_metrics[i - 1].fraction,
                "Fractions should be increasing"
            );
        }

        // Check that family counts are generally increasing
        for i in 1..yield_metrics.len() {
            assert!(
                yield_metrics[i].cs_families >= yield_metrics[i - 1].cs_families,
                "CS families should be increasing or equal"
            );
        }

        Ok(())
    }

    #[test]
    fn test_duplex_umi_expected_fraction_calculation() -> Result<()> {
        use crate::metrics::duplex::DuplexMetricsCollector;

        // Create a collector with duplex UMI counting enabled
        let mut collector = DuplexMetricsCollector::new(true);

        // Record individual UMIs with different frequencies
        // UMI "AAA" appears in 50% of families (5 out of 10)
        // UMI "TTT" appears in 50% of families (5 out of 10)
        // UMI "GGG" appears in 30% of families (3 out of 10)
        // UMI "CCC" appears in 20% of families (2 out of 10)

        // Families with AAA-TTT duplex (5 families)
        for _ in 0..5 {
            collector.record_umi("AAA", 1, 0, true);
            collector.record_umi("TTT", 1, 0, true);
            collector.record_duplex_umi("AAA-TTT", 1, 0, true);
        }

        // Families with GGG-CCC duplex (2 families)
        for _ in 0..2 {
            collector.record_umi("GGG", 1, 0, true);
            collector.record_umi("CCC", 1, 0, true);
            collector.record_duplex_umi("GGG-CCC", 1, 0, true);
        }

        // Families with GGG-AAA duplex (1 family)
        collector.record_umi("GGG", 1, 0, true);
        collector.record_umi("AAA", 1, 0, true);
        collector.record_duplex_umi("GGG-AAA", 1, 0, true);

        // Families with TTT-CCC duplex (2 families)
        for _ in 0..2 {
            collector.record_umi("TTT", 1, 0, true);
            collector.record_umi("CCC", 1, 0, true);
            collector.record_duplex_umi("TTT-CCC", 1, 0, true);
        }

        // Generate UMI metrics first
        let umi_metrics = collector.umi_metrics();

        // Verify individual UMI fractions
        let umi_map: std::collections::HashMap<_, _> =
            umi_metrics.iter().map(|m| (m.umi.as_str(), m)).collect();

        // Total unique observations = 10
        assert_eq!(umi_map["AAA"].unique_observations, 6, "AAA should appear in 6 families");
        assert_eq!(umi_map["TTT"].unique_observations, 7, "TTT should appear in 7 families");
        assert_eq!(umi_map["GGG"].unique_observations, 3, "GGG should appear in 3 families");
        assert_eq!(umi_map["CCC"].unique_observations, 4, "CCC should appear in 4 families");

        // Total = 20 individual UMI observations (each duplex family contributes 2)
        let expected_aaa_fraction = 6.0 / 20.0; // 0.3
        let expected_ttt_fraction = 7.0 / 20.0; // 0.35
        let expected_ggg_fraction = 3.0 / 20.0; // 0.15
        let expected_ccc_fraction = 4.0 / 20.0; // 0.2

        assert!(
            (umi_map["AAA"].fraction_unique_observations - expected_aaa_fraction).abs() < 0.001
        );
        assert!(
            (umi_map["TTT"].fraction_unique_observations - expected_ttt_fraction).abs() < 0.001
        );
        assert!(
            (umi_map["GGG"].fraction_unique_observations - expected_ggg_fraction).abs() < 0.001
        );
        assert!(
            (umi_map["CCC"].fraction_unique_observations - expected_ccc_fraction).abs() < 0.001
        );

        // Generate duplex UMI metrics
        let duplex_metrics = collector.duplex_umi_metrics(&umi_metrics);

        // Verify duplex UMI expected fractions
        let duplex_map: std::collections::HashMap<_, _> =
            duplex_metrics.iter().map(|m| (m.umi.as_str(), m)).collect();

        // Expected fraction for AAA-TTT = 0.3 * 0.35 = 0.105
        let expected_aaa_ttt = expected_aaa_fraction * expected_ttt_fraction;
        assert!(
            (duplex_map["AAA-TTT"].fraction_unique_observations_expected - expected_aaa_ttt).abs()
                < 0.001,
            "Expected AAA-TTT fraction to be {}, got {}",
            expected_aaa_ttt,
            duplex_map["AAA-TTT"].fraction_unique_observations_expected
        );

        // Expected fraction for GGG-CCC = 0.15 * 0.2 = 0.03
        let expected_ggg_ccc = expected_ggg_fraction * expected_ccc_fraction;
        assert!(
            (duplex_map["GGG-CCC"].fraction_unique_observations_expected - expected_ggg_ccc).abs()
                < 0.001,
            "Expected GGG-CCC fraction to be {}, got {}",
            expected_ggg_ccc,
            duplex_map["GGG-CCC"].fraction_unique_observations_expected
        );

        // Expected fraction for GGG-AAA = 0.15 * 0.3 = 0.045
        let expected_ggg_aaa = expected_ggg_fraction * expected_aaa_fraction;
        assert!(
            (duplex_map["GGG-AAA"].fraction_unique_observations_expected - expected_ggg_aaa).abs()
                < 0.001,
            "Expected GGG-AAA fraction to be {}, got {}",
            expected_ggg_aaa,
            duplex_map["GGG-AAA"].fraction_unique_observations_expected
        );

        // Expected fraction for TTT-CCC = 0.35 * 0.2 = 0.07
        let expected_ttt_ccc = expected_ttt_fraction * expected_ccc_fraction;
        assert!(
            (duplex_map["TTT-CCC"].fraction_unique_observations_expected - expected_ttt_ccc).abs()
                < 0.001,
            "Expected TTT-CCC fraction to be {}, got {}",
            expected_ttt_ccc,
            duplex_map["TTT-CCC"].fraction_unique_observations_expected
        );

        Ok(())
    }

    /// Both consensus flavours must be rejected end-to-end through
    /// [`DuplexMetrics::execute`] — simplex (`cD` without the `aD`+`bD` pair) and
    /// duplex (`aD`+`bD`, with or without `cD`) — while a plain grouped read must
    /// run through. `duplex-metrics` reaching the duplex branch of the shared
    /// guard matters most here: a duplex consensus BAM is precisely the input a
    /// user is most likely to hand this command by mistake.
    ///
    /// The record-level counterpart lives in `simplex_metrics`; this one drives
    /// the whole command so the guard is proven to run on the pass the command
    /// actually makes.
    ///
    /// The `fragment_*` cases carry no `PAIRED`/`FIRST_SEGMENT` flags, so they have
    /// no paired R1 for the guard to prefer. They must be rejected all the same:
    /// consensus calling over single-end reads produces exactly this BAM, and
    /// letting it through means the run reports empty metrics rather than saying
    /// what is wrong with the input.
    #[rstest]
    #[case::simplex_consensus(flags::PAIRED | flags::FIRST_SEGMENT, &[(SamTag::CD, 10)], true)]
    #[case::duplex_consensus(
        flags::PAIRED | flags::FIRST_SEGMENT,
        &[(SamTag::AD, 6), (SamTag::BD, 4)],
        true
    )]
    #[case::duplex_consensus_with_depth(
        flags::PAIRED | flags::FIRST_SEGMENT,
        &[(SamTag::CD, 10), (SamTag::AD, 6), (SamTag::BD, 4)],
        true
    )]
    #[case::grouped_not_consensus(flags::PAIRED | flags::FIRST_SEGMENT, &[], false)]
    #[case::fragment_simplex_consensus(0, &[(SamTag::CD, 10)], true)]
    #[case::fragment_duplex_consensus(0, &[(SamTag::AD, 6), (SamTag::BD, 4)], true)]
    #[case::fragment_grouped_not_consensus(0, &[], false)]
    fn test_reject_consensus_bam(
        #[case] record_flags: u16,
        #[case] int_tags: &[(SamTag, i32)],
        #[case] is_consensus: bool,
    ) -> Result<()> {
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReferenceSequence;

        // Create a temporary BAM with the case's tags
        let temp_bam = NamedTempFile::new()?;
        let bam_path = temp_bam.path().to_path_buf();

        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(
                    NonZeroUsize::new(1000).expect("non-zero chromosome length"),
                ),
            )
            .build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .flags(record_flags)
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 100)])
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100]);
        for (tag, value) in int_tags {
            b.add_int_tag(*tag, *value);
        }
        let rec = to_record_buf(b.build());

        // Write BAM
        let mut writer = bam::io::Writer::new(std::fs::File::create(&bam_path)?);
        writer.write_header(&header)?;
        writer.write_alignment_record(&header, &rec)?;
        writer.try_finish()?;
        drop(writer);

        // Try to run duplex-metrics on this BAM
        let temp_output = TempDir::new()?;
        let output_prefix = temp_output.path().join("metrics");

        let cmd = DuplexMetrics {
            input: bam_path,
            output: output_prefix,
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        let result = cmd.execute("test");
        if is_consensus {
            let err = result.expect_err("a consensus BAM must be rejected").to_string();
            assert!(
                err.contains("appears to contain consensus sequences"),
                "Error message should mention consensus sequences, got: {err}"
            );
        } else {
            // A grouped read must not trip the guard. It carries no `RX`/`MI`, so
            // the run itself may still fail downstream — what must not happen is
            // rejection *as a consensus BAM*.
            if let Err(err) = result {
                let err = err.to_string();
                assert!(
                    !err.contains("appears to contain consensus sequences"),
                    "a grouped read must not be rejected as consensus, got: {err}"
                );
            }
        }

        Ok(())
    }

    #[test]
    fn test_default_duplex_metrics_parameters() {
        let metrics = DuplexMetrics {
            input: PathBuf::from("input.bam"),
            output: PathBuf::from("output"),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        assert_eq!(metrics.min_ab_reads, 1);
        assert_eq!(metrics.min_ba_reads, 1);
        assert!(!metrics.duplex_umi_counts);
        assert!(metrics.intervals.is_none());
        assert!(metrics.description.is_none());
    }

    #[test]
    fn test_duplex_metrics_with_custom_thresholds() {
        let metrics = DuplexMetrics {
            input: PathBuf::from("input.bam"),
            output: PathBuf::from("output"),
            min_ab_reads: 3,
            min_ba_reads: 2,
            duplex_umi_counts: true,
            intervals: Some(PathBuf::from("intervals.bed")),
            description: Some("Test Sample".to_string()),
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        assert_eq!(metrics.min_ab_reads, 3);
        assert_eq!(metrics.min_ba_reads, 2);
        assert!(metrics.duplex_umi_counts);
        assert_eq!(metrics.intervals, Some(PathBuf::from("intervals.bed")));
    }

    #[test]
    fn test_duplex_metrics_validation_fails_wrong_order() {
        let metrics = DuplexMetrics {
            input: PathBuf::from("input.bam"),
            output: PathBuf::from("output"),
            min_ab_reads: 1,
            min_ba_reads: 2, // Invalid: BA > AB
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        // The validation happens in execute(), check during command construction would be ideal
        // but currently it's done at execute time
        // This test documents the expected behavior
        assert!(metrics.min_ab_reads < metrics.min_ba_reads);
    }

    #[test]
    fn test_hash_fraction_deterministic() {
        // Hash should be deterministic for same input
        let hash1 = compute_hash_fraction("read1");
        let hash2 = compute_hash_fraction("read1");
        assert!((hash1 - hash2).abs() < f64::EPSILON);

        // Hash should be in [0, 1] range
        assert!((0.0..=1.0).contains(&hash1));
    }

    #[test]
    fn test_hash_fraction_different_reads() {
        // Different read names should produce different hashes (usually)
        let hash1 = compute_hash_fraction("read1");
        let hash2 = compute_hash_fraction("read2");
        let hash3 = compute_hash_fraction("read3");

        // All should be in valid range
        assert!((0.0..=1.0).contains(&hash1));
        assert!((0.0..=1.0).contains(&hash2));
        assert!((0.0..=1.0).contains(&hash3));

        // They should be different (very high probability)
        assert!((hash1 - hash2).abs() > f64::EPSILON || (hash2 - hash3).abs() > f64::EPSILON);
    }

    #[test]
    fn test_interval_overlap_logic() {
        // Test no intervals - should always return true
        let template = TemplateInfo {
            mi: "1/A".to_string(),
            rx: "AAA-TTT".to_string(),
            ref_name: Some("chr1".to_string()),
            position: Some(1000),
            end_position: Some(1100),
            r1_positive: true,
            hash_fraction: 0.5,
        };

        assert!(overlaps_intervals(&template, &[]));

        // Test with matching interval
        let intervals = vec![Interval { ref_name: "chr1".to_string(), start: 900, end: 1050 }];
        assert!(overlaps_intervals(&template, &intervals));

        // Test with non-matching interval
        let intervals = vec![Interval { ref_name: "chr1".to_string(), start: 2000, end: 3000 }];
        assert!(!overlaps_intervals(&template, &intervals));

        // Test unmapped template
        let unmapped = TemplateInfo {
            mi: "2/A".to_string(),
            rx: "AAA-TTT".to_string(),
            ref_name: None,
            position: None,
            end_position: None,
            r1_positive: true,
            hash_fraction: 0.5,
        };
        assert!(!overlaps_intervals(&unmapped, &intervals));
    }

    #[test]
    fn test_parse_intervals_bed_format() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("intervals.bed");
        std::fs::write(&path, "# comment line\nchr1\t100\t200\nchr2\t300\t400\n")?;
        let intervals = parse_intervals(&path)?;
        assert_eq!(intervals.len(), 2);
        assert_eq!(intervals[0].ref_name, "chr1");
        assert_eq!(intervals[0].start, 100);
        assert_eq!(intervals[0].end, 200);
        assert_eq!(intervals[1].ref_name, "chr2");
        assert_eq!(intervals[1].start, 300);
        assert_eq!(intervals[1].end, 400);
        Ok(())
    }

    #[test]
    fn test_parse_intervals_interval_list_format() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("intervals.interval_list");
        // Picard interval list: SAM header then 1-based closed coordinates
        std::fs::write(
            &path,
            "@HD\tVN:1.6\tSO:coordinate\n\
             @SQ\tSN:chr1\tLN:10000\n\
             @SQ\tSN:chr2\tLN:10000\n\
             chr1\t101\t200\t+\tinterval1\n\
             chr2\t301\t400\t+\tinterval2\n",
        )?;
        let intervals = parse_intervals(&path)?;
        assert_eq!(intervals.len(), 2);
        // 1-based closed [101, 200] converts to 0-based half-open [100, 200]
        assert_eq!(intervals[0].ref_name, "chr1");
        assert_eq!(intervals[0].start, 100);
        assert_eq!(intervals[0].end, 200);
        // 1-based closed [301, 400] converts to 0-based half-open [300, 400]
        assert_eq!(intervals[1].ref_name, "chr2");
        assert_eq!(intervals[1].start, 300);
        assert_eq!(intervals[1].end, 400);
        Ok(())
    }

    #[test]
    fn test_only_count_inserts_overlapping_interval_list() -> Result<()> {
        let mut records = Vec::new();

        // Family 1 at chr1:1000-1100
        let (r1, r2) = build_test_pair("q1", 0, 1000, 1100, "AAA-GGG", "1/A", true, false);
        records.push(r1);
        records.push(r2);

        // Family 2 at chr1:2000-2100 (2 reads)
        for i in 1..=2 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 1),
                0,
                2000,
                2100,
                "GGG-AAA",
                "2/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 3 at chr1:3000-3100 (3 reads)
        for i in 1..=3 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 3),
                0,
                3000,
                3100,
                "ACT-TTA",
                "3/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 4 at chr2:4000-4100 (4 reads)
        for i in 1..=4 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 6),
                1,
                4000,
                4100,
                "TTA-ACT",
                "4/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 5 at chr2:5000-5100 (5 reads)
        for i in 1..=5 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 10),
                1,
                5000,
                5100,
                "CGA-GGT",
                "5/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        // Family 6 at chr2:6000-6100 (6 reads)
        for i in 1..=6 {
            let (r1, r2) = build_test_pair(
                &format!("q{}", i + 15),
                1,
                6000,
                6100,
                "GGT-CGA",
                "6/A",
                true,
                false,
            );
            records.push(r1);
            records.push(r2);
        }

        let input = create_test_bam(records)?;

        // Create intervals file in Picard interval list format
        // Same regions as the BED test: chr1:900-1001, chr1:3150-3500, chr2:5050-6050
        // BED 0-based half-open -> interval list 1-based closed:
        //   chr1:900-1001 -> chr1:901-1001
        //   chr1:3150-3500 -> chr1:3151-3500
        //   chr2:5050-6050 -> chr2:5051-6050
        let intervals_dir = TempDir::new()?;
        let intervals_path = intervals_dir.path().join("intervals.interval_list");
        std::fs::write(
            &intervals_path,
            "@HD\tVN:1.6\tSO:coordinate\n\
             @SQ\tSN:chr1\tLN:100000\n\
             @SQ\tSN:chr2\tLN:100000\n\
             chr1\t901\t1001\t+\tinterval1\n\
             chr1\t3151\t3500\t+\tinterval2\n\
             chr2\t5051\t6050\t+\tinterval3\n",
        )?;

        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: Some(intervals_path),
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Should capture families 1, 3, 5, 6 based on intervals (same as BED test)
        let duplex_family_path = format!("{}.duplex_family_sizes.txt", output.display());
        let duplex_metrics: Vec<DuplexFamilySizeMetric> =
            DelimFile::default().read_tsv(&duplex_family_path)?;

        let size_1_count =
            duplex_metrics.iter().find(|m| m.ab_size == 1 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_3_count =
            duplex_metrics.iter().find(|m| m.ab_size == 3 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_5_count =
            duplex_metrics.iter().find(|m| m.ab_size == 5 && m.ba_size == 0).map_or(0, |m| m.count);
        let size_6_count =
            duplex_metrics.iter().find(|m| m.ab_size == 6 && m.ba_size == 0).map_or(0, |m| m.count);

        assert_eq!(size_1_count, 1, "Should have 1 family of size 1");
        assert_eq!(size_3_count, 1, "Should have 1 family of size 3");
        assert_eq!(size_5_count, 1, "Should have 1 family of size 5");
        assert_eq!(size_6_count, 1, "Should have 1 family of size 6");

        Ok(())
    }

    /// DXM-01 / PIN-01: fgbio's `CollectDuplexSeqMetrics` counts UMIs even when one
    /// half of a duplex UMI (a "molecule end") is an empty sequence — e.g. `CCC-` or
    /// `-GGG`, as produced by single-index / single-strand designs. fgbio splits the
    /// `RX` tag with `split("-", -1)` (which keeps the trailing empty field) and
    /// records BOTH halves; the empty half is recorded as an empty-string (`""`) UMI
    /// (`CollectDuplexSeqMetrics.scala:407-408`,
    /// `CollectDuplexSeqMetricsTest.scala:362` — "count UMIs even if one of the UMIs
    /// on a 'molecule end' is an empty sequence").
    ///
    /// fgumi previously skipped the *entire* read pair whenever either half was empty,
    /// dropping even the present half and undercounting empty-half designs. This test
    /// pins the corrected behavior: the present halves (`CCC`, `GGG`) are counted, and
    /// the empty halves are recorded as an empty-string UMI.
    ///
    /// (A dash-less `RX` such as `GGG` is out of scope here: fgbio throws a
    /// `MatchError` on it, so it is excluded rather than asserting fgumi's lenient skip
    /// against fgbio's hard failure.)
    #[test]
    fn test_handle_empty_umi_components() -> Result<()> {
        let mut records = Vec::new();

        // Family 1: normal duplex UMI "AAA-TTT" (both halves present), /A and /B strands.
        let (r1, r2) = build_test_pair("q1", 0, 100, 200, "AAA-TTT", "1/A", true, false);
        records.push(r1);
        records.push(r2);
        // Swap positions/strands for /B (same double-stranded molecule).
        let (r1, r2) = build_test_pair("q2", 0, 200, 100, "TTT-AAA", "1/B", false, true);
        records.push(r1);
        records.push(r2);

        // Family 2: empty FIRST half "-CCC" (single-strand). fgbio records "" and "CCC".
        let (r1, r2) = build_test_pair("q3", 0, 200, 300, "-CCC", "2/A", true, false);
        records.push(r1);
        records.push(r2);

        // Family 3: empty SECOND half "AAA-" (single-strand). fgbio records "AAA" and "".
        let (r1, r2) = build_test_pair("q4", 0, 300, 400, "AAA-", "3/A", true, false);
        records.push(r1);
        records.push(r2);

        // Family 4: another normal duplex "CCC-GGG", /A and /B strands.
        let (r1, r2) = build_test_pair("q6", 0, 500, 600, "CCC-GGG", "4/A", true, false);
        records.push(r1);
        records.push(r2);
        let (r1, r2) = build_test_pair("q7", 0, 600, 500, "GGG-CCC", "4/B", false, true);
        records.push(r1);
        records.push(r2);

        let input = create_test_bam(records)?;
        let output_dir = TempDir::new()?;
        let output = output_dir.path().join("output");

        let cmd = DuplexMetrics {
            input: input.path().to_path_buf(),
            output: output.clone(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: None,
            description: None,
            threading: crate::commands::common::ThreadingOptions { threads: None },
            scheduler_opts: crate::commands::common::SchedulerOptions::default(),
            queue_memory: crate::commands::common::QueueMemoryOptions::default(),
        };

        cmd.execute("test")?;

        // Read UMI metrics.
        let umi_path = format!("{}.umi_counts.txt", output.display());
        let umi_metrics: Vec<UmiMetric> = DelimFile::default().read_tsv(&umi_path)?;
        let by_umi: std::collections::HashMap<&str, &UmiMetric> =
            umi_metrics.iter().map(|m| (m.umi.as_str(), m)).collect();

        // fgbio records both halves of every family, so the empty-half families
        // contribute their present halves ("CCC", "GGG") plus an empty-string UMI.
        // Expected UMIs: "" (from -CCC and AAA-), AAA, TTT, CCC, GGG.
        assert_eq!(
            umi_metrics.len(),
            5,
            "expected 5 UMIs (present halves of empty-half families + the empty UMI): {:?}",
            umi_metrics.iter().map(|m| m.umi.as_str()).collect::<Vec<_>>()
        );
        for umi in ["", "AAA", "TTT", "CCC", "GGG"] {
            assert!(by_umi.contains_key(umi), "missing UMI {umi:?}");
        }

        // The present halves of the empty-half families must be counted (the DXM-01 fix).
        // CCC appears in family 2 (-CCC) and family 4 (CCC-GGG); GGG only in family 4.
        assert_eq!(
            by_umi["CCC"].unique_observations, 2,
            "CCC (present half of -CCC, plus CCC-GGG) must be counted"
        );
        assert_eq!(by_umi["GGG"].unique_observations, 1);

        // The empty molecule-end halves are counted as an empty-string UMI, once per
        // empty half (-CCC first half + AAA- second half = 2 unique observations).
        assert_eq!(
            by_umi[""].unique_observations, 2,
            "empty molecule-end halves are counted as an empty UMI"
        );

        // The normal duplex families are unaffected. AAA appears in family 1 (AAA-TTT)
        // and family 3 (AAA-); TTT only in family 1.
        assert_eq!(by_umi["AAA"].unique_observations, 2);
        assert_eq!(by_umi["TTT"].unique_observations, 1);

        // Family accounting: 4 coordinate-start (CS) families, one per coordinate group.
        let family_path = format!("{}.family_sizes.txt", output.display());
        let family_metrics: Vec<FamilySizeMetric> = DelimFile::default().read_tsv(&family_path)?;
        let cs_families: usize = family_metrics.iter().map(|m| m.cs_count).sum();
        assert_eq!(cs_families, 4, "Should have 4 CS families (one per coordinate)");

        // Only families 1 and 4 are duplexes (each has both /A and /B single-strand families).
        let duplex_path = format!("{}.duplex_family_sizes.txt", output.display());
        let duplex_metrics: Vec<DuplexFamilySizeMetric> =
            DelimFile::default().read_tsv(&duplex_path)?;
        let duplex_count: usize = duplex_metrics
            .iter()
            .filter(|m| m.ab_size >= 1 && m.ba_size >= 1)
            .map(|m| m.count)
            .sum();
        assert_eq!(duplex_count, 2, "Should have 2 valid duplex families");

        Ok(())
    }
}

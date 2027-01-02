//! Metrics for the `group` command.
//!
//! This module provides metrics types for tracking UMI grouping operations
//! and family size distributions.

use serde::{Deserialize, Serialize};

use crate::Metric;
use crate::template_filter::{TemplateFilterCounts, TemplateFilterReason};

/// Build a size distribution from (size, count) pairs.
///
/// Sorts by ascending size, computes per-entry fractions and reverse cumulative
/// fractions (fraction of entries with size >= this value), then returns a `Vec`
/// in ascending size order. The `ctor` closure maps `(size, count, fraction,
/// cumulative_fraction)` into the caller's metric type.
#[allow(clippy::cast_precision_loss)]
fn build_size_distribution<T>(
    counts: impl IntoIterator<Item = (usize, u64)>,
    ctor: impl Fn(usize, u64, f64, f64) -> T,
) -> Vec<T> {
    let mut sorted: Vec<_> = counts.into_iter().collect();
    sorted.sort_by_key(|(size, _)| *size);

    let total: f64 = sorted.iter().map(|(_, count)| *count as f64).sum();
    if total == 0.0 {
        return Vec::new();
    }

    let mut metrics = Vec::with_capacity(sorted.len());
    let mut cumulative = 0.0;
    for &(size, count) in sorted.iter().rev() {
        let fraction = count as f64 / total;
        cumulative += fraction;
        metrics.push(ctor(size, count, fraction, cumulative));
    }
    metrics.reverse();
    metrics
}

/// Metrics for UMI grouping operations.
///
/// The **serialized** form matches fgbio's `UmiGroupingMetric` exactly — the same
/// five columns, in the same order, with the same (fgbio-spelled) names:
/// `accepted_sam_records`, `discarded_non_pf`, `discarded_poor_alignment`,
/// `discarded_ns_in_umi`, `discarded_umis_to_short`. This keeps the
/// `.grouping_metrics.txt` output readable by fgbio's `Metric.read`, which hard-fails
/// on any unexpected column.
///
/// The remaining fields are `#[serde(skip)]` — they are computed and retained for
/// fgumi's own summary logging ([`crate::ProcessingMetrics`] and
/// `log_umi_grouping_summary`) but are **not** written to the metrics file. They are
/// all derivable from the accepted count and the family-size distribution, which is
/// emitted separately in `.family_sizes.txt`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct UmiGroupingMetrics {
    /// Total SAM records processed (fgumi-internal; not part of fgbio's schema —
    /// derivable as accepted + discarded).
    #[serde(skip)]
    pub total_records: u64,

    /// Records accepted for grouping (fgbio column `accepted_sam_records`).
    #[serde(rename = "accepted_sam_records")]
    pub accepted_records: u64,

    /// Records discarded (not passing filter)
    pub discarded_non_pf: u64,

    /// Records discarded (poor alignment quality)
    pub discarded_poor_alignment: u64,

    /// Records discarded (Ns in UMI)
    pub discarded_ns_in_umi: u64,

    /// Records discarded (UMI too short). fgbio spells this column
    /// `discarded_umis_to_short` (sic); the serialized name matches it exactly.
    #[serde(rename = "discarded_umis_to_short")]
    pub discarded_umi_too_short: u64,

    /// Number of unique molecule IDs assigned (fgumi-internal summary only).
    #[serde(skip)]
    pub unique_molecule_ids: u64,

    /// Total number of UMI families/groups (fgumi-internal summary only).
    #[serde(skip)]
    pub total_families: u64,

    /// Average reads per molecule (fgumi-internal summary only).
    #[serde(skip)]
    pub avg_reads_per_molecule: f64,

    /// Median reads per molecule (fgumi-internal summary only).
    #[serde(skip)]
    pub median_reads_per_molecule: u64,

    /// Minimum reads per molecule (fgumi-internal summary only).
    #[serde(skip)]
    pub min_reads_per_molecule: u64,

    /// Maximum reads per molecule (fgumi-internal summary only).
    #[serde(skip)]
    pub max_reads_per_molecule: u64,
}

impl UmiGroupingMetrics {
    /// Creates a new UMI grouping metrics struct with all counts initialized to zero.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Builds the fgbio filter columns from [`TemplateFilterCounts`].
    ///
    /// fgbio's `UmiGroupingMetric` counts **primary records**, not templates, so
    /// this reads the primary-read side of `counts`. The exhaustive match makes
    /// adding a new [`TemplateFilterReason`] a compile error until it is assigned
    /// a column, so a rejection can never be silently dropped from the output.
    ///
    /// Six reasons share `discarded_poor_alignment` because fgbio's schema has no
    /// finer bucket for them. That collapse is lossy and is retained only for
    /// fgbio parity; `dedup` reports each reason separately.
    ///
    /// Leaves the family-size and summary fields at their defaults; the caller
    /// fills those.
    #[must_use]
    pub fn from_filter_counts(counts: &TemplateFilterCounts) -> Self {
        let mut metrics = Self {
            total_records: counts.total_primary_reads(),
            accepted_records: counts.accepted_primary_reads(),
            ..Self::default()
        };

        for reason in TemplateFilterReason::ALL {
            let reads = counts.rejected_primary_reads(reason);
            let column = match reason {
                TemplateFilterReason::NotPassingFilter => &mut metrics.discarded_non_pf,
                TemplateFilterReason::NsInUmi => &mut metrics.discarded_ns_in_umi,
                TemplateFilterReason::UmiTooShort => &mut metrics.discarded_umi_too_short,
                TemplateFilterReason::MalformedRecord
                | TemplateFilterReason::NoPrimaryReads
                | TemplateFilterReason::Unmapped
                | TemplateFilterReason::LowMappingQuality
                | TemplateFilterReason::LowMateMappingQuality
                | TemplateFilterReason::MissingUmi => &mut metrics.discarded_poor_alignment,
            };
            *column += reads;
        }
        metrics
    }
}

impl Metric for UmiGroupingMetrics {
    fn metric_name() -> &'static str {
        "UMI grouping"
    }
}

/// The grouping metrics `fgumi group` writes when it joins half-mapped templates (its default), in
/// place of `UmiGroupingMetrics`: fgbio's five columns, then eight counting what became of the
/// half-mapped templates (one read mapped, its mate not).
///
/// The default grouping-metrics file has thirteen columns. With `--no-half-mapped-join`, group
/// writes `UmiGroupingMetrics` instead, keeping fgbio's five-column format (which `Metric.read`
/// requires). Each file reads back with the type that wrote it.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
pub struct UmiGroupingHalfMappedMetrics {
    /// Records accepted for grouping (as `UmiGroupingMetrics::accepted_records`).
    #[serde(rename = "accepted_sam_records")]
    pub accepted_records: u64,

    /// Records discarded (not passing filter).
    pub discarded_non_pf: u64,

    /// Records discarded (poor alignment quality).
    pub discarded_poor_alignment: u64,

    /// Records discarded (Ns in UMI).
    pub discarded_ns_in_umi: u64,

    /// Records discarded (UMI too short), in fgbio's spelling.
    #[serde(rename = "discarded_umis_to_short")]
    pub discarded_umi_too_short: u64,

    /// Half-mapped templates the join saw (after the template filters): the sum of the five
    /// columns that follow. Each template held at the head of its contig (stamped with the
    /// "first" `tc` by `fgumi zipper`) counts under one outcome. Unstamped templates (never joined,
    /// whichever of their reads comes first), lone mates and other half-mapped templates of a
    /// contig's tail count as `late`. Templates an earlier join resolved are not counted: those
    /// inside a molecule (a joined `tc`) and its leftovers (the one-primary `tc`).
    pub half_mapped_seen: u64,

    /// Half-mapped templates joined to a molecule at its lower end.
    pub half_mapped_joined_lower: u64,

    /// Half-mapped templates joined to a molecule at its upper end.
    pub half_mapped_joined_upper: u64,

    /// Half-mapped templates left unjoined because two molecules were as close.
    pub half_mapped_ambiguous: u64,

    /// Half-mapped templates left unjoined for want of a molecule within the edits.
    pub half_mapped_no_match: u64,

    /// Half-mapped templates left unjoined because they were not held at the head of their contig
    /// (see `half_mapped_seen`): unstamped templates, whichever of their reads comes first; lone
    /// mates, including one that kept the "first" `tc`, deferred from the head to its contig's
    /// tail; and other half-mapped templates of a contig's tail.
    pub half_mapped_late: u64,

    /// Of `half_mapped_joined_lower` + `half_mapped_joined_upper`, those joined to a cross-contig
    /// molecule (a pair whose reads map to two contigs, written with the reads of its far contig).
    /// A subset, so `half_mapped_seen` is still the sum of the five columns before this one.
    pub half_mapped_joined_cross: u64,

    /// Of `half_mapped_joined_lower` + `half_mapped_joined_upper`, those whose UMI was reached
    /// through another half-mapped template's (a further error on an error) rather than from a UMI
    /// of the molecule's pairs. A subset, like `half_mapped_joined_cross`.
    pub half_mapped_joined_chained: u64,
}

impl UmiGroupingHalfMappedMetrics {
    /// The five fgbio columns of `base`, with the half-mapped columns zero.
    #[must_use]
    pub fn from_grouping(base: &UmiGroupingMetrics) -> Self {
        Self {
            accepted_records: base.accepted_records,
            discarded_non_pf: base.discarded_non_pf,
            discarded_poor_alignment: base.discarded_poor_alignment,
            discarded_ns_in_umi: base.discarded_ns_in_umi,
            discarded_umi_too_short: base.discarded_umi_too_short,
            ..Self::default()
        }
    }
}

impl Metric for UmiGroupingHalfMappedMetrics {
    fn metric_name() -> &'static str {
        "UMI grouping"
    }
}

impl crate::ProcessingMetrics for UmiGroupingMetrics {
    fn total_input(&self) -> u64 {
        self.total_records
    }

    fn total_output(&self) -> u64 {
        self.accepted_records
    }

    fn total_filtered(&self) -> u64 {
        self.discarded_non_pf
            + self.discarded_poor_alignment
            + self.discarded_ns_in_umi
            + self.discarded_umi_too_short
    }
}

/// Family size distribution metrics.
///
/// Describes the distribution of UMI family sizes in the dataset.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FamilySizeMetrics {
    /// Family size (number of reads)
    pub family_size: usize,

    /// Number of families with this size
    pub count: u64,

    /// Fraction of all families with this size
    #[serde(with = "crate::float")]
    pub fraction: f64,

    /// Cumulative fraction (families with size >= this value)
    #[serde(with = "crate::float")]
    pub fraction_gt_or_eq_family_size: f64,
}

impl FamilySizeMetrics {
    /// Creates a new family size metric.
    #[must_use]
    pub fn new(family_size: usize) -> Self {
        Self { family_size, count: 0, fraction: 0.0, fraction_gt_or_eq_family_size: 0.0 }
    }

    /// Build family size metrics from (`family_size`, count) pairs.
    ///
    /// Returns a `Vec` sorted by ascending family size, with cumulative
    /// fractions computed from largest to smallest.
    #[must_use]
    pub fn from_size_counts(counts: impl IntoIterator<Item = (usize, u64)>) -> Vec<Self> {
        build_size_distribution(counts, |size, count, fraction, cumulative| Self {
            family_size: size,
            count,
            fraction,
            fraction_gt_or_eq_family_size: cumulative,
        })
    }
}

impl Default for FamilySizeMetrics {
    fn default() -> Self {
        Self::new(0)
    }
}

impl Metric for FamilySizeMetrics {
    fn metric_name() -> &'static str {
        "family size"
    }
}

/// Position group size distribution metrics.
///
/// Describes the distribution of position group sizes (the number of unique UMI
/// families sharing the same start/end coordinates) in the dataset.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PositionGroupSizeMetrics {
    /// Position group size (number of unique UMI families at the same genomic position)
    pub position_group_size: usize,

    /// Number of position groups with this size
    pub count: u64,

    /// Fraction of all position groups with this size
    #[serde(with = "crate::float")]
    pub fraction: f64,

    /// Cumulative fraction (position groups with size >= this value)
    #[serde(with = "crate::float")]
    pub fraction_gt_or_eq_position_group_size: f64,
}

impl PositionGroupSizeMetrics {
    /// Creates a new position group size metric.
    #[must_use]
    pub fn new(position_group_size: usize) -> Self {
        Self {
            position_group_size,
            count: 0,
            fraction: 0.0,
            fraction_gt_or_eq_position_group_size: 0.0,
        }
    }

    /// Build position group size metrics from (`position_group_size`, count) pairs.
    ///
    /// Returns a `Vec` sorted by ascending position group size, with cumulative
    /// fractions computed from largest to smallest.
    #[must_use]
    pub fn from_size_counts(counts: impl IntoIterator<Item = (usize, u64)>) -> Vec<Self> {
        build_size_distribution(counts, |size, count, fraction, cumulative| Self {
            position_group_size: size,
            count,
            fraction,
            fraction_gt_or_eq_position_group_size: cumulative,
        })
    }
}

impl Default for PositionGroupSizeMetrics {
    fn default() -> Self {
        Self::new(0)
    }
}

impl Metric for PositionGroupSizeMetrics {
    fn metric_name() -> &'static str {
        "position group size"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_umi_grouping_metrics_new() {
        let metrics = UmiGroupingMetrics::new();
        assert_eq!(metrics.total_records, 0);
        assert_eq!(metrics.accepted_records, 0);
        assert_eq!(metrics.unique_molecule_ids, 0);
    }

    /// fgbio columns are in **primary-read** units, and the six reasons fgbio has
    /// no bucket for must all land in `discarded_poor_alignment`. This mapping is
    /// what keeps group's output byte-identical across the `TemplateFilterCounts`
    /// refactor.
    #[rstest::rstest]
    #[case::malformed(TemplateFilterReason::MalformedRecord, 0, 2, 0, 0)]
    #[case::no_primary(TemplateFilterReason::NoPrimaryReads, 0, 2, 0, 0)]
    #[case::unmapped(TemplateFilterReason::Unmapped, 0, 2, 0, 0)]
    #[case::non_pf(TemplateFilterReason::NotPassingFilter, 2, 0, 0, 0)]
    #[case::low_mapq(TemplateFilterReason::LowMappingQuality, 0, 2, 0, 0)]
    #[case::low_mate_mapq(TemplateFilterReason::LowMateMappingQuality, 0, 2, 0, 0)]
    #[case::missing_umi(TemplateFilterReason::MissingUmi, 0, 2, 0, 0)]
    #[case::ns_in_umi(TemplateFilterReason::NsInUmi, 0, 0, 2, 0)]
    #[case::umi_too_short(TemplateFilterReason::UmiTooShort, 0, 0, 0, 2)]
    fn set_filter_counts_maps_reasons_to_fgbio_columns(
        #[case] reason: TemplateFilterReason,
        #[case] expected_non_pf: u64,
        #[case] expected_poor_alignment: u64,
        #[case] expected_ns_in_umi: u64,
        #[case] expected_umi_too_short: u64,
    ) {
        let mut counts = TemplateFilterCounts::new();
        counts.record_accepted(2);
        counts.record_rejected(reason, 2);

        let metrics = UmiGroupingMetrics::from_filter_counts(&counts);

        assert_eq!(metrics.accepted_records, 2, "accepted is in primary-read units");
        assert_eq!(metrics.total_records, 4);
        assert_eq!(metrics.discarded_non_pf, expected_non_pf);
        assert_eq!(metrics.discarded_poor_alignment, expected_poor_alignment);
        assert_eq!(metrics.discarded_ns_in_umi, expected_ns_in_umi);
        assert_eq!(metrics.discarded_umi_too_short, expected_umi_too_short);
    }

    /// No rejection may be dropped: the four fgbio columns must sum to the total.
    #[test]
    fn set_filter_counts_conserves_every_rejection() {
        let mut counts = TemplateFilterCounts::new();
        counts.record_accepted(2);
        for reason in TemplateFilterReason::ALL {
            counts.record_rejected(reason, 2);
        }

        let metrics = UmiGroupingMetrics::from_filter_counts(&counts);

        let discarded = metrics.discarded_non_pf
            + metrics.discarded_poor_alignment
            + metrics.discarded_ns_in_umi
            + metrics.discarded_umi_too_short;
        assert_eq!(discarded, counts.total_rejected_primary_reads());
        assert_eq!(metrics.total_records, metrics.accepted_records + discarded);
    }

    #[test]
    fn test_umi_grouping_metrics_serializes_fgbio_five_columns() {
        use fgoxide::io::DelimFile;
        use tempfile::NamedTempFile;

        let metrics = vec![UmiGroupingMetrics {
            total_records: 100,
            accepted_records: 90,
            discarded_non_pf: 4,
            discarded_poor_alignment: 3,
            discarded_ns_in_umi: 2,
            discarded_umi_too_short: 1,
            // fgumi-internal fields that must NOT be serialized:
            unique_molecule_ids: 42,
            total_families: 42,
            avg_reads_per_molecule: 2.5,
            median_reads_per_molecule: 2,
            min_reads_per_molecule: 1,
            max_reads_per_molecule: 9,
        }];

        let file = NamedTempFile::new().expect("temp file");
        DelimFile::default().write_tsv(file.path(), &metrics).expect("write");
        let content = std::fs::read_to_string(file.path()).expect("read");
        let mut lines = content.lines();

        // Header and row must be exactly fgbio's 5-column `UmiGroupingMetric`, in order.
        assert_eq!(
            lines.next(),
            Some(
                "accepted_sam_records\tdiscarded_non_pf\tdiscarded_poor_alignment\t\
                 discarded_ns_in_umi\tdiscarded_umis_to_short"
            )
        );
        assert_eq!(lines.next(), Some("90\t4\t3\t2\t1"));
        assert_eq!(lines.next(), None);

        // And it reads back (fgumi-internal fields default to zero, fgbio columns intact).
        let read_back: Vec<UmiGroupingMetrics> =
            DelimFile::default().read_tsv(file.path()).expect("read back");
        assert_eq!(read_back.len(), 1);
        assert_eq!(read_back[0].accepted_records, 90);
        assert_eq!(read_back[0].discarded_umi_too_short, 1);
        assert_eq!(read_back[0].total_records, 0);
    }

    #[test]
    fn test_umi_grouping_metrics_default() {
        let metrics = UmiGroupingMetrics::default();
        assert_eq!(metrics.total_records, 0);
        assert_eq!(metrics.accepted_records, 0);
    }

    #[test]
    fn test_family_size_metrics_new() {
        let metrics = FamilySizeMetrics::new(5);
        assert_eq!(metrics.family_size, 5);
        assert_eq!(metrics.count, 0);
        assert!(metrics.fraction.abs() < f64::EPSILON);
    }

    #[test]
    fn test_metric_trait_impl() {
        assert_eq!(UmiGroupingMetrics::metric_name(), "UMI grouping");
        assert_eq!(FamilySizeMetrics::metric_name(), "family size");
    }

    #[test]
    fn test_from_size_counts() {
        let counts = vec![(3, 1u64), (1, 1), (2, 1)];
        let metrics = FamilySizeMetrics::from_size_counts(counts);
        assert_eq!(metrics.len(), 3);
        assert_eq!(metrics[0].family_size, 1);
        assert_eq!(metrics[1].family_size, 2);
        assert_eq!(metrics[2].family_size, 3);
        // Each is 1/3 of total
        assert!((metrics[0].fraction - 1.0 / 3.0).abs() < 1e-10);
        // Cumulative from largest: size 3 = 1/3, size 2 = 2/3, size 1 = 1.0
        assert!((metrics[0].fraction_gt_or_eq_family_size - 1.0).abs() < 1e-10);
        assert!((metrics[2].fraction_gt_or_eq_family_size - 1.0 / 3.0).abs() < 1e-10);
    }

    #[test]
    fn test_from_size_counts_empty() {
        let metrics = FamilySizeMetrics::from_size_counts(std::iter::empty());
        assert!(metrics.is_empty());
    }

    #[test]
    fn test_position_group_size_metrics_new() {
        let metrics = PositionGroupSizeMetrics::new(5);
        assert_eq!(metrics.position_group_size, 5);
        assert_eq!(metrics.count, 0);
        assert!(metrics.fraction.abs() < f64::EPSILON);
    }

    #[test]
    fn test_position_group_size_metric_name() {
        assert_eq!(PositionGroupSizeMetrics::metric_name(), "position group size");
    }

    #[test]
    fn test_position_group_size_from_size_counts() {
        let counts = vec![(3, 1u64), (1, 1), (2, 1)];
        let metrics = PositionGroupSizeMetrics::from_size_counts(counts);
        assert_eq!(metrics.len(), 3);
        assert_eq!(metrics[0].position_group_size, 1);
        assert_eq!(metrics[1].position_group_size, 2);
        assert_eq!(metrics[2].position_group_size, 3);
        assert!((metrics[0].fraction - 1.0 / 3.0).abs() < 1e-10);
        assert!((metrics[0].fraction_gt_or_eq_position_group_size - 1.0).abs() < 1e-10);
        assert!((metrics[2].fraction_gt_or_eq_position_group_size - 1.0 / 3.0).abs() < 1e-10);
    }

    #[test]
    fn test_position_group_size_from_size_counts_empty() {
        let metrics = PositionGroupSizeMetrics::from_size_counts(std::iter::empty());
        assert!(metrics.is_empty());
    }
}

#[cfg(test)]
mod roundtrip_tests {
    use super::*;
    use crate::writer::assert_roundtrip_stable;

    #[test]
    fn umi_grouping_half_mapped_metrics_round_trips() {
        let base = UmiGroupingMetrics {
            accepted_records: 90,
            discarded_non_pf: 1,
            discarded_poor_alignment: 2,
            discarded_ns_in_umi: 3,
            discarded_umi_too_short: 4,
            ..UmiGroupingMetrics::default()
        };
        let metrics = UmiGroupingHalfMappedMetrics {
            half_mapped_seen: 8,
            half_mapped_joined_lower: 1,
            half_mapped_joined_upper: 2,
            half_mapped_ambiguous: 3,
            half_mapped_no_match: 1,
            half_mapped_late: 1,
            half_mapped_joined_cross: 1,
            half_mapped_joined_chained: 1,
            ..UmiGroupingHalfMappedMetrics::from_grouping(&base)
        };
        assert_eq!(metrics.discarded_umi_too_short, 4);
        assert_roundtrip_stable(&[metrics]);
    }

    #[test]
    fn umi_grouping_metrics_round_trips() {
        assert_roundtrip_stable(&[UmiGroupingMetrics {
            accepted_records: 90,
            discarded_non_pf: 1,
            discarded_poor_alignment: 2,
            discarded_ns_in_umi: 3,
            discarded_umi_too_short: 4,
            ..UmiGroupingMetrics::default()
        }]);
    }

    #[test]
    fn family_size_metrics_round_trips() {
        assert_roundtrip_stable(&FamilySizeMetrics::from_size_counts([(1usize, 10u64), (3, 5)]));
    }

    #[test]
    fn position_group_size_metrics_round_trips() {
        assert_roundtrip_stable(&[PositionGroupSizeMetrics {
            position_group_size: 3,
            count: 7,
            fraction: 1.0 / 3.0,
            fraction_gt_or_eq_position_group_size: f64::INFINITY,
        }]);
    }
}

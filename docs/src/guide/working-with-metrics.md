# Working with Metrics

fgumi commands produce structured metrics files for quality control and analysis. This guide covers the file formats, terminology, and how to work with the outputs.

## Commands that Produce Metrics

| Command | Metrics Output | Flag |
|---------|---------------|------|
| `filter` | Filtering pass/fail statistics | `--stats` |
| `simplex` | Consensus calling statistics | `--stats` |
| `duplex` | Consensus calling statistics | `--stats` |
| `codec` | Consensus calling statistics | `--stats` |
| `dedup` | Deduplication metrics and family size histogram | `--metrics`, `--family-size-histogram` |
| `duplex-metrics` | Comprehensive duplex QC metrics | `--output` (prefix) |
| `simplex-metrics` | Comprehensive simplex QC metrics | `--output` (prefix) |
| `group` | Family sizes, grouping metrics, position group sizes | `--metrics` (prefix), `--family-size-histogram`, `--grouping-metrics` |

See the [Metrics Reference](../metrics/index.md) for field-level documentation of each metric type.

## File Formats

Most metrics files are tab-separated values (TSV) with a header row. There are two formats.
In both, the header row is always written, so a metrics file with nothing to report (for
example an empty family-size histogram) contains just its header. A metrics path ending in
`.gz` is written gzip-compressed.

### Horizontal TSV (Most Commands)

A header row followed by a single data row. Used by `dedup`, `duplex-metrics`,
`simplex-metrics`, `group`, and `filter`.

```text
filtered_templates	filtered_low_mapping_quality	…	total_templates	unique_templates	duplicate_templates	duplicate_rate
1200	1200	…	25000	18750	6250	0.25
```

The example above is abridged; see
[DeduplicationMetrics](../metrics/deduplication-metrics.md) for the full column list.

Note that `dedup` and `group` count their discards in **different units**. `dedup`'s
`filtered_*` columns count *templates*, while `group`'s `discarded_*` columns count *primary
records* — the latter match fgbio's `UmiGroupingMetric` schema exactly, so they are readable
by fgbio's `Metric.read`. Do not compare the two files' discard counts directly.

### Vertical Key-Value (Simplex/Duplex/Codec)

The `simplex`, `duplex`, and `codec` commands use a three-column format with one metric per row:

```text
key	value	description
raw_reads_considered	50000	Total raw reads considered from input file
raw_reads_used	41800	Total count of raw reads used in consensus reads
consensus_reads_emitted	12000	Total number of consensus reads (R1+R2=2) emitted
```

This format is compatible with fgbio's `CallMolecularConsensusReads` output.

`codec` appends five codec-specific rows after `consensus_reads_emitted`, matching fgbio's
`CallCodecConsensusReads`:

```text
consensus_reads_rejected_hdd	14	Consensus Reads Rejected: High Duplex Disagreement
consensus_bases_emitted	1560000	Total consensus bases emitted in consensus reads
consensus_duplex_bases_emitted	1240000	Consensus bases emitted with support from both strands of the duplex
duplex_disagreement_base_count	620	Number of consensus bases at which the top and bottom strands disagreed
duplex_disagreement_rate	0.000500	Rate of top/bottom strand disagreement within duplex regions of consensus reads
```

`duplex_disagreement_rate` is `duplex_disagreement_base_count / consensus_duplex_bases_emitted`,
and is 0 when no duplex bases were emitted.

### Filter Stats

The `filter --stats` output is a standard one-row metrics TSV with a header row:

```text
total_reads	passed_reads	failed_reads	pass_rate
10000	8542	1458	0.8542
```

`pass_rate` is `passed_reads / total_reads`, and is 0 when no reads were examined.
fgumi 0.7.0 and earlier wrote a headerless two-column key/value layout with `pass_rate`
rounded to four decimals; parsers of that older format must be updated.

## Group Metrics

`fgumi group` can produce three metrics files, all available together via `--metrics PREFIX`
(or individually with `--family-size-histogram` and `--grouping-metrics`):

| File | Description |
|------|-------------|
| `PREFIX.family_sizes.txt` | Histogram of UMI family sizes (number of templates per family; on paired-end data a read pair counts as one template) |
| `PREFIX.grouping_metrics.txt` | Overall grouping statistics: reads accepted/discarded and reasons |
| `PREFIX.position_group_sizes.txt` | Histogram of how many UMI families were observed at each genomic position |

The `position_group_sizes.txt` file is only written when using `--metrics`; it is not available
through the individual `--family-size-histogram`/`--grouping-metrics` flags.

A large fraction of singleton families in `family_sizes.txt` may indicate UMI collisions,
over-sequencing, or incorrect read structures. A distribution skewed toward large values in
`position_group_sizes.txt` may indicate UMI exhaustion or very high on-target duplication.

## Duplex Metrics

The `duplex-metrics` command uses specific terminology for family types:

| Prefix | Name | Definition |
|--------|------|------------|
| **CS** | Coordinate-Strand | Families defined by genome coordinates and strand only (no UMI information) |
| **SS** | Single-Stranded | Families defined by coordinates, strand, and UMI. Two SS families from the same molecule (e.g., 50/A and 50/B) are counted separately |
| **DS** | Double-Stranded | Collapsed across SS families from the same molecule. SS families from opposite strands become one DS family |

The duplex-metrics output files include:

| File | Description |
|------|-------------|
| `<prefix>.family_sizes.txt` | Family size distribution by type (CS/SS/DS) |
| `<prefix>.duplex_family_sizes.txt` | Duplex family sizes by A→B and B→A strand counts |
| `<prefix>.duplex_yield_metrics.txt` | Summary QC metrics at subsampling levels (5%–100%) |
| `<prefix>.umi_counts.txt` | UMI observation frequencies |
| `<prefix>.duplex_umi_counts.txt` | Duplex UMI pair frequencies (optional, `--duplex-umi-counts`) |
| `<prefix>.duplex_qc.pdf` | QC plots (see below) |

## Simplex Metrics

`fgumi simplex-metrics` collects comprehensive QC metrics for simplex (single-strand) sequencing
experiments. It takes a UMI-grouped BAM (output of `fgumi group`) as input:

```bash
fgumi simplex-metrics \
  --input grouped.bam \
  --output simplex_metrics \
  --min-reads 3
```

Key options:
- `--min-reads N` — minimum templates per SS family to count it as a consensus family in yield metrics (default: 1)
- `--intervals FILE` — restrict analysis to a BED or Picard interval list
- `--description TEXT` — sample name or description for PDF plot titles

The simplex-metrics output files include:

| File | Description |
|------|-------------|
| `<prefix>.family_sizes.txt` | Family size distribution (CS and SS) |
| `<prefix>.simplex_yield_metrics.txt` | Summary QC metrics at subsampling levels (5%–100%) |
| `<prefix>.umi_counts.txt` | UMI observation frequencies |
| `<prefix>.simplex_qc.pdf` | QC plots |

Both commands draw the QC plots themselves, with or without `--threads`. The inline `--metrics`
option of `simplex`, `duplex` and `codec` (and `runall`'s consensus stages) writes the same plots
beside its metrics files. Unlike the standalone default title `Sample`, inline plot titles use
the input's distinct sample names (`@RG SM`), comma-joined, or `Sample` when absent. Titles longer
than 100 characters are truncated with `...` to keep rendering bounded on pooled inputs. Inline
commands have no `--description`. The plots are a convenience on top of the metrics files: if
they cannot be drawn (for example, there is nothing to plot), a warning is logged, no PDF is left
behind, and the command still succeeds.

Yield metrics are computed at multiple subsampling fractions (5%, 10%, …, 100%), allowing you to
assess how yield scales with sequencing depth without re-running the full pipeline.

## Reading Metrics Files

### Python

```python
import pandas as pd

# Read horizontal TSV (dedup, codec, duplex-metrics, group)
dedup_metrics = pd.read_csv("dedup_metrics.txt", sep="\t")

# Read vertical KV format (simplex, duplex)
consensus_stats = pd.read_csv("simplex_stats.txt", sep="\t")
# Access metrics by key:
# consensus_stats[consensus_stats["key"] == "consensus_reads_emitted"]["value"]

# Read filter stats (one headered row)
filter_stats = pd.read_csv("filter_stats.txt", sep="\t")
# filter_stats.loc[0, "pass_rate"]
```

### R

```r
# Read horizontal TSV
dedup_metrics <- read.table("dedup_metrics.txt", header=TRUE, sep="\t")

# Read vertical KV format
consensus_stats <- read.table("simplex_stats.txt", header=TRUE, sep="\t")

# Read filter stats (one headered row)
filter_stats <- read.table("filter_stats.txt", header=TRUE, sep="\t")
# filter_stats$pass_rate
```

## Comparing Metrics

Use `fgumi compare metrics` to compare metrics files between runs:

```bash
fgumi compare metrics file1.txt file2.txt --precision 6 --rel-tol 1e-6
```

This is useful for validating that pipeline changes produce equivalent results. See the [compare documentation](https://github.com/fulcrumgenomics/fgumi/blob/main/docs/compare-cli.md) for details.

> **Note:** `fgumi compare` is a developer tool not included in standard builds. Build with `--features compare` to enable it: `cargo build --release --features compare`.

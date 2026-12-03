# UMI Grouping

## Overview

`fgumi group` assigns reads that appear to come from the same original molecule to the same group by writing a shared Molecular Identifier (`MI`) tag. Grouping relies on template-coordinate sort order.

This page describes:
1. How reads and templates are filtered before grouping
2. How mapping coordinates and UMIs identify reads from the same molecule
3. Template-coordinate sort order
4. Cell barcode support
5. Metrics output

## Filtering Reads and Templates

A *read* is a single sequenced strand. A *template* is all reads sharing the same query name (typically a read pair).

| Concept | Definition | Example |
|---------|------------|---------|
| **Read** | A single sequenced strand (R1 or R2) | `@read123/1` |
| **Template** | The full fragment, represented by both reads in a pair | `@read123` includes both /1 and /2 |

Reads and templates are filtered before grouping to prevent splitting reads from a single molecule into separate groups.

**Individual reads** are filtered if:
- Flagged as secondary (unless `--include-secondary`)
- Flagged as supplementary (unless `--include-supplementary`)

**All reads for a template** are filtered if:
- All reads for the template are unmapped (unless `--allow-unmapped`)
- Any non-secondary, non-supplementary read has mapping quality < `--min-map-q`
- Any UMI sequence contains one or more `N` bases
- `--min-umi-length` is specified and the UMI does not meet the length requirement

### Grouping Unmapped Reads

By default, templates where all reads are unmapped are excluded from grouping. Pass `--allow-unmapped`
to include them. This is useful for workflows where some templates genuinely fail to align
(e.g. cell-free DNA fragments that fall outside the target region) but should still be counted
and may share UMIs with mapped templates from the same molecule:

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --allow-unmapped
```

### Half-Mapped Templates

A half-mapped template is a pair with only one primary read mapped. It has one known end, so it is
not in the position group of the fully mapped pairs it may be a copy of. If fully mapped pairs have
the same end (library, cell barcode, contig, unclipped 5' position, and strand), it gets the
molecule whose UMI is within `--edits` mismatches of its own:

- The whole UMI is compared. Each segment of a two-segment UMI such as `ACGT-CCGG` is compared
  with the segment read by the same read (the first for read 1, the second for read 2), so with
  `paired` a template of either strand can join a molecule. The segment of the read that did not
  map was sequenced too. As in grouping, UMIs whose dash-delimited segments differ in length are
  never compared, and with `--min-umi-length` their bases are compared over the shorter length.
- The closest molecule wins: the fewest mismatches on the mapped end, then in all. A template as
  close to two molecules stays on its own, as does one with no such molecule. Its mapped read can
  then still support a structural variant. Templates left on their own are grouped with the
  others of their end, whatever their alignment starts. A family that spans several alignment
  starts is written together at the start of its first template, which each of its records carries
  in its `tc` tag, so `fgumi sort` keeps the family together.
- With `paired`, the strand suffix is that of the matched read if the template's mapped read is the
  same read (read 1 or read 2), else the other, so it can supply the strand that the molecule
  lacks. With the other strategies, the end must be read 1 in both or read
  2 in both.
- It never changes how fully mapped templates are grouped.

`fgumi sort --order template-coordinate` puts a half-mapped template at the alignment start of its
mapped read, right after the pairs whose lower end is there (see
[Template-Coordinate Sort Order](#template-coordinate-sort-order)). Every molecule it can join is
then read before it or soon after. `fgumi group` holds each position group of pairs on one contig
until the input has passed the upper end of its molecules by 1,000 bases, the soft clipping
allowed before a read's alignment start, and writes a joined template within its molecule, with the
molecule's template coordinate in its `tc` tag, so sorting the output again keeps it there. A
template clipped by more than that may miss its molecule, and is counted with a warning. Pairs on
two contigs are not held, and no template joins them. Memory grows with depth times the span held,
which `--half-mapped-window` caps (10,000 bases by default): a molecule longer than that is written
without waiting, and the half-mapped templates of its upper end stay on their own. The groups held
are also kept within a quarter of `--max-memory`: past that, the oldest are written early, and the
templates that would have joined them are counted as late. Output is streamed in batches, to a
pipe as to a file.

Input sorted by an earlier fgumi or by another tool puts half-mapped templates after every pair
of their contig. They are then too late to join a molecule: `fgumi group` keeps them on their own,
grouped with the others of their end, counts them, and warns once to sort the input again with
`fgumi sort`.

Consensus uses the mapped read of a half-mapped template. Its unmapped read adds no bases or depth.
Another tool that sorts the output of `fgumi group` puts a joined template after its molecule; the
`simplex`, `duplex`, `codec` and `downsample` commands then stop with an error, and `fgumi sort`
puts it back.

## Recording Windows for Re-alignment

`--realign-window` stamps each mapped primary read with an `rw` tag: the reference window
(`<contig>:<start>-<end>:<strand>`, 1-based, inclusive, unclipped) spanned by its molecule's raw
reads of the same segment (R1 or R2). The consensus callers copy it onto the consensus reads,
and `fgumi realign` uses it to prefer the alignment inside that window when it re-aligns them,
then removes it. `fgumi realign` rejects input grouped without the flag. See
[Best Practices](best-practices.md#step-2a2-re-alignment).

## Grouping Strategies

Grouping is performed by one of four strategies:

### identity

Only reads with identical UMI sequences are grouped together. This is simpler and faster than other strategies, but should usually be avoided because sequencing errors in the UMI will split reads from the same molecule into separate groups. Useful for data exploration.

### edit

Reads are clustered into groups such that each read within a group has at least one other read in the group with <= `--edits` differences, and there are no inter-group pairings with <= `--edits` differences. Effective when there are small numbers of reads per UMI, but breaks down at very high UMI coverage.

### adjacency

A version of the directed adjacency method described in [umi_tools](http://dx.doi.org/10.1101/051755) that allows for errors between UMIs but only when there is a count gradient. **Recommended for most simplex and CODEC workflows.**

### paired

Similar to adjacency but for duplex sequencing where each template has two UMIs (one from each strand). Expects UMI sequences stored in a single tag separated by a hyphen (e.g. `ACGT-CCGG`). Allows one UMI to be absent (e.g. `ACGT-` or `-ACGT`).

The molecular IDs produced have structure: `{base}/{A|B}`. For example, UMI pairs `AAAA-GGGG` and `GGGG-AAAA` map to `1/A` and `1/B` respectively. See [Tracking Reads](tracking-reads.md) for details. **Recommended for duplex workflows.**

The `edit`, `adjacency`, and `paired` strategies use the `--edits` parameter to control matching of non-identical UMIs.

The `edit` and `adjacency` strategies only compare UMIs whose dashes are in the same places. UMIs
whose dash-delimited segments differ in length, such as `ACGT-ACGT` and `ACGTA-CGT`, or `ACGTACGT`
and `ACGT-ACGT`, are never grouped together, whatever `--edits` is. This is the rule of
[fulcrumgenomics/fgbio#1185](https://github.com/fulcrumgenomics/fgbio/pull/1185), which is not in a
released fgbio yet. The UMIs at one position must still have the same number of bases, or the
command exits with an error; `--min-umi-length` removes dashes and compares bases only.

These strategies match UMIs through a 2-bit encoding that holds 32 bases, so they cannot
error-correct a longer UMI (for `paired`, a UMI with a half over 32 bases; for `edit` and
`adjacency` without `--min-umi-length`, also a UMI over 64 characters, dashes included). Such a
UMI is grouped only with identical UMIs, and for `paired` it is not matched with its opposite
strand. `group` and `dedup` end the run with a warning that counts the templates that had one.

> **Note:** `fgumi group` and fgbio's `GroupReadsByUmi` produce identical groupings (for UMIs
> that share one dash layout and are within the encoding limits above, which fgbio does not have;
> released fgbio, 4.1.1 and earlier, also compares UMIs whose dashes fall in different places)
> but generally assign different integer `MI` values to the same
> molecules. This is a known, expected divergence — the `MI` integer is only a label for an
> equivalence class. See
> [Migration from fgbio → MI Tag Values](migration-from-fgbio.md#mi-tag-values) for why, and use
> `fgumi compare bams --mode grouping` (not a raw `MI` diff) to check equivalence.

## Cell Barcode Support

When processing data with cell barcodes (e.g. single-cell sequencing), reads at the same genomic
position are partitioned by cell barcode *before* UMI assignment. This ensures that reads from
different cells are never grouped together, even if they share a UMI and mapping position.

The cell barcode is read from the standard `CB` tag. No correction or
error-handling is performed on cell barcodes — they must be corrected upstream before grouping.

Cell barcodes are detected automatically across the entire pipeline — no additional flags are
needed. The consensus callers validate that all source reads in a group share the same cell
barcode and propagate it to the output consensus read.

## Metrics Output

`fgumi group` can emit three types of metrics files. They can be specified individually or all at
once with the `--metrics` prefix flag.

### Using `--metrics` (recommended)

The `-M`/`--metrics` flag writes all three metrics files under a single prefix in one step:

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --metrics my_sample
```

This produces:
- `my_sample.family_sizes.txt` — histogram of UMI family sizes
- `my_sample.grouping_metrics.txt` — overall grouping statistics
- `my_sample.position_group_sizes.txt` — histogram of UMI families per genomic position

### Using individual flags

The three metrics can also be written to explicit paths:

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --family-size-histogram family_sizes.txt \
  --grouping-metrics grouping_metrics.txt
```

Note: `position_group_sizes.txt` is only available via `--metrics`. The individual flags
`--family-size-histogram` and `--grouping-metrics` can be used alongside `--metrics`.

### Family sizes

The `family_sizes.txt` file is a histogram of how many reads belong to each UMI family. A large
fraction of singleton families may indicate UMI collisions, over-sequencing, or UMI extraction
errors.

### Grouping metrics

The `grouping_metrics.txt` file contains summary statistics about the grouping run, including
total reads, accepted reads, discarded reads by reason, and UMI assignment counts.

### Position group sizes

The `position_group_sizes.txt` file is a histogram of how many distinct UMI families were
observed at each unique genomic position (coordinate + strand). A distribution skewed toward
large position groups may indicate high on-target duplication or UMI exhaustion.

## Template-Coordinate Sort Order

`fgumi group` requires its input to be template-coordinate sorted. The header must advertise
`SO:unsorted`, `GO:query`, and `SS:template-coordinate`; without `SS:template-coordinate` the
input is treated as queryname-grouped (e.g. FASTQ-order output from `fgumi extract`) and
rejected with an actionable error pointing back here. `fgumi group` does **not** sort
internally — pre-sort with:

```bash
fgumi sort --order template-coordinate --input aligned.bam --output sorted.bam
```

The streaming grouper relies on records that share a position key being consecutive in the
input, which is what template-coordinate sort guarantees. Any other ordering (queryname,
coordinate, FASTQ-order) would split each true molecule across many small groups and assign
distinct `MI` values to reads that should share one.

For single-cell data, the `CB` cell barcode tag is automatically incorporated in the sort key,
keeping templates from different cells at the same locus separate:

```bash
fgumi sort --order template-coordinate --input aligned.bam --output sorted.bam
```

Template-coordinate order sorts reads by:
1. The earlier unclipped 5' coordinate of the read pair
2. The higher unclipped 5' coordinate of the read pair
3. Strand orientation
4. The cellular barcode (CB tag, if present)
5. The molecular identifier (MI tag, if present)
6. Read name
7. Library (from read group)
8. Whether R1 has the lower coordinates of the pair

A pair with only one mapped read sorts at the alignment start of that read, as if its other end
were on the same contig at the largest position: after every pair whose lower end is at that
position, and before the next position. Both of its records know that start, so they stay together
whether or not the unmapped one has an `MC` tag, and every fully mapped pair it may be a copy of is
read before it or soon after (see [Half-Mapped Templates](#half-mapped-templates)). Earlier
versions, fgbio and samtools put it after every pair of its contig instead; sort such input again
with `fgumi sort` before `fgumi group`. A half-mapped pair that `fgumi group` put into a molecule
sorts with that molecule, by its `tc` tag.

Reads grouped by `fgumi group` with the same MI will share the same outer start/stop coordinates.
Because 5' coordinates are strand-aware, reads from opposite strands with the same UMI and
position will not be grouped together (they belong to different strands of the same duplex
molecule).

See also: [Consensus Calling](consensus-calling.md), [Duplex Consensus Calling](duplex-consensus-calling.md), [Best Practices](best-practices.md)

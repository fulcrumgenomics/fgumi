# UMI Grouping

## Overview

`fgumi group` assigns reads that appear to come from the same original molecule to the same group by writing a shared Molecular Identifier (`MI`) tag. Grouping mapped templates by position relies on template-coordinate sort order; `--allow-unmapped` also accepts query-grouped input for unmapped workflows.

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

`--allow-unmapped` includes fully unmapped templates and also accepts query-grouped input
(`SO:queryname` or `GO:query`); it does not choose the UMI assigner. Query-grouped input may
contain mapped templates, but query grouping alone can split their families; use
template-coordinate order to group them by position.

In template-coordinate input, the fully unmapped templates of a library (and cell) form one position
group, so with `--allow-unmapped` memory grows with their number. Without it they are discarded as
they are read.

Earlier releases also used it, like the since-removed `--parallel-group-min-templates`, at
`--threads` greater than 1 to select a parallel UMI assigner. Every strategy now gives identical
output at every `--threads` value, so the MI numbering of a multi-threaded run that used either
flag, `--strategy paired` included, can differ from an earlier release, and runs can be slower
wherever a position group keeps the pairwise scan or is too small for the pool (see [Performance
Tuning](performance-tuning.md#umi-assignment-threads-group-and-dedup)).

## Recording Windows for Re-alignment

`--realign-window` stamps each mapped primary read with an `rw` tag: the reference window
(`<contig>:<start>-<end>:<strand>`, 1-based, inclusive) spanned by its molecule's raw reads of
the same segment (R1 or R2), counting soft clips but not hard clips. The consensus callers copy
it onto the consensus reads, and `fgumi realign` uses it to prefer the alignment inside that
window when it re-aligns them, then removes it. `fgumi realign` rejects input grouped without the
flag. See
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
> released fgbio, 4.1.1 and earlier, also compares UMIs whose dashes fall in different places,
> and groups some [half-mapped templates](migration-from-fgbio.md#half-mapped-pairs-in-grouping)
> differently, with each other or with unpaired reads)
> but generally assign different integer `MI` values to the same
> molecules. This is a known, expected divergence — the `MI` integer is only a label for an
> equivalence class. See
> [Migration from fgbio → MI Tag Values](migration-from-fgbio.md#mi-tag-values) for why, and use
> `fgumi compare bams --mode grouping` (not a raw `MI` diff) to check equivalence.

### Strand of origin

With `identity`, `edit`, `adjacency` or `--no-umi`, `group` also splits templates by strand of
origin, because in consensus calling every R1 of a molecule must be from the same strand. It compares
the strands of the mapped reads:

- F1R2 and F2R1 pairs at the same positions get different `MI` values.
- Two half-mapped templates (one read mapped, its mate not) at the same position get different `MI`
  values if the mapped read is R1 in one and R2 in the other.
- The strand flag of an unmapped read is ignored, as aligners set it differently.
- An unpaired read is grouped with half-mapped templates whose mapped read is R1, and never with
  those whose mapped read is R2.
- A paired read whose mate is flagged as mapped, but whose mate record is missing from the BAM, is
  kept apart from full pairs, as the strand of the missing read is taken as unknown.

This does not separate the two strands of a molecule whose reads both map to the same strand (FF or
RR pairs): they get one `MI` if their UMIs match.

`paired` does not split templates this way: it tells the strands apart by their UMIs. `dedup` splits
templates as `group` does, except with `--no-umi`.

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

By default, `fgumi group` requires template-coordinate sorted input: the header must advertise
`SO:unsorted`, `GO:query`, and `SS:template-coordinate`. With `--allow-unmapped`, query-grouped
input (`SO:queryname` or `GO:query`, including output from `fgumi extract`) is also accepted.
Mapped templates are accepted in that input too, but query grouping alone can split their
families. `fgumi group` does **not** sort internally; to group mapped templates by position,
pre-sort with:

```bash
fgumi sort --order template-coordinate --input aligned.bam --output sorted.bam
```

The streaming grouper relies on records that share a position key being consecutive in the
input, which is what template-coordinate sort provides. Other orderings (queryname,
coordinate, FASTQ-order) can split mapped molecules across small groups and assign distinct
`MI` values to reads that should share one.

For single-cell data, the `CB` cell barcode tag is automatically incorporated in the sort key,
keeping templates from different cells at the same locus separate:

```bash
fgumi sort --order template-coordinate --input aligned.bam --output sorted.bam
```

With more than 65,535 reference sequences, the sort key holds only part of each cell barcode's
hash, so on rare occasions the templates of two cells interleave at one position. `fgumi group`
and `fgumi dedup` still group each cell separately, provided the input was sorted by the same
build of `fgumi`: a build for a different CPU, or another version, may hash barcodes differently
and split such a cell's molecules.

The unclipped 5' coordinate counts terminal soft clips and ignores hard clips: on the forward
strand it is the alignment start minus the leading soft clips, and on the reverse strand the
alignment end plus the trailing soft clips. It can fall before the start of the reference. Every
fgumi command that sorts or groups by position uses this definition, for a read's own CIGAR and
its mate's `MC` tag, and it matches current fgbio and `samtools sort --template-coordinate` in
samtools 1.23.2 and later. Reads that differ only in hard clipping therefore share a position.

Template-coordinate order sorts reads by:
1. The earlier unclipped 5' coordinate of the read pair
2. The higher unclipped 5' coordinate of the read pair
3. Strand orientation
4. The cellular barcode (CB tag, if present)
5. The molecular identifier (MI tag, if present)
6. Read name
7. Library (from read group)
8. Whether R1 has the lower coordinates of the pair

Reads grouped by `fgumi group` with the same MI will share the same outer start/stop coordinates.
Because 5' coordinates are strand-aware, reads from opposite strands with the same UMI and
position will not be grouped together (they belong to different strands of the same duplex
molecule), except for FF and RR pairs (see [Strand of origin](#strand-of-origin)).

### Upgrading from fgumi 0.9.0 or earlier

fgumi 0.9.0 and earlier also counted hard clips, and nothing in a BAM header records which
definition produced it. Use one fgumi version from `zipper` through `group` or `dedup`, and before
using files from an earlier release:

- **Re-sort template-coordinate files** with `fgumi sort --order template-coordinate`. `group` and
  `dedup` accept an old file without complaint and can split families whose reads differ in hard
  clipping. Pass `--verify` to either command, or run `fgumi sort --verify`, to check a file's
  order. `MI` tags already assigned are not corrected by sorting; group the raw reads again.
- **If the records carry `tc` tags from an earlier `zipper`, rerun `zipper` and then sort.** The
  `tc` tag on a secondary or supplementary record stores its primaries' 5' coordinates, so
  sorting alone keeps the old values. Where a primary is hard-clipped, that places the record
  apart from its primaries, and `dedup` can drop it. Nothing detects this, `--verify` included; the
  only trace is a `no_primary_reads` count in `dedup`'s log.

The change in hard clipping alters families and duplicate calls only where a primary alignment is
hard-clipped. The sort position can also change for a hard-clipped secondary or supplementary record
without a `tc` tag.

fgumi 0.9.0 and earlier could also give one `MI` to two half-mapped templates at one
position when the mapped read was R1 in one and R2 in the other, and `simplex` then called a false
read pair from them. They could also give separate `MI` values to two templates with the same read
mapped (see [Strand of origin](#strand-of-origin)). They took a read whose record is missing from the
BAM as forward, so a reverse-strand read whose mate record is missing could join the full pairs at
its position; it is now kept apart from them. If the input has half-mapped templates, or paired reads
whose mate record is missing, run `group` again, and call consensus again from its output. `dedup`
made the same mistakes when marking duplicates, so run it again too, on its original input (a file
written with `--remove-duplicates` no longer holds the templates it dropped), unless it was run with
`--no-umi`.

See also: [Consensus Calling](consensus-calling.md), [Duplex Consensus Calling](duplex-consensus-calling.md), [Best Practices](best-practices.md)

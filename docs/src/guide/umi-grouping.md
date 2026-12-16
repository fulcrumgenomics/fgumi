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
Earlier releases also used it, like the since-removed `--parallel-group-min-templates`, at
`--threads` greater than 1 to select a parallel UMI assigner. Every strategy now gives identical
output at every `--threads` value, so the MI numbering of a multi-threaded run that used either
flag, `--strategy paired` included, can differ from an earlier release, and runs can be slower
wherever a position group keeps the pairwise scan or is too small for the pool (see [Performance
Tuning](performance-tuning.md#umi-assignment-threads-group-and-dedup)).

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
input, which is what template-coordinate sort guarantees. Other orderings (queryname,
coordinate, FASTQ-order) can split mapped molecules across small groups and assign distinct
`MI` values to reads that should share one.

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

A half-mapped template (a read pair with exactly one mapped primary read) is keyed by its mapped
end, and a cross-contig pair (both primaries mapped, to different contigs) by its lower end; left
alone, both sort after the same-contig pairs of that contig. By default, `fgumi zipper` stamps them
so that they sort first on that contig instead:

- both primaries of a half-mapped template, and its secondary and supplementary records, get a
  "first" `tc` tag that sorts the whole template to the head of the mapped read's contig, ahead of
  every full pair;
- both primaries of a cross-contig pair, and its secondary and supplementary records, get a
  "cross-first" `tc` tag that sorts the pair right after the half-mapped templates of its lower
  contig.

Same-contig pairs and unmapped templates are unaffected. Pass `--no-half-mapped-join` to stamp
neither form; the output uses standard placement. `--skip-tc-tags` adds no `tc`, so it
implies `--no-half-mapped-join` (zipper logs this; giving both is allowed). If inherited placement
stamps would separate secondary or supplementary records from cleaned primaries, zipper rejects
this combination: rerun without `--skip-tc-tags` to regenerate coherent tags. In `fgumi runall`, the
zipper stage stamps the same way and opts out with `--zipper::no-half-mapped-join` or
`--zipper::skip-tc-tags`.

Nothing about the stamping is written to the header: each record's `tc` says how it was stamped,
and the sort reads it. Stamping controls ordering, not molecule joining. Whether it stamps or not,
zipper removes a `tc` its inputs carry on the primaries of a half-mapped template or a cross-contig
pair, so a BAM reverted from stamped output and re-aligned sorts only as this run stamps it.
`samtools sort` and fgbio ignore `tc`, so they place these templates back where they would sort
unstamped, and such a file then fails `--verify` (in `fgumi sort`, `group` and `dedup`); sort it
with `fgumi sort --order template-coordinate` instead.

fgumi 0.9.0 and earlier misread these two `tc` forms: on a stamped file their `sort` misplaces
secondary and supplementary records and their `dedup` drops them without an error. Run every step
after `zipper` with a version that writes the stamps, or pass `--no-half-mapped-join` to `zipper`
if a later step has to run an older fgumi.

`fgumi merge --order template-coordinate` warns when its inputs mix stamping (a stamped and an
unstamped half-mapped template, or a stamped and an unstamped cross-contig pair), once per kind,
naming a read of each (not the input, which a merged record does not record), and merges as usual;
the unstamped templates sort at their own positions, apart from stamped copies of the same
template. Where they come from `fgumi zipper --no-half-mapped-join` or `--skip-tc-tags`, an older
fgumi or another tool, running `fgumi zipper` without those options before sorting stamps them.
Mixed stamping also arises within one file when a tool unmaps reads after zipper: for example,
`fgumi clip` unmapping a fully clipped read of a pair leaves a half-mapped template that zipper
never stamped beside stamped ones. The check is best-effort: it finds an unstamped template when no
other unstamped primary read of its kind comes between its two primary reads, which
template-coordinate order gives when each primary read whose mate is mapped has the `MC` tag (the
unmapped read of a half-mapped template, both reads of a cross-contig pair). `fgumi sort` does not
check.

Stamping moves only pairs. An unpaired mapped read (a single-end fragment) at the same position
and strand as a half-mapped template stays at the contig end, so in a library that mixes fragments
and pairs, `fgumi group` no longer sees the two next to each other and gives them separate
molecules, where without stamping they could share one.

`fgumi group` and `fgumi dedup` key a half-mapped template by its mapped end whichever of its two
primary reads comes first (`fgumi group` writes a template's R1 first, so a template with only R2
mapped has its unmapped read first). Given `MC`, the unmapped read is keyed by its mate's unclipped
5' end; without `MC`, it takes its mate's key and `MC`. Without `MC`, a template-coordinate sort
places the unmapped read at its mate's leftmost position rather than at the mate's 5' end, so other
templates can sort between the two reads (when the mapped read is reverse, or forward and clipped
at its start). `group` and `dedup` join the two reads again and group the template at its mapped
end, as if its reads had been next to each other, holding the groups in between until they do;
earlier versions grouped the unmapped read apart and dropped it as an unmapped template. The
template's secondary and supplementary records that follow the joined read go with it. The
unmapped read is given its mate's `MC` (as `fgumi zipper` would have), whether or not the input had
the two apart, so the output stays in template-coordinate order. A read whose mate comes right
after it is always grouped with it. Which read comes first is judged by the two primaries: a
secondary or supplementary record of the template that sorts before them (it ties with the mapped
read) changes nothing. Otherwise an unmapped read waits until the input passes its position by
twice the longest read seen so far (its mate's 5' end is at most a read length, plus clipping and
deletions, away), and a forward mapped read waits until the input passes its alignment start,
where the sort places its mate; a mapped read the sort keys by its `tc` tag (the "first" form
`fgumi zipper` stamps on a half-mapped template) never waits, since the sort places its mate next
to it, while one whose `tc` the sort does not key by (a pair's form) waits like an unstamped read
(an unmapped read without `MC` waits whether or not it is stamped). A wait also ends where the input leaves the block of template-coordinate order
it began in: positions start again from a contig's start at each block (stamped templates, pairs,
templates with one mapped primary, each contig in turn, then the unmapped templates), and the sort
keeps a template's two reads in one block. So what is held at any time is the groups whose sort
position lies in one block within one window of the oldest waiting read: it depends on read length
and depth, not on the input's size, and is not counted in `--max-memory`. A read whose other
primary does not come in time (missing from the input, or past the window with other templates
between, as after a deletion longer than a read) is grouped on its own: an unmapped read on its
own, which the template filter counts as unmapped, and a mapped read without its mate. One warning
per kind at the end of the run gives their count; add `MC` tags (as `fgumi zipper` does) and sort
again to group them with their mates.

Reads grouped by `fgumi group` with the same MI will share the same outer start/stop coordinates.
Because 5' coordinates are strand-aware, reads from opposite strands with the same UMI and
position will not be grouped together (they belong to different strands of the same duplex
molecule).

See also: [Consensus Calling](consensus-calling.md), [Duplex Consensus Calling](duplex-consensus-calling.md), [Best Practices](best-practices.md)

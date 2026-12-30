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
(e.g. cell-free DNA fragments that fall outside the target region) but should still be counted.
They are grouped by UMI within each library and cell barcode, apart from mapped templates:

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --allow-unmapped
```

`--allow-unmapped` includes fully unmapped templates and also accepts query-grouped input
(`SO:queryname` or `GO:query`); it does not choose the UMI assigner. Query-grouped input may
contain mapped templates, but query grouping alone can split their families. The unmapped reads of
each library and cell barcode must be together: if several libraries or cells alternate, or mapped
templates lie between the unmapped reads, `fgumi group` stops with an error. Sort such input with
`fgumi sort --order template-coordinate`, which also groups mapped templates by position.

An unmapped read flagged as having a mapped mate, but with no mate position, does not sort with the
other unmapped reads, so sorted input can fail too. The error names such a read; correct the flags
with, for example, `samtools fixmate`, and sort again.

In template-coordinate input, the fully unmapped templates of a library (and cell) form one position
group, so with `--allow-unmapped` memory grows with their number. Without it they are discarded as
they are read.

Earlier releases also used `--allow-unmapped`, like the since-removed
`--parallel-group-min-templates`, at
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

The `edit`, `adjacency`, and `paired` strategies use the `--edits` parameter to control matching of non-identical UMIs. The half-mapped join uses the same `--edits` to bound a half-mapped template's whole UMI (see [Matching rule](#matching-rule)).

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

## Half-Mapped Templates

A half-mapped template is a read pair with exactly one mapped primary read. By default, on input
stamped by `fgumi zipper` (see [Stamped input](#stamped-input)), `fgumi group` gives each
half-mapped template the `MI` of the molecule it copies and writes it inside that molecule's
reads, so `fgumi group | fgumi simplex` (or `duplex`, `codec`) needs no sort in between. This
includes molecules whose two reads map to different contigs: a copy at either end joins them, and
those are written on their far contig (see [Matching rule](#matching-rule)).

With `--no-half-mapped-join`, `group` keys a half-mapped template by its one mapped end and groups
it with the other templates keyed by that end (other half-mapped templates, and unpaired
fragments), never with full pairs, so it gets its own `MI` even when it is a copy of a molecule
made of full pairs. The join groups unstamped templates as the opt-out does. Unless `fgumi zipper`
stamped them, each contig's half-mapped templates arrive in template-coordinate order as one block
after all of that contig's full pairs.

`fgumi group` and `fgumi dedup` key a half-mapped template by its mapped end, whichever of its two
primary reads comes first (`group` writes a template's R1 first, so a template with only R2 mapped
has its unmapped read first). The unmapped read takes that end from its `MC` tag, so both commands,
with or without the join, stop with an error on an unmapped read whose mate is mapped but which has
no `MC` (unless the mate has no CIGAR, so there is none to give). Without the tag a
template-coordinate sort places the read at its mate's leftmost position instead of its 5' end,
where other templates can come between the two reads. `fgumi zipper` adds `MC`; run it and sort
again.

Half-mapped copies are often lower in quality than the pairs they join: a poor read is one reason a
mate did not map. When you call consensus on joined output with `simplex` or `duplex`, set
`--min-input-base-quality 20` rather than the default of 10, so their weak bases do not count
against the pairs' (see [Best Practices](best-practices.md#step-13a-joining-half-mapped-templates)).
The caller weighs each base by its quality, but counts every disagreeing base as one error whatever
its quality. At the default setting, a poor half-mapped copy can therefore leave the consensus bases
correct and still raise the error rate enough for `fgumi filter` to reject the molecule.

### Matching rule

A half-mapped template joins the molecule that `--strategy` would group it with if its other read were
mapped. Its candidates are the molecules of full pairs that share its mapped end (library, cell
barcode, contig, unclipped 5' position and strand), at either their lower or their upper end. The
full pairs' molecules are settled first, and half-mapped templates never change them. UMIs are then
linked in rounds:

1. A UMI joins the molecule of the closest full-pair UMI at the end that links it.
2. A UMI not linked yet joins through the closest half-mapped UMI linked in the round before, and so
   on until a round links nothing. So an error on an error is followed as it is among full pairs.
   `half_mapped_joined_chained` counts the templates joined this way.

What links two UMIs is the strategy's own rule:

- `identity` links equal UMIs only, and `edit` links UMIs within `--edits`.
- `adjacency` and `paired` link equal UMIs, and UMIs within `--edits` when the UMI being joined is no
  more abundant than an error would be: at most half as many templates as the UMI it joins, plus
  one. For example, with `--edits 1`, one full pair with UMI `AAAA`, and at its end one half-mapped
  template with `AAAT` and one with `AATT`: `AAAT` joins the pair, and `AATT` joins through `AAAT`.
  Two half-mapped templates with `AAAT` would not join that one pair.

How UMIs are compared:

- `--edits` bounds the whole UMI, both segments together, as it does for full pairs. Unlike full
  pairs, whose UMIs too long to encode (see above) are matched exactly only, a half-mapped template
  is matched within `--edits` whatever its UMI's length. A two-segment UMI is read the way the mapped
  read reads it, its own segment first, so it is compared with the same segment of each full pair at
  that end.
- A UMI with no dash is one segment. A UMI of three or more segments is compared whole. UMIs with
  different dash layouts or segment lengths are never compared, unless `--min-umi-length` is given:
  dashes are then ignored and bases are compared over the shorter length, so `AC-GT` and `A-CGT`
  match. A UMI containing an `N` never joins.
- Closest is fewest mismatches in the whole UMI. With the `paired` strategy it is fewest mismatches
  in the segment of the mapped end (the segment its mapped read reads), then fewest in the whole
  UMI, since only `paired` says a UMI's two segments are those read with R1 and R2 (they may come
  from index reads, for example). For example, with `--edits 2` a half-mapped pair with UMI
  `AAAA-CCCC`, mapped by the read that reads `AAAA`, joins a molecule with UMI `AAAA-CCGG` (no
  mismatch in its segment, two in all) over one with `AAAT-CCCC` (one in its segment, one in all).
  With `adjacency` or `edit` it joins the second.
- If the closest UMIs are of two molecules, the template joins neither, and nothing joins through it.
  If no round reaches its UMI, it joins nothing. So structural-variant evidence is kept (fgbio issues
  #768 and #948). Neither is recorded in the output: `group` counts ties in `half_mapped_ambiguous`,
  and a tied template is written like any other that joins nothing.
- A half-mapped template is compared with every molecule that has its one end, where a full pair is
  compared only with those that have both of its ends. With short UMIs at a deep end, some of those
  molecules match by chance: with a random 6-base UMI and `--edits 1`, an unrelated molecule matches
  with probability 19/4096, about 0.5%. Two 8-base segments make that about 1 in 90 million. With
  short UMIs, use `--edits 0` or `--no-half-mapped-join` if such joins matter.

The result depends only on the UMIs at the end and how many templates have each, not on base
qualities or the order of the input. Running `group` on its own output changes no molecule, except
that a half-mapped template that joined nothing may be grouped with an unpaired fragment at its end,
as the end of this section says.

- With the `paired` strategy the template takes the `/A` or `/B` suffix of the matched entry when
  its mapped read is the same read number as the entry's, and the other suffix otherwise. When the
  read numbers differ, the template is from the other strand, so its UMI is compared swapped
  (`B-A` against `A-B`), as full pairs of the two strands are. With other strategies only entries
  with the same read number are candidates.
- A molecule of pairs whose two reads map to different contigs is matched at both ends: at its
  lower end (on the lower contig) and at its far end (on the far contig), each time together with
  the molecules of pairs on one contig at that end: the closest wins, and a tie between them joins
  nothing. A molecule that no template links at its lower end, and that `fgumi sort` marked as having
  no half-mapped template at its far end (see
  [Template-Coordinate Sort Order](#template-coordinate-sort-order)), is written where it is, at the
  head of its lower contig. Any other is carried to its far contig and written there, with every
  template joined to it at either end, after the far contig's pairs on one contig and before its
  half-mapped leftovers and fragments. Every record of it takes the "carried" form of `tc` (its
  two ends, with 8 added to the last value; a joined template's form adds 2 as well), which is
  what sorts it there. A far contig with no records of its own still gets its molecules, where
  the stream passes it, before the unmapped templates. `fgumi sort`, `fgumi merge` and `--verify`
  keep this order; `samtools sort` and fgbio, which ignore `tc`, place such molecules back at their
  lower end. Running `group` again on its output reads a carried molecule as an ordinary group
  where it sits on its far contig, with the templates joined to it, and does not carry it again.
  A file whose carried molecules are elsewhere (before their far contig's pairs, after its
  fragments, or on their lower contig) fails, naming a read of the molecule.

A joined template also gets the molecule's template coordinate in its `tc` tag, on every record, in
a "joined" form: the last value (the second end's strand) has 2 added, so a reader never takes it
for the older form that copied a template's one primary into both ends. A template held at the head
of its contig that joins nothing is written at the end of its contig with the one-primary form of
`tc` (at its mapped end), grouped among the other leftovers at that end as with
`--no-half-mapped-join`, but never with an unpaired fragment there: the fragment is grouped after
the leftovers, apart from them. Running `group` again on the output may put such a leftover and
fragment in one molecule, since both then arrive at the contig end. `group` drops secondary and
supplementary records, as it does with `--no-half-mapped-join`.

### Stamped input

The join needs each contig's half-mapped templates ahead of its full pairs, and it decides from
each record's `tc` tag. By default `fgumi zipper` stamps both primaries of each half-mapped
template, and its secondary and supplementary records, with a "first" `tc` tag that sorts the whole
template to the head of the mapped read's contig, ahead of every full pair. It stamps both
primaries of each cross-contig pair (both primaries mapped, to different contigs), and its secondary
and supplementary records, with a "cross-first" `tc` tag that sorts the pair right after the
half-mapped templates of its lower contig. Same-contig pairs and unmapped templates are unaffected.
`fgumi sort --order template-coordinate` puts them there, and `group` streams the result:

```bash
fgumi zipper ... \
  | fgumi sort --order template-coordinate ... \
  | fgumi group ...
```

`fgumi zipper --no-half-mapped-join` stamps neither form, so the output uses standard placement;
`--skip-tc-tags` adds no `tc`, so it implies `--no-half-mapped-join` (zipper logs this; giving both
is allowed). If inherited placement stamps would separate secondary or supplementary records from
cleaned primaries, zipper rejects this combination: rerun without `--skip-tc-tags` to regenerate
coherent tags. Whether it stamps or not, zipper removes a `tc` its inputs carry on the primaries of
a half-mapped template or a cross-contig pair, so a BAM reverted from stamped output and re-aligned
sorts only as this run stamps it. `fgumi sort` adds no stamp.

**Unstamped input is not joined.** On input whose half-mapped templates carry no stamp (from
`fgumi zipper --no-half-mapped-join` or `--skip-tc-tags`, or another tool), `group` processes them
as with `--no-half-mapped-join`: the records (apart from such a `tc`, below) and their molecules
are the same, and the grouping metrics add the half-mapped columns, with every half-mapped template
counted in `half_mapped_late`. A `tc` that fgumi does not read on the primary records of such a
template (as `fgumi clip` can leave) is removed, so the template is written as unstamped input is
and a `group` run on the output takes it as unstamped again, with the fragments at its end (its
place in the sort is the same with or without that `tc`); one on its secondary or supplementary
records alone (as `fgumi zipper --no-half-mapped-join` writes them) leaves its primaries without a
`tc`, and `group` drops those records. At the end of the run one
warning names their count and the fix: re-run `fgumi zipper` (without those options), then
`fgumi sort --order template-coordinate`.
In `fgumi runall`, a chain that merges (zipper or a fused align) stamps in the merge, as
`fgumi zipper` does by default; a chain that does not (for example `--start-from sort`,
`--zipper::no-half-mapped-join` or `--zipper::skip-tc-tags`) does not add stamps. Its unstamped
half-mapped templates do not join, with the same warning. Stamped input still joins.
With `--group::no-half-mapped-join` or `--dedup::no-half-mapped-join` the chain neither joins nor
stamps.

**Mixed input is warned about.** A stream that mixes stamped and unstamped half-mapped templates,
or stamped and unstamped cross-contig pairs, is processed: each record is joined or not by its own
`tc`, so the stamped templates are joined as usual and the unstamped ones are left as
`--no-half-mapped-join` leaves them, apart from stamped copies of the same template. Mixing costs
only joins. `group` logs one warning per kind, naming a read of each, and says how to stamp the
unstamped ones where that is possible: if they come from `fgumi zipper --no-half-mapped-join` or
`--skip-tc-tags`, an older fgumi or another tool, run `fgumi zipper` without those options before
sorting. The end-of-run count of unstamped half-mapped templates then refers to that warning
instead of repeating it. With `--no-half-mapped-join` nothing is joined, so there is no such
warning. Valid fgumi output can mix: a tool that unmaps reads after zipper, such as `fgumi clip`
unmapping a fully clipped read of a pair, leaves a half-mapped template zipper never stamped beside
stamped ones; so can files from both kinds of zipper run, merged. `fgumi merge --order
template-coordinate` gives the same warning; `fgumi sort` does not check. The check is best-effort:
it finds an unstamped template when no other unstamped primary read of its kind comes between its
two primary reads, which needs the `MC` tag on each primary read whose mate is mapped (the unmapped
read of a half-mapped template, both reads of a cross-contig pair).

Pass `--no-half-mapped-join` to `group` to skip the join. Query-grouped input, which
`--allow-unmapped` accepts, is not in the order the join reads, so it is never joined: `group`
processes it as with that flag, stamped or not, and logs that it does.

A file with both read groups that have no `LB` and read groups with `LB:unknown` is not joined either:
the two are one library to `group` but are sorted as two, and the join needs each library's
templates together. `group` warns, and processes the file as with that flag. To join its half-mapped
pairs, give every read group an `LB` before sorting.

The join's output has no templates waiting at the head of their contig (the one-primary form of
`tc` places leftovers at the contig end, and the "carried" form places molecules across contigs on
their far contig); a later `fgumi sort` keeps that order, since it reads the same `tc` tags.

A stamped file sorted again by another tool (`samtools sort` or fgbio, which ignore `tc`) has its
stamped templates (half-mapped templates and cross-contig pairs) among or after the full pairs of
their contig, where they could no longer be joined. `group` fails on the first one it finds, naming
the read, rather than leave them unjoined; sort such a file with
`fgumi sort --order template-coordinate` first, or pass `--no-half-mapped-join`. With
`--no-half-mapped-join`, `group` takes a stamped file's records as ordinary groups where they sit,
and its output stays in that order. A leftover of an earlier join (one-primary `tc`) is already
resolved: running `group` again on its own output passes it through without counting it late.

A lone mate (a mapped read whose unmapped mate's record is missing) is never joined, unless an
earlier join already placed it in a molecule, where it stays. Nor does a half-mapped template join
through a read of a full pair whose mate's record is missing: only pairs with both primary records
are matched. Zipper stamps only templates with both primary reads present, so a lone mate usually has no stamp and sorts after the
full pairs of its contig. One whose other primary was removed after zipper stamped it (by a filter,
say) keeps the "first" `tc` and sorts at the head of its contig; `group` defers it to the end of
the contig, where it would sort unstamped, and writes it there with the one-primary form of `tc`.
Either way it is counted late, once. An unmapped read whose mapped mate was removed after stamping
(kept with `--allow-unmapped`) is deferred the same way, but not counted: it is not half-mapped.
The end-of-run warning counts lone mates apart from unstamped templates, since re-running zipper
does not help them.

Stamping moves only pairs. An unpaired mapped read (a single-end fragment) at the same
position and strand stays at the contig end, so in a library that mixes fragments and pairs, a
stamped half-mapped pair and a fragment are no longer next to each other and get separate
molecules, where unstamped input could give them one.

`samtools sort` and fgbio ignore `tc`, so they place joined templates back at the contig end, away
from their molecule. Use `fgumi sort` after any step that must keep the joined layout. A stamped
file sorted by `samtools sort` also fails `--verify` (in `fgumi sort`, `group` and `dedup`), whose
order places stamped templates first.

fgumi 0.9.0 and earlier misread the stamps: on a stamped file their `sort` misplaces secondary and
supplementary records and their `dedup` drops them without an error. Run every step after `zipper`
with a version that writes the stamps, or pass `--no-half-mapped-join` to `zipper` if a later step
has to run an older fgumi.

### Metrics

When it joins, `group`'s `grouping_metrics.txt` file keeps fgbio's five columns and adds eight
more (see [`UmiGroupingHalfMappedMetrics`](../metrics/umi-grouping-half-mapped-metrics.md)), all
counts of half-mapped templates: `half_mapped_seen`, `half_mapped_joined_lower`,
`half_mapped_joined_upper`, `half_mapped_ambiguous` (two molecules were as close),
`half_mapped_no_match` (no UMI links it), `half_mapped_late`,
`half_mapped_joined_cross` and `half_mapped_joined_chained`. `half_mapped_seen` is the sum of the
five before the last two.
`half_mapped_joined_cross` counts again those of `half_mapped_joined_lower` and
`half_mapped_joined_upper` joined to a molecule across contigs, and `half_mapped_joined_chained`
those joined through another half-mapped template. Templates an earlier join already
resolved are not counted: one placed inside a molecule (joined `tc`) is matched to it again, and a
leftover (one-primary `tc`) is passed through, so running `group` again on its own output reports
zeros for them. An unstamped template counted in `half_mapped_late` stays unstamped in the output
(a `tc` fgumi does not read is removed), so it is counted there again; a lone mate deferred with
the "first" `tc` is written with the one-primary form, so it is not. With `--no-half-mapped-join`
the file has fgbio's five columns only.

### Marking duplicates

By default `fgumi dedup` marks a half-mapped template as a duplicate, whatever its score, when it is
a copy of a full pair. It decides that by the same [matching rule](#matching-rule) as `group`, under
its own `--strategy` and `--edits`, at either end of a pair whose reads map to two contigs. A
half-mapped template never makes a full pair a duplicate, nor changes which pair is kept. Like
`group`, it needs [stamped input](#stamped-input), and deduplicates unstamped half-mapped templates
as with `--no-half-mapped-join`, with the same warnings. It does the same for a whole file that has
both read groups with no `LB` and read groups with `LB:unknown`. Three things are `dedup`'s own:

- A template is marked only if its strand of the molecule has a full pair, since `dedup` keeps the
  two strands of a molecule as separate duplicate sets.
- A template as close to two molecules as to any is marked if either has a full pair on its strand:
  it is a copy of one of them, whichever that is. `group` leaves it out of both.
- With `--no-umi`, any full pair at its end makes it a copy.

A lone mate (a mapped read whose unmapped mate's record is missing) is never marked as a copy of a
pair. One that `group` joined to a pair before its mate was removed stays beside that pair, and is
deduplicated only with the other such lone mates at its end.

Stamped half-mapped templates that are no copies are deduplicated with each other, end by end, and
not with the unpaired fragments there. `dedup` writes all of them at the end of their contig, and
pairs across contigs where they are. A copy keeps an `MI` of its own, all its records are marked, and
it counts in `duplicate_orphans`. The log gives the numbers of half-mapped templates seen, marked
and late.

### Deduplicating joined output

`fgumi dedup` on `group`'s joined output, with the same options, marks the templates that
`fgumi dedup` on `group`'s input marks, with one exception. A template that `group` left out because
two molecules were as close is not marked, since the output does not say that it was tied. To mark
ties too, run `dedup` on the output of `fgumi sort` rather than on `group`'s.

What `group` did not join is not compared with the full pairs again, so a `dedup` with looser
options than `group`'s (more `--edits`, or `--no-umi`) does not mark more of them. Running `dedup`
again on its own output marks the same templates.

Merge files before deduplicating them, not after. `dedup` writes the half-mapped templates it keeps
as resolved, so those kept in two files deduplicated apart are not compared with each other, or with
the other file's pairs, when the merged file is deduplicated.

### Memory

When it joins, `group` keeps the records the join holds within a quarter of `--max-memory`: each
contig's half-mapped templates, the groups of full pairs waiting for an upper-end match, and the
molecules across contigs set aside until the input reaches their far contig. The queues between the
pipeline's steps get the rest of `--max-memory`. Past its quarter the join spills records to
temporary files and reads them back when it needs them; it logs what it spilled and the most the
files held at once. It hands groups on in batches of at most a sixteenth of its quarter, or of one
group if that group is larger, so it never reads many large groups back at once.

A few things sit outside the quarter: per-thread working memory, as without the join; the keys of
what is held (the UMI of each half-mapped template, and a few words for each template or molecule
held); and the spill files' own buffers, a few tens of megabytes. A very small `--max-memory`
therefore spills early but does not shrink the process below that. `group` logs the peak of the held
templates' keys at debug level. To size `--max-memory` for your data, measure the peak memory of a
run, for example with `/usr/bin/time -v` on Linux or `/usr/bin/time -l` on macOS.

The files go to the sort's temporary directories (`--sort::tmp-dir` in a `runall` that sorts,
else `FGUMI_TMP_DIRS` when set, else the system's temporary directory), spread across them as the
sort spreads its own. A `runall` with no sort stage (for example `--start-from group`) ignores
`--sort::tmp-dir`, and the join uses `FGUMI_TMP_DIRS`. A file whose contents have all been read
back is deleted, so the files hold about what is still on disk, not everything spilled. The output
never depends on `--max-memory` or `--threads`: a smaller budget changes only how much is written
to disk.

`dedup`'s join has the same quarter and the same temporary directories, and spills the same way. It
holds each contig's half-mapped templates until the pairs at their ends have gone by, then until
the contig ends, where it writes them. For pairs across contigs it keeps only the far end's position
and UMI until the input reaches the far contig, since it writes the pairs where they are. The keys
of the held templates stay in memory, as in `group`.

These figures are estimates, not measurements. They assume the largest contig holds about 8% of
the data, 1% of pairs are half-mapped, and an uncompressed pair is about 800 bytes:

| Data | Held half-mapped templates, largest contig |
|------|--------------------------------------------|
| Panel, 50M pairs | ~30 MB |
| Exome, 100M pairs | ~65 MB |
| 30x genome, 450M pairs | ~290 MB |

Output held for upper-end matches spans about one insert size near hits: a few MB at 1,000x,
about 270 MB at 100,000x amplicon depth. A single-contig reference multiplies the first table by
about 12, and a 5-10% half-mapped rate scales it linearly.

### Cross-contig cost

A molecule across contigs that a half-mapped template may join is held, and may spill, until the
input reaches its far contig. `fgumi sort` marks the pairs that none could join at their far end, and
those that none joins at the lower end either are not held. After `fgumi merge`, which clears the
marks, or on input sorted by an older fgumi, every such molecule is held: on libraries with many
pairs across contigs, such as CODEC, that takes noticeably more CPU, wall time and temporary disk.
Sort the merged file again to avoid that, or pass `--no-half-mapped-join`. To bound its memory,
`fgumi sort` also leaves every pair unmarked when the half-mapped templates of the input have more
than about 14.7 million distinct mapped ends.

### Differences from fgbio

fgbio's `GroupReadsByUmi` groups a half-mapped pair with the other templates keyed by its one
mapped end (other half-mapped pairs, and unpaired fragments), never with full pairs, which
matches `fgumi group --no-half-mapped-join`. It has no equivalent of the join. fgbio's sort,
like `samtools sort`, ignores `tc`, so on `group`'s joined output it would move joined templates
back to the end of their contig and molecules across contigs back to their lower contig.

## Template-Coordinate Sort Order

By default, `fgumi group` requires template-coordinate sorted input: the header must advertise
`SO:unsorted`, `GO:query`, and `SS:template-coordinate`. With `--allow-unmapped`, query-grouped
input (`SO:queryname` or `GO:query`, including output from `fgumi extract`) is also accepted.
In that input the unmapped reads of each library and cell barcode must be together, and query
grouping alone can split the families of mapped templates. `fgumi group` does **not** sort
internally; to group mapped templates by position, pre-sort with:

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

With more than 16,383 reference sequences, the sort key holds only part of each cell barcode's
hash, so on rare occasions the templates of two cells interleave at one position. `fgumi group`
and `fgumi dedup` still group each cell separately, provided the input was sorted by the same
build of `fgumi`: a build for a different CPU, or another version, may hash barcodes differently
and split such a cell's molecules.

Read groups with no `LB` and read groups with `LB:unknown` are one library to `fgumi group` and
`fgumi dedup`, as in fgbio, but two to the sort. If a file has both, molecules are assigned
correctly. But where several cells or a third library share a position, `simplex-metrics`,
`duplex-metrics` and `--metrics` of the consensus commands can count a cell's reads from the two as
separate coordinate groups, where `fgumi runall` counts them as one. `runall` can also write the
consensus reads in another order than the separate commands.
Give every read group an `LB` to avoid both.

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

`fgumi zipper` stamps half-mapped templates and cross-contig pairs, in `tc`, so that they sort first
on their contig instead of after its same-contig pairs (see [Stamped input](#stamped-input)).

`fgumi sort --order template-coordinate` also records, in the `tc` of each stamped cross-contig pair,
whether the file holds no stamped half-mapped template at the pair's far end (the same contig,
unclipped 5' position and strand). It adds 16 to the `tc`'s last value when there is none, whatever
the input said, and `group` need not hold such a pair for a copy there. `fgumi merge` clears that
mark, because its inputs were sorted apart and one may hold a template at the far end of a pair in
another; sorting the merged file sets it again. The mark does not change the sort order, and without
it `group` only holds more. A pair without the mark may still have no such template: `sort` marks
none when the half-mapped templates have more than about 14.7 million distinct ends, to bound its
memory.
Reads grouped by `fgumi group` with the same MI will share the same outer start/stop coordinates.
Because 5' coordinates are strand-aware, reads from opposite strands with the same UMI and
position will not be grouped together (they belong to different strands of the same duplex
molecule).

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

Families and duplicate calls change only where a primary alignment is hard-clipped. The sort
position can also change for a hard-clipped secondary or supplementary record without a `tc` tag.

See also: [Consensus Calling](consensus-calling.md), [Duplex Consensus Calling](duplex-consensus-calling.md), [Best Practices](best-practices.md)

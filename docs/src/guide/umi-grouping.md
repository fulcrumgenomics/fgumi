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
they are written on their far contig (see [Matching rule](#matching-rule)).

With `--no-half-mapped-join`, `group` keys a half-mapped template by its one mapped end and groups
it with the other templates keyed by that end (other half-mapped templates, and unpaired
fragments), never with full pairs, so it gets its own `MI` even when it is a copy of a molecule
made of full pairs. It does so whichever of the template's two primary reads comes first (`group`
writes a template's R1 first, so a template with only R2 mapped has its unmapped read first): given
`MC`, the unmapped read is keyed by its mate's unclipped 5' end, and without `MC` it takes its
mate's key and `MC` (below). The join groups unstamped templates as the opt-out does.
Unless `fgumi zipper` stamped them (see [Stamped input](#stamped-input)), each contig's half-mapped
templates arrive in template-coordinate order as one block after all of that contig's full pairs.

Without `MC` on the unmapped read, a template-coordinate sort places that read at its mate's
leftmost position rather than at the mate's 5' end, so other templates can sort between the two
reads of a half-mapped template (when the mapped read is reverse, or forward and clipped at its
start). `group` and `dedup` join the two reads again and group the template at its mapped end, as
if its reads had been next to each other, holding the groups in between until they do; earlier
versions grouped the unmapped read apart and dropped it as an unmapped template. The template's
secondary and supplementary records that follow the joined read go with it. The unmapped read is
given its mate's `MC` (as `fgumi zipper` would have), whether or not the input had the two apart,
so the output stays in template-coordinate order. A read whose mate comes right after it is always
grouped with it. Which read comes first is judged by the two primaries: a secondary or
supplementary record of the template that sorts before them (it ties with the mapped read) changes
nothing. Otherwise an unmapped read waits until the input passes its position by twice the longest
read seen so far (its mate's 5' end is at most a read length, plus clipping and deletions, away),
and a forward mapped read waits until the input passes its alignment start, where the sort places
its mate; a mapped read the sort keys by its `tc` tag (the "first" form `fgumi zipper` stamps on a
half-mapped template) never waits, since the sort places its mate next to it, while one whose `tc`
the sort does not key by (a pair's form) waits like an unstamped read (an unmapped read without
`MC` waits whether or not it is stamped). A wait also ends where the
input leaves the block of template-coordinate order it began in: positions start again from a
contig's start at each block (stamped templates, pairs, templates with one mapped primary, each
contig in turn, then the unmapped templates), and the sort keeps a template's two reads in one
block. What is held is bounded in [Memory](#memory). A read whose other primary does not come in
time (missing from the input, or past the window with other templates between, as after a deletion
longer than a read) is grouped on its own: an unmapped read on its own, which the template filter
counts as unmapped, and a mapped read without its mate. One warning per kind at the end of the run
gives their count; add `MC` tags (as `fgumi zipper` does) and sort again to group them with their
mates.

By default, `fgumi dedup` marks a half-mapped template keyed by its mapped end as a duplicate
when it is a copy of a full pair, by the same [matching rule](#matching-rule) under its own
`--strategy` (the segment of the mapped end ranks first only with `paired`), except that with UMIs
only ends of the same read number are candidates, under every strategy: `dedup` keeps the two
strands of a molecule as separate duplicate sets, whereas `group` with `paired` joins a copy from
the other strand to the molecule as its `/B` strand. This never marks the full pair (but see
[Deduplicating joined output](#deduplicating-joined-output) for templates `group` already placed
among a molecule's pairs). `dedup --no-half-mapped-join` (in `runall`,
`--dedup::no-half-mapped-join`) opts out, and its output on unstamped input is then as it was
before the join existed.

### Matching rule

A half-mapped template joins a molecule when its mapped end (library, cell barcode, contig,
unclipped 5' position and strand) is an end of that molecule's full pairs, at either the lower or
the upper end, and the UMIs agree:

- `--edits` bounds the whole UMI, as it does for full pairs: the mismatches of both segments
  together. Unlike full pairs, whose UMIs too long to encode (see above) are matched exactly only, a
  half-mapped template is matched within `--edits` whatever its UMI's length. A two-segment UMI is
  read the way the mapped read reads it, its own segment first, so it is compared with the same
  segment of each full pair at that end. For example, with `--edits 1` a molecule with UMI `AAA-CCC`
  is not matched by a half-mapped pair with UMI `AAA-GTG` (three mismatches), but is matched by one
  with UMI `AAA-CCG` (one mismatch).
- A UMI with no dash is one segment. A UMI of three or more segments is compared whole. UMIs with
  different dash layouts or segment lengths are never compared; with `--min-umi-length`, bases are
  compared over the shorter length. A UMI containing an `N` never joins.
- The template is compared with every UMI in the molecule, and the closest molecule wins. With
  the `paired` strategy, closest is fewest mismatches in the segment of the mapped end (the
  segment its mapped read reads), then fewest in the whole UMI. For example, with `--edits 2` a
  half-mapped pair with UMI `AAAA-CCCC`, mapped by the read that reads `AAAA`, joins a molecule
  with UMI `AAAA-CCGG` (no mismatch in its segment, two in all) over one with `AAAT-CCCC` (one in
  its segment, one in all). A UMI with no dash, or of three or more segments, is its own segment,
  so only the whole UMI counts. With every other strategy (`identity`, `edit`, `adjacency`),
  closest is fewest mismatches in the whole UMI alone, since only `paired` says a UMI's two
  segments are those read with R1 and R2 (they may come from index reads, for example). The same
  pair then joins the molecule with UMI `AAAT-CCCC` (one mismatch) over `AAAA-CCGG` (two), and is
  as close to `AAAT-CCCC` as to `AAAA-CCCG`, so it joins neither. If two different molecules are
  as close, or none is within `--edits`, it joins nothing, so structural-variant evidence is kept
  (fgbio issues #768 and #948).
- A half-mapped template is compared with every molecule that has its one end, where a full pair is
  compared only with those that have both of its ends. With short UMIs at a deep end, some of those
  molecules match by chance: with a random 6-base UMI and `--edits 1`, an unrelated molecule matches
  with probability 19/4096, about 0.5%. Two 8-base segments make that about 1 in 90 million. With
  short UMIs, use `--edits 0` or `--no-half-mapped-join` if such joins matter.
- With the `paired` strategy the template takes the `/A` or `/B` suffix of the matched entry when
  its mapped read is the same read number as the entry's, and the other suffix otherwise. When the
  read numbers differ, the template is from the other strand, so its UMI is compared swapped
  (`B-A` against `A-B`), as full pairs of the two strands are. With other strategies only entries
  with the same read number are candidates.
- A molecule of pairs whose two reads map to different contigs is matched at both ends: at its
  lower end (on the lower contig) and at its far end (on the far contig), each time together with
  the molecules of pairs on one contig at that end: the closest wins, and a tie between them joins
  nothing. Such a molecule is carried to its far contig and written there, with every template
  joined to it at either end, after the far contig's pairs on one contig and before its
  half-mapped leftovers and fragments. Every record of it takes the "carried" form of `tc` (its
  two ends, with 8 added to the last value; a joined template's form adds 2 as well), which is
  what sorts it there. A far contig with no records of its own still gets its molecules, where
  the stream passes it, before the unmapped templates. `fgumi sort`, `fgumi merge` and `--verify`
  keep this order; `samtools sort` and fgbio, which ignore `tc`, place such molecules back at their
  lower end. Running `group` again on its output reads a carried molecule as an ordinary group
  where it sits on its far contig, with the templates joined to it, and does not carry it again.
  A file whose carried molecules are elsewhere (before their far contig's pairs, after its
  fragments, or on their lower contig) fails, naming a read of the molecule. `dedup` matches pairs
  across contigs at both ends the same way, but writes them where they are: a copy of one is
  marked at its lower end against the molecules at that end, and at its far end once the input
  reaches the far contig, against that contig's molecules there. `dedup` given `group`'s joined
  output reads a carried molecule as an ordinary group where it sits.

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
`fgumi zipper --no-half-mapped-join` or `--skip-tc-tags`, or another tool), `group` and `dedup`
process them as with `--no-half-mapped-join`: the records (apart from such a `tc`, below) and their
molecules (or duplicate flags) are the same, and so are the metrics, apart from `group`'s
half-mapped columns, which count every half-mapped template in `half_mapped_late`. A `tc` that
fgumi does not read on the primary records of such a template (as `fgumi clip` can leave) is
removed from them (its place in the sort is the same with or without that `tc`); in `dedup`, its
secondary and supplementary records that sort with its primaries get the one-primary form, as
`fgumi zipper --no-half-mapped-join` writes them (`group` drops such records). So a second run of
either command, or `dedup` on `group`'s output, takes the template as unstamped again, with the
fragments at its end, as the first run did. A secondary or supplementary record that keeps a `tc`
fgumi does not read does not always sort with its primaries: `fgumi clip` leaves the pair's
cross-first `tc` on a supplementary record, which then sorts away from them, and `dedup` finds a
template without primary reads there and filters it out, counted in `filtered_no_primary_reads`
(as without this join; the primaries are still deduplicated). A `tc` on the secondary or
supplementary records alone leaves the primaries without one (`group` drops those records). At
the end of the run one warning names their count and the fix: re-run `fgumi zipper`
(without those options), then `fgumi sort --order template-coordinate`. In `fgumi runall`, a chain
that merges (zipper or a fused align) stamps in the merge, as `fgumi zipper` does by default; a
chain that does not (for example `--start-from sort`, `--zipper::no-half-mapped-join` or
`--zipper::skip-tc-tags`) does not join, with the same warning. With
`--group::no-half-mapped-join` the chain neither joins nor stamps, and with
`--dedup::no-half-mapped-join` it neither marks copies nor stamps.

**Mixed input is warned about.** A stream that mixes stamped and unstamped half-mapped templates,
or stamped and unstamped cross-contig pairs, is processed: each record is joined or not by its own
`tc`, so the stamped templates are joined (in `dedup`, marked) as usual and the unstamped ones are
left as `--no-half-mapped-join` leaves them, apart from stamped copies of the same template. Mixing
costs only joins. `group` and `dedup` log one warning per kind, naming a read of each, and say how
to stamp the unstamped ones where that is possible: if they come from `fgumi zipper
--no-half-mapped-join` or `--skip-tc-tags`, an older fgumi or another tool, run `fgumi zipper`
without those options before sorting. The end-of-run count of unstamped half-mapped templates then
refers to that warning instead of repeating it. With `--no-half-mapped-join` nothing is joined (or
marked), so there is no such warning. Valid fgumi output can mix: a tool that unmaps reads after
zipper, such as `fgumi clip` unmapping a fully clipped read of a pair, leaves a half-mapped template
zipper never stamped beside stamped ones; so can files from both kinds of zipper run, merged.
`fgumi merge --order template-coordinate` gives the same warning; `fgumi sort` does not check. The
check is best-effort: it finds an unstamped template when no other unstamped primary read of its
kind comes between its two primary reads, which needs the `MC` tag on each primary read whose mate
is mapped (the unmapped read of a half-mapped template, both reads of a cross-contig pair).

Pass `--no-half-mapped-join` to `group` to skip the join. Query-grouped input, which
`--allow-unmapped` accepts, is not in the order the join reads, so it is never joined: `group`
processes it as with that flag, stamped or not, and logs that it does.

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
earlier join already placed it in a molecule, where it stays. (A read of a full pair whose mate's
record is missing still counts as that pair at both ends, the other taken from its `MC` tag, so a
half-mapped template can join it.) Zipper stamps only
templates with both primary reads present, so a lone mate usually has no stamp and sorts after the
full pairs of its contig. One whose other primary was removed after zipper stamped it (by a filter,
say) keeps the "first" `tc` and sorts at the head of its contig; `group` and `dedup` write it at
the end of the contig, where it would sort unstamped, with the one-primary form of `tc`, wherever
it sits in the input (whatever shares its position, on a contig with pairs or without). Either way
it is counted late, once. An unmapped read whose mapped mate was removed after stamping
(kept with `group --allow-unmapped` or `dedup --include-unmapped`) is deferred the same way, but not
counted: it is not half-mapped. `dedup` never marks a lone mate as a copy of a pair: like any
template, it is deduplicated with the unpaired fragments at its end (one stamped "first" again, at
the end of its contig), as it would be unstamped, so it may be marked as a duplicate of one of them
or they of it. The end-of-run warning counts lone mates apart from unstamped templates, since re-running
zipper does not help them.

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

When it joins, `group`'s `grouping_metrics.txt` file keeps fgbio's five columns and adds seven
more (see [`UmiGroupingHalfMappedMetrics`](../metrics/umi-grouping-half-mapped-metrics.md)), all
counts of half-mapped templates: `half_mapped_seen`, `half_mapped_joined_lower`,
`half_mapped_joined_upper`, `half_mapped_ambiguous` (two molecules were as close),
`half_mapped_no_match` (nothing within `--edits`), `half_mapped_late` and
`half_mapped_joined_cross`. `half_mapped_seen` is the sum of the five before the last.
`half_mapped_joined_cross` counts again those of `half_mapped_joined_lower` and
`half_mapped_joined_upper` joined to a molecule across contigs. Templates an earlier join already
resolved are not counted: one placed inside a molecule (joined `tc`) is matched to it again, and a
leftover (one-primary `tc`) is passed through, so running `group` again on its own output reports
zeros for them. An unstamped template counted in `half_mapped_late` stays unstamped in the output
(a `tc` fgumi does not read is removed), so it is counted there again; a lone mate deferred with
the "first" `tc` is written with the one-primary form, so it is not. With `--no-half-mapped-join`
the file has fgbio's five columns only.

In `dedup`, a half-mapped template marked as a copy has all its records flagged, keeps its own `MI`,
and counts in `duplicate_orphans`. Unless `--no-half-mapped-join`, `dedup` deduplicates a stamped
half-mapped template only with the other stamped half-mapped templates at its end, not with unpaired
fragments, lone mates, unstamped half-mapped templates or templates an earlier join resolved
(one-primary `tc`) there, as `group` keeps it out of their molecules (stamped input has those at the
other end of the contig). An unstamped half-mapped template is deduplicated with the fragments, lone
mates and other unstamped templates at its end, as with `--no-half-mapped-join`, and as `group`
groups it. `dedup` never marks a lone mate as a copy of a pair (it is deduplicated with the
fragments at its end). A template an earlier join resolved is not matched again: it keeps the duplicate flag that join gave it, so running `dedup` again on its own output
marks the same templates, and it is deduplicated apart from the unpaired fragments at its end, so
running `dedup` again never marks a fragment because of one. A late template whose primaries carry a
`tc` fgumi does not read keeps none there (its secondary and supplementary records that sort
with its primaries get the one-primary form), so a second run takes it as unstamped again; `group`
writes its primaries the same way.

### Deduplicating joined output

`fgumi dedup` on `group`'s joined output keys a joined template by its joined `tc`, so it lands in
its molecule's position group. Dedup's own rules then decide its molecule: when its orientation (the
mapped read's strand, an unmapped read counted as forward) is that of the molecule's pairs, as for a
template joined at the upper end of a forward-reverse pair, it is deduplicated with the molecule's
pairs by score like any other member, and is marked unless it scores higher than every pair (on
equal scores a pair is kept); otherwise, as for one joined at the lower end, it is kept as a
molecule of its own. Leftovers (one-primary `tc`) are keyed at their mapped end, as without the
join, and dedup does not match them against the pairs again (`group` found no molecule for them), so
it does not mark them. When dedup's matching options differ from `group`'s (another `--strategy` or
`--edits`, or `--no-umi`), a leftover that dedup alone would mark as a copy therefore stays
unmarked; to mark such copies, run dedup on the output of `fgumi zipper` and `fgumi sort` rather
than on `group`'s. An unstamped half-mapped template `group` counted late (grouped with the
templates at its end as with `--no-half-mapped-join`) is written with no `tc` on its primaries:
none if it had none, and a `tc` fgumi does not read (as `fgumi clip` leaves) removed. So dedup on
`group`'s output deduplicates it with the templates at its end, marking the same ones as dedup on
the input does.

### Memory

When it joins, `group` keeps the join's state within a quarter of `--max-memory`: each contig's
half-mapped templates, the groups of full pairs waiting for an upper-end match, and the molecules
across contigs set aside until the input reaches their far contig. The queues between the
pipeline's steps get the rest of `--max-memory`, so the two together stay within `--max-memory`.
Past its quarter the join spills to temporary files and reads them back when it needs them; it
logs what it spilled and the most the files held at once. It hands groups on in batches of at most a
sixteenth of its quarter, or of one group if that group is larger, so it never reads many large
groups back at once.

A few things sit outside the quarter: per-thread working memory, as without the join; the groups
held while a half-mapped read without `MC` waits for its mate (see above, with or without the join,
and in `dedup` too): the groups whose sort position lies in one block of template-coordinate order
within one window of the oldest waiting read (twice the longest read past an unmapped read, up to
the leading clip past a forward mapped read), so a function of read length and depth, not of the
input's size; a few words for each template joined to a molecule across contigs, until that molecule
is written (`group` logs their peak at debug level); and the spill files' own buffers and indexes, a
fixed allowance of a few tens of megabytes, whatever the budget. A very small `--max-memory`
therefore spills early but does not shrink the process below that allowance. To size `--max-memory`
for your data, measure the peak memory of a run, for example with `/usr/bin/time -v` on Linux or
`/usr/bin/time -l` on macOS.

The files go to the sort's temporary directories (`--sort::tmp-dir` in a `runall` that sorts,
else `FGUMI_TMP_DIRS` when set, else the system's temporary directory), spread across them as the
sort spreads its own. A `runall` with no sort stage (for example `--start-from group`) ignores
`--sort::tmp-dir`, and the join uses `FGUMI_TMP_DIRS`. A file whose contents have all been read
back is deleted, so the files hold about what is still on disk, not everything spilled. The output
never depends on `--max-memory` or `--threads`: a smaller budget changes only how much is written
to disk.

`dedup`'s join on stamped input has the same quarter budget and spills the same way; it holds each
head group (the stamped half-mapped templates at one position, library and cell) of the current
contig until the pairs at its end have gone by, and keeps a record of it in memory until it is
written: about 250 bytes plus 40 per family, which cannot spill. These records are charged to the
held templates' share of the quarter (nine sixteenths of it), so the held templates spill sooner to
make room for them; memory stays within `--max-memory` unless the records of one contig's head
groups alone outgrow that share. As in `group`, a stamped template found after the pairs of its
contig makes `dedup` fail and tells you to sort with `fgumi sort` or pass `--no-half-mapped-join`.
Unstamped input is deduplicated as with `--no-half-mapped-join` and holds nothing (see [Stamped
input](#stamped-input)).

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

On libraries with many pairs across contigs, such as CODEC, grouping with the join takes
noticeably more CPU and wall time than with `--no-half-mapped-join`: molecules across contigs are
held, and may spill, until the input reaches their far contig, and the join runs on one thread.
Libraries with few such pairs see little difference. Temporary disk usage grows with the number of
cross-contig molecules held for their far contig. `--no-half-mapped-join` avoids the cost.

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

Reads grouped by `fgumi group` with the same MI will share the same outer start/stop coordinates.
Because 5' coordinates are strand-aware, reads from opposite strands with the same UMI and
position will not be grouped together (they belong to different strands of the same duplex
molecule).

See also: [Consensus Calling](consensus-calling.md), [Duplex Consensus Calling](duplex-consensus-calling.md), [Best Practices](best-practices.md)

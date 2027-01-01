# Migration from fgbio

fgumi is the Rust successor to [fgbio](https://github.com/fulcrumgenomics/fgbio) for UMI-based tools. This guide maps fgbio tools to their fgumi equivalents and highlights key differences.

## Command Mapping

| fgbio Tool | fgumi Command | Notes |
|-----------|---------------|-------|
| `ExtractUmisFromBam` | `extract` | Extracts directly from FASTQ (not BAM) |
| `CorrectUmis` | `correct` | |
| `ZipperBams` | `zipper` | Also replaces `picard MergeBamAlignment`; accepts SAM or BAM input |
| `SortBam` | `sort` | Adds template-coordinate sort order with optional cell barcode key |
| `GroupReadsByUmi` | `group` | Same strategies: identity, edit, adjacency, paired |
| `CallMolecularConsensusReads` | `simplex` | |
| `CallDuplexConsensusReads` | `duplex` | |
| `CallCodecConsensusReads` | `codec` | |
| `FilterConsensusReads` | `filter` | |
| `ClipBam` | `clip` | |
| `CollectDuplexSeqMetrics` | `duplex-metrics` | |
| *(no equivalent)* | `simplex-metrics` | New: simplex QC metrics (yield, family sizes, UMI counts) |
| *(no equivalent)* | `realign` | New: re-aligns consensus reads, preferring each molecule's raw-read window (needs `group --realign-window`) |
| *(samtools merge)* | `merge` | k-way merge of pre-sorted BAMs; supports all sort orders |
| `ReviewConsensusVariants` | `review` | |

## Key Differences

### Input Format

fgbio's `ExtractUmisFromBam` takes an unmapped BAM as input. fgumi's `extract` takes FASTQ files directly, which is more common in practice and avoids an unnecessary BAM conversion step.

### UMIs From Read Names

`fgumi extract --extract-umis-from-read-names` follows fgbio `FastqToBam --extract-umis-from-read-names` for the read name itself and for most field counts:

- The read name ends at the first whitespace character (such as a space or TAB), as in fgbio. A comment, such as `1:N:0:ACGT` or the TAB-separated tags written by `samtools fastq -T`, is dropped and never read as the UMI.
- A name with exactly 7 `:`-separated fields carries no UMI.
- A name with 8 fields takes its UMI from the last field.
- A name with 6 or fewer fields is an error that names the read, with a message adapted from fgbio's: `Trying to extract UMI from read with <n> colon-separated fields; expected at least 7 (7 = no UMI, 8 or more = UMI in the last field). Check the read-name format, or omit --extract-umis-from-read-names if the read names carry no UMI. Read name: <name>`. fgbio's text says "(7-8 expected)", which does not hold for fgumi because it accepts 9 or more fields.

When the name carries no UMI, `RX` holds only the UMI from the read structure's `M` segments, and is absent when there are none.

fgumi differs from fgbio in three cases:

- A name with 9 or more fields takes its UMI from the last field, because some demultiplexers add the sample index as an extra field. fgbio rejects these names.
- An 8-field name whose last field is empty carries no UMI. fgbio extracts an empty UMI instead, so it writes an empty `RX`, or `-<read UMI>` when the read structure has `M` segments, where fgumi writes no `RX`, or the read UMI alone.
- A header with no name before its first whitespace (such as `@\tRX:Z:ACGT` or `@ 1:N:0:ACGT`), or whose name is only a `/1` or `/2` suffix, is an error, with or without `--extract-umis-from-read-names`. fgbio writes these reads with an empty name, which the SAM spec does not allow.

### Streaming Pipeline

fgumi supports Unix pipe-based streaming for the alignment workflow:

```bash
fgumi fastq --input unaligned.bam \
  | bwa mem -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped unaligned.bam \
  | fgumi sort --output sorted.bam --order template-coordinate
```

This replaces multiple separate fgbio/picard steps (SortBam, ZipperBams/MergeBamAlignment) with a single streaming pass. `fgumi zipper` accepts SAM or BAM on stdin or via `--input`; for best performance, pipe uncompressed BAM from the aligner (e.g. `bwa-mem3 mem --bam=0`).

### Merging Multiple BAMs

fgbio users who relied on `samtools merge` to combine per-lane BAMs before grouping should use
`fgumi merge` instead. It performs an equivalent k-way merge and correctly handles
template-coordinate order with cell barcodes:

```bash
# fgbio/samtools workflow
samtools merge -n merged.bam lane1.bam lane2.bam lane3.bam

# fgumi equivalent (also supports template-coordinate and queryname sort orders)
fgumi merge --order template-coordinate --output merged.bam \
  lane1.bam lane2.bam lane3.bam
```

`@RG` and `@PG` records shared by several inputs are handled differently from `samtools merge`.
samtools renames every record whose `ID` is already taken, even an identical one, unless you pass
`-c`/`-p`, which instead keep the first record and drop the rest. fgumi compares content: an
identical record (e.g. the same read group in every lane BAM of one sample) is written once,
and a record that reuses an `ID` for different content is written under a fresh `ID` (`A.1`,
`A.2`, ...), with the `RG`/`PG` tags of that input's reads rewritten to match. `@PG` records that
differ only in their command line (`CL`), as those of scattered runs do, count as identical, and
the first input's is kept; runs of different fgumi or samtools subcommands stay separate. Records
count as identical only if the `@PG` their `PP` (or an `@RG`'s `PG`) names is identical too. The
fresh IDs are deterministic, where samtools appends a random suffix.

If you produce a queryname-sorted output from `fgumi merge` (or from any
other source — `fgumi extract`, `samtools sort -n`, etc.), insert a
`fgumi sort --order template-coordinate` step before `fgumi group`,
`fgumi dedup`, or `fgumi downsample`. Unlike fgbio's `GroupReadsByUmi`,
`fgumi group` does not sort internally — it requires its input to be
template-coordinate sorted with the `SS:template-coordinate` header tag,
and rejects any other sort order with an actionable error.

### Simplex QC Metrics

fgbio has no equivalent to `fgumi simplex-metrics`. This command provides yield curves,
family size distributions, and UMI frequency statistics specifically for simplex sequencing
experiments, analogous to what `duplex-metrics` provides for duplex experiments.

### Threading Model

fgumi uses a multi-threaded pipeline architecture where reading, processing, and writing happen
concurrently. Most commands accept `--threads` to control parallelism. See
[Performance Tuning](performance-tuning.md) for details.

### Grouping Strategies

fgumi supports the same four UMI assignment strategies as fgbio:
- `identity` — exact UMI matching only
- `edit` — edit-distance clustering
- `adjacency` — directional adjacency (recommended for most use cases)
- `paired` — paired adjacency for duplex workflows

The algorithms are equivalent but fgumi's implementations are optimized for throughput.

### Mapped Reads Without a CIGAR

`fgumi group` and `fgumi dedup` place a mapped read that has no CIGAR at its alignment start, on either
strand, as `fgumi sort` and `samtools sort` do. fgbio places a reverse-strand one a base earlier. When
both reads of a pair are mapped and either has no CIGAR, the pair cannot be placed and both commands
stop with an error.

### Half-Mapped Pairs in Grouping

In fgbio 3.0.0 to 4.1.1, `GroupReadsByUmi` separates the strands of a molecule by the strand
flags of both reads of a pair, even if one is unmapped. `fgumi group` and `fgumi dedup` use only the
mapped reads. With the `identity`, `edit` and `adjacency` strategies, this changes two results for
half-mapped pairs at the same position with the same UMI:

- If the mapped read is R1 in one pair and R2 in the other, fgumi gives them different `MI` values.
  Those fgbio versions give them the same one if all four strand flags are the same. `fgumi simplex`
  would take the R1 and the R2 of such a molecule for its two ends, and write a false read pair.
- If the mapped read is R1 in both, or R2 in both, fgumi gives them the same `MI` even if the
  strand flags of their unmapped mates differ. Those fgbio versions give them different ones.

An unpaired read is grouped with half-mapped pairs whose mapped read is R1, and never with those
whose mapped read is R2. Those fgbio versions compare its strand flags with the pair's, counting its
missing read as forward, so they can group it with an R2-mapped pair or keep it apart from an
R1-mapped one.

With the same strategies, if a read's mate is flagged as mapped but the mate's record is missing from
the BAM, fgumi keeps the read apart from full pairs. Those fgbio versions do the same for a lone R1,
and stop with an error on a lone R2.

The same holds for which of these templates `dedup` marks as duplicates of each other, except with
`--no-umi`, which does not separate strands.

fgumi 0.9.0 and earlier grouped half-mapped pairs as those fgbio versions do, and could group a lone
read whose mate record is missing with full pairs; see
[Upgrading from fgumi 0.9.0 or earlier](umi-grouping.md#upgrading-from-fgumi-090-or-earlier).

### MI Tag Values

`fgumi group` and fgbio's `GroupReadsByUmi` produce **identical UMI groupings** — the same reads are
assigned to the same molecule (for UMIs that share one dash layout; released fgbio, 4.1.1 and
earlier, also compares UMIs whose dashes fall in different places, which fulcrumgenomics/fgbio#1185
changes to match fgumi, and groups some [half-mapped pairs](#half-mapped-pairs-in-grouping)
differently, with each other or with unpaired reads) — but they generally write **different integer
`MI` values** for those molecules. This is a known, expected divergence: the grouping is what is biologically meaningful,
while the `MI` integer is only an arbitrary label for an equivalence class. Verify equivalence with
`fgumi compare bams --mode grouping`, which compares the partition of reads into families rather
than the raw integers; it reports 0 mismatches between the two tools' outputs (run on the same
source reads) even though the integers differ.

The groupings can differ for UMIs too long for fgumi's 2-bit encoding (the limits are listed under
[Grouping Strategies](umi-grouping.md#grouping-strategies)). fgumi groups such a UMI only with
identical UMIs, while fgbio still error-corrects it, so `compare bams --mode grouping` can report
mismatches for those inputs.

The two tools agree on the overall numbering scheme:

- Both emit **consecutive** integer labels `0..N-1` for the `N` distinct molecules (fgumi since
  [issue #269](https://github.com/fulcrumgenomics/fgumi/issues/269); earlier fgumi versions left
  gaps).
- Both number **position groups in template-coordinate order** — the molecule(s) at the earliest
  coordinate cluster get the lowest integers.
- For `--strategy paired` (duplex), both use the `{base}/A` · `{base}/B` form, sharing the numeric
  `{base}` between a molecule's two strands and assigning `/A` to the top strand. See
  [Tracking Reads](tracking-reads.md).

They diverge only on *which* integer a molecule within a single coordinate cluster receives,
because the within-cluster numbering order differs (fgumi uses deterministic sorted orders; fgbio
uses Scala hash-bucket iteration order, which can also shift across Scala/JVM versions). Both are
deterministic per tool version — fgumi even under `--threads N > 1`.

Because downstream consensus callers derive read names from the input `MI` base (e.g.
`<prefix>:<mi_base>`), comparing two pipelines' consensus BAMs by read name or raw `MI` will
mismatch even when the molecules are identical — verify equivalence at the **grouped** stage with
`fgumi compare bams --mode grouping`, which preserves the input read names, rather than at the
consensus stage.

### Deduplication Without UMIs

`fgumi dedup --no-umi` groups templates by coordinate, with neither UMI nor strand-of-origin
sub-partitioning, as Picard `MarkDuplicates` does and fgbio's `GroupReadsByUmi` does not. It is
not coordinate-*only*: the grouping key also carries the read group's library and, for
cell-barcoded input, the `CB` tag, so duplicates are still never called across libraries or
across cells. `--no-umi` removes the UMI and strand-of-origin splits, nothing else.

Its 5' coordinates count soft clips and ignore hard clips, as they do everywhere in fgumi (see
[Template-Coordinate Sort Order](umi-grouping.md#template-coordinate-sort-order)). Picard counts
both, so the two no longer use the same endpoints for a template with a hard-clipped primary
alignment, and can call different duplicates there. Input whose primaries are not hard-clipped has
the same endpoints in both.

Dropping the strand-of-origin split is deliberate. A standard library prep ligates the same
asymmetric Y-adapter to both ends of a double-stranded fragment, and read 1 is primed from the P5
end, so a *single* input fragment yields both an F1R2 and an F2R1 read pair at the same unclipped
5' coordinates. Strand of origin therefore distinguishes the two halves of one molecule, not two
molecules — sub-partitioning on it while marking duplicates keeps two reads per input fragment and
double-counts it.

An earlier release, which also counted hard clips, was validated against Picard
`MarkDuplicates` 3.4.0 on a 15.8M-primary-read duplex panel: fgumi's marked count equaled Picard's
expectation exactly, with per-template flag agreement of 99.9%. The residual was a representative
tie-break — fgumi keeps the first template in template-coordinate order, Picard the earliest
`read1IndexInFile` — and was symmetric. That comparison has not been repeated since hard clips
stopped counting.

`fgumi group --no-umi` **does** still split by strand of origin, because consensus calling is a
positional pileup that requires every read 1 in a molecule to be the same physical strand from the
same 5' start. `dedup` calls no consensus, so it needs no such split.

> **Changed in v0.5.0.** Earlier versions split `dedup --no-umi` by strand of origin, so v0.5.0
> marks more duplicates (+~2 percentage points on a moderately duplicated panel). There is no flag
> to restore the previous behavior; use the UMI grouping path if you need strand separation.

### Hard Clips in 5' Coordinates

fgumi's 5' coordinates count terminal soft clips and ignore hard clips, matching current fgbio
([fgbio#1065](https://github.com/fulcrumgenomics/fgbio/pull/1065)). fgumi 0.9.0 and earlier counted
both. Files they sorted, and `tc` tags their `zipper` wrote, must be regenerated: see
[Upgrading from fgumi 0.9.0 or earlier](umi-grouping.md#upgrading-from-fgumi-090-or-earlier).

### Group Metrics

fgumi's `group` command now produces a third metrics file beyond family sizes and grouping
metrics: `position_group_sizes.txt`, a histogram of how many UMI families appear at each
genomic position. This has no fgbio equivalent but is useful for detecting UMI exhaustion or
abnormal duplication patterns.

Use the `--metrics PREFIX` flag to write all three files in one step.

### Metrics Compatibility

fgumi's `simplex` and `duplex` stats output uses the same three-column key-value format as
fgbio's `CallMolecularConsensusReads`, allowing direct comparison with `fgumi compare metrics`.

### Mate CIGAR (`MC`) Handling in Consensus Calling

Like fgbio, `simplex` and `duplex` need each read's mate CIGAR to clip read-through bases past
the mate, and fill it in from the read's mate in the same UMI group when the `MC` tag is absent.
Four edge cases differ:

- fgbio overwrites the `MC` of **both** reads of a template whenever either one lacks it; fgumi
  keeps an `MC` that is present and fills in only the missing one.
- fgbio fails with a `MatchError` when a read name lacking `MC` does not appear exactly twice in
  the group. fgumi fails only when a read lacking `MC` has no mate in the group, with an error
  naming the read; when a name appears more than twice, the first mate found is used.
- fgbio backfills, and so can fail on, only pairs it judges FR, which it infers from `TLEN`.
  fgumi requires the mate for any read lacking `MC` whose mate is mapped to the same reference
  on the opposite strand, RF pairs included, because `TLEN` misclassifies dovetailed FR pairs.
  An RF pair lacking `MC` whose mate is missing from the group is therefore an error in fgumi
  but not in fgbio.
- fgbio backfills every group before any filtering, so a missing mate fails the run even when
  the group would produce no consensus. fgumi fails only for a read that can still reach a
  consensus. In `simplex` that is a read in an emitted consensus, so a read whose end falls
  below `--min-reads`, that is dropped as a minority alignment or by `--max-reads`, or whose
  single-end consensus is an orphan is rejected as usual. In `duplex` it is any read of a group
  that passes the `--min-reads` checks and the strand-orientation (potential UMI collision)
  check.

### Half-Mapped Pairs in Consensus Calling

Like fgbio, `simplex` and `duplex` by default call a molecule made only of half-mapped pairs (one read
mapped, its mate not) as a pair. Results can differ from those of fgbio 4.1.1 and earlier as follows:

- `simplex`, `duplex` and `codec` drop the unmapped reads of a molecule that also has a fully mapped
  pair, without counting them in their statistics or writing them to `--rejects`. In simplex and
  duplex calling, fgbio can count their bases in the consensus, or call an end from them alone. In
  codec calling, it rejects them.
- By default, in a molecule made only of half-mapped pairs, unmapped reads are combined only with each
  other, and the larger of the mapped and unmapped groups at each end is used, the mapped one in a
  tie. fgbio can add unmapped reads to the consensus of mapped ones.
- `duplex` ignores the strand flag of unmapped reads when it checks that the two strands align in
  the same orientation. fgbio does not, so it can reject such a molecule as a potential collision.
- The consensus `RX` is built only from fully mapped pairs, where the consensus read has any.
- `simplex` and `duplex` clip the mapped read of a half-mapped pair where the fully mapped FR pairs
  at its end of the molecule show that the fragment ends. fgbio does not clip it, so there it can
  extend the consensus into adapter.
- Where alignments that differ in their indels have equally many reads at one end, `simplex` and
  `duplex` use the one with fewer half-mapped reads. fgbio goes straight to strand support and the
  CIGAR. `duplex` may then not call a molecule in which a half-mapped read would have decided the tie
  for an alignment with reads of both strands.

With `--rescue-half-mapped`, which fgbio does not have, `simplex` and `duplex` call such a molecule from
its mapped reads alone. See
[Calling Half-Mapped Molecules from Their Mapped Reads](consensus-calling.md#calling-half-mapped-molecules-from-their-mapped-reads)
and [Caveats](consensus-calling.md#caveats).

### Duplex UMI Orientation

`duplex-metrics` pairs the two halves of each duplex UMI by strand family, as fgbio's
`CollectDuplexSeqMetrics` does: one single-strand family's `RX` is used as written and the other's
is swapped. fgumi takes the `/A` family (or an unsuffixed `MI`) first, uses it as written, and swaps
the `/B` family; a lone `/B` family is used as written. This matches fgbio with its families sorted
by `MI` (fulcrumgenomics/fgbio#1186). fgbio 4.1.1 and earlier take the two families in hash-map
iteration order instead, so which one comes first depends on the `MI`. Against those versions the
per-UMI counts in `umi_counts.txt` agree except in two cases:

- A tied UMI position. Observations are summed in family order (`/A` then `/B`, each in file
  order), and that order decides a tie, whether the tied bases are split between the families or
  within them. This makes fgumi's call deterministic, but the winning base is not necessarily the
  `/A` family's.
- Halves of different lengths at one UMI position. fgumi uses the first family's first
  observation; fgbio fails.

With `--duplex-umi-counts`, both tools orient each duplex UMI the way it reads on an F1R2 read
pair: it leads with the first family's half if any of that family's read 1s is on the positive
strand, and with the second family's half otherwise. When one family's read 1 is on the positive
strand and the other's on the negative strand, as for a normal FR read pair, that is the
positive-strand family's `RX` as written whichever family comes first, so fgumi and fgbio agree on
the orientation (the halves can still differ at tied positions, as above). When both families'
read 1s are on the same strand (for example inversions, and inter-chromosomal chimeras whose mates
map to the same strand), the result depends on which family comes first. fgumi, with `/A` first,
prints the `/A` family's `RX` as written when both read 1s are on the positive strand and the `/B`
family's `RX` as written when both are on the negative strand. In fgbio 4.1.1 and earlier the
choice depends on hash-map iteration order, so its `duplex_umi_counts.txt` can list those duplex
UMIs with the halves reversed.

### Sort Orders

fgumi's `sort` command supports the same sort orders as fgbio:
- `coordinate` — standard genomic coordinate sort
- `queryname` — sort by read name
- `template-coordinate` — sort by template 5' positions (required input for `group`)

For single-cell data, `fgumi sort --order template-coordinate` automatically includes the `CB`
cell barcode tag in the sort key so that templates from different cells at the same locus are not
interleaved. fgbio's template-coordinate sort does not support this.

### Rejects BAM Sort Order

When `--rejects` is enabled on `simplex`, `duplex`, `codec`, or `correct`, fgumi writes
rejected records from worker threads in mutex-acquisition order, which is not guaranteed
to match input order under `--threads > 1`. Because of this, fgumi stamps the rejects BAM
header with `SO:unsorted` (and drops any `GO`/`SS` tags inherited from the input) so
downstream tools don't assume the input's sort order carried over.

fgbio's equivalent tools copy the input header onto the rejects BAM unchanged, which can
leave a stale `SO` tag when more than one consensus-calling thread is used. If you were
relying on fgbio's rejects header carrying the input's sort order, sort the rejects BAM
explicitly after the fact.

### Records With No Bases

A record can carry no bases (`SEQ` `*`), as `bwa mem -a` writes secondary alignments. `filter` and
`clip` handle these differently from fgbio's `FilterConsensusReads` and `ClipBam`:

- `filter --min-mean-base-quality` gives a read with no bases a mean of 0, so any minimum greater
  than 0 rejects it. fgbio's mean is `NaN` and the read passes.
- A kept mapped record with no bases (e.g. a secondary in count mode, `--max-no-call-fraction` >= 1)
  keeps its NM, UQ and MD tags unchanged. fgbio fails when it regenerates them.
- `clip` passes a mapped secondary or supplementary record with no bases through with its tags
  unchanged; fgbio fails. A mapped primary record with no bases is an error in both tools.

With `--max-no-call-fraction` below 1.0, both tools reject a read with no bases.

### Program Records (@PG)

`fgumi zipper` writes the unmapped BAM's `@PG` records first, then the mapped BAM's (a record
identical in both is written once, in its mapped position), and adds one `@PG` of its own
chained to the aligner's program. fgbio `ZipperBams` adds no `@PG`.

When both inputs hold an `@PG` with the same `ID`, fgbio keeps the mapped record if the two are
identical and fails (htsjdk rejects the duplicate `ID`) if they differ. fgumi also writes an
identical record once, but when the records differ it keeps both: the unmapped copy gets a fresh
`ID` (e.g. `samtools` becomes `samtools.1`), and every `PP` in the unmapped records that named it
is rewritten to the new `ID`, so both program chains keep their provenance. An unmapped read's
`PG` tag is rewritten the same way, whether it is copied onto the merged read or written on an
unmapped read with no mapped match. As in fgbio, the unmapped read's `PG` is copied only when the
mapped read has none, and a mapped read's own `PG` is never changed.

### Boolean Flag Values

fgumi boolean flags (e.g. `--output-per-base-tags`, `--trim`, `--require-single-strand-agreement`)
accept the following values: `true`/`false`, `yes`/`no`, `y`/`n`, `t`/`f` (case-insensitive).
fgbio uses standard true/false only.

### Reads Without Base Qualities

`filter` fails with an error naming the read when a record has bases but no base qualities
(`QUAL` `*`). fgbio's `FilterConsensusReads` has no deliberate handling for this case: htsjdk
decodes such qualities as an empty array, so fgbio rejects the read when `--min-mean-base-quality`
is above 0 (the mean comes out as 0) or a read-level check fails first. Otherwise per-base masking
throws an `ArrayIndexOutOfBoundsException` for every simplex read and for every duplex read with
at least one non-N base; a duplex read whose bases are all N skips masking and is kept or rejected
by the no-call check alone.

### CODEC Minimum Duplex Length

`codec --min-duplex-length` counts the positions at which both single-strand consensus reads
make a (non-N) call, disagreements included, as fgbio does from
[fgbio#1174](https://github.com/fulcrumgenomics/fgbio/pull/1174). Earlier fgbio releases
compared the threshold to the length of the reference window between the two alignments.
`--legacy-overlap-window` restores that reference-window threshold together with the legacy
window's rejection of dovetailed pairs.

### Removed Options

The `--sort-order` flag has been removed from `simplex` and `codec`. Output sort order for
consensus reads is determined by the downstream pipeline step (`zipper` + `sort`), not by the
consensus caller itself.

## What fgumi Does Not Replace

fgumi focuses on UMI-based tools. The following fgbio tools do **not** have fgumi equivalents:

- Non-UMI tools (e.g., `TrimFastq`, `ErrorRateByReadPosition`, `EstimatePoolingFractions`)
- VCF tools (e.g., `FilterSomaticVcf`, `HapTyper`)
- FASTQ/FASTA utilities (e.g., `FastqToBam`, `HardMaskFasta`)

Continue using fgbio for these tools.

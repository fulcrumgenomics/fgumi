# fgumi Best Practice FASTQ -> Consensus Pipeline

This document describes the recommended best practice pipeline for processing FASTQ files through to consensus sequences using fgumi.

## Tools Required

This pipeline uses only fgumi and a read aligner:

- **fgumi** (version 0.1 or higher)
- a read aligner — one of:
  - **[bwa-mem3](https://github.com/fg-labs/bwa-mem3)** (version 0.8.0 or higher), a drop-in
    bwa-mem2 replacement that can write uncompressed BAM (`--bam`) straight into `fgumi zipper`
  - **bwa mem** (version 0.7.19 or higher recommended)

Unlike fgbio-based pipelines, **no samtools is required** - fgumi provides native `fastq`, `sort`, and `merge` commands.

### Mate Information and Aligner Version

No separate mate-fixing step (`samtools fixmate`, fgbio `SetMateInformation`) is required
either, for any aligner or aligner version. `fgumi zipper` recomputes mate information for
every template it emits — `RNEXT`, `PNEXT`, `TLEN`, and the `MC` (mate CIGAR), `MQ` (mate
mapping quality), and `ms` (mate score) tags — from the alignments themselves, so it does not
matter whether the aligner wrote those tags. (`ms` is the one exception to "from the alignments
themselves": it carries the mate's `AS` value, so it is written only when the aligner scored the
mate with `AS`, which every supported aligner does.)

The version recommendations are primarily about what each aligner emits natively:

- `bwa mem` has written `MC` since 0.7.16 but only added `MQ` in 0.7.18.
- `bwa-mem3` writes both `MC` and `MQ` by default. `--compat=bwa-mem2`, which shapes output to
  be byte-identical to bwa-mem2 v2.2.1, suppresses `MQ` (along with the `HN:i` tag and the
  default `@HD` line); that is safe in this pipeline for the same reason — `fgumi zipper`
  re-derives `MQ` — and it changes no alignments.

The `bwa mem` floor of 0.7.19 is not about tags at all: 0.7.18 began emitting an internal `@HD`
line but printed it *after* the `@SQ` block, whereas the SAM specification requires `@HD` to be
the first header line. 0.7.19 moves it to the top. That is a pure header-correctness fix —
0.7.19 produces alignments identical to 0.7.17 and 0.7.18 — and it applies whether or not you
rely on bwa's native mate tags.

Older aligners, and `--compat` runs, still work in the pipeline below, because `fgumi zipper`
supplies the mate tags regardless.

If you **skip `fgumi zipper`** and feed an externally aligned BAM into the rest of the
pipeline, mate information must already be correct in that BAM. Of the mate tags, only a
missing `MC` is caught up front; the rest degrade silently:

- `fgumi group` and `fgumi dedup` **require** `MC` on paired primary reads where both the read
  and its mate are mapped. A read whose mate position cannot be resolved from `MC` fails the run
  with an error — *"requires MC tags on paired-end reads. Run `fgumi zipper` to add MC tags
  before `fgumi group`"* — so a BAM missing `MC` stops at grouping rather than reaching consensus
  calling.
- `fgumi group` applies `--min-map-q` to each read's own MAPQ and, when the mate is mapped, to
  the `MQ` tag. A read with no `MQ` tag skips the mate half of that check silently, so it is no
  longer filtered on its mate's alignment quality.
- `fgumi simplex` and `fgumi duplex` clip the bases at each read's 3' end that run past its
  mate — read-through past the fragment boundary, which is adapter rather than template — and
  they locate that boundary from the read's own `MC` tag. A read with no `MC` tag takes the mate
  CIGAR from its mate in the same UMI group instead, as fgbio does; if that mate is mapped to
  the same reference on the opposite strand but is not in the group, the run fails with an
  error naming the read, once that read would reach a consensus (see the
  [fgbio migration guide](migration-from-fgbio.md)). An `MC` tag that is present is trusted as
  written, so a stale `MC` still mis-places the boundary silently. The mapped read of a
  half-mapped pair has no mapped mate, so its boundary is that of the fully mapped pairs at its
  end of the molecule, from the same mate CIGARs. (`fgumi codec` reads the boundary from the mate
  record in hand and never consults `MC`.)

Correct mate tags are necessary but not sufficient: `fgumi group` and `fgumi dedup` also
constrain the sort order, and `fgumi dedup` requires a tag that no mate-fixing tool writes.

- Both commands require **template-coordinate sorted** input — the header must advertise
  `SO:unsorted`, `GO:query`, and `SS:template-coordinate` — so that a template's records are
  adjacent and position grouping matches the grouping key. (`fgumi group --allow-unmapped` is
  the one exception: it also accepts merely query-grouped input, if the unmapped reads of each
  library and cell barcode are together.) Produce template-coordinate order with
  `fgumi sort --order template-coordinate`.
- `fgumi dedup` additionally **requires the `tc` tag on every secondary and supplementary
  read**, and aborts at the end of the run reporting how many lacked it. `fgumi zipper` writes
  `tc` during the merge of the unmapped and mapped BAMs, unless it is run with
  `--skip-tc-tags`; `samtools fixmate` and fgbio `SetMateInformation` never write it at all.
  `samtools sort --template-coordinate` is likewise not a substitute for `fgumi sort`, because
  it does not consult `tc` when ordering secondary and supplementary reads.

So repairing `MC` and `MQ` alone does not satisfy `fgumi dedup`'s contract: `tc` comes from
`fgumi zipper`, and a `fgumi sort --order template-coordinate` step is still required afterwards.

Align through `fgumi zipper` — the only route that covers both the mate tags and `tc` — or, if
you only need grouping and consensus calling, repair the BAM with `samtools fixmate` or fgbio
`SetMateInformation` instead. Both repair tools need every template's records adjacent in their
input, so the BAM must be prepared first: name-sort or name-collate it (`samtools sort -n`,
`samtools collate`) before `samtools fixmate`, and give fgbio `SetMateInformation`
query-name-sorted or query-name-grouped input — it inspects the header and fails outright if the
sort order is not `queryname` and the group order is not `query`. Coordinate-sorted input meets
neither precondition and yields incorrect mate fields. Either way, sort the result with `fgumi
sort --order template-coordinate` before grouping, deduplication, or consensus calling.

### Input That Mixes Pairs and Unpaired Reads

Align pairs and unpaired reads separately. Given both in one interleaved input, `mem -p` of `bwa`,
`bwa-mem2` and `bwa-mem3` through v0.19.0 can split a pair between two batches and write its reads
as two unpaired reads ([lh3/bwa#403](https://github.com/lh3/bwa/issues/403), fixed in later
`bwa-mem3` versions by [fg-labs/bwa-mem3#971](https://github.com/fg-labs/bwa-mem3/pull/971)). Input
made only of pairs, or only of unpaired reads, is not affected.

Split the unmapped BAM first, then align each part and run `fgumi zipper` on it with its own
unmapped BAM:

```bash
samtools view -b -f 1 -o pairs.unmapped.bam unmapped.bam
samtools view -b -F 1 -o unpaired.unmapped.bam unmapped.bam
```

Do not give `fgumi zipper` the original unmapped BAM for both parts: it writes every read that is
missing from the alignment as an unmapped read, so each read would appear in both outputs. Sort each
output with `fgumi sort --order template-coordinate`, then combine them with `fgumi merge`.

`fgumi zipper` stops with an error that names the read when it meets a split pair. `fgumi runall`
and `fgumi realign` do not stop when they run bwa or bwa-mem3 through `--aligner::preset`: they keep
the pair as two unpaired reads.

## Common Configuration Options

### Compression Level

fgumi supports compression levels 1-12 for BAM output:

| Use Case | Level | Notes |
|----------|-------|-------|
| Final outputs | 6-9 | Balance of size and speed |
| Intermediate files | 1 | Fast compression, larger files |
| Piped commands | 1 | Minimize CPU overhead |

Set with `--compression-level N` on any command that writes BAM.

### Threading

All major fgumi commands support multi-threading via `--threads N`:

```bash
# Single-threaded (default, optimized fast path)
fgumi group --input in.bam --output out.bam --strategy adjacency

# Multi-threaded with 8 threads
fgumi group --input in.bam --output out.bam --strategy adjacency --threads 8
```

`--threads` sizes each command's pipeline directly; there is no automatic per-command tuning, so pick a value that suits the machine and the rest of the pipeline.

### Memory

fgumi's memory model differs significantly from fgbio's JVM `-Xmx`. In particular, `--max-memory` is per-thread by default and controls only pipeline queue backpressure — actual process memory will be higher. On a fixed-RAM host, pass `--max-memory auto` to size the budget to the host. See the [Performance Tuning Guide](performance-tuning.md) for detailed guidance, including a comparison table for fgbio users.

### Boolean Flags

All boolean flags accept the following values (case-insensitive): `true`/`false`, `yes`/`no`,
`y`/`n`, `t`/`f`. For example:

```bash
fgumi filter --require-single-strand-agreement yes ...
fgumi simplex --output-per-base-tags true ...
fgumi group --allow-unmapped y ...
```

---

## Pipeline Overview

<p align="center">
  <img src="../images/fgumi_subway.png" alt="fgumi Pipeline" width="800"/>
</p>

The diagram shows the workflow from FASTQ files to filtered consensus reads:
- **Red**: Simplex (single-strand) consensus
- **Blue**: Duplex (double-strand) consensus
- **Green**: CODEC consensus
- **Orange**: Optional UMI correction for fixed UMI sets

### Phase 1: FASTQ → Grouped BAM

```mermaid
graph TD;
A["fgumi extract"]-->B["fgumi fastq | bwa mem | fgumi zipper"];
B-->C["fgumi sort"];
C-->D["fgumi merge (optional)"];
D-->E["fgumi group"];
```

### Phase 2a: Grouped BAM → Filtered Consensus (R&D Version)

```mermaid
graph TD;
A["fgumi simplex/duplex"]-->B["fgumi realign (or fgumi fastq | bwa mem | fgumi zipper)"];
B-->C["fgumi filter | fgumi sort"];
```

### Phase 2b: Aligned BAM → Filtered Consensus (High-Throughput Version)

```mermaid
graph TD;
A["fgumi group | fgumi simplex/duplex"]-->B["fgumi fastq | bwa mem | fgumi zipper | fgumi filter | fgumi sort"];
C["fgumi runall --realign (group, consensus, filter, realign, sort)"];
```

---

## Phase 1: FASTQ to Grouped BAM

### Step 1.1: UMI Extraction

Convert FASTQ files to unmapped BAM with UMI extraction:

```bash
fgumi extract \
  --inputs r1.fq.gz r2.fq.gz \
  --read-structures 8M+T +T \
  --sample "sample_name" \
  --library "library_name" \
  --output unmapped.bam \
  --threads 4
```

Key parameters:
- `--read-structures`: Define UMI and template positions (e.g., `8M+T` = 8bp UMI + template)

For dual-index UMIs (duplex sequencing), use paired read structures:

```bash
fgumi extract \
  --inputs r1.fq.gz r2.fq.gz \
  --read-structures 8M+T 8M+T \
  --sample "sample_name" \
  --library "library_name" \
  --output unmapped.bam
```

#### Optional: UMI Error Correction

For fixed/known UMI sets, correct sequencing errors before alignment:

```bash
fgumi correct \
  --input unmapped.bam \
  --output corrected.bam \
  --umi-files known_umis.txt \
  --min-distance 1
```

### Step 1.2: Alignment

Align reads using the fgumi fastq + zipper pipeline:

```bash
fgumi fastq --input unmapped.bam \
  | bwa mem -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped unmapped.bam --reference ref.fa --output aligned.bam
```

With bwa-mem3, add `--bam` so the aligner hands `fgumi zipper` uncompressed BAM instead of SAM
text:

```bash
fgumi fastq --input unmapped.bam \
  | bwa-mem3 mem --bam -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped unmapped.bam --reference ref.fa --output aligned.bam
```

Key points:
- `fgumi fastq` converts BAM to interleaved FASTQ for the aligner
- `-p` tells bwa mem to expect interleaved paired-end reads
- `-K 150000000` sets batch size (improves reproducibility)
- **`-Y` is critical**: Use soft-clipping for supplementary alignments to preserve bases
- `fgumi zipper` transfers tags from unmapped BAM to aligned reads
- `fgumi zipper` also recomputes mate information (`RNEXT`, `PNEXT`, `TLEN`, and the `MC`, `MQ`,
  and `ms` tags), so no `samtools fixmate` / fgbio `SetMateInformation` step is needed even when
  the aligner does not write those tags
- `fgumi zipper` accepts SAM or BAM on stdin or `--input`. For best performance, pipe
  uncompressed BAM from the aligner (e.g. `bwa-mem3 mem --bam`); SAM is fine for aligners
  that can't emit BAM

For large files, add threading:

```bash
fgumi fastq --input unmapped.bam --threads 4 \
  | bwa mem -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped unmapped.bam --reference ref.fa --output aligned.bam --threads 4
```

### Step 1.3: Sorting

Sort into template-coordinate order before grouping:

```bash
fgumi sort \
  --input aligned.bam \
  --output sorted.bam \
  --order template-coordinate \
  --threads 8 \
  --max-memory 4G
```

For single-cell data, the `CB` cell barcode tag is automatically included in the
template-coordinate sort key, keeping templates from different cells at the same locus separate:

```bash
fgumi sort \
  --input aligned.bam \
  --output sorted.bam \
  --order template-coordinate \
  --threads 8
```

For unsorted scatter outputs, repeat `--input` to sort all chunks together without writing sorted intermediate files:

```bash
fgumi sort \
  --input chunk1.bam --input chunk2.bam --input chunk3.sam \
  --output sorted.bam \
  --order template-coordinate \
  --threads 8 \
  --max-memory 4G
```

Each `--input` takes one path. Reference names, lengths and order must match. Conflicting read-group and program IDs are renamed, including their record tags. Program definitions differing only in their command line (`CL`) are combined, retaining the first input's command line, unless they ran different fgumi or samtools subcommands. Undeclared `RG`/`PG` tag values are left unchanged; reconciliation does not repair missing declarations. Inputs are not deduplicated: listing a regular file twice includes its records twice. The output and optional index must not alias an input. `--verify` still accepts only one input.

BAM inputs are decompressed, SAM inputs parsed, CRAM inputs (with the `cram` feature) decoded, and read-group and program IDs renamed in parallel. If any input is not BGZF, or any ID is renamed, that work takes an eighth of the sort's total memory budget while reading (at most 64 MiB, or 512 MiB if an input is CRAM; more for records over 1 MB, or when one CRAM slice needs more: about 32 MB for 10,000 short reads); the log states the amount. Plain-gzip inputs are decompressed on a single thread. Multiple inputs are read sequentially, sharing one sort budget and worker pool. Independent streams are supported, but a stream must not be listed twice, even through aliases. One program writing several of the streams, such as `tee`, can block on a stream that is not being read yet, and then neither side finishes; use an independent producer or a regular file for each input. When there are several streams, `fgumi` logs a warning naming the input it has waited on for 30 seconds. Multi-input CRC verification defaults to on, including stdin.

`fgumi runall --start-from sort` also accepts repeated `--input`, and streams the sorted records on to the later stages (see [Running Pipelines](running-pipelines.md)).

### Step 1.3a: Joining Half-Mapped Templates

By default `group` gives half-mapped pairs (one read mapped) the molecule of the full pair they
copy, including molecules whose reads map to two contigs. A pair joins the molecule `--strategy` would
group it with if both its reads were mapped; when two molecules are as close, it joins neither (see
[Matching rule](umi-grouping.md#matching-rule)). Run it on output that `fgumi zipper` stamped (its
default), then sorted with `fgumi sort --order template-coordinate`. Unstamped input (from
`fgumi zipper --no-half-mapped-join`, or `fgumi zipper --skip-tc-tags`, which implies it) is not
joined: `group` groups it as with `--no-half-mapped-join` and warns once, naming the count and the
fix (re-run `fgumi zipper`, then `fgumi sort --order template-coordinate`). Pass
`--no-half-mapped-join` to `group` to skip the join and keep the earlier output. The grouping
metrics gain half-mapped columns, including `half_mapped_joined_cross` for pairs joined to a
molecule across contigs.

Half-mapped copies are often low in quality, so call consensus on joined output with
`--min-input-base-quality 20`, as the commands of [Step 2a.1](#step-2a1-consensus-calling) do.

```bash
fgumi zipper ... | fgumi sort --order template-coordinate ... \
  | fgumi group ...
```

`fgumi runall` stamps in its merge; a chain with no stamping merge adds no stamps, so it joins only
input that is already stamped. Do not use
`samtools sort` on stamped files or on the result: it ignores `tc`, moves joined pairs to the
contig end and molecules across contigs back to their lower contig, and makes `group` fail on a
stamped file. `fgumi sort`, `fgumi merge` and `--verify` keep the order. See
[Half-Mapped Templates](umi-grouping.md#half-mapped-templates).

`fgumi dedup` finds the same copies and marks them as duplicates. It needs stamped input too, and
`--no-half-mapped-join` (`--dedup::no-half-mapped-join` in `runall`) turns it off. See
[Marking duplicates](umi-grouping.md#marking-duplicates).

### Step 1.3b: (Optional) Merging Multiple BAMs

When processing multiple lanes or flowcells separately, merge the sorted BAMs before grouping.
`fgumi merge` performs an efficient k-way merge without re-sorting:

```bash
fgumi merge \
  --order template-coordinate \
  --output merged.bam \
  lane1_sorted.bam lane2_sorted.bam lane3_sorted.bam
```

For large numbers of files, use `--input-list`:

```bash
fgumi merge \
  --order template-coordinate \
  --input-list bam_paths.txt \
  --output merged.bam
```

For single-cell data, the `CB` cell barcode tag is automatically included in the merge key.

All inputs must be sorted in the same order as `--order`, and must have the same reference names
and lengths in the same order. `@RG` and `@PG` records are reconciled exactly as `fgumi sort` does
for repeated `--input`. Do not use `samtools merge` for
template-coordinate BAMs — it does not understand the `tc` tag that `fgumi zipper` adds, and
will produce incorrect ordering.

### Step 1.4: UMI Grouping

Group reads by UMI using the appropriate strategy:

**For simplex/single-UMI workflows:**

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --edits 1 \
  --metrics group_metrics \
  --threads 8
```

**For duplex/paired-UMI workflows:**

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy paired \
  --edits 1 \
  --metrics group_metrics \
  --threads 8
```

The `--metrics PREFIX` flag writes all three metrics files in one step:
- `PREFIX.family_sizes.txt` — family size histogram
- `PREFIX.grouping_metrics.txt` — grouping statistics
- `PREFIX.position_group_sizes.txt` — UMI families per genomic position

These can also be written to explicit paths with `--family-size-histogram` and
`--grouping-metrics`.

If the consensus reads will be re-aligned with `fgumi realign` ([Step 2a.2](#step-2a2-re-alignment)), add `--realign-window` to the `fgumi group` command (any of the ones in this step): it records each molecule's raw-read window, and `fgumi realign` rejects input grouped without it.

**For workflows with unmapped templates** (e.g., some cfDNA assays):

```bash
fgumi group \
  --input sorted.bam \
  --output grouped.bam \
  --strategy adjacency \
  --allow-unmapped \
  --metrics group_metrics
```

By default, templates where all reads are unmapped are excluded. `--allow-unmapped` includes
them, grouped by UMI within each library and cell barcode, apart from mapped reads.

### Step 1.5: (Optional) QC Metrics Before Consensus

For **simplex** libraries, collect QC metrics from the grouped BAM:

```bash
fgumi simplex-metrics \
  --input grouped.bam \
  --output simplex_metrics \
  --min-reads 3
```

This produces `simplex_metrics.family_sizes.txt`, `simplex_metrics.simplex_yield_metrics.txt`,
`simplex_metrics.umi_counts.txt`, and QC plots in `simplex_metrics.simplex_qc.pdf`. The yield metrics show how the
number of callable consensus reads scales with sequencing depth (computed at 5%, 10%, …, 100%
of reads), so you can assess whether deeper sequencing would materially improve yield.

For **duplex** libraries, use `duplex-metrics`:

```bash
fgumi duplex-metrics \
  --input grouped.bam \
  --output duplex_metrics
```

---

## Phase 2a: R&D Pipeline (Separate Consensus and Filtering)

This approach generates an intermediate consensus BAM, allowing you to experiment with different filtering parameters without re-running consensus calling.

### Step 2a.1: Consensus Calling

**Simplex consensus:**

```bash
fgumi simplex \
  --input grouped.bam \
  --output consensus.bam \
  --min-reads 1 \
  --min-input-base-quality 20 \
  --output-per-base-tags true \
  --threads 8
```

**Duplex consensus:**

```bash
fgumi duplex \
  --input grouped.bam \
  --output consensus.bam \
  --min-reads 1 \
  --min-input-base-quality 20 \
  --output-per-base-tags true \
  --threads 8
```

Key parameters:
- `--min-reads 1`: Keep all consensus reads (filter later)
- `--output-per-base-tags true`: Enable per-base filtering downstream
- `--min-input-base-quality`: Minimum quality for input bases (default: 10)

Note: `--output-per-base-tags` accepts `true`/`false`, `yes`/`no`, `y`/`n`, or `t`/`f`.

### Step 2a.2: Re-alignment

Consensus reads are unmapped and must be re-aligned. `fgumi realign` aligns them and, for each end, prefers the alignment inside the region the molecule's raw reads aligned to: where the aligner places a consensus read elsewhere (typically on a paralogous copy) and lists an alternative inside that region in `XA`, the alternative becomes the primary (with MAPQ 0). Failing that, where the aligner split the read (a chimera, such as a consensus read whose low-quality tail collapsed into a homopolymer that aligns elsewhere) and one of its supplementary pieces lies inside that region, that piece and the primary swap roles: the piece becomes the primary, with the full read soft-clipped and its own MAPQ, `NM`, `AS` and `XS`, and the old primary becomes a supplementary record, clipped as the piece was; `SA` is rewritten on every piece. When the aligner flagged the pair proper, its two ends move together or not at all: neither swap is made for an end unless the mate is also outside its own window with an in-window alternative of its own, and otherwise the end keeps the aligner's primary. If the mate lies in its own window, it agrees with the aligner's placement, so the window of this end is the suspect (for example, raw reads placed on a poly-G artefact); the summary counts these ends as "Primary kept outside window (proper pair with an in-window mate)". If the mate cannot move into its window (it has no in-window alternative, or no window), moving this end alone would split the pair the aligner placed together; the summary counts these ends as "Primary kept outside window (proper pair whose mate cannot move into its window)". One end of an improper pair can still move alone. This needs each molecule's raw-read window, which `fgumi group --realign-window` records in the `rw` tag and the consensus callers copy onto the consensus reads, so add `--realign-window` to the grouping step:

```bash
fgumi realign \
  --input consensus.bam \
  --output consensus.mapped.bam \
  --ref ref.fa \
  --aligner::preset bwa-mem3 \
  --threads 16
```

`--ref` needs the aligner's index and a `.dict` beside it. The aligner is chosen with the same `--aligner::*` options as `fgumi runall` (`--aligner::preset bwa-mem3|bwa|bwa-mem3-inproc` or `--aligner::command`), and with the `bwa-mem3` or `bwa-mem3-inproc` preset `--methylation-mode` aligns conversion-aware (`bwa-mem3 mem --meth` for `em-seq`, `--meth=taps` for `taps`; the `bwa` preset is rejected under `em-seq` and aligns `taps` plain), which suits simplex consensus reads only: do not pass it for duplex consensus reads, whose sequence is the molecule's own and which align with a standard aligner (as in the methylation guide). The output is in input order and carries no `rw` tag. `realign` reverses the per-base consensus tags of reverse-strand reads itself, so do **not** pass `--reverse-per-base-tags` to `fgumi filter` afterwards. Consensus ends without a window (their raw reads never mapped) are aligned and left where the aligner put them; an input grouped without `--realign-window` is an error. A consensus end whose mate was removed (by `fgumi filter --filter-by-template false`) keeps its tags and its R1/R2 flag, with its mate marked unmapped. After a promotion the mate fields are recomputed, and the proper-pair flag is only ever kept or cleared, never set: it stays only if the aligner had set it and the pair is still FR on one contig with an insert no larger than before, since the windows say where each end belongs but not that the molecule's raw reads were a concordant pair.

`realign` reads the `--ref` FASTA only to rescore the alignments it promotes, and few ends are promoted, so by default it reads just those regions through the FASTA's `.fai` index instead of holding the whole FASTA in memory (about 3 GB for a human reference). The disk reads are few and small, and cost little once the FASTA is in the page cache. A compressed (gzip or BGZF) FASTA, one not indexed with `samtools faidx`, or one that is not a regular file (a pipe, such as `<(cat ref.fa)`), cannot be read this way: realign then loads it into memory (decompressing a compressed one) and warns. `--in-memory-reference` (`--realign::in-memory-reference` on `fgumi runall`) loads it into memory regardless; the output is identical either way.

The `rw` tag stays on the consensus reads until `realign` removes it: the consensus callers copy it and `fgumi filter` keeps it, so a pipeline that groups with `--realign-window` but aligns the consensus reads some other way writes `rw` to its final BAM.

Without window-grouped input, align the consensus reads directly:

```bash
fgumi fastq --input consensus.bam \
  | bwa mem -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped consensus.bam --reference ref.fa --output consensus.mapped.bam
```

This keeps the aligner's primary for every read and leaves the per-base tags unreversed, so filter it with `--reverse-per-base-tags` as below.

### Step 2a.3: Filtering

Filter consensus reads with desired stringency:

**Simplex filtering:**

```bash
fgumi filter \
  --input consensus.mapped.bam \
  --output filtered.bam \
  --ref ref.fa \
  --min-reads 3 \
  --max-read-error-rate 0.025 \
  --max-base-error-rate 0.1 \
  --min-base-quality 40 \
  --max-no-call-fraction 0.2 \
  --reverse-per-base-tags \
  --threads 8
```

**Duplex filtering (with strand-specific thresholds):**

```bash
fgumi filter \
  --input consensus.mapped.bam \
  --output filtered.bam \
  --ref ref.fa \
  --min-reads 10,5,3 \
  --max-read-error-rate 0.025 \
  --max-base-error-rate 0.1 \
  --min-base-quality 40 \
  --max-no-call-fraction 0.2 \
  --reverse-per-base-tags \
  --require-single-strand-agreement true \
  --threads 8
```

For duplex, `--min-reads 10,5,3` means:
- 10 raw reads minimum for final duplex consensus
- 5 raw reads minimum for AB single-strand consensus
- 3 raw reads minimum for BA single-strand consensus

### Step 2a.4: Final Sort (if needed)

Sort to coordinate order for downstream tools:

```bash
fgumi sort \
  --input filtered.bam \
  --output final.bam \
  --order coordinate \
  --threads 8
```

---

## Phase 2b: Aligned BAM → Filtered Consensus (High-Throughput Version)

For production use where filtering parameters are established, combine steps for better throughput.

**Stage 1: Group and call consensus in a single pipe:**

```bash
fgumi group --input aligned.bam --strategy adjacency --threads 4 --compression-level 1 --output - \
  | fgumi simplex --input /dev/stdin --min-reads 1 --output-per-base-tags true \
    --output consensus.bam --threads 4 --compression-level 1
```

Both stages can also run as one `fgumi runall` command with `--realign`, which records the windows at grouping, filters, then re-aligns with `fgumi realign`'s window preference and coordinate-sorts (see [Running Pipelines](running-pipelines.md#re-aligning-consensus-reads-with---realign)):

```bash
fgumi runall \
  --start-from group --stop-after filter --consensus simplex \
  --input aligned.bam --output filtered.bam \
  --group::strategy adjacency \
  --simplex::min-reads 1 --filter::min-reads 3 \
  --ref ref.fa --aligner::preset bwa-mem3 --realign \
  --threads 16
```

There filter runs before alignment, on the unaligned consensus reads. With separate commands:

**Stage 2: Align, filter, and sort in a single pipe:**

```bash
fgumi fastq --input consensus.bam \
  | bwa mem -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped consensus.bam --reference ref.fa \
  | fgumi filter --input /dev/stdin --ref ref.fa --min-reads 3 --reverse-per-base-tags --output - \
  | fgumi sort --input /dev/stdin --output filtered.bam --order coordinate --threads 4
```

Note: These two stages cannot be joined into one shell pipe because `fgumi zipper --unmapped` needs random access to the consensus BAM; `fgumi runall --realign` (above) runs them as one command instead. For most use cases, the R&D pipeline with intermediate files provides better debuggability and flexibility.

---

## Alternative: Deduplication Without Consensus

For workflows that need UMI-aware duplicate marking without consensus calling (e.g., when downstream tools handle deduplication differently, or for QC purposes), use `fgumi dedup`:

```mermaid
graph TD;
A["fgumi extract"]-->B["fgumi fastq | bwa mem | fgumi zipper"];
B-->C["fgumi sort --order template-coordinate"];
C-->D["fgumi dedup"];
```

### Dedup Pipeline

```bash
# Step 1: Extract UMIs from FASTQ
fgumi extract \
  --inputs r1.fq.gz r2.fq.gz \
  --read-structures 8M+T 8M+T \
  --sample "sample_name" \
  --library "library_name" \
  --output unmapped.bam

# Step 2: Align reads (fgumi zipper adds required `tc` tag)
fgumi fastq --input unmapped.bam \
  | bwa mem -t 16 -p -K 150000000 -Y ref.fa - \
  | fgumi zipper --unmapped unmapped.bam --reference ref.fa --output aligned.bam

# Step 3: Sort with fgumi (required - samtools sort won't work)
fgumi sort --input aligned.bam --output sorted.bam --order template-coordinate

# Step 4: Mark duplicates
fgumi dedup --input sorted.bam --output deduped.bam --metrics metrics.txt
```

**Important:** You MUST use `fgumi zipper` and `fgumi sort` before `fgumi dedup`:
- `fgumi zipper` adds the `tc` (template-coordinate) tag to secondary/supplementary reads
- `fgumi sort --order template-coordinate` keeps all alignments for a template together; downstream `fgumi dedup` uses the `tc` tag to validate input
- `samtools sort --template-coordinate` does NOT understand the `tc` tag and will produce incorrect results for dedup

### Dedup Options

```bash
# Remove duplicates instead of marking
fgumi dedup --input sorted.bam --output deduped.bam --remove-duplicates true

# Use a different UMI strategy (default: adjacency)
fgumi dedup --input sorted.bam --output deduped.bam --strategy paired --edits 1

# Write family size histogram
fgumi dedup --input sorted.bam --output deduped.bam \
  --metrics metrics.txt \
  --family-size-histogram histogram.txt
```

---

## Alternative: UMI-Extracted FASTQ Output (for third-party tools)

Some downstream tools expect the UMI in the **FASTQ read name** rather than in a BAM tag — for example Illumina DRAGEN, which reads the UMI from the read header and, for duplex UMIs, requires the two UMIs joined with a `+`. Because `fgumi extract` already parses the UMIs, trims them off the reads, and stores them in the standard `RX` tag, `fgumi fastq --annotate-read-names` can write them straight back into the read name. This replaces the slow `umi-tools` + `samtools fastq` combination with a single fast pipeline that yields both a UMI-tagged BAM and UMI-in-header FASTQs.

```mermaid
graph TD;
A["fgumi extract"]-->B["extracted.bam (UMI in RX tag, reads trimmed)"];
B-->C["fgumi fastq --annotate-read-names"];
C-->D["R1.fastq.gz / R2.fastq.gz (UMI in read name)"];
```

```bash
# Step 1: Extract UMIs from FASTQ (UMIs trimmed off, stored in the RX tag)
fgumi extract \
  --inputs r1.fq.gz r2.fq.gz \
  --read-structures 8M+T 8M+T \
  --sample "sample_name" \
  --library "library_name" \
  --output extracted.bam

# Step 2: Write paired, gzipped FASTQs with the UMI in the read name
fgumi fastq \
  --input extracted.bam \
  --annotate-read-names \
  --threads 8 \
  --out1 out_R1.fastq.gz \
  --out2 out_R2.fastq.gz \
  --out0 /dev/null
```

Key points:
- Set `--read-structures` in Step 1 to match where your UMIs actually live (e.g. `8M+T +T` for a UMI on R1 only). See [Read Structures](read-structures.md).
- **DRAGEN-ready by default**: a duplex UMI stored as `RX:Z:AAAAAAAA-CCCCCCCC` becomes the read name `@readname:AAAAAAAA+CCCCCCCC` — identical to `samtools fastq -U`, and the `+`-joined format DRAGEN expects.
- In split (`--out1`/`--out2`) mode the `/1` `/2` suffixes are omitted so R1 and R2 read names match, as in `samtools fastq -1/-2`. Reads that are neither cleanly R1 nor R2 go to `--out0` (or stdout if `--out0` is omitted).
- Any `.gz`/`.bgz` output path is written as **BGZF** (gzip-compatible for downstream tools, yet block-indexable). Pass `--threads` to parallelize BGZF compression on compressed output.

### Optional: Interleaved output and custom delimiters

```bash
# Interleaved FASTQ to stdout (e.g. to pipe elsewhere), UMI in the read name.
# `-U` is a short alias for `--annotate-read-names`, matching `samtools fastq -U`.
fgumi fastq --input extracted.bam -U > umi_in_name.fastq

# Custom delimiters for non-DRAGEN platforms (e.g. MGI, Element, ONT):
# underscore between the read name and UMI, and no delimiter between duplex UMIs.
fgumi fastq --input extracted.bam --annotate-read-names \
  --umi-name-delim _ --umi-sep '' \
  --out1 out_R1.fastq.gz --out2 out_R2.fastq.gz
```

Options:
- `--umi-tag`: tag(s) to read the UMI from, first present wins (default `RX,OX`)
- `--umi-name-delim`: delimiter between the read name and the UMI (default `:`)
- `--umi-sep`: delimiter joining duplex UMIs, replacing the stored `-` (default `+`)

---

## Recommended Parameters by Application

### Variant Calling (High Sensitivity)

```bash
fgumi simplex --min-reads 1 --min-input-base-quality 10
fgumi filter --min-reads 2 --max-base-error-rate 0.2 --max-no-call-fraction 0.3
```

### Variant Calling (High Specificity)

```bash
fgumi duplex --min-reads 1 --min-input-base-quality 20
fgumi filter --min-reads 10,5,3 --max-base-error-rate 0.1 --max-no-call-fraction 0.1 \
  --require-single-strand-agreement true
```

### Liquid Biopsy / ctDNA

```bash
fgumi duplex --min-reads 1 --min-input-base-quality 20
fgumi filter --min-reads 3,2,2 --max-base-error-rate 0.05 \
  --require-single-strand-agreement true
```

---

## Troubleshooting

### Low Consensus Yield

1. Check family size distribution with `--metrics` on `fgumi group`
2. Lower `--min-reads` threshold
3. Verify UMI extraction with correct `--read-structures`
4. Run `fgumi simplex-metrics` or `fgumi duplex-metrics` on the grouped BAM to assess yield curves

### High Error Rates

1. Increase `--min-input-base-quality` during consensus calling
2. Tighten `--max-base-error-rate` during filtering
3. For duplex, use `--require-single-strand-agreement true`

### Memory Issues

1. Use `--max-memory` with `fgumi sort` to limit RAM usage
2. Reduce `--threads` (fewer threads = less memory)
3. Process in smaller batches
4. See [Performance Tuning](performance-tuning.md) for detailed guidance

---

## See Also

- [UMI Grouping](umi-grouping.md) — grouping strategies and cell barcode support
- [Working with Metrics](working-with-metrics.md) — metrics file formats and interpretation
- [Performance Tuning](performance-tuning.md) — threading, memory, and compression

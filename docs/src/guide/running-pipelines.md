# Running Pipelines

Most fgumi work is a *pipeline*: extract UMIs, align, sort, group, call consensus, filter — or, when you want duplicate-marked reads rather than consensus reads, extract, align, sort, dedup. You can run each stage as its own command — writing a BAM to disk between every step — or fuse a run of stages into a single streaming process with `fgumi runall`.

## When to use `runall`

> **Rule of thumb:** run a single stage with its own command (`fgumi sort`, `fgumi group`, `fgumi simplex`, …). Chain **two or more** stages with `fgumi runall`.

`runall` streams records directly from one stage to the next, so the intermediate BAMs a sequential run would write are not written unless you ask for one (see [Keeping the grouped BAM](#keeping-the-grouped-bam) and [Keeping the unfiltered consensus BAM](#keeping-the-unfiltered-consensus-bam)). Its output is **record-identical** to running the equivalent standalone commands in turn — the same aligned records in the same order, and the same `@HD` `SO`/`GO`/`SS`, `@SQ`, and `@RG` header fields. The output is *not* byte-for-byte identical: the fused chain writes a single `@PG` record where the staged run writes one per command, and the `@HD` `VN` and `@CO` fields are not compared. Same algorithm, just without the round-trips to disk.

Reach for individual commands when you want to inspect or reuse an intermediate BAM other than the grouped BAM and the consensus BAM (for example, the sorted BAM), or when you need a metrics file that `runall` does not emit, such as `simplex-metrics` or `duplex-metrics` (see [Caveats](#caveats)).

If you have several aligned files, such as scattered chunks or separate sequencing runs, that still need sorting, repeat `--input` with `--start-from sort`: `runall` sorts them together, exactly as [`fgumi sort` with repeated `--input`](best-practices.md) does, and streams the result on to the later stages. The block checksums (CRC) of several inputs are always verified, stdin included. Every other start stage reads one input. If your BAMs are already in template-coordinate order, combine them with `fgumi merge --order template-coordinate` instead, then point `runall` at the merged file with `--start-from group`.

## The stage model

`runall` understands a fixed, linearly ordered set of stages, with two alternative branches after `sort`:

```text
extract < correct < align < zipper < sort < group < consensus < filter
                                            sort < dedup
```

A chain ends at either `dedup` or the group → consensus → filter branch, never both.

| Stage | What it does | Reads |
|-------|--------------|-------|
| `extract` | UMIs from FASTQ → unmapped BAM | FASTQ (`--extract::inputs`) — the only stage that reads FASTQ rather than a BAM |
| `correct` | Correct UMIs against a fixed whitelist | unmapped BAM (`--input`) |
| `align` | Run the aligner subprocess and zipper-merge the result | unmapped BAM (`--input`) + `--ref` + an aligner (`--aligner::preset` or `--aligner::command`) |
| `zipper` | Merge a mapped BAM with its unmapped BAM, restoring tags | mapped BAM (`--input`) + `--unmapped` + `--ref` (with a companion `.dict`) |
| `sort` | Sort into template-coordinate order | aligned BAM (`--input`, repeated for several files) |
| `group` | Group reads by UMI, assigning MI tags | template-coordinate-sorted BAM (`--input`) |
| `consensus` | Call consensus (algorithm set by `--consensus`) | grouped, MI-tagged BAM (`--input`) |
| `filter` | Filter/mask consensus reads | consensus BAM (`--input`) |
| `dedup` | Mark (or remove) duplicates by UMI, instead of group → consensus → filter | template-coordinate-sorted BAM (`--input`) |

The `align` and `zipper` stages need complete pairs in the unmapped BAM: a read flagged as paired must be next to its mate, or the run stops with an error ([details](migration-from-fgbio.md#incomplete-pairs-in-zipper)).

The `align` stage writes the reads to the aligner's stdin as interleaved FASTQ (R1 then R2, with no `/1` `/2` suffix). For a custom STAR command using `--readFilesType SAM PE`, select `--aligner::input-format sam`: an `@HD` line, then one record per read with FLAG 77 (R1), 141 (R2) or 4 (an unpaired read), `*` for `RNAME`, `RNEXT` and `CIGAR`, `0` for `POS` and `PNEXT`, and no tags. Other custom aligners that read paired SAM input can use it too. The bwa presets read FASTQ and reject `--aligner::input-format sam`; the `star` preset reads this SAM.

For a standalone pipe into STAR, `fgumi fastq --format sam` writes the same format without needing `samtools`. This is read export for alignment: reads are restored to their original orientation, marked unmapped, and written without alignment fields or tags, with only a minimal header. Unlike `samtools view -h`, it does not preserve the input's alignments, tags or header. `runall` writes this stream internally; it does not invoke `fgumi fastq`.

### Spliced alignment with STAR

`--aligner::preset star` aligns with STAR, the splice-aware RNA-seq aligner (`STAR` on `PATH`, or `--aligner-bin`). STAR takes a genome directory, so the preset needs `--aligner::index <DIR>`; `--ref` is still the FASTA whose `.dict` names the output's sequences. Before STAR starts, runall checks its mandatory index files (`Genome`, `SA`, `SAindex`, `genomeParameters.txt`, `chrName.txt`, `chrLength.txt`, `chrStart.txt` and `chrNameLength.txt`). It compares both the chromosome metadata STAR uses for `@SQ` (`chrName.txt` and `chrLength.txt`) and `chrNameLength.txt` with the `.dict`, including sequence order, so a mismatched index fails before the genome load. Optional junction files are not required by preflight.

The preset writes unaligned SAM to STAR's stdin and runs `STAR --runMode alignReads --readFilesType SAM PE --readFilesIn /dev/stdin --readNameSeparator none --outStd SAM --outSAMtype SAM --outSAMorder PairedKeepInputOrder --outSAMunmapped Within`, with `--runThreadN` from `--aligner::threads` (default `--threads`). The input must be paired-end: STAR reads it as `SAM PE`, two records per template. The writer rejects an incomplete primary pair by template name before sending any of its records. Index and scratch paths must be UTF-8; paths with spaces are quoted. STAR's logs (`Log.out` and the rest), `SJ.out.tab` and its per-chunk temporary files go to a directory under the first `FGUMI_TMP_DIRS` entry (else `TMPDIR`; runall's `--sort::tmp-dir` does not apply), which runall logs at the start and removes when the run ends, whether or not STAR succeeded, so STAR's diagnostics are only what it writes to stderr. With more than one thread, every alignment passes through those files, so put them on fast storage.

- **Extra parameters.** `--aligner::extra-args "<STAR parameters>"` appends parameters, for example `--outSAMattributes NH HI AS nM NM MD`. The parameters the preset sets are rejected, as are `--twopassMode` (two-pass mapping re-reads the input; build the genome with annotated junctions or pass `--sjdbFileChrStartEnd` instead), `--outFilterType BySJout` (it cannot keep reads in input order), `--outSAMprimaryFlag AllBestScore`, `--outSAMfilter`, `--readMapNumber`, `--outSAMreadID` other than `Standard` and `--outSAMmode` other than `Full` (the merge pairs STAR's full records with the input by name), `--genomeLoad` other than `NoSharedMemory` (termination during a shared-memory load can leave a partial segment), `--outSAMmultNmax` other than `-1` or a positive limit (zero suppresses mapped reads), flag masks that change pairing, mapping, strand or alignment-classification bits (`--outSAMflagAND` / `--outSAMflagOR`), and `--parametersFiles` (it could set any of these out of sight of the check). So are parameters whose output STAR writes to a side file (`--quantMode`, `--outReadsUnmapped Fastx`, chimeric detection with `--chimSegmentMin` above 0 or `--chimOutType`, `--soloType`, `--sjdbInsertSave All`): those files would land in the scratch directory and be deleted. Parameters accept both `--name value` and `--name=value`; the inline value is split once before validation, budget sizing and command construction. Values are split on whitespace, so they cannot contain spaces, and quotes are rejected. To keep them, run STAR through `--aligner::command` with `--aligner::input-format sam`.
- **MAPQ.** STAR's MAPQ is kept: 255 for a unique read, 3 for two loci, 1 for three or four, 0 for five or more. Add `--outSAMmapqUnique 60` to the extra parameters for tools that read 255 as "unavailable". A `--min-map-q` threshold above 3 removes every multimapper.
- **Memory.** Before it writes anything, STAR reads one chunk per thread (`--limitIObufferSize`, 30 MB by default). The preset sizes the in-flight budget to hold that (about 180 MB of fgumi memory per thread), and still grows it up to `--aligner::max-read-ahead` if STAR reads further ahead.
- **Genome load.** STAR loads its genome before it writes any output, which takes minutes for a large genome. The deadlock watchdog counts the wait for STAR's first output as waiting on the aligner and reports it rather than declaring a deadlock, so `--deadlock-timeout` need not be raised. A separate `--aligner::startup-timeout <SECONDS>` bounds this wait from subprocess spawn (default 900 seconds, or 15 minutes; positive whole seconds only). If STAR has not produced output by then, runall fails with a startup-timeout error, releases the wait claim and kills the subprocess. Increase the timeout for slower genome loads. Once STAR has written anything, the watchdog judges the stage as usual.
- **Methylation.** STAR has no conversion-aware mode: the preset is rejected under `--methylation-mode em-seq` and aligns `taps` plain.
- **Not for `--realign`.** Realign picks alternative alignments from bwa's `XA` tag and rescores them with bwa scoring, so it rejects the `star` preset, as does standalone `fgumi realign`.

`--realign` adds a `realign` stage and a coordinate `sort` after the last of these; see [Re-aligning consensus reads](#re-aligning-consensus-reads-with---realign).

## Selecting the slice to run

Pick the slice with `--start-from` and `--stop-after` (both required). `--start-from` declares the state of your input; `--stop-after` names the last stage to run. They must satisfy `start-from ≤ stop-after` in the order above, and `--stop-after` cannot be `align` — it is start-only, so the valid stop stages are `extract`, `correct`, `zipper`, `sort`, `group`, `consensus`, `filter`, and `dedup`. `--stop-after dedup` accepts `--start-from` `extract`, `correct`, `align`, `zipper`, `sort`, or `dedup`; combining `dedup` with `group`, `consensus`, or `filter` in either flag is an error. Both are required because `runall` cannot infer either one: the same BAM could be valid input to several stages, and you may want to stop anywhere along the chain.

> **Important — match the input to `--start-from`.** `runall` validates the stage *range* but **cannot** verify that your input file is actually in the state `--start-from` claims. If you pass, for example, a raw unsorted BAM to `--start-from group`, the run may fail in a later stage or silently produce incorrect output, depending on what the mismatched input trips. Confirm your input matches the declared start stage (the [stage model](#the-stage-model) table lists what each stage expects).

When the slice reaches the `consensus` stage, choose the algorithm with `--consensus`:

| `--consensus` | Consensus caller | Required grouping strategy |
|---------------|------------------|----------------------------|
| `simplex` | single-strand ([Consensus Calling](consensus-calling.md)) | `adjacency` (or `identity`/`edit`) |
| `duplex` | double-strand ([Duplex Consensus Calling](duplex-consensus-calling.md)) | **`paired`** |
| `codec` | CODEC duplex from single read pairs | `adjacency` (or `identity`/`edit`) |

The algorithm is chosen by `--consensus`, **not** by the stage name. `--stop-after consensus` produces the same BAM as the matching `fgumi simplex`/`duplex`/`codec` command. **`--consensus duplex` requires `--group::strategy paired`** (so MIs carry the `/A`·`/B` strand suffixes duplex needs); `simplex` and `codec` require a non-paired strategy. Mismatching these is a hard error.

### Automatically inserted stages

You only name the *first* and *last* stages; `runall` fills in any stages in between that the chain requires. The one case that surprises people: the `align` and `zipper` stages emit reads in queryname order, but `group` needs template-coordinate order, so `runall` always inserts a `sort` step between them. For example, `--start-from extract --stop-after consensus` expands to extract → align → sort → group → consensus, `--start-from zipper --stop-after group` expands to zipper → sort → group, and `--start-from align --stop-after dedup` expands to align → sort → dedup (`dedup` needs template-coordinate order too). You never write the inserted `sort` yourself, but you can still tune it with `--sort::*` flags.

## Per-stage options

Tune any stage with prefixed flags of the form `--<stage>::<flag>`. These mirror the standalone command's options exactly:

| Standalone | `runall` |
|------------|----------|
| `fgumi sort --max-memory 4G` | `--sort::max-memory 4G` |
| `fgumi group --strategy adjacency` | `--group::strategy adjacency` |
| `fgumi duplex --min-reads 1,1,0` | `--duplex::min-reads 1,1,0` |
| `fgumi extract --read-structures +T +T` | `--extract::read-structures +T +T` |
| `fgumi dedup --remove-duplicates` | `--dedup::remove-duplicates` |

Cross-cutting options stay at the top level: `--threads`, `--compression-level`, `--max-memory`, `--ref`, `--rejects`, `--stats`, `--methylation-mode`. Run `fgumi runall --help` for the full, grouped list.

To see a run's options on the standalone commands, add `--explain` (see [Seeing the equivalent standalone commands](#seeing-the-equivalent-standalone-commands)).

## Examples

Each example chains two or more stages, so each one is a job for `runall` rather than a sequence of standalone commands.

**Sort → group → simplex consensus**, replacing three commands and two intermediate BAMs:

```bash
fgumi runall \
  --start-from sort --stop-after consensus --consensus simplex \
  --input unsorted.bam --output consensus.bam \
  --group::strategy adjacency --group::edits 1 \
  --simplex::min-reads 1 \
  --threads 8
```

**Group → duplex consensus** (duplex requires the `paired` strategy):

```bash
fgumi runall \
  --start-from group --stop-after consensus --consensus duplex \
  --input sorted.bam --output duplex.bam \
  --group::strategy paired --group::edits 1 \
  --duplex::min-reads 1,1,0 \
  --threads 8
```

**Consensus → filter, fused** — the consensus BAM is not written (add `--consensus::output` to keep it; see [Keeping the unfiltered consensus BAM](#keeping-the-unfiltered-consensus-bam)):

```bash
fgumi runall \
  --start-from group --stop-after filter --consensus simplex \
  --input sorted.bam --output filtered.bam \
  --group::strategy adjacency \
  --simplex::min-reads 1 \
  --filter::min-reads 1 --filter::max-read-error-rate 0.025 \
  --threads 8
```

**FASTQ → consensus**, the whole pipeline in one command (`runall` inserts `align`, `sort`, and `group`):

```bash
fgumi runall \
  --start-from extract --stop-after consensus --consensus simplex \
  --extract::inputs R1.fq.gz R2.fq.gz \
  --extract::read-structures 8M+T +T \
  --extract::sample MySample --extract::library MyLibrary \
  --ref ref.fa --aligner::preset bwa-mem3 --output consensus.bam \
  --group::strategy adjacency \
  --simplex::min-reads 1 \
  --threads 8
```

**FASTQ → duplicate-marked BAM**, for UMI data where consensus calling is not wanted (for example as a UMI-aware replacement for Picard `MarkDuplicates`; choose an aligner that suits the data, such as a splice-aware one through `--aligner::command` for RNA-seq). `runall` inserts `align` and `sort`, and the sorted reads stream straight into `dedup`:

```bash
fgumi runall \
  --start-from extract --stop-after dedup \
  --extract::inputs R1.fq.gz R2.fq.gz \
  --extract::read-structures 8M+T +T \
  --extract::sample MySample --extract::library MyLibrary \
  --ref ref.fa --aligner::preset bwa-mem3 --output deduped.bam \
  --dedup::strategy adjacency \
  --dedup::metrics deduped.metrics.txt \
  --threads 8
```

`--stop-after dedup` produces the same BAM as `fgumi dedup` on the sorted reads, and its metrics outputs (`--dedup::metrics`, `--dedup::family-size-histogram`, `--dedup::duplication-ladder`) are the same files. Add `--dedup::remove-duplicates` to drop duplicates instead of marking them. To deduplicate a BAM that is already template-coordinate sorted, use `--start-from dedup --stop-after dedup`.

## Re-aligning consensus reads with `--realign`

Consensus reads come out unmapped. `--realign` aligns them at the end of the same run: it appends a `realign` stage and a coordinate `sort` after the last stage, so a run ending at `consensus` or `filter` writes aligned, coordinate-sorted consensus reads (it is rejected for any other `--stop-after`). For example, `--start-from group --stop-after filter --realign` runs group → consensus → filter → realign → sort (coordinate), and `--start-from filter --stop-after filter --realign` filters an existing consensus BAM, then re-aligns and sorts the reads it keeps. Filter behaves as it does without `--realign`: it keeps the same reads, and `--filter::rejects` and `--filter::stats` are written as usual (the rejects are unaligned consensus reads). To keep the unaligned consensus reads as they were before re-alignment, add `--consensus::output` (see [Keeping the unfiltered consensus BAM](#keeping-the-unfiltered-consensus-bam)); this works with `--stop-after consensus --realign` too.

`realign` is the standalone `fgumi realign` (see [Best Practices](best-practices.md#step-2a2-re-alignment)): for each end of a consensus read it keeps the aligner's primary if it lies inside the region the molecule's raw reads aligned to, and otherwise promotes the first in-window alternative from `XA`, or, failing that, swaps the primary with an in-window supplementary piece of the same read. The two ends of a pair the aligner flagged proper move together or not at all: no swap is made for one end unless its mate is also outside its own window with an in-window alternative of its own. That region (the `rw` tag) is recorded by group, so `--realign` implies `--group::realign-window` (and rejects an explicit `--group::realign-window false`); with `--start-from consensus` or `--start-from filter` the input must already come from `fgumi group --realign-window`.

- **Aligner.** `realign` uses the same aligner as the `align` stage: `--aligner::preset` or `--aligner::command`, `--aligner-bin`, `--ref` (with its index and a `.dict`), and `--methylation-mode`. These are required even when the run does not align raw reads. One exception: under `--methylation-mode` (`em-seq` or `taps`), duplex consensus reads are re-aligned with the plain preset (no `--meth`), since a duplex read's sequence is the molecule's own (its methylation is in `MM`/`ML`); simplex consensus reads keep their conversions and re-align conversion-aware with the `bwa-mem3` and `bwa-mem3-inproc` presets (`--meth`, or `--meth=taps`); the `bwa` preset re-aligns `taps` plain. With `--start-from filter`, pass `--consensus duplex` when the input is duplex consensus, since runall cannot otherwise tell; the duplex re-align then does not use `--methylation-mode`, so drop it unless one of filter's methylation options needs it. This applies to presets only: an `--aligner::command` runs as written for realign too, so for duplex input do not put `--meth` in it (runall warns if you do).
- **`--realign::xa-max-hits <primary>[,<alt>]`** sets bwa's `-h` for the realign stage only: only alternatives listed in `XA` can be promoted, so a larger value widens the candidates. bwa omits `XA` entirely when more than `-h` hits score near the best, so the most repetitive reads get no candidates at all. It requires `--realign`. Unset, the aligner keeps its own default (bwa's `5,200`) and an `--aligner::command` is run as written. Set, with `--aligner::command`, `-h` goes right after the command's first `mem` word, or at the end of the command (with a warning) if there is none; a command that already passes `-h` keeps its own (with a warning).
- **Per-base tags.** realign reverses (and reverse-complements) the per-base consensus tags of reverse-strand reads itself, as `--zipper::tags-to-reverse Consensus --zipper::tags-to-revcomp Consensus` would; `--zipper::tags-to-*` apply only to the raw-read merge of the `align` or `zipper` stage (runall warns when they are set with `--realign`). Do not pass `--reverse-per-base-tags` to a later `fgumi filter`.
- **Sorting.** The trailing sort always sorts by coordinate and reuses the `--sort::*` memory, temporary-directory and thread options. `--sort::order` does not apply to it; runall warns that the order is ignored only when you pass one.
- **Open files.** When the run also sorts raw reads, that sort's merge can overlap the trailing sort's ingest and spill consolidation. With `--sort::max-temp-files auto`, the two sorts each get half of the soft open-file limit (`ulimit -n`) left after reserving 64 descriptors for other files, with each share clamped to 16-1024. The log names both shares and, under a low limit, suggests raising `ulimit -n` to consolidate less; if the minimum shares exceed the budget, the run warns. An explicit `--sort::max-temp-files N` applies to each sort and must fit a conservative peak of `2N` descriptors: although the final merges run in sequence, serial-merge readers can retain their file handles until the pipeline finishes. A value that does not fit fails at startup. A run with only the trailing sort keeps the standalone sort's limit resolution. A [coordinate-sorted grouped output](#a-coordinate-sorted-grouped-bam) adds another sort to the shared budget.
- **Filter runs first.** With `--stop-after filter`, filter sees unaligned consensus reads and keeps, rejects and counts them as it does without `--realign`. Filter's methylation options follow the same rule as without `--realign`: accepted after `duplex`, rejected after `simplex` (see Methylation limits below). With `--start-from filter`, `--consensus` names the input's consensus type: `--consensus duplex` accepts them, and `--consensus simplex` (or `codec`) rejects them, since on single-strand consensus input they check nothing (the reads are not yet aligned). Without `--consensus` runall cannot tell simplex from duplex input, so it accepts them and warns; run `fgumi filter` after `fgumi realign` instead for single-strand input.
- **Memory.** A run with `--realign` holds more at once than one without. On a chain that also sorts raw reads there are two sorts, and each may use up to `--sort::max-memory` (the raw-read sort's merge can overlap the coordinate sort's buffer), so budget up to twice that. The reference is read on demand: realign reads it only to rescore the alignments it promotes, which are few, so it reads just those regions through the FASTA's `.fai` index rather than holding the FASTA (on hg38 with in-process bwa-mem3, about 3.3 GB lower peak memory than holding it, with identical output). A compressed (gzip or BGZF) FASTA, one without a `.fai` (`samtools faidx`), or one that is not a regular file (a pipe, such as `<(cat ref.fa)`), cannot be read on demand, so realign loads it into memory (decompressing a compressed one) with a warning; `--realign::in-memory-reference` loads it into memory regardless. When a methylation-aware consensus caller already holds the same `--ref` in memory, realign shares that copy. The aligner index: with `--aligner::preset bwa-mem3-inproc` one index is shared with the `align` stage, except for duplex consensus under `--methylation-mode`, where the `align` stage loads the `bwa-mem3 index --meth` dual index and `realign` (which aligns duplex reads plain) the plain index, so both are resident for the whole run. A subprocess preset (`bwa-mem3`, `bwa`) or `--aligner::command` on a chain that also aligns raw reads runs two aligner processes for the whole run, each holding its own copy of the index. Budget for these on top of the usual run.

## Keeping the grouped BAM

`--group::output <PATH>` also writes the grouped (MI-tagged) BAM, in template-coordinate order, while the reads stream on to consensus. It is the file `runall --stop-after group` would write for the same upstream stages: the same records in the same order, and the same header except the `@PG` command line. Use it to keep the grouped reads for re-running consensus or filter with other settings, without a second pass over the input.

It is allowed only on a chain whose group stage is followed by another stage: a run that starts at `consensus` or `filter`, stops before `group`, or takes the `dedup` branch has no group stage, and on `--stop-after group` the grouped BAM is `--output` itself; runall rejects the flag in those cases. The path must be a file (not `-` or another name for a standard stream) and must differ from every other output and input of the run. A name ending in `.cram` writes CRAM (with the `cram` feature). `--group::compression-level` sets a BAM file's compression level (0-12); unset, it is the run's `--compression-level`. A CRAM file uses htslib's CRAM codecs at their defaults and ignores the level, with a warning naming the flag that set it when it is not the default (1).

```bash
fgumi runall \
  --start-from sort --stop-after filter --consensus simplex \
  --input unsorted.bam --output filtered.bam \
  --group::strategy adjacency --group::edits 1 \
  --group::output grouped.bam --group::compression-level 5 \
  --simplex::min-reads 1 \
  --filter::min-reads 1 \
  --threads 8
```

Things to know:

- **It is not a copy of the input reads.** Group drops templates: those with mapping quality below `--group::min-map-q`, UMIs containing `N` or shorter than `--group::min-umi-length`, non-PF reads unless included, and unmapped templates unless `--group::allow-unmapped`; and it drops secondary and supplementary records. It is not a replacement for keeping the FASTQ or the aligned BAM.
- **`rw` under `--realign`.** `--realign` turns on `--group::realign-window`, so the grouped records carry the `rw` tag, as `--stop-after group --group::realign-window` writes them.
- **Header.** It matches `--stop-after group` on the same chain except the `@PG` command line; on a chain that aligns, it carries the aligner's `@PG` too.
- **Creation and failure.** A BAM file is created when the run starts, with the other outputs; if it cannot be created, the run fails before writing anything and removes the outputs it created. A CRAM file is created when the first grouped records reach its writer (or, if group writes none, when group finishes), like a CRAM `--output`: a run that fails before then leaves a pre-existing file of that name alone. If the run fails before group finishes, the file is left without its end-of-file marker (a BGZF EOF block, or a CRAM EOF container), so readers report it as truncated. A run that fails later (in consensus, filter or realign) can leave a complete grouped file, so check the run's exit status, not only the file.
- **Cost.** The grouped BAM is usually the largest BAM in the run. Serializing and compressing it shares the worker pool with the rest of the run, so the run is slower than without it.

### A coordinate-sorted grouped BAM

`--group::output-order coordinate` sorts the grouped BAM by coordinate while the run goes on, and `--group::write-index` writes its index beside it (`<path>.bai` for a BAM, `<path>.crai` for a CRAM). The default, `--group::output-order template-coordinate`, writes the grouped reads in the order group produces them, as above. `--group::output-order coordinate` and `--group::write-index` need `--group::output` (the default order, and `--group::write-index false`, are accepted without it), and the index needs the coordinate order.

```bash
fgumi runall \
  --start-from sort --stop-after filter --consensus simplex \
  --input unsorted.bam --output filtered.bam \
  --group::strategy adjacency --group::edits 1 \
  --group::output grouped.bam --group::output-order coordinate --group::write-index \
  --simplex::min-reads 1 \
  --filter::min-reads 1 \
  --threads 8
```

- **What the file is.** The same records as the template-coordinate grouped BAM, in the order, and with the index, that `fgumi sort --order coordinate --write-index` gives when run on that BAM. Its header is the grouped BAM's with `SO:coordinate` and no `GO` or `SS`. `--output` is unchanged by either flag.
- **When it is complete.** A second sort, fed by the grouped reads, sorts the file beside the rest of the chain. It cannot write its first record before group has seen every read, so it merges after group finishes (the log says `Writing the coordinate-sorted grouped BAM <path>: merging now that the group stage has finished`) and the file, and its index, are complete only when the side sort finishes, near the end of the run. A run that fails or is interrupted before then leaves the file without its end-of-file marker and with no index; one that fails later (in consensus, filter or realign) can leave a complete, indexed side file, so check the run's exit status, not only the file. For a BAM, the file is created when the run starts and, with `--group::write-index`, an index left by an earlier run at `<path>.bai` is removed then. A CRAM file and its `.crai` are created when the side sort's first merged records reach the CRAM writer (or, with no records, when the side sort finishes): a run that fails before then leaves an existing file and index of those names alone, and one that fails after leaves the file without its EOF container and removes the `.crai`.
- **An index from an earlier run.** Without `--group::write-index`, runall leaves an existing `<path>.bai` or `<path>.crai` in place. It indexes the earlier file, not the new one, so delete it or re-index before querying by region.
- **Memory.** `--sort::max-memory` stays the total across the run's sorts: the side sort and, under `--realign`, the trailing sort take their run sizes from what the raw-read sort is not holding, so while the raw-read sort merges the side sort's runs are small, and they grow as the raw-read sort gives its memory back. The one exception is a raw-read sort whose input fits in memory: it holds its buffer `M` through its merge, while its read-ahead `R` and the side sort's first runs (at most `E`, one sixteenth of `M` and no more than 512 MiB) add to it, so the peak is about `M + R + E`. More generally, while the raw-read sort's merge still holds its memory, each later sort keeps a minimum run size of `E'` (`E`, or `M` divided by the number of later sorts if that is smaller), so the sorts together can exceed `--sort::max-memory` by up to that minimum times the number of later sorts (one with a side output, two with `--realign`).
- **Temp disk.** The side sort spills the grouped reads, so the run needs about twice the temp space of the raw-read sort alone, in the same `--sort::tmp-dir` directories with the same `--sort::temp-compression` and `--sort::temp-codec`. `--group::compression-level` sets only the final file's level.
- **Open files.** The run's sorts share the open-file limit. With `--sort::max-temp-files auto`, of what `ulimit -n` leaves after a reserve of 64 for the run's other files, the raw-read sort gets half and the side sort and the trailing sort split the other half evenly, or, on a chain with no raw-read sort (one that starts at `group`), split all of it (each share is at least 16), so each consolidates its spill files sooner. The log line `Max temp files:` names each sort's share; raise `ulimit -n` to consolidate less. When the limit is so low that the floor of 16 overruns it, the run warns, naming the numbers. An explicit `--sort::max-temp-files N` applies to each sort and must fit a conservative peak of `N` times the number of sorts: serial-merge readers can retain their file handles until the pipeline finishes, even when the merges run in sequence. A value that does not fit fails at startup, naming the numbers.
- **Queue memory.** The side branch's queues have fixed limits outside the run's queue budget, so the main chain keeps its queues; they hold up to about 56 MiB.
- **Not a stream.** The path must be a file. `/dev/null` is accepted (the sort runs and its output is discarded) but cannot be indexed.
- **CRAM.** A `.cram` name writes CRAM (with the `cram` feature), reference-based when a reference is given (`fgumi --reference <fasta> runall ...`, `--ref`, or `FGUMI_REFERENCE`) and reference-free otherwise.
- **`--realign`.** The trailing coordinate sort of the re-aligned reads shares the memory budget with the side sort (each takes half of what the raw-read sort leaves), and the open-file shares are split three ways.
- **Cost.** Beyond `--group::output` itself, the side sort costs sort CPU on the run's worker pool, a second set of spill files on disk, small runs (more spill runs, so more merge sources) while the raw-read sort still holds memory, and a merge after group finishes, so the side file is complete later than `--output`. On a 12M-pair simulated run (`--start-from sort`, simplex, `--sort::max-memory 768M`; one 16-vCPU host), a coordinate-sorted side output made the run 8%, 14% and 23% longer than a template-coordinate `--group::output` at 4, 8 and 16 threads, and raised peak memory by 0.3 to 0.8 GB. `--output` finished at the same time either way, and the run was still faster than sorting the template-coordinate file with `fgumi sort` afterwards. Under `--realign` it added 8% at 8 threads.

## Keeping the unfiltered consensus BAM

`--consensus::output <PATH>` also writes the consensus BAM, before filter, while the consensus reads stream on to filter or to `--realign`. It is the file `runall --stop-after consensus` would write for the same upstream stages: the same records in the same order, and the same header except the `@PG` command line, for each of `--consensus simplex`, `duplex` and `codec`. The reads are unaligned consensus reads. Use it to re-run `fgumi filter` with other thresholds without calling consensus again.

It is allowed only when a stage runs after consensus: `--stop-after filter` (with or without `--realign`), or `--stop-after consensus --realign`, where it is the unaligned consensus BAM and `--output` is the re-aligned, coordinate-sorted one. A run that starts at `filter`, stops before `consensus`, or takes the `dedup` branch has no consensus stage, and on `--stop-after consensus` without `--realign` the consensus BAM is `--output` itself; runall rejects the flag in those cases. The filtered consensus BAM needs no flag: it is `--output` with `--stop-after filter`. The path rules are those of `--group::output`: a file (not a standard stream), different from every other output and input of the run (including `--group::output`). `--consensus::compression-level` sets a BAM file's compression level (0-12); unset, it is the run's `--compression-level`.

One run can write all three BAMs — grouped, unfiltered consensus and filtered consensus:

```bash
fgumi runall \
  --start-from sort --stop-after filter --consensus simplex \
  --input unsorted.bam --output filtered.bam \
  --group::strategy adjacency --group::edits 1 \
  --group::output grouped.bam \
  --consensus::output consensus.bam \
  --simplex::min-reads 1 \
  --filter::min-reads 1 \
  --threads 8
```

Things to know:

- **Header.** It matches `--stop-after consensus` on the same chain except the `@PG` command line.
- **`rw` under `--realign`.** `--realign` turns on `--group::realign-window`, and the consensus reads carry the `rw` tag until the realign stage removes it, so the unfiltered consensus BAM has `rw`, as `--stop-after consensus --group::realign-window` writes it.
- **CRAM.** A name ending in `.cram` writes CRAM (with the `cram` feature). The reads are unmapped, so no reference is needed and runall does not warn about writing it without one. CRAM uses htslib's codecs at their defaults and ignores the level, with a warning naming the flag that set it when it is not the default (1).
- **Creation and failure.** A BAM file is created when the run starts, with the other outputs; if it cannot be created, the run fails before writing anything and removes the outputs it created. A CRAM file is created when the first consensus reads reach its writer (or, if consensus writes none, when consensus finishes): a run that fails before then leaves a pre-existing file of that name alone. If the run fails before consensus finishes, the file is left without its end-of-file marker, so readers report it as truncated. A run that fails later (in filter or realign) can leave a complete file, so check the run's exit status, not only the file.
- **Cost.** Each consensus block is copied once for the side file, and compressing it shares the worker pool with the rest of the run. The copy also adds one queue to the main path's share of the queue-memory budget. Consensus reads are far fewer than raw reads, so this costs much less than `--group::output`.

## Seeing the equivalent standalone commands

`--explain` prints, on stdout, a shell script of the standalone commands that reproduce the run, then exits without reading an input, creating an output or starting an aligner. Each stage is one command, reading the file the previous one wrote. Logs and warnings stay on stderr, so `fgumi runall ... --explain > run.sh` captures only the script.

For the three-BAM run in [Keeping the unfiltered consensus BAM](#keeping-the-unfiltered-consensus-bam), with `--explain` added:

```bash
fgumi runall \
  --start-from sort --stop-after filter --consensus simplex \
  --input unsorted.bam --output filtered.bam \
  --group::strategy adjacency --group::edits 1 \
  --group::output grouped.bam \
  --consensus::output consensus.bam \
  --simplex::min-reads 1 \
  --filter::min-reads 1 \
  --threads 8 \
  --explain
```

prints:

```bash
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group -> consensus (simplex) -> filter
# Intermediate files the fused run does not write: filtered.sort.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# sort
fgumi sort \
  --input unsorted.bam \
  --output filtered.sort.bam \
  --order template-coordinate \
  --threads 8

# group
fgumi group \
  --input filtered.sort.bam \
  --output grouped.bam \
  --strategy adjacency \
  --edits 1 \
  --threads 8

# consensus (simplex)
fgumi simplex \
  --input grouped.bam \
  --output consensus.bam \
  --min-reads 1 \
  --threads 8

# filter
fgumi filter \
  --input consensus.bam \
  --output filtered.bam \
  --min-reads 1 \
  --threads 8
```

The fused run writes `grouped.bam`, `consensus.bam` and `filtered.bam`; the script also writes `filtered.sort.bam`.

What it prints:

- **Intermediate names.** Each stage that is not the last writes `<output>.<stage>.bam` beside `--output`, where `<output>` is `--output` without a trailing `.bam`, `.sam` or `.cram`, and `<stage>` is the runall stage (`extract`, `correct`, `zipper` for the align step's output, `sort`, `group`, `consensus`, `filter`, `realign`). When `--output` is stdout or the null device (`/dev/null`, or another name for it), the names are `runall.<stage>.bam` in a scratch directory that the script creates in the current directory with `mktemp -d` each time it runs and removes when it exits, so two copies of the script running in one directory never share an intermediate. A name that is already one of the run's own files (an input, `--rejects`, a metrics file) is an error, as two outputs on one path are for a run.
- **Side outputs.** With `--group::output` or `--consensus::output`, that command writes the given path instead of a derived name and the next command reads it, so the script writes the side outputs too. With `--group::output-order coordinate`, group writes the derived `<output>.group.bam` (which the next command reads) and a `fgumi sort --order coordinate` block after it writes the given path, with `--write-index` under `--group::write-index`, `--group::compression-level` as its `--compression-level`, and the run's `--sort::*` options (never `--sort::order`); the rules below about reading a side output back do not apply to it. A side output on `/dev/null` (or another name for it) cannot be read back, so that command writes the derived name instead, with a note; any other path that exists and is not a regular file (a FIFO, a device) is an error. A `.cram` side output is read back through a CRAM round trip, which is not lossless, so a note says to name a `.bam` file to reproduce the run exactly. `--group::compression-level` and `--consensus::compression-level` are printed as `--compression-level` on the command that writes that file; every other command keeps the run's `--compression-level`.
- **Options.** Per-stage options are printed as typed, under their standalone names (`--group::strategy adjacency` becomes `fgumi group --strategy adjacency`); a comma-separated value such as `--duplex::min-reads 3,1,1` stays one word, and a single value starting with `-` is printed as `--flag=-value`; a value starting with `-` among several values of one option has no standalone form and is an error. Top-level options go on each command that takes them. Values runall chooses are printed explicitly: the sort orders (`template-coordinate`, and `coordinate` for the sort after `--realign`), `--max-memory 768M` for a fused `--sort::max-memory auto`, every path `--all-metrics` derives, `fgumi group --realign-window true` under `--realign`, and the aligner command.
- **The align step** is one pipe, `fgumi fastq | <aligner> | fgumi zipper`, with `fgumi zipper --unmapped` naming the file `fgumi fastq` reads. `fgumi fastq` gets `--no-read-suffix true` because runall sends the aligner read names without `/1` `/2`. A preset prints its command as runall builds it; an `--aligner::command` is printed as `/bin/bash -c '<command>'`, which is how runall runs it, so a pipe or comment in it stays inside the aligner step. `--aligner::preset star` prints `fgumi fastq --format sam`, after a `mkdir -- "$work_dir"/star` block: STAR's logs and temporary files go to that directory, which the script removes when it exits, as runall removes its own STAR scratch directory. An `--input` read from stdin or a FIFO is saved first to `<output>.input.bam`, because `fgumi fastq` and `fgumi zipper` both read it: stdin with `cat`, so the script reads its own stdin and runs as `bash run.sh < input.bam`; a FIFO with `cat -- <fifo>`, so feed the FIFO again when the script runs. The copy is written into the scratch directory and then moved to `<output>.input.bam` (with stdout as `--output`, it stays in the scratch directory), so rerunning the script on the copy itself (`bash run.sh < out.input.bam`) reads it whole before replacing it. A `/dev/fd/N` input is a descriptor of the runall process, which the script does not have, so it is an error. `--realign` prints `fgumi realign` with your `--aligner::*` options as typed, then `fgumi sort --order coordinate`.
- **The scratch directory.** A script that needs scratch space (the intermediates of a stdout run, STAR's logs, a saved stdin or FIFO input) starts by creating it with `work_dir="$(mktemp -d -- <output>.work.XXXXXX)"` beside `--output` (`runall.work.XXXXXX` in the current directory for a stdout run) and removes it with `trap 'rm -rf -- "$work_dir"' EXIT`; paths in it are printed as `"$work_dir"/<name>`.
- **`# NOTE:` lines** explain what has no standalone form or could not be checked: a missing `.dict` beside `--ref` (the script and the run fail without it), a per-stage option for a stage the chain does not run, a top-level option a command does not take, or takes with another meaning (`--max-memory` is not passed to `fgumi sort`, whose `--max-memory` is the sort buffer), `--pipeline-trace-out` and `--pipeline-telemetry-out` (each command would overwrite the same file, so they are not printed), `--aligner::*` options that only tune how runall feeds the aligner, aligner options on a chain with no align or realign stage, a top-level option no stage of the chain takes (`--rejects`, `--stats`, `--read-name-prefix`, `--read-group-id`, `--aligner-bin`), `--aligner::preset bwa-mem3-inproc` (the equivalent `bwa-mem3` command is printed), STAR's scratch directory, stdout as `--output`, CRAM files, and `--ref` on a chain that uses it only for a CRAM input (including one read from stdin or a FIFO).

Limits:

- **`@PG` differs.** Each command adds its own `@PG` record; the records and the rest of the header match the fused run.
- **Options before `runall` are not echoed.** `fgumi --reference <fasta> runall ...` and `fgumi -v runall ...` are parsed by `fgumi` itself, not by `runall`; add them to the printed commands yourself (a command that reads or writes CRAM takes the reference as `fgumi --reference <fasta> <subcommand>`).
- **Comment lines hold no line breaks.** A path or value with a newline or carriage return that would appear in a `#` line is an error, as it would end the comment and run the rest.
- **Validated from the arguments only.** An invalid combination of options fails as it would for a run, but a missing input, reference index or aligner binary shows up only when the script runs.

## `runall` vs. individual commands

| | `runall` | Individual commands |
|---|----------|---------------------|
| Intermediate BAMs | none (in-memory), except the grouped BAM with `--group::output` (template-coordinate, or coordinate-sorted and indexed with `--group::output-order coordinate --group::write-index`) and the unfiltered consensus BAM with `--consensus::output` | written to disk between stages |
| Output | record-identical to the command chain (header `@PG`/`@HD VN` differ) | the same records |
| Per-stage metrics/histograms | the stages' own, opt-in (`--correct::metrics`, `--group::metrics`, `--simplex::metrics`, `--duplex::metrics`, `--codec::metrics`, `--dedup::metrics`, or `--all-metrics`); includes consensus QC PDFs | available (e.g. `fgumi group --metrics`) |
| Inspect/reuse an intermediate | the grouped BAM (`--group::output`) and the unfiltered consensus BAM (`--consensus::output`) only | yes — the BAM is on disk |
| Best for | production runs, multi-stage chains | single stages, debugging, metrics, experimentation |

`--explain` converts a `runall` command into the individual ones (see [Seeing the equivalent standalone commands](#seeing-the-equivalent-standalone-commands)).

For the recommended end-to-end pipelines and parameter choices, see [Best Practices](best-practices.md).

## Caveats

- **Only the stages' own metrics.** A fused chain writes the metrics a stage exposes as a `--<stage>::` option, each only when asked for. Consensus stages' `--simplex::metrics`, `--duplex::metrics` and `--codec::metrics` write the numeric metrics and QC PDF inline, without a separate `simplex-metrics` or `duplex-metrics` pass. `--all-metrics` derives the standard metrics and histogram paths, including those consensus outputs, but dedup's duplication ladder remains opt-in via `--dedup::duplication-ladder`. For standalone-only options such as `--description` or `--duplex-umi-counts`, run the separate metrics command on the grouped input BAM — see [Working with Metrics](working-with-metrics.md).
- **`dedup` replaces the consensus branch.** A chain ends at either `dedup` or group → consensus → filter, so `--start-from group|consensus|filter --stop-after dedup` and `--start-from dedup --stop-after group|consensus|filter` are rejected, as is `--realign` with `--stop-after dedup` (there are no consensus reads to re-align). Dedup is configured only by `--dedup::*`: `--group::*` options do not apply to it, and `--consensus` is ignored (with a warning).
- **No `--stop-after align`.** Raw aligner output before the zipper-merge has lost every original tag, so the earliest stop after `--start-from align` is `zipper`.
- **Input state is not validated** against `--start-from` — see the warning under [Selecting the slice to run](#selecting-the-slice-to-run).
- **UMI rejects need `--correct::rejects` when `correct` is fused mid-chain.** On a chain that runs past `correct`, pass `--correct::rejects <path>` to capture correct's UMI rejects. The top-level `--rejects` does not capture them there: on a chain that reaches a consensus stage it is that stage's rejects file, and on one that does not it is unused (the run warns). On a `correct` self-pair (`--stop-after correct`), the top-level `--rejects` takes precedence over `--correct::rejects`.
- **Strategy constraints.** `--consensus duplex` requires `--group::strategy paired`; `--consensus simplex` and `--consensus codec` require a non-paired strategy.
- **Methylation limits.** On a chain that includes the `align` stage (`--start-from align`, or an `extract`/`correct` chain, which inserts it), `--methylation-mode` makes alignment conversion-aware: the `bwa-mem3` and `bwa-mem3-inproc` presets align with `bwa-mem3 mem --meth --meth-scoring genomic` under `em-seq` and `bwa-mem3 mem --meth=taps --meth-scoring neutral` under `taps`, and both need the dual index built by `bwa-mem3 index --meth <ref>`. From bwa-mem3 0.18.0 that command also builds the plain index and refuses to replace an existing one, so beside a plain index run `bwa-mem3 index --meth --force <ref>`; earlier releases do not accept `--force`, and do not need it. The `bwa-mem3` preset also accepts a methylation-only index (`bwa-mem3 index --meth --meth-only <ref>`, which skips the plain `<ref>.bwt.2bit.64`); `bwa-mem3-inproc` needs the full dual index, since it also loads the plain one. Duplex consensus reads re-align without `--meth` (`--realign`, `fgumi realign`), so that step needs the plain `<ref>.bwt.2bit.64`, and a `--meth-only` index is rejected there at startup. `--meth=taps` places TAPs reads better than plain alignment and writes `XM` calls with the TAPs meaning (a bare `--meth` would invert them); see the [Methylation](methylation.md) guide. The `bwa` and `star` presets have no conversion-aware mode: they are rejected under `em-seq` and align `taps` plain. With `--aligner::command`, the command runs as written, so it must pass the mode itself (`bwa-mem3 mem --meth …` or `bwameth.py …` for EM-seq, `bwa-mem3 mem --meth=taps …` for TAPs, with the `=`). `--methylation-mode` is unsupported with `--consensus codec`. Filter's methylation options (`--filter::min-methylation-depth`, `--filter::require-strand-methylation-agreement`, `--filter::min-conversion-fraction`) need aligned simplex reads. runall cannot re-align between the consensus caller and filter (`--realign` re-aligns after filter), so it rejects them on a chain where filter follows `simplex`, with or without `--realign`; re-align the consensus reads (for example with `fgumi realign`) and run `--start-from filter` instead. Duplex reads carry their methylation sites in their own sequence, so after `duplex` the options are accepted. On a chain that reaches a consensus stage they also need `--methylation-mode` (and `--ref`): without it the consensus caller writes no `cu`/`ct` counts, so the options are rejected. See [Methylation](methylation.md).
- **Interrupting a run.** A subprocess aligner (`--aligner::preset bwa`/`bwa-mem3`/`star`, or `--aligner::command`) runs in its own process group, so a terminal's Ctrl-C reaches only fgumi, which then stops the aligner, removes its temporary files and exits by the signal. A second Ctrl-C at least 0.5 s later stops fgumi at once. See [Stopping fgumi](troubleshooting.md#stopping-fgumi-ctrl-c-sigterm-sighup).
- **`zipper` start needs a dictionary.** `--start-from zipper` requires `--ref` with a companion `.dict` file (create one with `samtools dict`).

## See Also

- [Getting Started](getting-started.md) — the step-by-step tutorial these stages come from
- [Best Practices](best-practices.md) — recommended end-to-end pipelines and parameters
- [Troubleshooting](troubleshooting.md) — fixes for common `runall` and sort-order errors
- [Glossary](glossary.md) — UMI, template-coordinate, strand labels, and BAM tags

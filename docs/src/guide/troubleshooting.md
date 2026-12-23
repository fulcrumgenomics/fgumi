# Troubleshooting

Common errors and unexpected results, with their causes and fixes.

## `fgumi extract` rejects the read structures

**Cause.** The number of read structures does not match the number of `--inputs` FASTQs, or a structure's fixed-length segments add up to more bases than a read contains.

**Fix.** Supply exactly one read structure per FASTQ, in the same order as `--inputs`, and use `+` for the final segment so it absorbs whatever bases remain (e.g. `8M+T` rather than `8M142T` when read length varies). See [Read Structures](read-structures.md) for the syntax and worked examples.

## "Input BAM must be template-coordinate sorted"

```text
Input BAM must be template-coordinate sorted (header must advertise
SO:unsorted, GO:query, and SS:template-coordinate).
```

**Cause.** `fgumi group`, `fgumi dedup`, and `fgumi downsample` require template-coordinate order, and the input is in some other order. `fgumi dedup` also stops with `input is not in template-coordinate sort order, although its header says so` when the header claims that order but the records are not in it.

**Fix.** Sort with fgumi (not samtools — see below):

```bash
fgumi sort -i input.bam -o sorted.bam --order template-coordinate
```

## "no BGZF end-of-file marker, so the input may be truncated"

**Cause.** A complete BAM ends with an empty BGZF block. A BAM without one was probably cut short, for example by a job that was killed or a copy that did not finish. fgumi warns once and names the input (`stdin` for standard input). What happens next depends on where the cut fell:

- Between two blocks and also between two records, as is usual for a BAM that samtools wrote: the BAM is otherwise valid, so fgumi processes the records that are there and exits zero. The warning is the only sign that records are missing.
- Partway through a record, which is where a block often ends in a BAM that fgumi wrote: the command usually goes on to fail with a truncated-record or unexpected-end-of-file error.

A missing marker does not prove that records are missing: some tools do not write one. Check that the input is complete before using the output.

fgumi checks every BAM that a command reads as BGZF from start to end: a file, standard input or a named pipe, each input of `fgumi merge`, and a BAM that was compressed again with `gzip`. These are not checked:

- SAM, CRAM, and BAM bytes that plain `gzip` holds without BGZF blocks, which have no such marker.
- FASTQ, even when it is BGZF-compressed and so has one.
- The BAMs `fgumi review` reads through an index.
- The output of an aligner that `fgumi runall` or `fgumi realign` runs.

`fgumi sort`, and `fgumi runall --start-from sort`, with more than one `--input` do not warn: they fail with `missing BGZF EOF marker`, naming the input.

**Fix.** Check the file with `samtools quickcheck`, then write or copy it again.

## `samtools sort` output gives wrong grouping or dedup results

**Cause.** `fgumi zipper` writes a `tc` tag on secondary/supplementary reads so they sort and deduplicate correctly. `samtools sort --template-coordinate` ignores the `tc` tag, so its output orders those reads incorrectly for `fgumi group`/`dedup`.

**Fix.** Always sort with `fgumi sort --order template-coordinate` after `fgumi zipper`. Reserve `samtools sort` for plain coordinate or queryname sorting of BAMs that will not feed `group`, `dedup`, or `downsample`.

## Every UMI family has size 1 (all singletons)

**Cause.** Reads from the same molecule are not being grouped together. Common reasons:

- The UMI length in `--read-structures` is wrong, so the wrong bases are stored in `RX`.
- UMI diversity is high relative to depth (genuinely few duplicates).
- The `identity` grouping strategy is splitting families on sequencing errors in the UMI.

**Fix.** Verify the read structure against your library design ([Read Structures](read-structures.md)); switch from `identity` to `adjacency` so single-base UMI errors are tolerated ([UMI Grouping](umi-grouping.md)); and inspect the family-size histogram from `fgumi group --metrics` ([Working with Metrics](working-with-metrics.md)).

## Low consensus yield

**Cause.** `--min-reads` is set higher than most families can satisfy, or families are too small.

**Fix.** Lower `--min-reads` (it is always safe to call with `--min-reads 1` and filter later), confirm UMI extraction, and run `fgumi simplex-metrics` / `fgumi duplex-metrics` on the grouped BAM to see how yield scales with depth.

## Excessive duplex strand disagreement / many no-calls

**Cause.** The two strands disagree at many positions, often from low input base quality or reads extending past the insert.

**Fix.** Raise `--min-input-base-quality`, enable `--trim` to remove low-quality read ends, and tune the per-strand `--min-reads` triple `[duplex, AB, BA]`. See [Duplex Consensus Calling](duplex-consensus-calling.md).

## Out-of-memory / process killed

**Cause.** `--max-memory` bounds only the pipeline queue, and it is *per thread* by default, so total RSS scales with `--threads`. A high thread count can exceed host RAM.

**Fix.** On a fixed-RAM host, use `--max-memory auto` (self-throttles to the host) or set a fixed total budget with `--max-memory <N> --memory-per-thread false`; reduce `--threads`. See the [Performance Tuning](performance-tuning.md) memory section for the full model.

## Stopping fgumi (Ctrl-C, SIGTERM, SIGHUP)

On Linux and macOS, on the first SIGINT (Ctrl-C), SIGTERM or SIGHUP, fgumi logs `Received <signal>: stopping and cleaning up`, stops the running pipeline, terminates a subprocess aligner's process group, and removes sort temporary directories and staged (unpublished) outputs; a staged output's existing destination file is left untouched (an output written directly can be left truncated, see below). It then exits *by that signal*, so a shell or workflow manager sees an interrupted job, not an ordinary failure (a shell loop over files stops on Ctrl-C).

- **Stopping at once.** A second signal sent at least 0.5 s after the first, or cleanup still running 8 s after the first signal, stops fgumi immediately without further cleanup. Set `FGUMI_SIGNAL_GRACE_SECS` to change the 8 s bound (decimal seconds); `FGUMI_SIGNAL_GRACE_SECS=0` turns this handling off, so every signal stops fgumi at once as before.
- **`nohup`.** A signal fgumi was started with ignored (SIGHUP under `nohup`, SIGINT for a background job of a non-interactive shell) stays ignored.
- **Ctrl-Z (SIGTSTP)** suspends fgumi but is not forwarded to the aligner, which runs in its own process group; it stalls on its full output pipe until fgumi resumes (`fg`).
- **SIGKILL** (`kill -9`, an out-of-memory kill) cannot be caught: temporary files remain, and the aligner exits when it next reads or writes its closed pipes.
- **Input that never ends.** fgumi notices the request between reads. A command blocked reading a pipe or FIFO whose writer stays open (for example `kill` sent to fgumi alone in `producer | fgumi sort -i - ...`) cannot finish cleaning up, and the 8 s bound stops it without cleanup, leaving staged files behind. A Ctrl-C in a terminal also stops the producer, which closes the pipe.
- **Metrics files.** Metrics and histograms that a command writes even when a run fails are also written for an interrupted run, and count only the records processed before the interrupt.
- **Commands that write their output directly** (for example `group`, `dedup` and `runall`) leave a truncated output file when interrupted, as on any failure. `sort` and `merge` stage their output, and `review` its two BAMs, publishing them only on success; `review`'s `.txt` file, like other metrics files, replaces an existing regular file atomically, so an interrupted run leaves the old one unchanged.

## `fgumi runall` produces wrong or empty output (input doesn't match `--start-from`)

**Cause.** `runall` cannot verify that your input file is actually in the state `--start-from` claims. If the input is in a different state — e.g. a raw unsorted BAM passed to `--start-from group`, or an ungrouped BAM passed to `--start-from consensus` — the pipeline runs on whatever it finds. Depending on the mismatch, a downstream stage may reject the input and fail partway through (for example, stages that require template-coordinate order error if the header does not advertise it), or the run may complete but silently produce wrong (or empty) results.

**Fix.** Make the input match the declared start stage. Check the BAM's sort order in its header (`samtools view -H in.bam | grep @HD`) and confirm the expected tags are present (`RX` after extract, `MI` after group). The [stage model table](running-pipelines.md#the-stage-model) lists what each start stage expects. When in doubt, start from an earlier stage so `runall` does the upstream work itself.

## `--stop-after align` is rejected (runall)

**Cause.** Raw aligner output before the zipper-merge has lost every original tag, so `align` is not a valid stop point.

**Fix.** Use `--stop-after zipper` as the earliest stop after `--start-from align`. See [Running Pipelines](running-pipelines.md).

## `fgumi group` rejects `--strategy paired` with another flag

```text
Paired strategy cannot be used with --min-umi-length
--no-umi cannot be used with --strategy paired
```

**Cause.** The `paired` strategy (for duplex data) is incompatible with `--min-umi-length` and `--no-umi`.

**Fix.** Drop the conflicting flag. Use `paired` only for duplex workflows; use `adjacency` for simplex and CODEC.

## `fgumi realign` rejects the input: no `rw` tag

```text
realign: none of the first 1000 consensus templates carries an rw tag (the molecule's raw-read window), starting with consensus read '<name>'. realign needs consensus reads called from a BAM grouped with `fgumi group --realign-window` (or `fgumi runall --realign`); an input grouped without it (or by another tool) has no windows to choose alignments with.
```

**Cause.** `fgumi realign` judges each consensus read's alignment against the `rw` window that `fgumi group --realign-window` records and the consensus callers copy onto the consensus reads. The input was grouped without that flag, by an older fgumi, or by fgbio. A few consensus reads without `rw` are expected (an end whose raw reads never mapped has no window) and are aligned as usual; the error means none of the first 1000 templates (or of a shorter input) has one. `fgumi runall --realign` with `--start-from consensus` or `--start-from filter` fails the same way. The check runs before any read is aligned, so nothing is written.

**Fix.** Re-run `fgumi group` with `--realign-window`, then the consensus caller (and filter). To align consensus reads that were grouped without it, use the `fgumi fastq | bwa-mem3 | fgumi zipper` pipe instead ([Best Practices](best-practices.md#step-2a2-re-alignment)). An error naming a read with an `invalid rw tag` means its `rw` value was damaged or written by another tool.

## Per-base tags misaligned after `fgumi realign`

**Cause.** `fgumi realign` reverses the per-base consensus tags of reverse-strand reads itself (as `fgumi zipper --tags-to-reverse Consensus --tags-to-revcomp Consensus` would). Passing `--reverse-per-base-tags` to a later `fgumi filter` reverses them a second time, so per-base masking (and, for methylation, `cu`/`ct`) reads the wrong positions on every reverse-strand read, and the tags written out stay reversed.

**Fix.** Drop `--reverse-per-base-tags` from `fgumi filter` when its input came from `fgumi realign` or `fgumi runall --realign`. With methylation filters, filter's end-of-run report of reverse-mapped reads checked without it is expected on that route.

## `rw` tags in the final BAM

**Cause.** The consensus reads were grouped with `--realign-window` but aligned with something other than `fgumi realign`. The consensus callers copy `rw` and `fgumi filter` keeps it; only `fgumi realign` removes it.

**Fix.** Re-align with `fgumi realign`, or drop `--realign-window` from `fgumi group` when the consensus reads will be aligned another way. The tag is harmless to downstream tools.

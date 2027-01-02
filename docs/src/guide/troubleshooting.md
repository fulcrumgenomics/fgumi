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

**Cause.** A complete BAM ends with an empty BGZF block. A BAM without one was probably cut short, for example by a job that was killed or a copy that did not finish, or is still being written. fgumi stops with this error and names the input (`stdin` for standard input; `input N (path)` when `fgumi sort` or `fgumi runall --start-from sort` reads more than one `--input`).

A missing marker does not prove that records are missing: some tools do not write one. fgumi cannot tell the two cases apart, so it stops either way. The error is raised even when every record that is present reads cleanly: a BAM cut between two blocks and also between two records, as is usual for a BAM that samtools wrote, is otherwise valid, and the missing marker is the only sign that anything may be gone.

When the error is raised depends on how the input is read:

- A file that `fgumi sort` or `fgumi merge` reads at several positions at once is refused when it is opened, before anything is written.
- Everything else (standard input, a named pipe, a file read from start to end) fails once its last byte has been read. By then the command has usually written part of its output. A BAM output is left without its own end-of-file marker, so it is reported as truncated in turn; `fgumi sort` and `fgumi merge` leave an existing output file as it was.

Either way the exit status is non-zero, and the output must not be used. Delete whatever else the failed run wrote, too. A text output has no marker to withhold: FASTQ from `fgumi fastq` holds only the records written before the failure, and any metrics, statistics or histogram file that the run did write covers only the part of the input read before it.

fgumi checks every BAM that a command reads as BGZF from start to end: a file, standard input or a named pipe, each input of `fgumi merge`, and a BAM that was compressed again with `gzip`. These are not checked:

- SAM, CRAM, and BAM bytes that plain `gzip` holds without BGZF blocks, which have no such marker. A `gzip` file that stops short fails with `the input ends before it is complete`.
- FASTQ, even when it is BGZF-compressed and so has one.
- The BAMs `fgumi review` reads through an index.
- The output of an aligner that `fgumi runall` or `fgumi realign` runs.

**Fix.** First find out whether the file is complete, for example by comparing its size or checksum with the source, or its record count with what the tool that wrote it reported.

If it is not complete, write or copy it again from its source; that is the only way to get back any records that were lost. If the input comes from another program through a pipe, look at why that program stopped early.

If it is complete and its writer left the marker out, or if it cannot be made again and you accept that it may be missing records, `samtools view` rewrites the records that are present into a BAM that ends with the marker:

```bash
samtools quickcheck input.bam        # exits non-zero for a BAM without the marker
samtools view -b -o rewritten.bam input.bam
```

samtools warns that the marker is absent and keeps every record it can read. If the file was cut inside a block or inside a record, it also reports a read error and exits non-zero, but `rewritten.bam` still holds the records before the cut and ends with the marker. fgumi reads `rewritten.bam` without complaint, so if records were lost it is up to you to remember that.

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

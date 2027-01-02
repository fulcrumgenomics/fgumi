# Performance Tuning Guide

fgumi provides three key options to optimize performance for your system: threading, memory management, and compression. This guide explains how to configure these options for different scenarios.

## Coming from fgbio?

If you're used to fgbio's JVM-based memory model (`java -Xmx4g`), there are important differences in how fgumi manages memory:

| | fgbio (JVM) | fgumi |
|---|---|---|
| **Memory control** | `-Xmx` sets a hard ceiling on the entire process | `--max-memory` controls pipeline queue backpressure |
| **Enforcement** | Hard limit — JVM throws `OutOfMemoryError` at the ceiling | Soft limit — triggers backpressure to slow producers |
| **Scope** | Total process memory (heap + off-heap) | Queue memory only; does not cover UMI data structures, decompressors, thread stacks, or working buffers |
| **Scaling** | Fixed regardless of threads | Per-thread by default (`--max-memory 768 --threads 8` = ~6 GB) |
| **Recommendation** | Set once and forget | Monitor RSS and adjust; use `--max-memory auto` (or `--memory-per-thread false`) for a host-aware/fixed total budget |

**Key takeaway:** fgumi's actual process memory (RSS) will be higher than the `--max-memory` value. When estimating memory needs, account for:
- Queue memory (controlled by `--max-memory`)
- UMI grouping data structures (scales with UMI diversity and position depth)
- Per-thread decompressor and compressor instances
- Thread stacks and I/O buffers

For memory-constrained environments, pass `--max-memory auto` to detect (cgroup-aware) host memory and subtract `--memory-reserve`, so the budget shrinks to fit the host. Alternatively, start with `--memory-per-thread false` and a conservative total budget, then increase if throughput is too low.

## Threading Options

### No-flag Fast Path (default)
- **Usage**: Omit `--threads` entirely
- **Behavior**: Command-dependent. Commands that special-case `ThreadingMode::SingleThreaded` run an optimized fast path with minimal pipeline overhead; others (e.g. `correct`) always run the declarative chain and simply execute it with a single worker. Either way, omitting `--threads` never runs more than one worker. (`fgumi merge` has no fast path: its `--threads` defaults to 1 and counts output-compression threads, beside which it runs read and decompress workers — see [Merge](#merge).)
- **Best for**: Small files, memory-constrained systems, debugging

### Explicit Single-threaded Mode
- **Usage**: `--threads 1`
- **Behavior**: Uses the chain pipeline with a single worker thread — same pipeline as `--threads N` but with N=1; does **not** use the no-flag fast path
- **Best for**: Isolating pipeline behavior in a single-threaded context

### Multi-threaded Mode
- **Usage**: `--threads N` where N > 1
- **Behavior**: Uses the declarative chain pipeline with N worker threads (the same engine as `--threads 1`, scaled out); the legacy `--scheduler` flag is inert on the chain — it selects no dispatch policy. `fgumi merge` is the exception: it runs up to N more workers that read and decompress its inputs (see [Merge](#merge))
- **Best for**: Large files, high-performance systems, production workloads

### UMI Assignment Threads (`group` and `dedup`)

With `--strategy edit`, `adjacency` or `paired` at `--edits 1` or more and `--threads N` greater
than 1, `fgumi group` and `fgumi dedup` run the UMI neighbour enumeration of large position groups
on one shared pool of N threads. Only groups that the assigner sends to enumeration take this
route. An `adjacency` or `paired` enumeration that exceeds the retained-neighbour limit instead
looks neighbours up on demand on the calling thread, without building the pool when the
sample predicts the limit would be exceeded. This remains enumeration, not the pairwise scan.
At `--edits 1` a large `edit` or `adjacency` group that would otherwise use the single-threaded
N-gram index enumerates instead when it can use the pool. At `--edits 2` or more, a large `edit`
group that would use the single-threaded set-merge, or `adjacency` group that would use the
single-threaded pairwise scan, enumerates instead when enumeration on the pool is predicted to
be cheaper, modelling a pool of N threads as min(N, C, 16) / 2 times faster than one, where C
is the number of UMIs per discovery chunk. This override requires at least two UMIs per chunk.
An adjacency pooled-only override keeps its
index or scan if its retention sample or shared admission declines, or the pool cannot be built.
A `paired` group that keeps the pairwise scan (halves of different lengths, a pair over 32
bases, mixed prefixes, or too few pairs to repay enumeration) splits each step of that scan over
the pool instead, under its own size gate: at least 2^18 count-eligible scan-range visits across
the group, including visits to already-assigned nodes, and at least 256 unassigned count-
eligible forms in the step. It can use the pool where enumeration would not. At `--edits 0` a
`paired` group runs no search, since no two of its UMIs can match. Groups too small for the
pool, and `edit` or `adjacency` groups that keep the set-merge or pairwise scan even on the pool
(for example dense pools of short UMIs, such as 8-base UMIs at `--edits 3`), run on a single
thread. `--index-threshold never` or `always` turns enumeration off: `edit` and `adjacency`
groups then never use the pool, and under `never` a large `paired` group runs its pairwise scan
on it. `--index-threshold always` is rejected for `paired`, which never indexes, and for `edit`
and `adjacency` at `--edits 2` or more. The pool is built only when the first such group
arrives, and it runs beside the pipeline's own threads, so it adds up to N threads to the
process (at `--threads 8`, 20 threads in all were measured, 8 of them the pool's). Size a cgroup
or a scheduler slot for that, not for N alone. Output is identical at every `--threads` value.

Adjacency and paired enumeration retain at most 2^24 neighbour entries across the shared pool:
only one position may keep lists at a time, through its graph walk. Concurrent positions look
neighbours up on demand without waiting. On 64-bit builds, list capacity is bounded by 512 MiB,
including spare capacity (up to four slots for a one-entry list), plus 24 bytes per distinct UMI
in that one position for list headers. The index, graph, temporary discovery chunks, and other
working buffers are separate; these allocations are outside `--max-memory`, which budgets
pipeline queues. A position already selected for enumeration that exceeds or is predicted to
exceed the entry cap also uses on-demand lookup. As described above, a one-edit `adjacency`
position considered only by the pooled override instead keeps the N-gram index if its retention
sample or admission declines. These fallbacks change only speed, not molecule IDs or record order.

`--allow-unmapped` no longer selects a parallel assigner for any strategy; it includes fully
unmapped templates and also accepts query-grouped input (`SO:queryname` or `GO:query`), within
[limits](umi-grouping.md#grouping-unmapped-reads). Use template-coordinate order to group mapped
templates by position; query grouping alone can split their families. Every position group that does not take the pool route above is assigned on a
single thread: every `identity` group, every `edit` or `adjacency` group that keeps the set-merge
or pairwise scan, and every group too small for the pool. Because output is now identical at every
`--threads` value, the MI numbering can differ from an earlier multi-threaded run that used
`--allow-unmapped` or the since-removed `--parallel-group-min-templates`, both of which selected a
parallel assigner, `--strategy paired` included.

## Memory Management

fgumi's unified memory management controls pipeline queue memory to prevent out-of-memory conditions while maintaining throughput.

### Memory Options

```bash
# Basic usage (768 MiB per thread - default; plain numbers are MiB)
fgumi filter --max-memory 768 --memory-per-thread true

# Human-readable formats
fgumi filter --max-memory 2GB
fgumi filter --max-memory 1024MiB

# Fixed total memory (no per-thread scaling)
fgumi filter --max-memory 4096 --memory-per-thread false

# Host-aware: detect (cgroup-aware) RAM and subtract --memory-reserve
fgumi filter --max-memory auto
fgumi filter --max-memory auto --memory-reserve 12GiB
```

This is the same `--max-memory` surface as `fgumi sort`. The default is opt-in:
the budget stays 768 MiB/thread unless you pass `auto`, so on a fixed-RAM host
(e.g. a 30 GiB container at `--threads 16`) prefer `--max-memory auto` or a fixed
total budget to avoid OOM.

### Memory Scaling Behavior

| Threads | Per-thread Mode | Fixed Mode |
|---------|----------------|------------|
| 1       | 768 MiB        | 768 MiB    |
| 4       | 3 GiB          | 768 MiB    |
| 8       | 6 GiB          | 768 MiB    |
| 16      | 12 GiB         | 768 MiB    |

With `--max-memory auto`, the total budget is instead `host RAM − reserve`
(divided across threads when per-thread), so it never scales past the host.

### What the Budget Bounds

`--max-memory` is a **ceiling** on the bytes queued between pipeline stages,
not a target. Each queue has its own declared byte limit: 4 MiB by default,
including grouping, consensus, BGZF decompression and output compression;
this transport default does not scale with thread count. At startup, each
budgeted queue gets `min(declared limit, share)`, where the share is
`max(total budget / budgeted queue count, 1 MiB)`. Fixed-limit queues keep
their declared limits and are excluded from the split. The 1 MiB share floor
never grows a queue declared below 1 MiB, but can make the combined limits
exceed a very small budget. Each queue is capped independently: declared
limits of 4 and 64 MiB with a 100 MiB total budget become 4 and 50 MiB,
even though the budget exceeds their sum. Raising `--max-memory` above the
default rarely changes memory use, while a small value still shrinks the
queues. A runtime rebalancer may move limit from an idle queue to a full one,
but it never grows the total.

For an ordered queue fed by a unary step (most of the BAM pipeline), a finished
item is never refused. Instead, the step stops taking new input while the queue
is over its bound. The producer may take new input past the byte limit while fewer than
4 items per worker thread are queued in total, subject to a byte ceiling of
min(share, 256 MiB), whatever the item count. This lets large position groups
keep workers busy. The share is `--max-memory` divided by the number of budgeted
queues, floored at 1 MiB. Fixed-limit queues instead use their declared byte
limit as the admission ceiling. An independent queued-item ceiling of
max(1024, 4 × worker threads) prevents zero-heap payloads from accumulating
unbounded reorder entries, on byte-bounded and unbounded queues alike. Sources,
multi-input merges and steps whose output queues rejoin downstream retain
bounded, head-aware publication retries, without gating their input pops.

It is not a hard RSS cap. Outside it sit work already in progress (each
thread's current item, and what it adds to its output queue when done), a
single position group larger than a queue's bound (admitted whole), and
per-thread working memory. The startup line reports the resolved budget:

```
Queue memory budget: 6.0 GiB total (768.0 MiB/thread × 8 threads) (a ceiling: each inter-stage queue keeps its own limit, or an even share of the budget if smaller)
```

## Compression Options

### Compression Level
- **Range**: 1 (fastest) to 12 (best compression)
- **Default**: 1 (fastest) for most commands; `fgumi merge` defaults to 6
- **Usage**: `--compression-level N`

### Compression Threading
- **Default**: Matches `--threads` setting
- **Override**: `--compression-threads N`
- **Best practice**: Usually leave at default

## I/O and Storage Tuning

For sequential workloads like BAM and FASTQ processing, I/O throughput is often the
bottleneck — not CPU. Two areas to check: OS readahead and volume throughput.

### OS Readahead

The Linux kernel prefetches file data into the page cache ahead of the application.
The default readahead window is typically 128 KB, which fgumi's decompression threads
can easily outpace. When that happens the processing thread stalls waiting on disk.

Check the current readahead (in 512-byte sectors):

```bash
blockdev --getra /dev/nvme1n1    # e.g. 256 = 128 KB
```

For sequential BAM/FASTQ workloads, increasing to 4 MB eliminates most I/O stalls:

```bash
# 4 MB = 8192 sectors (requires root)
sudo blockdev --setra 8192 /dev/nvme1n1
```

This setting does not persist across reboots. Add it to a startup script or udev rule
if needed.

### `--async-reader` (Experimental)

When you cannot tune OS readahead — containers, managed cloud instances, network
mounts — `--async-reader` provides a similar benefit from userspace. It spawns a
dedicated I/O thread that reads raw bytes into a bounded queue ahead of the
decompression step, so processing threads do not block on disk.

```bash
fgumi group \
  --async-reader \
  --threads 8 \
  --input reads.bam \
  --output grouped.bam
```

`--async-reader` works with all input types: BAM files, BGZF/gzip/plain FASTQs,
and piped stdin. It is supported by all commands that read BAM/FASTQ input,
including `sort`. It is most effective when I/O latency is high (network storage,
cold page cache, small OS readahead). On systems where you can already set 4 MB+
readahead, the additional benefit is modest.

### `fgumi sort --read-buffer` (piped input)

Each time `fgumi sort` seals a run (sorts it, compresses it and writes it to a
temporary file), it stops consuming input for a few seconds. A pipe holds very
little, so without a buffer the process writing into it -- an aligner or a
duplicate marker upstream -- blocks until the sort reads again. `--read-buffer`
(default `2GiB`) has a dedicated thread keep reading the pipe into a buffer
meanwhile, so the upstream process keeps running. It applies to streamed input
only (stdin, a FIFO, process substitution); a regular file (including
`-i - < in.bam`) is read without one.

The buffer is taken out of `--max-memory`, which stays the total, and is capped
at a quarter of the resolved budget. The final merge starts after the input has
been read, so its spill read-ahead is sized from the whole budget. The startup
log names the size in force (`Read buffer: ...`), and when the input is closed a
second line says how full the buffer got and how long it was full (`full N times
for S s`): time during which the upstream process could block. If that is not
zero, a larger buffer helps; `--read-buffer 0` turns it off. The
sorted records and their order are identical at any size; only the `@PG`
command line records the option. On non-Unix systems stdin cannot be inspected,
so it is read without a buffer.

**Sizing.** While a run is sealed the sort takes in no input, so the buffer must
hold everything the upstream process writes during the longest seal: its output
rate times the seal's duration. A seal takes longer the larger the sort buffer,
so the 2 GiB default can be too small with a large `--max-memory`. For example,
on a 32-vCPU machine sorting 30x human WGS from `bwa-mem3 | duplicate-marker` at
about 400 MB/s with `-m` near 79 GiB, seals took 14 to 22 s. The default buffer
was full five times for 21 s in all, while the aligner sat idle. A 6 GiB buffer
was never full and peaked at 4.3 GiB. Raising it costs little, since the buffer
comes out of `--max-memory` and is released before the final merge.

```bash
aligner ... | duplicate-marker ... | fgumi sort -i - -o sorted.bam --order coordinate \
  -@ 32 --memory-per-thread false -m 20G --read-buffer 2GiB
```

### AWS EBS Volume Throughput

On AWS, `gp3` volumes default to 125 MB/s throughput regardless of size. For BAM
processing this is often the binding constraint. Increasing to 300-500 MB/s is
inexpensive and has a large impact:

```bash
# Increase throughput on an existing volume (takes effect within minutes)
aws ec2 modify-volume \
  --volume-id vol-0123456789abcdef0 \
  --throughput 500
```

For sustained sequential I/O, also consider increasing IOPS (default 3000) if your
reads are small. Monitor with `iostat -x 1` to confirm the volume is the bottleneck
before spending on higher provisioned throughput.

## Scenario-Based Configurations

### High-Throughput Server
**Goal**: Maximum processing speed for large datasets

```bash
fgumi filter \
  --threads 16 \
  --max-memory 1GB \
  --compression-level 3 \
  --input large_dataset.bam \
  --output filtered.bam
```

**Rationale**:
- High thread count for parallel processing
- Generous memory for pipeline buffers
- Lower compression for speed

### Memory-Constrained Node
**Goal**: Minimize memory usage while maintaining reasonable performance

```bash
fgumi filter \
  --threads 8 \
  --max-memory 512 \
  --memory-per-thread false \
  --compression-level 6 \
  --input dataset.bam \
  --output filtered.bam
```

**Rationale**:
- Moderate thread count
- Fixed memory limit (512MB total)
- Default compression for balance

### Fast Local SSD
**Goal**: Optimize for fast I/O with minimal compression overhead

```bash
fgumi filter \
  --threads 8 \
  --max-memory 2GB \
  --compression-level 1 \
  --input dataset.bam \
  --output filtered.bam
```

**Rationale**:
- High memory for large pipeline buffers
- Minimal compression (I/O not bottleneck)

### Network Storage
**Goal**: Minimize network I/O with maximum compression

```bash
fgumi filter \
  --async-reader \
  --threads 4 \
  --max-memory 512 \
  --compression-level 9 \
  --input dataset.bam \
  --output filtered.bam
```

**Rationale**:
- `--async-reader` hides network I/O latency (see [I/O and Storage Tuning](#io-and-storage-tuning))
- Moderate threading to avoid overwhelming network
- Conservative memory usage
- Maximum compression to reduce network transfer

### Development/Testing
**Goal**: Fast iteration with minimal resource usage

```bash
fgumi filter \
  --max-memory 256 \
  --compression-level 1 \
  --input small_test.bam \
  --output test_output.bam
```

**Rationale**:
- Single-threaded for simplicity
- Minimal memory footprint
- Fast compression for quick turnaround

## Verbose Logging

Use `--verbose` (or `-v`) to enable debug-level logging for any command:

```bash
fgumi group --verbose --input reads.bam --output grouped.bam
```

This is equivalent to setting `RUST_LOG=debug`. If `RUST_LOG` is explicitly set, it takes precedence over `--verbose`.

## Advanced Pipeline Options

The following options are available on all multi-threaded pipeline commands. They are hidden from the default help text but can be useful for debugging and performance analysis.

### Pipeline Statistics

```bash
fgumi group --pipeline-stats --input reads.bam --output grouped.bam
```

Prints detailed per-step timing, throughput, contention metrics, and per-thread work distribution at completion.

When any step woke another thread or held an item, a second `wake` table follows the step table, one row per step:

- `notify` / `nowait` / `suppressed`: pool event-count notifies issued on the step's `Progress` (or, in a chain with a dedicated-thread step, on a dispatch that flushed a held item); how many of them found no parked worker; and how many found one but left it parked because the pool's concurrency ceiling was reached (0 unless a ceiling is set). `nowait` and `suppressed` are subsets of `notify`: `notify − nowait − suppressed` notifies woke a worker.
- `unpark`: direct wakes of a dedicated driver thread or a pinned pool worker that consumes the step's output, or of the step's own thread, for a same-thread consumer of a flushed held item.
- `reverse`: threads woken because this step's pops made room for an item they were holding.
- `fallback`: pool wakes that found no parked event-count waiter and woke a worker idling on its own timer instead: one that is pinned or holding an item, else one parked only because a phase cap refused it (when the woken step's own cap, if any, has a free permit).
- `gated_off`: memory-bounded output branches of a step that pushed nothing on a `Progress` dispatch (or on a dispatch that flushed a held item), so no wake was sent for them; a dispatch counts once per such branch. Only chains with a dedicated-thread step (such as `sort`) gate wakes this way, and there every producer's memory-bounded outputs are gated.
- `req_woken` / `req_awake` / `req_pending`: outcomes of a step's explicit request for a pool worker: another worker was woken; no other worker was parked where a request reaches it; or the request was dropped because an earlier one is still unanswered (at most one such event-count request is in flight per run).
- `holds` / `retries`: items whose push into one of the step's memory-bounded outputs was refused back to the step and later went through, and refused retries in between; `held_p50_ms` / `held_p99_ms` / `held_max_ms` are the wait from the first refusal to the push (p50/p99 are histogram upper bounds). On an ordered output a refusal is the queue's or the reorder buffer's cap; an item the reorder buffer accepted while the queue was full is not a hold, and a held item it accepted ends its hold. A parallel step's holds are timed per worker; any other step's per step, so a held item another worker pushes ends the hold.

Each pool worker row also reports `waits notified% timed_out%`: how many times it waited on the shared event-count, the share of those waits a peer ended while the worker was blocked (`notified%`), and the share its own timer ended (`timed_out%`). The rest of its waits never blocked: work was published between the worker arming its wait and blocking, so it re-polled at once. A worker that idles on its own timer instead (a pinned worker, the only worker, one holding an item, or one a phase cap refused, which that cap's release wakes) adds `timer_parks=N (unparked U, timed_out T)`. Each dedicated-thread (`detached`) line reports its parks as `N parks (unparked U, timed out T, avg …µs)`; a high timed-out share means the thread is being fed by its timer rather than by wakes.

### Sort Statistics

```bash
fgumi sort --sort-stats --input reads.bam --output sorted.bam
```

`fgumi sort` runs through the same shared `ChainBuilder` pipeline as every other command, but it carries a dedicated `--sort-stats` flag instead of `--pipeline-stats` for its own merge-loop diagnostic. Whenever the k-way merge runs -- any sort that spills, or a no-spill sort that still holds more than one in-memory chunk -- it prints a `Sort merge diag: stalls=... contention=... output_full=... progress_dispatches=...` line reporting merge-loop stalls (waiting on decompress), contention (dispatches that produced nothing), and output backpressure. `stalls=` counts only stalls the merge could not resolve at once: when the merge finds the block it is waiting on has landed by the time it registers to be woken for it, it keeps merging and the stall is not counted, so compare `stalls=` only between runs of the same release.

When the merge reads spill files, the diag line is followed by the merge-demand lines, in this order:

- `Merge demand:` stall episodes (one per wait for a block, however many times the merge re-checks within it) and their exact total time; then `wakes delivered W of P parking registrations (R registrations)`: of the `R` times the merge registered to be woken for the spill file it waits on, `P` were followed by a park, and `W` parks were ended by the delivery of that file's block (the rest ended on the merge's idle timer).
- `Awaited slot at stall:` the share of stall episodes by what the awaited spill file was doing when the stall began: nothing read, stashed or decompressing (`starved`), a read outstanding (`issued`), or blocks being decompressed (`decompressing`). Read blocks waiting to be claimed are not a stall: the merge decompresses them itself first (next line).
- `Pool at stall:` the merge asks the pool for one sleeping worker once per stall episode, before it parks; the outcomes of those requests (`woken`, `all-awake`: no worker was asleep where a request reaches it, `pending`: an earlier request was still unanswered, `unavailable`: no pool to ask), the share of requests that found a sleeping worker (parked on the pool's shared wait, or idling on its own timer), and the stall time of the episodes whose request did. The same outcomes, per step, are the `req_*` columns of the `--pipeline-stats` wake table.
- `Merge prediction:` how often the merge's prediction of the spill file it would need next (so the supply can read that file ahead) named the file it switched to next. The merge publishes a prediction on its first source switch, on the first switch after a source drains, and 64 switches after the last one it published, and scores each one against the switch right after it, so the count is of published predictions, not of switches.
- `Consumer served itself:` how many stalls the merge resolved by decompressing the awaited spill file's already-read blocks on its own thread instead of parking, and how many blocks it decompressed that way (including on stalls that still parked).

Every k-way merge then prints `Merge output: records borrowed B / assembled A`, whether or not it read spill files (a no-spill sort with several in-memory chunks prints it too; the single-chunk fast path, which runs no merge, does not): how many merged records the merge emitted in place, by reference to a decompressed spill block or a shared in-memory chunk (`borrowed`), and how many it first copied into its scratch buffer, such as a record that spans two spill blocks (`assembled`). The two sum to the `Sort merge complete:` total.

The spill supply then reports, in this order (the budget line is logged when the merge starts, the rest when it ends):

- `Spill supply: read-ahead budget R=...` the read-ahead target derived from the sort's total memory budget (`--max-memory`, times the sort threads under the default `--memory-per-thread`): one sixteenth of it, between 64 MiB and 512 MiB, each slot's cold allowance, the shared pool the hot slots top up from, and the merge's peak memory above the sort buffer: `k x (cold + one carried frame) + pool + decoded`. The read-ahead adds to the sort buffer: the last run is merged from memory, so up to one full buffer stays resident through the merge.
- `Byte fetch:` the spill read requests (hot / cold, request size p50 / p90 / min, reads in flight) and the read-stream count they adopted.
- `Spill blocks:` the mean compressed spill block size measured over the run, beside the fixed 4 MiB hot fill.
- `Spill disk read:` fills and slices read, hot and cold, and the bytes read.
- `Spill supply: frames ...` frames parsed into the slots' stashes, the peak stashed bytes, claims by decompress workers and by the merge itself, the slice pool's peak held memory (leased + idle), and how often the read planner found the awaited spill file with nothing read ahead.

When the input is read positionally -- a seekable BGZF file at a `--read-streams` other than `1` -- the sort summary also logs `Byte fetch (input):` the input's read requests (count, request size p50 / p90 / min, reads in flight) and the read-stream count: `4 (fixed)` for a pinned count, `1 (auto)` for a ratchet that never rose, or the ratchet's history (`1 -> 2 (fill 8) -> 4 (fill 16); starved 31% -> 28%`: each step, the fill it happened at, and the share of each window the device starved the framer).

In a `fgumi runall` chain with a coordinate-sorted grouped BAM (`--group::output-order coordinate`, see [Running Pipelines](running-pipelines.md#a-coordinate-sorted-grouped-bam)), the sorts share `--sort::max-memory`: each later sort logs a `Sort run limit (<sort>): L bytes (upstream holds H of M)` line whenever the run size it reads changes, and the chain logs one `Max temp files:` line with each sort's share of the open-file limit.

Only when the sort spills nothing *and* fits in a single in-memory chunk does no k-way merge run; there it instead prints one `Sort fast-path diag: ...` line noting the single-chunk in-memory fast path was taken. Off by default; it is instrumentation for performance work, read from a log with a `grep`.

### Scheduler Strategy (legacy, inert)

The `--scheduler` flag selects a legacy scheduler strategy that the typed-step chain engine does **not** consume, so it has no effect on any chain-backed command. It is retained for backward compatibility only; setting it to a non-default value logs a warning that the requested strategy is ignored. The strategy names still parse, and the common ones once meant:

| Strategy | Former behavior |
|----------|-----------------|
| `balanced-chase-drain` | Default. Balanced work distribution with output drain mode. |
| `fixed-priority` | Static thread roles (reader, writer, workers). Simple baseline. |
| `chase-bottleneck` | Threads dynamically follow work through the pipeline. |

Additional legacy strategy names (`thompson-sampling`, `ucb`, `epsilon-greedy`, and others) also parse but are equally inert.

### Deadlock Detection

```bash
# Adjust timeout (default: 10 seconds, 0 to disable)
fgumi group --deadlock-timeout 30 --input reads.bam --output grouped.bam

# Enable automatic recovery (default: detection only)
fgumi group --deadlock-recover --input reads.bam --output grouped.bam
```

Every command that runs a multi-threaded pipeline accepts `--deadlock-timeout`, including `sort`, `merge` and `zipper` (whose pipeline runs only at `--threads 4` or more with file inputs; piped input takes a path with no watchdog). Raise it if a healthy run on a heavily loaded machine is reported as a deadlock.

On a multi-threaded run, a monitor watches for progress stalls. When nothing makes progress for the timeout duration while work is still queued, it logs a warning with diagnostic information (queue depths, memory usage, per-queue timestamps), and the run fails if the stall lasts six times the timeout; `0` turns the monitor off. A run on a single thread (most commands at `--threads 1`) has no monitor: it fails, without a prior warning, once nothing has progressed for one timeout, or 60 seconds when the timeout is `0`.

Time a step spends blocked reading or writing a pipe or file outside the process does not count toward either threshold: for example `fgumi fastq` writing to a pipe whose reader (an aligner still loading its index, or a downstream `fgumi sort` spilling to disk) is not reading yet, or a sort spilling to a slow filesystem. A piped command therefore waits for a slow neighbor rather than failing. Such a wait never fails the run, however long it lasts. On a multi-threaded run, once it outlasts the timeout, a warning that the pipeline is waiting on external I/O is logged once per timeout window. The aligner that `fgumi runall` runs as a subprocess is not covered yet: a stall while it loads its index still counts.

With `--deadlock-recover`, the pipeline progressively doubles queue memory limits (2x, 4x, up to 8x) to resolve backpressure deadlocks, then restores original limits after 30 seconds of sustained progress.

## Performance Monitoring

### Memory Usage
- Monitor system memory usage during execution
- Watch for "exceeds available memory" warnings
- Adjust `--max-memory` if seeing swap activity (or pass `--max-memory auto`)

### Thread Utilization
- Use `htop` or similar to monitor CPU usage
- All threads should show activity during processing
- Consider reducing threads if not fully utilized

### I/O Patterns
- Monitor disk I/O with `iotop` or `iostat -x 1`
- If threads are idle waiting on I/O, increase OS readahead or try `--async-reader` (see [I/O and Storage Tuning](#io-and-storage-tuning))
- Network storage may benefit from lower thread counts
- SSD storage can handle higher thread counts

## Troubleshooting

### Out of Memory Errors
1. Pass `--max-memory auto` to size the budget to the host, or reduce `--max-memory`
2. Set `--memory-per-thread false` for a fixed total budget
3. Reduce `--threads`

### Poor Performance
1. Increase `--threads` if CPU usage is low
2. Increase `--max-memory` if I/O bound
3. Reduce `--compression-level` if CPU bound
4. Check OS readahead and EBS throughput if disk I/O is the bottleneck (see [I/O and Storage Tuning](#io-and-storage-tuning))

### Pipeline Appears Stuck
If a command hangs without producing output:
1. Check if a deadlock warning appears in the log (default timeout: 10 seconds)
2. Run with `--verbose` to see detailed pipeline activity
3. Run with `--pipeline-stats` to see per-step metrics at completion
4. Try `--deadlock-recover` to allow automatic recovery from backpressure deadlocks
5. Reduce `--threads` — fewer threads means simpler scheduling and less contention

### System Memory Warnings
```text
Requested memory 16GB exceeds 90% of system memory (14.4GB)
```
- Reduce memory allocation or add more RAM
- Consider using `--memory-per-thread false` (or `--max-memory auto`)

## Command-Specific Considerations

### Extract
- Benefits from high memory (large FASTQ processing)
- Compression level affects output size significantly

### Zipper
- For best throughput, pipe uncompressed BAM from the aligner (e.g. `bwa-mem3 mem --bam=0`).
  Uncompressed BAM skips SAM text formatting on the aligner side and SAM parsing on the zipper
  side, and adds only ~26 bytes of BGZF framing per ~64 KiB block
- SAM input is fine for aligners that can't emit BAM; compressed BAM on a pipe wastes CPU on
  both ends for data the sort step will re-compress anyway
- The zipper pipeline uses raw-byte merging internally: aligned records are not fully decoded and
  re-encoded unless the record actually needs modification, which eliminates a significant CPU
  bottleneck on high-throughput runs

### Sort
- Uses an internal LoserTree (tournament tree) for k-way merging, which performs significantly
  better than a simple heap merge when the number of sorted runs is large
- `--max-memory` controls how much RAM is used for sort buffers; increase for large files to
  reduce the number of intermediate merge passes. The budget covers each run's records **and** their sort refs (24 to 56 bytes per record, by
  order and key lanes), so a run holds somewhat fewer bytes of records than the budget — the
  queue budget and the final merge's spill read-ahead are separate. The refs are charged at the
  previous run's mean record size, so a run of much shorter records than the one before it can
  exceed the budget.
- A standalone sort leaves mimalloc's purge delay at its 1 s default, as v0.7.0 did: on a
  whole-genome sort, keeping freed memory mapped for 60 s raised peak RSS by 3–5 GiB and made
  the sort no faster. `MIMALLOC_PURGE_DELAY` still applies if you set it.
- `--max-temp-files` sets how many spilled runs may be live at once; when the limit is reached,
  adjacent runs are merged — the smallest first — until the count is back under it. A
  consolidation reads, decompresses and recompresses its runs on the worker pool, as phase-1
  work: an explicit `--sort-threads` caps it together with ingest and spilling, and it adds a
  small read-ahead to the sort's memory while it runs, targeting the sort's total memory budget
  / 64 (between 8 and 64 MiB; the charged peak per consolidation adds one carried frame and the
  cold FIFOs per input run, so it can exceed that target slightly). The final
  k-way merge opens every remaining run at once, so
  this limit is what bounds the sort's open file descriptors — and consolidation rewrites data
  that is already sorted, making it pure overhead whenever the descriptor budget could have
  carried the runs. The default, `auto`, sizes the limit to the process's soft open-file limit
  (`ulimit -n`), less a reserve for the input, output and index handles, and capped at a tested
  maximum. On a host with a low `ulimit -n`, raising it lets the sort avoid consolidation
  entirely. Every spilling sort reports `Merge sources:` in its summary (equal to `Spill runs:`
  unless it consolidated); a sort that consolidated also reports `Consolidations:`, and its
  phase-timing roll-up has a consolidation bucket. Pass
  an explicit value (`--max-temp-files 64`) to pin it instead — if that value exceeds the
  open-file budget, the sort says so at startup rather than failing partway through with "Too
  many open files". Must be at least 2; the output is unchanged either way
- For template-coordinate sort with single-cell data, the `CB` tag is included automatically
- `--async-reader` is supported and can improve Phase 1 (input reading) throughput when disk
  latency is high or the OS page cache readahead is small

### Merge
- `fgumi merge` performs a k-way merge using a LoserTree for efficient multi-file merging
- Thread count (`--threads`, default 1) is the number of threads that compress the output.
  The merge adds one worker per input, at most `--threads` more, that reads and decompresses
  the inputs while the output is compressed, so it runs `--threads` + min(inputs, `--threads`)
  pool workers — two at `--threads 1` — and the k-way merge itself runs on one more thread.
  Size a CPU allocation (cgroup quota, scheduler slot) for that total, not for `--threads`
- `--threads` also sizes the merge's read-ahead: 768 MiB per thread, as `fgumi sort`'s default
  budget. `fgumi merge` has no `--max-memory`; its inter-step queues share a small fixed
  budget of 16 MiB per pool worker
- An input that is not a regular BGZF file (a pipe, FIFO, process substitution, SAM or gzip)
  gets one more thread of its own, mostly waiting on its producer, that opens it and drains
  it into a buffer of about 4 MiB as it is written. This is what lets one producer feed
  several inputs at once (`tee`, a demultiplexer writing each input in turn) at any
  `--threads`, whatever order it opens its FIFOs in: the merge keeps every pipe drained
  while it waits for another, until one input runs more than that buffer, plus its share of
  the read-ahead, ahead of the others in merge order. Past that point the producer blocks,
  as it would on any bounded reader. It costs at most 5 MiB per such input
- For template-coordinate merges with single-cell data, the `CB` tag is included automatically

### Group/Dedup
- Memory usage scales with UMI diversity and the number of reads at any given position
- Higher thread counts improve UMI processing
- The `--metrics PREFIX` flag writes all grouping metrics in one step with minimal overhead

### Simplex/Duplex Metrics
- Both `simplex-metrics` and `duplex-metrics` are single-threaded; they do not benefit from `--threads`
- Memory usage is proportional to the number of unique genomic positions in the input

### Consensus (Simplex/Duplex/CODEC)
- Memory proportional to family sizes
- Benefits from balanced threading and memory

### Realign
- Memory is usually dominated by the aligner index: a subprocess preset (`bwa-mem3`, `bwa`) or
  `--aligner::command` holds it in the aligner process, and `--aligner::preset bwa-mem3-inproc`
  loads it into fgumi's own process
- The reference FASTA is read on demand through its `.fai` (`samtools faidx`), since only
  promoted alignments are rescored; on hg38 this measured about 3.3 GB lower peak memory than
  holding the FASTA, with identical output. A compressed FASTA, one without a `.fai`, or a pipe
  is loaded into memory instead (with a warning); `--in-memory-reference` loads it regardless
- Output is in input order; pipe it to `fgumi sort --order coordinate`, or use
  `fgumi runall --realign`, which appends the coordinate sort (see
  [Running Pipelines](running-pipelines.md#re-aligning-consensus-reads-with---realign) for its
  memory budget)

### Filter
- Streaming operation benefits from pipeline memory
- Compression affects final output size

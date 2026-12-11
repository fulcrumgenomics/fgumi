# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

fgumi is a high-performance Rust CLI tool for UMI (Unique Molecular Identifier) processing in sequencing data. It provides extraction, grouping, correction, and consensus calling functionality.

## Build and Test Commands

```bash
# Build
cargo build --release

# Run all tests (recommended - uses nextest)
cargo ci-test

# Run tests with test-utils feature
cargo t

# Check formatting
cargo ci-fmt

# Run linting
cargo ci-lint

# Run all CI checks
cargo ci-test && cargo ci-fmt && cargo ci-lint

# Run a single test
cargo nextest run test_name

# Run benchmarks
cargo bench
```

## Features

- `compare` - Enable compare subcommand (developer tools)
- `simulate` - Enable simulate command for test data generation
- `profile-adjacency` - Enable profiling output for adjacency UMI assigner
- `cram` - Opt-in CRAM input and output through a vendored, patched htslib (`crates/fgumi-htslib`); off by default, and compiling it requires a C toolchain. CRAM input is detected by content; alignment outputs named `*.cram` are written as CRAM (`--write-index` writes a `.crai`). Pipeline commands encode containers on their worker pool; serial commands (`downsample`, simulation writers, and zipper with streamed inputs or fewer than four threads) use the shared serial alignment writer. The reference is `fgumi --reference <fa>` (before the subcommand) or the subcommand's own `--ref`/`-r` (the two must agree), else `FGUMI_REFERENCE`; past that, CRAM input uses htslib's `REF_PATH`/`REF_CACHE`/`@SQ UR:` lookup, and CRAM output uses htslib's lookup if `REF_PATH` or `REF_CACHE` is set, else is written reference-free. CRAM input older than version 2.1 is refused: it has no EOF container, so a truncated file could not be told from a complete one. In a default build (no `cram`), any output named `*.cram` is rejected; before this feature such a name was silently written as BAM. As with samtools, a CRAM round trip is not lossless at the record level: reading regenerates `MD`/`NM` on mapped records (so a record read from CRAM can carry tags the source BAM lacked), unmapped records keep no MAPQ or CIGAR, aux tag order is not preserved (`RG`/`MD`/`NM` move to the end), and a reference-based CRAM's header gains `M5`/`UR` on its `@SQ` lines. CRAM output bytes are not reproducible run to run; compare decoded records instead.
- `aligner-bwa-mem3` - Opt-in in-process bwa-mem3 aligner for `runall` (`--aligner::preset bwa-mem3-inproc`); off by default, and compiling it requires a C++17 toolchain (see `Cargo.toml`'s `bwa-mem3-rs` dependency)

Build with features: `cargo build --release --features compare,simulate`

## Code Architecture

### Entry Points
- `src/main.rs` - CLI entry point using clap with enum_dispatch for command routing
- `src/lib/mod.rs` - Library crate (`fgumi_lib`) with all core functionality

### Library Modules (`src/lib/`)

**Core UMI Processing:**
- `umi/` - UMI assignment strategies: identity, edit-distance, adjacency, paired
- `consensus/` - Consensus callers: simplex, duplex, codec
- `grouper.rs` - Read grouping by UMI

**I/O:**
- `bam_io/` - BAM file reading/writing helpers
- `bgzf_reader/`, `bgzf_writer/` - BGZF compression I/O
- `sam/` - SAM/BAM alignment utilities and tag manipulation

**Utilities:**
- `bitenc.rs` - 2-bit DNA encoding (4 bases per byte, 32 per u64)
- `metrics/` - QC metrics for duplex, consensus, grouping
- `validation.rs` - Input file and parameter validation
- `progress.rs` - Progress tracking
- `reference.rs` - Reference genome/dict file handling

**Specialized:**
- `clipper.rs` - Overlapping read pair clipping
- `template.rs` - Template-based read grouping
- `vendored/bam_codec/` - Isolated vendored BAM compression codec

### Commands (`src/commands/`)

Commands implement the `Command` trait dispatched via enum:

1. **Extraction:** `extract` - Extract UMIs from FASTQ to unmapped BAM
2. **Alignment Support:** `fastq`, `zipper`, `sort`
3. **UMI Operations:** `correct`, `group`, `dedup`
4. **Consensus:** `simplex`, `duplex`, `codec`
5. **Post-consensus:** `filter`, `clip`, `duplex-metrics`, `review`
6. **Utilities:** `downsample`, `compare` (feature-gated), `simulate` (feature-gated)

### Key Design Patterns

- **Enum Dispatch:** Commands use `enum_dispatch` for trait-based routing
- **Streaming I/O:** Large files processed without full loading
- **Thread Pooling:** Work-stealing with per-command thread optimization
- **2-bit Encoding:** DNA bases packed efficiently for fast operations

## Development Practices

### Pre-commit Hooks
Install with `./scripts/install-hooks.sh`. Runs `cargo ci-fmt`, `cargo ci-lint`,
`cargo ci-tag-literals`, and `cargo ci-publish-order` before commits.

To include tests: `FGUMI_PRECOMMIT_TEST=1 git commit`

### Commit Messages
Use conventional commits format: `<type>[(scope)][!]: <description>`

Types: `feat`, `fix`, `build`, `chore`, `ci`, `config`, `docs`, `example`, `perf`, `refactor`, `style`, `test`

### Changelog

Do not edit `CHANGELOG.md` (or any crate's `CHANGELOG.md`) in a PR. release-plz generates
the changelogs from conventional commit messages via git-cliff (`cliff.toml`) when it opens
the release PR. Hand-written `[Unreleased]` entries conflict across concurrent PRs and are
duplicated below the generated section at release.

The squash-commit subject is the changelog line, so write it for users; commit bodies are not
rendered. For a breaking change, add a `!` after the type/scope and end the message with a
one-paragraph `BREAKING CHANGE:` footer; its text is rendered under the entry as the
migration note. Do not start a wrapped footer line with a token followed by `:` or ` #`
(e.g. `` `Foo::bar` `` or `--x::y`): git-cliff parses it as a new footer and truncates the note.

### Branch Naming
`<issue-number>/<user>/<type>-<description>` (e.g., `42/jdidion/fix-fibonacci-calculation`)

### Testing
- Unit tests alongside source in `src/`
- Integration tests in `tests/integration/`
- Uses `rstest` for parameterized tests, `proptest` for property-based testing
- `criterion` for benchmarks in `benches/`

## Rust Version

Minimum supported and pinned build version: 1.95.0 (edition 2024).

fgumi supports exactly the Rust it is developed and tested on: `rust-version`
in `Cargo.toml` (the published MSRV) is kept identical to the `channel` in
`rust-toolchain.toml`, and CI's `msrv-lockstep` job fails if they drift. When
raising the toolchain, bump `rust-version` in the same change and adopt any
idioms the newer compiler unlocks (e.g. let-chains) rather than suppressing the
clippy lints that flag them.

## Allocator

Uses `mimalloc` as global allocator for performance.

## Signal Handling

`main` calls `fgumi_lib::termination::install()`, which turns SIGINT, SIGTERM
and SIGHUP into cancellation (`src/lib/termination.rs`; user-facing behaviour
in `docs/src/guide/troubleshooting.md`). Two rules keep it working:

- **Scope rule.** Code that creates state needing cleanup on interruption (a
  spawned process, temp directories, a staged output) opens a
  `termination::scope()` *before* creating it, declared so it drops *after*
  that state, and attaches a cancel target (`Scope::on_cancel`) or polls
  `termination::check()`. `build_for`/`build_merge` (attaching the pipeline's
  `CancelHandle`), `StagedSortOutput`, `merge` and `review` do. With no scope
  open, a signal kills fgumi at once, as it would without the handler. Call
  `termination::check()?` before creating (truncating) or publishing a
  user-visible output while a scope is open (the chain build does so before
  `add_sink` and the rejects files; staged outputs before `persist`), and end
  a scope once nothing it covers needs cleanup, so a later signal is not
  accepted for work that will never notice it.
- **Signal-thread invariant.** After accepting a request the `fgumi-signal`
  thread only sleeps, reads signal-hook's pipe, takes the coordinator's leaf
  mutex and stores atomics: no logging, joins or cancel targets (those run on
  a one-shot thread), so a blocked stderr or wedged worker cannot disable the
  second-signal and watchdog escape hatches.

## Unsafe Code

`#![deny(unsafe_code)]` is set at the crate root of every workspace member except
`fgumi-htslib` (see the approved FFI section below). Targeted
`#[allow(unsafe_code)]` blocks are permitted only at the documented sites listed below;
any new `unsafe` block requires updating this section with a written justification.

Enabling the optional `aligner-bwa-mem3` feature links `bwa-mem3-sys`/`bwa-mem3-rs`
(vendored C++ plus its Rust FFI bindings), which contain their own `unsafe` outside
this workspace's `deny(unsafe_code)`; fgumi's own crates carry no new `unsafe` for it
and remain `#![deny(unsafe_code)]` regardless of the feature.

### Approved FFI crate: `fgumi-htslib` (feature `cram`)

`crates/fgumi-htslib` is the one workspace crate that is `#![allow(unsafe_code)]`
at its root: it is the Rust FFI to a vendored htslib (`vendor/htslib`, patched by
`vendor/container-executor.patch`, the container-executor API proposed
upstream as samtools/htslib#2157) plus C glue (`csrc/fgumi_hts.c`). As a workspace member it
is compiled (C included, so a C toolchain is needed) and tested by every
`--workspace` build, lint and test, with or without `cram`; the `fgumi` binary
links it only with the `cram` feature, which also gates the CRAM code paths in
`fgumi`, `fgumi-bam-io` and `fgumi-pipeline-io`. Every other crate stays `#![deny(unsafe_code)]`
and reaches it only through its safe API (`CramReader`/`SliceJob`,
`CramWriter`/`EncodeJob`/`EncodedContainer`/`CramFinisher`). Approved because
there is no safe alternative for CRAM at this speed: decoding the same 2M-read
CRAM took 24.7 s wall / 18.8 CPU-s with noodles (single-threaded) and 3.0 s /
6.1 CPU-s with htslib (4 threads), and htslib exposes CRAM only through C. Each `unsafe` block carries a
`// SAFETY:` comment; the invariants that matter:

- **Ownership.** Containers and slices are freed exactly once: a `SliceJob` owns
  its slice and holds an `Arc` to its container and file; a container is freed
  when the reader has moved past it and its last slice job drops; the file closes
  when the last `Arc` drops. Write-side containers are owned by one
  `EncodeJob`/`EncodedContainer` at a time (`cram_free_container` on drop).
- **Concurrency mirrors htslib's own thread pool.** Slice decodes and container
  encodes run on any thread concurrently, guarded by htslib's own
  `ref_lock`/`metrics_lock`/`bam_list_lock`, exactly as under
  `CRAM_OPT_THREAD_POOL`; like that option, the crate sets `fd->shared_ref = 1`
  (otherwise concurrent decodes clobber a shared partial reference window and
  bases decode as `N`). The patch also protects every decoder access to the
  mutable container `unsorted` flag with `ref_lock`; an unlocked read would
  race a different slice's update even with shared references enabled.
  Serial operations (`next_slice`, `write_raw`, `seal`) need
  `&mut`; container writes are serialized by a mutex and checked for order.
- **The dispatch hook's context** is the `CramWriter`'s `DispatchSink`, owned
  through a raw pointer for its whole life and accessed only through it. The
  executor is detached only in `CramWriter::drop`, which then frees the sink;
  that drop always runs before a `CramFinisher` or the last `WriterInner`
  reference can use the file, because `CramWriter::seal` consumes the writer
  before returning the finisher. The finisher and `WriterInner::drop` never
  detach it.
- **Callbacks.** `read_cb` and `dispatch_cb` are called by htslib only from the
  thread driving the corresponding serial operation (`next_slice`; `write_raw`
  or `seal`). `close_cb` runs from `hts_close` in `ReaderInner::drop`, on
  whichever thread drops the file's last `Arc` (often a worker finishing a
  `SliceJob`); by then no other reference to the file exists. Before calling a
  safe Rust `Read`, the callback initializes the native destination storage;
  afterward it rejects counts exceeding the buffer or `isize` range.

### Approved non-stdlib FFI exceptions

The following external FFI calls are approved because they back core infrastructure:

- **`libmimalloc_sys`** (`crates/fgumi-sort/src/memory_probe.rs`) — mimalloc is the configured
  global allocator. The FFI wrappers (`force_mi_collect`, `process_rss_bytes`, the
  `memory-debug`-gated `print_mi_stats` calling `mi_stats_print_out`, and
  `retain_freed_memory` / `mi_purge_delay_ms` calling `mi_option_set` /
  `mi_option_get`) are isolated to a single `#[allow(unsafe_code)]` sub-module.
  mimalloc synchronizes these calls internally, so they are safe to invoke
  concurrently. `retain_freed_memory` sets mimalloc's purge delay to
  `RETAINED_PURGE_DELAY_MS` (60 s); both align backends call it at wiring (via
  `crate::aligner::retain_freed_memory_unless_user_set`) unless
  `MIMALLOC_PURGE_DELAY` is set, because their per-batch buffer churn otherwise
  costs millions of page faults at mimalloc's 1 s default. Sort chains do not
  call it: v0.7.0 never set the delay, and on a production-sized sort (EC2,
  HG00096) the 60 s delay cost 3–5 GiB of peak RSS with no speed benefit, so a
  standalone sort keeps mimalloc's default. The setting is process-wide and never restored. It is
  deliberately bounded, not -1 (never purge): under -1 every page a later stage
  frees stays resident (mimalloc does not even mark it purgeable, so
  `force_mi_collect()` cannot release it), and a fused sort's freed spill memory
  then adds roughly the sort's budget to peak RSS (+5.5 GB on 30M pairs). 60 s
  matches -1 on wall time, CPU and page faults (3M pairs, 32 threads) while
  returning most of that memory. The subprocess route also passes the same delay to
  the aligner child through `MIMALLOC_PURGE_DELAY`, which needs no FFI. A safe
  alternative does not exist:
  mimalloc reads its environment only at process start, and `libmimalloc-sys`
  exports no safe setter.
  The option index (15) is not exported as a constant; a unit test pins it against
  the linked mimalloc v3's 1000 ms default. `force_mi_collect` is also called
  where a range-merging sort frees its retired phase-1 arena (`ArenaPool::release`'s
  retired branch, and the merge's `transition_to_range_mode` on the coordination
  thread that allocated it): an arena under 2 GiB is mimalloc-arena-served, so
  freeing it only schedules a purge, and a block of another thread's page is freed
  only when that thread collects; without the collects the dead arena stays
  resident while the merge builds its plan (`tests/arena_release_rss.rs`).
- **`mach2`** (`crates/fgumi-sort/src/memory_probe.rs`, macOS only) — `task_info(TASK_VM_INFO)`
  is the only way to read `phys_footprint` (the RSS metric mimalloc reports accurately).
  Isolated to the same sub-module as the mimalloc FFI.

(The former `libc::umask` merge-output re-stamp site was removed: the shared,
`unsafe`-free `fgumi_bam_io::restamp_for_persist` — which derives the new-file
mode by observing a one-time probe `File::create` (the kernel applies the umask
at open time, so the process-wide umask is never mutated), cached once per
process — is now the single home for that logic across the merge output, the BAI
index writer, and the compare/bench commands.)

### Approved hot-path unsafe (sort engine)

The radix-sort, in-memory record buffer, and natural-order comparator hot paths in
`fgumi-sort` use `unsafe` for performance. Each site is `#[allow(unsafe_code)]` and
covered by a `// SAFETY:` comment that documents the invariant. These are approved
because the hot path runs once per record (BAM workloads are millions to billions
of records) and a safe rewrite measurably regresses sort throughput.

- **`crates/fgumi-sort/src/inline.rs`** — three `#[allow(unsafe_code)]` regions:
  the `radix_sort_record_refs_with_max` (coordinate; `radix_sort_record_refs`
  delegates to it after scanning for the max) and `radix_sort_template_refs` /
  `radix_sort_template_field` (template) LSD radix sorts use `Vec::set_len` to
  skip per-element initialization on the auxiliary scratch buffer, plus
  raw-pointer slice swaps to avoid double-borrow restrictions across the
  source/destination ping-pong. The template path is now generic over the
  `TemplateLaneKey` trait (`TemplateKey24`/`32`/`40`), so the buffers are
  `Vec<TemplateRecordRef<K>>`; the field scatter was extracted into
  `radix_sort_template_field` to keep the per-field getter type fixed across the
  generic recursion. The unsafe invariant is unchanged by going generic. SAFETY
  relies on (a) the buffer being written exactly once per pass before being read,
  and (b) the pointers always referring to disjoint, properly-aligned
  `Vec<RecordRef>` / `Vec<TemplateRecordRef<K>>` storage (`TemplateRecordRef<K>`
  is `Copy`/`Pod` for any `K: TemplateLaneKey`).
- **`crates/fgumi-sort/src/keys.rs`** — `RawQuerynameKey::cmp` calls
  `natural_compare_nul` (defined in `fgumi-raw-bam`) over raw `*const u8`
  pointers. SAFETY: the names that back these pointers are always
  null-terminated by construction (see `extract_queryname_key` and
  `RawQuerynameKey::new`).
- **`crates/fgumi-sort/src/radix.rs`** — internal radix-sort helpers; see file
  comments for the `SAFETY:` invariants.
- **`crates/fgumi-sort/src/ref_sort.rs`** — one `#[allow(unsafe_code)]` site in
  `sort_coordinate_refs`: a pointer cast reinterpreting `&mut [RecordRef]` as
  `&mut [CoordSortRef]` to feed the parallel `voracious_mt_sort` radix on the
  large-input / multi-thread coordinate path. SAFETY: `CoordSortRef` is
  `#[repr(transparent)]` over `RecordRef`, so the two have identical size,
  alignment, and layout; the pointer cast (clippy rejects a ref-to-ref
  `transmute`) is sound. This is approved for the same reason as the other sort
  hot paths — it runs once per coordinate sort over millions of record refs, and
  the parallel radix is measurably (~4×) faster than the safe single-threaded
  fallback. Two tests cover this, and they establish *different* things — do not
  read either as proving both:
  - `prop_ref_sort_matches_copy_sorter` runs `sort_threads = 1`, so it proves
    **byte parity** of the *serial* path against the copy sorter. It never
    reaches the cast.
  - `parallel_coordinate_sort_matches_serial_radix_at_threshold` is the one that
    exercises the cast — 4 threads at the parallel cutoff over deliberately tied
    keys — but it asserts **ref order**, comparing `(sort_key, offset)` against
    the serial radix. It does not compare serialized bytes.

  Byte-identity of the parallel path therefore follows by construction rather
  than by direct assertion: the chunk is materialized from the refs in order, so
  identical ref order yields identical output bytes. That is a sound inference,
  but it is an inference, and a change that broke the materialization step would
  not be caught by either test.
- **`crates/fgumi-sort/src/prefetch.rs`** — two cfg-gated `#[allow(unsafe_code)]`
  sites in `prefetch_read_l1`: one `prfm pldl1keep` (`aarch64`) / `_mm_prefetch`
  (`x86_64`) per call. SAFETY: both are non-faulting hints over a live `&u8`; they
  never read or write observable memory. The one copy for the sort engine (the
  arena boundary scan in `fgumi-pipeline-io` and the batched template key
  extraction both import it).
- **`crates/fgumi-sort/src/segmented_buf.rs`** — two `#[allow(unsafe_code)]`
  sites backing the arena record buffer (a segmented, append-only `Vec<u8>` the
  sort engine decompresses/frames records into without per-record allocation):
  - `grow_uninit` — grows a segment's live `len` over
    reserved-but-uninitialized bytes via `Vec::set_len` (after `reserve`), to skip
    zero-filling the slot on the ingest hot path. SAFETY: after `reserve(additional)`,
    `capacity() >= new_len`, so `set_len(new_len)` only extends `len` over
    already-allocated bytes; `u8` has no drop glue and no validity invariant, so
    growing `len` over uninitialized bytes is not itself UB — the documented contract
    requires the caller to fully write the grown `[old_len, new_len)` region (via
    `slice_mut`) before any read, and a read-before-write is the only UB, which the
    contract forbids. Pointer stability is a *separate* invariant: this `reserve`
    MAY reallocate and move the segment, so no `slice_mut` borrow may be live across
    a `grow_uninit` — the borrow checker enforces this in the single-threaded case
    (`&mut self`), and `reserve_full_capacity`, called once per fresh segment,
    makes the per-slot `reserve` a no-op so it cannot move the inner buffer.
    That covers the inner buffer ONLY. It is NOT sufficient to run `grow_uninit`
    concurrently with a live `slice_mut` — that overlap is exactly what
    `slice_mut`'s third precondition forbids, and Miri reports UB on it.
    `grow_uninit` may reach `advance_segment`, which pushes to `self.segments`;
    that push reallocates the OUTER `Vec<Vec<u8>>` whenever the vector is at
    capacity, freeing the buffer a concurrent reader is indexing
    (use-after-free), while its `set_len` races that reader's bounds check on
    every call. Neither hazard is closed by pre-sizing, and neither can be:
    the two methods take `&mut self` and `&self`, so overlapping them is an
    aliasing violation whatever the caller does. That is why this is stated as
    a precondition rather than engineered around. The supported concurrent shape
    is to reserve every slot for a segment before handing any of them to workers.
  - `slice_mut` — synthesizes a `&mut [u8]` slot from a shared `&self`
    (so disjoint slots can be written concurrently by different workers). SAFETY:
    the asserted `seg_offset + len <= seg.len()` keeps the range inside the
    segment's live region (in-bounds pointer + length); the `&mut` is sound only
    under the caller's disjointness contract — each call's range must not overlap
    any other concurrently-borrowed range — so the produced `&mut` aliases no
    other `&`/`&mut`, AND under the separate requirement that no `&mut self`
    method runs while the borrow is live (see the `grow_uninit` note above).
    Approved for the same reason as the other sort hot paths:
    ingest runs once per record over millions-to-billions of records, and a safe
    rewrite (zero-fill on grow, or an owning `Vec` per slot) measurably regresses
    sort throughput.

### Approved hot-path unsafe (parallel-inflate sort ingest, fgumi-pipeline-io)

The sort's block-input front (`crates/fgumi-pipeline-io/src/sort/arena_ingest.rs`
and `sort/arena_split.rs`) inflates BGZF blocks in parallel straight into one
shared arena segment and scans the records in place. It calls the two approved
`SegmentedBuf` methods above (`grow_uninit`, `slice_mut`) at three production
`#[allow(unsafe_code)]` sites, under their documented contracts. Approved for
the same reason as those methods: the ingest runs once per BGZF block over
millions of blocks, and the safe alternatives (zero-filling the segment, or
inflating into an owned buffer and copying it into the arena) add a full extra
pass over every inflated byte.

- `ReadBlocks::ensure_arena` — one `grow_uninit(segment_size)` that grows the
  whole segment once, on the serial admit path, before the arena is wrapped in an
  `Arc` or any slot is handed out. SAFETY: sole writer with no live borrow;
  `reserve_full_capacity` just guaranteed the capacity, so the grow cannot
  reallocate; every live byte is written exactly once (block slots by their
  inflate worker, the front region by the straddler carry) before any read, and
  bytes never written are never sliced.
- `InflateToArena::inflate_one` — one `slice_mut(offset, len)` over the block's
  slot. SAFETY: the slot was grown before the block was enqueued; the ISIZE
  prefix sum partitions the arena into disjoint slots, so no two workers' `&mut`
  overlap; `decompress_into_slice_with_crc` fills every byte before any read.
- `FindRecordBoundaries::ingest_block` (`arena_split.rs`) — one `slice_mut`
  writing the previous run's straddler carry right-aligned into
  `[FRONT_REGION - l, FRONT_REGION)`. SAFETY: that range lies strictly below
  `FRONT_REGION`, where no inflate slot ever lies, so it aliases no slot a worker
  is writing; the segment was frozen by `reserve_full_capacity` before sharing,
  so no grow can move it.

The prefetch hint this front also uses is `fgumi-sort`'s `prefetch_read_l1`
(listed above); `fgumi-pipeline-io` has no intrinsic of its own.

Concurrent reads (safe code, but the invariant the sites above must keep): on
the split front, `ExtractKeys` workers read a key batch's
`[byte_start, byte_end)` while inflate workers write later slots of the same
run. Every byte of a batch lies below the boundary scan's cursor, which only
advances over slots whose `InflatedBlock` token arrived (the inflate write
happens-before the token's push, the scan's pop, the batch's push and the
extractor's pop); the carry is written before any batch of its run is cut; and
nothing below the cursor is written again during the run.

### Approved natural-order comparator (fgumi-raw-bam)

`natural_compare` and `natural_compare_nul` (the samtools-compatible queryname
comparator) live in `crates/fgumi-raw-bam/src/sort.rs` because they operate on
raw BAM read-name bytes; both are called from `fgumi-sort` via
`RawQuerynameKey::cmp`. They use `unsafe` for the same reason as the sort hot
path: the comparator runs once per sort-key comparison, and the safe form
(re-bounds-checking every byte / re-validating the null terminator) measurably
regresses `samtools sort -n`–style throughput.

- **`crates/fgumi-raw-bam/src/sort.rs`** — two production `#[allow(unsafe_code)]`
  sites plus two test sites (the `#[cfg(test)]` boundary sits between them):
  - `natural_compare` — `get_unchecked` over `&[u8]` in the digit-run
    hot loop. SAFETY: indices are bounded by the loop invariants `pa < alen` /
    `pb < blen`, asserted in `debug_assert!` for the `at` helper.
  - `natural_compare_nul` — raw `*const u8` reads feeding `strnum_walk`, the
    samtools `strnum_cmp` state machine it shares with the safe
    `natural_cmp_bounded`. SAFETY: caller guarantees both pointers are
    null-terminated, and the walk never reads past a side's terminator;
    `RawQuerynameKey::new` enforces termination for every production call site.
  - `compare_nul` test helper and the `proptest` agreement test — push an
    explicit NUL into a `Vec<u8>` then take `as_ptr()`.
    SAFETY: the buffers are `to_vec()` + push, so the pointer is valid and
    null-terminated for the call's lifetime.

### Approved spare-capacity record read (fgumi-raw-bam)

- **`crates/fgumi-raw-bam/src/raw_bam_record.rs`** — `read_raw_record` reads a BAM record body into the spare capacity of the caller's reused `Vec<u8>` to skip the `resize(_, 0)` zero-fill (gigabytes of wasted zero-stores on large BAMs). SAFETY: `spare_capacity_mut()[..block_size]` is valid uninitialized storage and `set_len(block_size)` runs only after `read_exact` returns `Ok`, so every byte covered by the new length is initialized — *provided* `read_exact` only writes to the destination and never reads from it. That is a trust boundary on the concrete reader's behavior, not a guarantee `Read` makes at the trait level; it holds because every call site passes a trusted first-party reader (the BGZF decode stream, `File`, `Cursor`). On error `set_len` is skipped and the Vec length stays 0.

### Approved SIMD intrinsics (fgumi-simd-fastq)

`crates/fgumi-simd-fastq/src/lexer.rs` classifies 64-byte FASTQ blocks through
hand-written NEON (aarch64) and AVX2 (`x86_64`) intrinsics, with a scalar
fallback. All `unsafe` in the crate is confined to this one file. It is approved
because the lexer runs once per 64 bytes of every FASTQ processed (billions of
blocks on production inputs) and the scalar fallback — retained and exercised in
tests as the reference implementation — is materially slower.

Calling a `#[target_feature]` function is `unsafe` because the caller must
guarantee the CPU supports that feature; the intrinsics themselves are then safe
within it. Two obligations therefore apply at every site, and both are recorded
in `// SAFETY:` comments:

- **Feature availability.** `lex_block` / `lex_block_full` dispatch on the
  architecture. On aarch64 NEON is architecturally mandatory, so the precondition
  is unconditional. On `x86_64` every AVX2 call is guarded by
  `is_x86_feature_detected!("avx2")` with a scalar `else` branch.
- **Load bounds.** The only memory accesses are vector loads from
  `block.as_ptr()`, where `block: &[u8; 64]`. NEON issues four 16-byte
  `vld1q_u8` loads at offsets 0/16/32/48; AVX2 issues two 32-byte
  `_mm256_loadu_si256` loads at offsets 0 and 32. Both cover exactly 64 bytes and
  no more. Both use unaligned load forms, so no alignment beyond `u8` is
  required.

Seven `#[allow(unsafe_code)]` sites: the two public dispatch functions
(`lex_block`, `lex_block_full`), the NEON helpers (`neon_movemask`,
`lex_block_newlines_neon`, `lex_block_neon`), and the AVX2 implementations
(`lex_block_newlines_avx2`, `lex_block_avx2`). The nested `neon_two_bits` /
`avx2_two_bits` helpers are covered by the lexically-enclosing allow.

Note that Miri cannot execute these intrinsics, so `miri.yml` does not cover
this crate. Correctness rests instead on the scalar-parity tests in `lexer.rs`,
which assert the SIMD and scalar lexers agree. Fixed inputs pin specific shapes
(`test_simd_matches_scalar_newlines`, `test_simd_full_matches_scalar_all_fields`,
`test_simd_full_matches_scalar_all_acgt`,
`test_simd_full_matches_scalar_every_position`), and `proptest` sweeps cover
arbitrary lane combinations (`simd_newlines_match_scalar_on_arbitrary_blocks`,
`simd_full_matches_scalar_on_arbitrary_blocks`,
`newline_fast_path_matches_full_classifier`,
`simd_matches_scalar_on_uniform_random_blocks`). Any change to the intrinsic
paths must keep these passing on both architectures — note that a dev machine
runs only one of the two, so the other is verified in CI.

The sweeps compare `two_bits` only on lanes where `is_acgt` is set. That is the
contract rather than a weakened assertion: `ENCODE_LUT` maps non-ACGT bytes to a
don't-care value, which the SIMD paths write through unconditionally while the
scalar path leaves those lanes zero.

### Approved typed-handle cache (fgumi-pipeline-core)

The pipeline runtime hands each step its input/output handles as
`&dyn Any`, so the `ErasedStep` adapter must `downcast_ref` them back to
their concrete types. That downcast sits on the per-item dispatch path: a
4-thread CODEC 8M run spends ≈1.6% of samples on `TypeId` compares alone.
The adapter resolves the handles once and caches them, which requires
storing a reference whose real lifetime the struct cannot name.

- **`crates/fgumi-pipeline-core/src/erased.rs`** — six `#[allow(unsafe_code)]`
  sites, two on `TypedStep<S>` (`resolve_input`, `resolve_outputs`), two on
  `TypedStep2<S>` (`resolve_inputs`, `resolve_outputs`), and two on
  `TypedStepK<S>` (`resolve_inputs`, `resolve_outputs`) — the homogeneous
  K-input adapter, whose safety argument is identical to `TypedStep2` (the
  `KInputHandles` box is owned by `ChainContexts` and outlives every adapter;
  each dispatch passes the same box for a given `step_idx`; the unconditional
  `assert_eq!(erased_addr(...))` guards reuse across two live `ChainContexts`).
  Each is a
  `std::mem::transmute` that extends a `&'a Handle` to `&'static Handle` for
  storage in the cache slot, and narrows it back to `&'a` on read. No pointer
  is dereferenced through the `'static` form. SAFETY rests on three invariants
  documented on `TypedStep` itself: the handle boxes are owned by
  `ChainContexts` (alive for the whole `Pipeline::run`), every step instance is
  dropped before those contexts are, and every dispatch passes the *same* box
  for a given `step_idx`. The third is the one the compiler cannot check, so
  each cache slot stores the address of the erased box it was resolved from and
  every cached hit `assert!`s it — **unconditionally, release included**, so a
  step reused across two *live* `ChainContexts` panics instead of reading
  through the wrong one. The check is one load and one compare, not the
  `downcast_ref` `TypeId` probe the cache exists to elide. A debug-only
  `debug_assert!` keeps re-resolving the typed pointer as a second diagnostic.
  Treat the assert as defence in depth, not as the safety argument: it compares
  data addresses only, so an allocator that reuses a freed box's address defeats
  it. Soundness rests on the second invariant — every step instance is dropped
  before the contexts it cached from — which is what must be preserved by any
  future change. `run_fused_single_thread` (`runtime/fused.rs`) is the one path
  where the natural drop order inverts it: `steps` is a by-value parameter and
  `ChainContexts` is a local, and parameters drop *after* locals. It re-binds
  `steps` as a local declared *after* the contexts, so reverse-declaration order
  drops the steps before the contexts on every exit — the normal return and a
  panic unwinding out of a step — rather than relying on an explicit drop that an
  unwind would skip.

### Test-only `#[allow(unsafe_code)]` sites

The counts above are **production** sites. Tests carry their own
`#[allow(unsafe_code)]` where they exercise an already-approved `unsafe` API
directly. In `fgumi-sort` those are `segmented_buf.rs` (8), `ref_sort.rs` (3),
and `chunk_sorter.rs` (1), all of them driving `SegmentedBuf::grow_uninit` /
`slice_mut` to check a reserve-then-write round-trip, or that a sorted chunk
matches its oracle. In `fgumi-raw-bam` they are the `compare_nul` helper and the
`proptest` agreement test in `src/sort.rs`, both already named above. In
`fgumi-pipeline-io` they are the three test functions in `sort/arena_ingest.rs`
that build an arena by hand with `grow_uninit` / `slice_mut`. They add no new
`unsafe` *surface*: each calls a function already justified above, under that
function's documented contract.

A raw `grep -c 'allow(unsafe_code)'` over either crate therefore reports more
sites than this document names, and the difference is tests plus prose. When
auditing, count **attributes**, not matches: exclude the production sites listed
above, and exclude occurrences inside `///` / `//!` comments that merely *name*
the attribute (`segmented_buf.rs` has one such mention, which is why a naive
`grep -c` there over-counts the test sites by one). Then check each entry's own
wording for whether it is quoting a production-only count.

Entries name the function rather than a line number on purpose: approximate
line numbers go stale the moment anything above them moves, and a confidently
wrong pointer is worse than none.

Any new `unsafe` site must extend this list and explain why the safe
alternative is unacceptable. Do not introduce `unsafe` outside the crates
listed in this section.

## Benchmarking Notes

### Profiling fgumi: what works, in order

Reach for these in order. The first two answer most questions and need no new
code; only drop to sampling when you genuinely need per-function attribution.

**1. `tricorder` — core utilization, memory, and I/O.** The fastest way to learn
whether a command is CPU-bound, I/O-bound, or leaving cores idle:

```sh
tricorder --interval 0.25 --summary --out agg.tsv --trace trace.tsv -- fgumi <cmd> ...
# tricorder: wall=23.68s cpu=23.22s mean_load=98% max_rss=20.3MiB io_in=4.5MiB
```

`mean_load` is the number to read first: **98% means one core busy**, so on a
12-core box the command is single-threaded regardless of what `--threads` was
passed. `--trace` gives cores-over-time, which distinguishes "parallel
throughout" from "parallel phase followed by a serial tail". Note that `io_in`
collapses to near zero once the input is in page cache — a low `io_in` means the
run was CPU-bound *on that invocation*, not that the tool does little I/O.

**2. In-tree phase timers — the primary attribution tool.** `fgumi sort` reports
a `=== Sort Phase Timing ===` per-phase cumulative busy-time breakdown
(read+decompress / in-memory sort / spill write / consolidation / k-way merge /
write output, each with a percentage). Percentages are cumulative per-step
busy-time shares — steps may run concurrently — not wall-clock proportions.
Standalone `fgumi sort` runs on the declarative pipeline chain, where each phase
is a discrete step and the runtime already records every step's cumulative busy
time; the breakdown is re-derived from that end-of-run stats snapshot
(`SortPhaseTimingFinalizeHook`,
`src/lib/pipeline/chains/commands/sort.rs`). Enable it with **`RUST_LOG=info` plus
`FGUMI_PIPELINE_STATS=1`** — standalone `fgumi sort` does not accept
`--pipeline-stats` (that flag exists only on commands that flatten it, e.g. the
runall front-end, which honor it too). The phase-timing *report* is opt-in via
`FGUMI_PIPELINE_STATS=1`; it does not itself add a collector, because the
standalone sort path already attaches a `PipelineStats` collector for its
default deadlock monitor (`deadlock_timeout: 10`). Other features may collect
statistics regardless, so the report is what is gated, not stats collection:

```sh
RUST_LOG=info FGUMI_PIPELINE_STATS=1 fgumi sort -i in.bam -o out.bam --order coordinate
# ... logs the `=== Sort Phase Timing ===` block plus the full `Pipeline
#     end-of-run stats:` per-step table it is rolled up from.
```

The percentages are shares of cumulative per-step *busy* time (the steps run
concurrently on the pool), not of wall clock — read them for "which phase
dominates the sort work", and pair with `tricorder`'s `mean_load` / `--trace`
above for the wall-clock / core-utilisation picture. The block is emitted only
for a standalone `fgumi sort` (a sole-sort chain, where the chain's phases are
exactly the sort's); a fused pipeline such as `runall` does not print it, and
SAM-input parse time (a source adapter, not a sort step) is not counted.
`fgumi-sort` has no standalone sorter of its own: library callers sort through
the same chain (`fgumi_lib::sort::sort_bam`), so this block is the only sort
phase timer.

Mirror the phase-timing pattern when optimizing any other command: the phases
you would name in a design doc are exactly the phases worth timing, it works
identically on macOS and Linux, and it cannot be defeated by inlining or missing
symbols the way a sampling profiler can. Prefer a phase breakdown over fighting a
profiler.

**3. `perf record` / `perf stat` on Linux (EC2)** when per-function or
per-instruction attribution is genuinely required. This is the reliable path for
function-level work; see the EC2 host recipe in the user-level CLAUDE.md.

#### macOS sampling: pitfalls that produce confidently wrong profiles

`samply` works on macOS but has three traps with this codebase. All three
silently yield a plausible-looking, wrong profile:

- **The release binary has no symbols.** `[profile.release]` builds get
  `-C strip=debuginfo`, so everything symbolicates to raw addresses. Use the
  existing `[profile.profiling]` (inherits release, `debug = "line-tables-only"`),
  or `CARGO_PROFILE_PROFILING_DEBUG=2` for full DWARF.
- **Blocked threads are counted as CPU.** samply samples every thread on a timer,
  including ones parked on a channel or condvar. Counting raw samples credited an
  idle BGZF worker pool the same CPU as the working thread and made an 18 s run
  look like 285 s across 21 threads. Weight samples by `threadCPUDelta`
  (microseconds of real CPU between samples) instead of counting them.
- **`atos` mis-resolves addresses from other images.** Feeding every sampled
  address to `atos -o target/profiling/fgumi` resolves `libsystem_kernel` /
  `libsystem_pthread` / `libsystem_malloc` addresses against the fgumi image,
  landing on whatever symbol happens to sit at that offset. This is where
  nonsense like "38% of CPU in `clap_builder::error::Error::print`" on a
  *successful* run comes from. Map each frame to its library first (Gecko
  `funcTable.resource` → `resourceTable` → `libs`) and only symbolicate frames
  belonging to the fgumi image. Under fat LTO, local symbols are gone, so even
  in-image resolution can land on a neighbouring function — treat any
  suspiciously hot dependency symbol as misattribution until corroborated.

Corroborate a sampling result against `tricorder` or a phase timer before acting
on it. In the `compare bams` work, the sampling profile and `tricorder` agreed
that BGZF decode dominates (~61% self time; `mean_load=98%`), which is what made
the conclusion trustworthy — not the profile alone.

### Sort engine reads and merge read-ahead

Both of the sort's read paths are positional reads on the pipeline's worker pool
(no reader threads; `PositionalSource` is Unix-only, so the sort builds on Linux
and macOS only):

- **Input.** A seekable BGZF input (decided by `stat` plus a header sniff, never
  by opening a FIFO) is read as `PlanInputReads → PreadInputSlices →
  FrameBgzfBlocks`. `--read-streams auto` starts at one stream and doubles (up
  to 8) when the device starves the framer; SAM, plain gzip, stdin and FIFOs are
  read sequentially.
- **Merge.** `SpillReadPlanner → PreadSpillSlices → SortSpillDecompress` feeds
  each spill slot's raw stash; the merge pops the slots' FIFOs. The read-ahead
  target is `R = clamp(total / 16, 64 MiB, 512 MiB)` of `--max-memory`, and it
  adds to the sort buffer: in the serial merge the last run is merged from
  memory, so up to one full buffer stays resident through the merge (the
  upstream sort of a chain with a memory hand-off gate,
  `sort/memory_gate.rs`, spills its last run instead whenever a run is
  already on disk; only a `runall` chain with a coordinate-sorted grouped
  output and another sort creates a gate). Every
  slot may hold its cold allowance (an even share of `R` after a 48 MiB hot
  reserve, never below one 256 KiB IOP); everything a slot holds above that
  is charged to one pool, `P = max(R - k x cold, 3 x 16 MiB)`, which the hot
  slots (the ones the merge needs next) top up from. A slot keeps its charge
  until it is drained, so hot-set churn cannot grow read-ahead past
  `k x cold + P`. The merge's peak
  above the buffer is at most `k x (cold + one carried frame) + P + decoded`.
  `--sort-stats` logs that bound (`Spill supply:`), the spill byte fetch, disk
  reads, and stash/claim counts.

  **Range merge.** When the sort is eligible (indexable runs, no
  `FGUMI_SORT_SERIAL_MERGE`; any phase-2 width), the final run is spilled too
  (`RunSeal::FinalSpill`) and the arena is retired, so the key-range merge reads
  spill runs only. `range_fit` (`merge_mode.rs`) picks the run-index stride, the
  range size and the window in one model: decode amplification `A = 1 + kNF/T`
  targets 1.05 and is bounded at 1.25, a live range holds `rho = 2 + S_c/S`
  bytes per raw byte, and the total fits `max(R, merge_memory)`; `F` is
  64 KiB, or the largest frame when a record longer than one frame made one
  larger. The front (`ReadBlocks` / `SortBuffer`, one `RunIndexPolicy`)
  decides each run's index stride; `SpillWrite` builds the open run's index
  at that stride (folded block by block) and writes it as a footer of the
  run's spill file (`RunIndex::write_footer`; `WriteConsolidatedRun` does the
  same for a consolidated run, at its job's stride). Through phase 1 the only
  indexes held are the open run's and an in-flight consolidation's, each at
  its stride, so `--max-memory` bounds records + refs exactly as in the
  serial sort. When the final run spilled, `SpillWrite` reads the footers
  back at `AllAnnounced`, sparsified to the final stride, and the merge
  budget pays for them (at most `merge_memory / 4`, `INDEX_BUDGET_DIVISOR`);
  with a resident final run the merge is serial and the footers stay unread.
  A slot's `len()` is its frames' end, never the footer: the opener is told
  where the writer ended the frames (`FramesEnd`) and never infers a footer
  from the file's last bytes. The final run spills only when the front's
  conservative estimate (worst-case compression, an upper bound on frames
  and key bytes) fits; the planner then decides on the runs' exact indexes.
  When nothing fits, the merge is serial (`Sort merge mode: serial (...)`
  names the reason) and keeps the final run in memory unless it was already
  spilled. `--sort-stats` logs the stride, planned and plan amplification,
  and `final run spilled` on the `Sort merge mode: range` line; a plan that
  decodes more than the fit planned is logged as a warning.

  Scheduling (`sort/merge/range_mode.rs`, `sort/merge/claim.rs`): the merge
  thread posts each range job, and per merged range one assembly job for the
  batches its cut closed, into a claim table, with one `MergeTicket` per job
  on the `MergeWork` edge. The merge thread and the workers both claim the
  oldest unstarted job; a worker runs a claimed job to completion in one
  dispatch, holding its phase-2 permit throughout and stopping early only
  when the pipeline is done, and a ticket whose job is already taken is spent
  (`JobStep::Spent`). The pool keeps its compression-first walk
  (compression is the one job only it can do) and the merge thread owns the
  head of the line: the next result it needs is always delivered, running
  on a worker, or claimable by itself. `range_fit`'s `started` term counts
  the merge thread's own range. The assembly job that drops a merged range's
  last segment returns its output buffers to a pool (at most `window`
  buffers, none larger than the `T + B` merged output `range_fit` charges
  a live range) that later range jobs build their output in, so a range's tens of
  MiB are not page-faulted in again per range. A range the merge thread
  claims once every earlier range is cut is *fused*: merged straight into
  output batch builders (`RangeTask::merge_into`, the serial merge's own
  loop), with no merged buffer and no assembly job; with no assembly
  outstanding its closed batches go to the output after every slice,
  otherwise they are emitted at a fresh ordinal behind earlier assemblies,
  and its open batch's builder leads the next batch plan (`BatchPlan::lead`).
  The merge thread posts ranges up to the window whatever the ticket edge
  does (a job without a ticket is claimed by the merge thread, or by a
  worker once the edge drains), so the pool's pace never paces posting.
  Downstream backpressure is a gate on workers' claims: they claim only
  while fewer than `p` (phase-2 width) blocks wait for compression, counted
  by `OutputDepth` (the merge counts pushes, `BgzfCompress` pops, so it does
  not depend on the edge's budgeted capacity; without it, e.g. an
  intermediate sort, the gate reads the merge's refused-block backlog).
  Meanwhile the merge thread keeps merging ahead in order, taking results
  so its ranges still fuse, within the window (a queued block keeps its
  range live; the window is `max(2p, 4)` when memory allows, else `p`,
  which can be as low as 1); it runs two-batch slices and
  claims assemblies before ranges. With nothing left to merge and a built
  block waiting for the output, the merge thread compresses the waiting
  blocks itself (`OutputCompressor`, the
  pool compressor's code and settings): the terminal sort emits
  `OutputBlock`s (`CompressibleBlockOutput`) and `BgzfCompress<OutputBlock>`
  passes the compressed ones through (its `passed_through` counter), so
  the BAM and `.bai` are unchanged; intermediate sorts and `fgumi merge`
  never compress on the merge thread.
  `FGUMI_SORT_RANGE_CLAIM=merge|pool` (default `auto`; `pool` has no gate)
  restricts claiming to one side, a diagnostic knob for A/B runs, not
  a tuning option. `--sort-stats` adds `Range merge thread:` (busy, idle by
  reason), `Range window occupancy:`, `Range output backlog:` (share of
  time with a block refused by the output edge), `Range output depth:`
  (share of time compression's queue held `p` blocks, gate refusals),
  `Range output:` (blocks the merge thread compressed), `Range jobs (kind, runner):`
  (queue wait post to claim, run), `Range claims:` (with tickets the gate
  refused) and `Range fused:` (with batches streamed) lines.

### Spill framing

`SpillGather` (on the `sort-coord` driver) does not frame spill records: it
plans each sorted chunk into record ranges of at most one BGZF block of framed
bytes, from the chunk's length index alone (`plan_next_block`, the cut rule of
`frame_one_block`), and sends them as `SpillBlockEvent::Range`.
`SpillBlockCompress` frames each range into a per-worker scratch buffer and
compresses it on the pool. Only a run's final block is framed by the gather,
serially, and withheld until the next chunk shows whether the run extends —
which is what lets the gather drop the chunk, so its arena returns as soon as
the last range is compressed. Spill files are byte-identical to serial framing.

### Spill consolidation (`--max-temp-files`)

`SpillWrite` keeps the run-stack policy (`run_stack.rs`) but no longer merges:
when the stack asks for a merge it emits `ConsolidationStart`, and the chain's
consolidation tail runs the job — `SpillReadPlanner` opens the inputs as slots
under fresh slot ids (from `CONSOLIDATION_SLOT_IDS_START`; a merged run inherits
its first input's `file_id` and is read again, so every supply map keys by
`slot_id`) and plans their reads under a per-job budget
(`ReadAheadBudget::for_consolidation`, `R_c = clamp(total / 64, 8, 64 MiB)`),
`PreadSpillSlices`/`SortSpillDecompress` read and decompress them,
`ConsolidateRuns` (`sort-io`) merges and frames them with the gather's cut rule,
`SpillBlockCompressConsolidation` compresses (and, for a sort that can merge
by range, indexes) on the pool and `WriteConsolidatedRun` writes the run and
its index footer and completes the job through `ConsolidationRegistry`, which
unparks `SpillWrite`'s thread (pool writer or `sort-io` driver).
`ConsolidationRetire` then retires the inputs' slots; every supply map drops
them within one pass. The three supply steps admit through a
`PhasedCap`: phase 1's cap until `AllAnnounced` (no job may be in flight then —
a protocol error), phase 2's after. The tail exists whenever the limit can
trigger (always on the CLI); `NoConsolidation` takes branch 2 otherwise.

### Queryname sort refs

A queryname run sorts 40-byte refs, not owned name keys
(`crates/fgumi-sort/src/queryname_ref.rs`). A `QnKey` holds a 24-byte window of
the read name after an elided common prefix — the `instrument:run:flowcell:lane:`
part every read of a lane shares — plus the flag class, the tail length and the
prefix's class id in a per-sort `QnClassTable` (at most 256 classes, lock-free
reads). Prefixes are learned per 4096-record batch (`QnRefBuilder`). The
comparator (`cmp_qn_refs`) decides from the windows, concatenates two classes'
prefixes on the stack, and reads the names from the arena only when a truncated
window was read to its end; then flags, then arena offset. That is exactly the
owned keys' order, so the output is unchanged. A prefix holds no NUL and does
not end on a digit (`trim_to_class_rule`), so a natural digit run is never split
between prefix and window. `--sort-stats` logs a `Queryname keys:` line with the
classes, re-windowed batches and the compare shares (`arena fallbacks` is the
share that read the arena). The spill format is unchanged: queryname keys are
embedded in the record, and the merge rebuilds them from the body as
`QnMergeKey<C>` — the same window against the sort's class table
(`RawSortKey::MergeCtx`), trying the source's last class first
(`RawSortKey::MergeHint`), with the full name kept for the fallback — so the
merge compares through the windows as the run sort does. Residual chunks keep
their phase-1 classes; a slot and a residual key in different classes compare
by full name. Every other key's `MergeCtx`/`MergeHint` is `()`.

### Split arena front (every sort order)

A BAM sort's phase 1 runs as three steps generic over an
`ArenaKeyExtractor` (`crates/fgumi-pipeline-io/src/sort/arena_split.rs`). For
template order: `FindTemplateBoundaries` (serial, `sort-coord`) cuts 4096-record key batches
and run ends, `ExtractTemplateKeys` (parallel, excluded from the reader's
worker) extracts refs under the phase-1 cap, and `SortTemplateRun` (serial,
`sort-coord`) sorts each run behind the ordinal reorder, reserving the whole
phase-1 cap for a parallel sort. Every run's chunk is identical to the one the
single-step front produced. `--sort-stats` logs a `Deferred key extraction:`
census (records keyed before the scan reached their run's end, and the tail
wait). `FGUMI_SORT_EXTRACT_ALL_WORKERS=1` lets extraction run on the reader's
worker too — a diagnostic knob for measuring the reader exclusion, not a tuning
option.

Queryname (`FindQuerynameBoundaries` → `ExtractQuerynameKeys` →
`SortQuerynameRun`) extracts each batch's `QnRef`s with the extraction clone's
own `QnRefBuilder` and classifies (and, on a learned prefix, re-windows) the
batch before it leaves the extractor, so the run sort only sorts.

**What `--max-memory` bounds.** The record budget (`--max-memory` × the phase-1
thread count) covers each run's records **and** their sort refs (24 B
coordinate, 40 B queryname, 40–56 B template). `ReadBlocks` seals a run at
`run_cap_for(memory_limit, ledger.snapshot())` = `memory_limit × m / (m + w)`:
`w` the ref width, `m` the previous run's exact mean record size from the
sort's `RunLedger` (run 0: `RUN0_MEAN_RECORD_BYTES` = 258, and the widest
56-byte template ref under `--key-types auto` until the first record chooses
the lanes). The run sort publishes each run's totals before its chunk can free
the arena, so boundaries are a function of the input alone. The cap is an
estimate: a run of much shorter records than the previous one holds more refs
than `w × cap / m`. The published `run_bytes` span complete records only (no
BAM header, no carried tail), so `m` is exact. Every seal moves the run's refs
into its chunk (in place for coordinate and serial template sorts; the parallel
template merge and the final run's pieces copy once and free the refs), so a
run's refs are resident once, never beside a retained buffer while the chunk
spills or through the merge. `SortBuffer` charges each record its strategy's
exact ref width. Queue memory and the merge's spill read-ahead are separate
budgets.

Coordinate (`FindCoordinateBoundaries` → `ExtractCoordinateKeys` →
`SortCoordinateRun`) extracts 24-byte `RecordRef`s and radix-sorts each run;
the radix spawns its own `sort_threads` threads, so a whole-run seal leaves the
bounded pool the trait hands it unused. Unlike template and queryname order,
coordinate does not split the final run of a spilled sort into pieces
(`SPLITS_FINAL_RUN = false`): its whole-run radix is already parallel, and each
piece would be one more source on the single-threaded k-way merge. The
single-step front these replace is gone; SAM and fused inputs still sort through
`SortBuffer` and its per-order `ArenaSortStrategy`.

### `fgumi compare bams` performance (issue #686, 2026-08-01)

Baseline on M2 Max (12 core), 20.1M records/file, ~2 GB BAMs, page-cached,
`--threads 8`:

| mode | wall | cpu | mean_load | cores busy | peak OS threads |
| --- | --- | --- | --- | --- | --- |
| `--command sort` (coordinate) | 23.7s | 23.2s | 98% | 0.98 / 12 | **1** |
| `--command group` | 24.7s | 24.3s | 98% | 0.98 / 12 | **1** |
| `--command simplex` (content) | 18.3s | 45.1s | 246% | 2.46 / 12 | 21 |

`sort` and `group` ignored `--threads` entirely — the tricorder `--trace`
`n_threads` column stayed at **1** for the whole run, so the flag created no
threads at all. Sampling put ~55% of that single thread in
`libdeflate_deflate_decompress_ex` and ~6% in
`fgumi_bgzf::reader::verify_decompression` (the per-block CRC32): ~61% in BGZF
decode, serialized. `content` reached only 2.46 cores and additionally traversed
each input **twice**, because `verify_records_in_order` ran over both paths before
`positional_compare` reopened and streamed them again.

After the work on #686:

| mode | before | after | note |
| --- | --- | --- | --- |
| `--command sort` `-t 8` | 23.44s | **4.14s** | 5.7x; scales `-t 1` 8.92s → `-t 4` 5.58s → `-t 8` 4.14s |
| `--command group` `-t 8` | 24.36s | ~10s | reader concurrency only; its engine was not otherwise changed |
| `--command simplex` (content) | 47.1 CPU-s | **27.4 CPU-s** | -42% CPU |

`compare --command sort` is now 2.0x *faster* than the `fgumi sort` it validates
(4.14s vs 8.20s), having started 2.7x slower.

Two findings worth keeping:

- **Report content-mode results in CPU-seconds, not wall.** This host's wall time
  is unreliable under interactive load — identical `-t 8` runs measured 3.56s and
  16.56s — while total CPU stayed within 24–27s across the same sweep. Total CPU is
  the metric the content conclusions rest on.
- **Parallel BGZF decode costs ~40% more total CPU** than single-threaded decode
  for the same work (19.3 CPU-s at `-t 1` vs ~27 CPU-s at `-t 4`+), spent in
  `crossbeam_channel::recv` and thread parking. It buys wall-clock on an idle host
  and costs throughput on a busy one. Raising the read-ahead batch from 256 to 4096
  records did **not** reduce it (26.5 vs 27.0 CPU-s) but tripled peak RSS, so that
  time is the consumer waiting on decode, not per-handoff overhead.

### samtools sort orders
`samtools sort` supports `--template-coordinate` for template-coordinate sorting. When benchmarking sort orders:
- Coordinate: `samtools sort -@ 4 -m 50M input.bam -o output.bam`
- Queryname: `samtools sort -n -@ 4 -m 50M input.bam -o output.bam`
- Template-coordinate: `samtools sort --template-coordinate -@ 4 -m 50M input.bam -o output.bam`

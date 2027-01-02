# Changelog

All notable changes to this project will be documented in this file.

## [0.10.0] - 2027-01-02

### Bug Fixes

- Keep the .bai when an indexed BAM cannot be created ([#1196](https://github.com/fulcrumgenomics/fgumi/pull/1196))
- Refuse an unindexable --write-index before creating temp dirs ([#1197](https://github.com/fulcrumgenomics/fgumi/pull/1197))
- [**breaking**] Key template-coordinate order on headers with more than 65,535 references ([#1220](https://github.com/fulcrumgenomics/fgumi/pull/1220))
  - Template-coordinate BAMs whose header has more than 65,535 reference sequences, sorted by an earlier fgumi, were misordered and must be re-sorted before fgumi merge or --verify. On such headers every --key-types setting keeps the cell-barcode lane. In the fgumi-sort crate, TemplateKey::new, TemplateKey::unmapped, extract_template_key_inline and select_template_variant take a new TidLayout argument, built from the header with TidLayout::for_header.
- Keep output in template-coordinate order when a position group mixes sort keys ([#1229](https://github.com/fulcrumgenomics/fgumi/pull/1229))
- Document every unsafe block and enforce SAFETY comments ([#1189](https://github.com/fulcrumgenomics/fgumi/pull/1189))
- Report a corrupt BGZF block size in a streamed BAM instead of panicking ([#1265](https://github.com/fulcrumgenomics/fgumi/pull/1265))
- Name --sort::max-memory in messages about sort memory ([#1266](https://github.com/fulcrumgenomics/fgumi/pull/1266))

### Documentation

- Move CLAUDE.md detail next to the code it describes ([#1186](https://github.com/fulcrumgenomics/fgumi/pull/1186))

### Features

- Keep reading piped input while a run is sealed (--read-buffer) ([#1096](https://github.com/fulcrumgenomics/fgumi/pull/1096))
- [**breaking**] Add opt-in CRAM input and output ([#1121](https://github.com/fulcrumgenomics/fgumi/pull/1121))
  - Outputs named *.cram now require a build with --features cram instead of silently containing BAM. CRAM input older than version 2.1 is refused because truncation cannot be detected reliably.
- Add unaligned SAM output for SAM-input aligners ([#1139](https://github.com/fulcrumgenomics/fgumi/pull/1139))
- Add a dedup stage ([#1141](https://github.com/fulcrumgenomics/fgumi/pull/1141))
- [**breaking**] Add --group::output to write the grouped BAM as an intermediate output ([#1183](https://github.com/fulcrumgenomics/fgumi/pull/1183))
  - fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform is now Arc<dyn Fn(Header) -> io::Result<Header> + Send + Sync> (was Box).  * feat(runall): add --group::output to write the grouped BAM as an intermediate output  * test(runall): cover --group::output identity, compression, CRAM and chain shape
- Build the inline BAI on deferred-creation and pending-header BAM sinks ([#1195](https://github.com/fulcrumgenomics/fgumi/pull/1195))
- Add a memory hand-off gate between sequential sorts ([#1198](https://github.com/fulcrumgenomics/fgumi/pull/1198))
- Add a coordinate-sorted, indexed grouped side output ([#1200](https://github.com/fulcrumgenomics/fgumi/pull/1200))
- [**breaking**] Accept repeated -i/--input to sort several inputs together ([#1219](https://github.com/fulcrumgenomics/fgumi/pull/1219))
  - `fgumi::commands::sort::Sort::input` is now `Vec<PathBuf>` (was `PathBuf`), `fgumi::commands::runall::RunAll::input` is now `Vec<PathBuf>` (was `Option<PathBuf>`), and the public enums `SourceSpec` and `InputSource` gain a variant.
- [**breaking**] Stamp half-mapped templates and cross-contig pairs to sort first on their contig ([#1208](https://github.com/fulcrumgenomics/fgumi/pull/1208))
  - zipper now stamps by default and its output sorts differently; pass --no-half-mapped-join for the previous output. fgumi 0.9.0 and earlier misread the new tc forms: their sort misplaces the secondary and supplementary records of a stamped template and their dedup drops them, so process stamped files with this version or later, or pass --no-half-mapped-join. The fgumi-sort and fgumi-raw-bam library APIs change as well: TemplateKey::new and extract_template_key_inline take a TidLayout (TidLayout::for_refs of the header's reference count), and TemplateCoordinateTag has a private form marker, so it is built with its constructors (from_values, from_primaries, one_primary_first, cross_first) rather than a struct literal.
- [**breaking**] Join half-mapped templates to the molecule they copy by default ([#1209](https://github.com/fulcrumgenomics/fgumi/pull/1209))
  - `group` and `dedup` stop with an error on an unmapped read whose mate is mapped but which has no MC tag, where they used to group the template or drop the read. Run `fgumi zipper` to add MC tags, then `fgumi sort --order template-coordinate`.  * feat(metrics): add grouping metrics with half-mapped join counts  Add UmiGroupingHalfMappedMetrics: fgbio's five grouping columns followed by counts of the half-mapped templates a join saw, joined at the lower or upper end, left ambiguous, matched to nothing, or found late, and how many of the joins were to a molecule across contigs. Add a fixed-order word form of TemplateFilterCounts so the counts can be stored outside memory.  * feat(group)!: join half-mapped templates to the molecule they copy by default  By default, group holds each contig's half-mapped templates (stamped first by zipper, its default) and gives each the MI of the molecule it copies, writing it inside that molecule with the molecule's tc. One that copies nothing, or is as close to two molecules, is written at the end of its contig with the one-primary tc.  Which molecule a half-mapped template copies is decided in one place, EndCopies, by the rule --strategy applies to full pairs: a UMI at an end links the closest UMI of the pairs there, within --edits and, under adjacency and paired, by the assigner's count test (now

### Miscellaneous Tasks

- Raise MSRV to 1.95 and bump parking_lot to 0.13 and sysinfo to 0.40 ([#1114](https://github.com/fulcrumgenomics/fgumi/pull/1114))
- Run the full test suite once per feature set ([#1277](https://github.com/fulcrumgenomics/fgumi/pull/1277))

### Performance

- Cut serial work in a spilled coordinate sort's final merge ([#1094](https://github.com/fulcrumgenomics/fgumi/pull/1094))
- Run the in-memory parallel gather on the pipeline pool, not a private thread pool ([#1098](https://github.com/fulcrumgenomics/fgumi/pull/1098))
- Merge spilled coordinate and template-coordinate sorts by key range in parallel ([#1099](https://github.com/fulcrumgenomics/fgumi/pull/1099))
- Rename clashing read groups and programs of several inputs in parallel ([#1239](https://github.com/fulcrumgenomics/fgumi/pull/1239))
- Decode several CRAM inputs in parallel ([#1248](https://github.com/fulcrumgenomics/fgumi/pull/1248))

### Refactor

- Have a terminal sort wire its own output writer ([#1190](https://github.com/fulcrumgenomics/fgumi/pull/1190))

### Testing

- Record reader-worker reads with a scoped source, not a global hook ([#1100](https://github.com/fulcrumgenomics/fgumi/pull/1100))
- Stamp a key batch before the probe releases the held scan ([#1159](https://github.com/fulcrumgenomics/fgumi/pull/1159))

### Build

- Bump fgoxide, itertools, rstest, statrs, lru and mach2 ([#1112](https://github.com/fulcrumgenomics/fgumi/pull/1112))

<!-- generated by git-cliff -->

## [0.9.0] - 2026-10-27

### Bug Fixes

- [**breaking**] Don't fail runs blocked on slow I/O, and expose --deadlock-timeout on every command ([#1075](https://github.com/fulcrumgenomics/fgumi/pull/1075))
  - In the library, `SchedulerOptions::deadlock_timeout` moves to `SchedulerOptions::deadlock.deadlock_timeout` (read it through `deadlock_timeout_secs()`), `SORT_CHAIN_DEADLOCK_TIMEOUT_SECS` is replaced by `DEFAULT_DEADLOCK_TIMEOUT_SECS`, and `MergeSpec` gains a required `deadlock_timeout_secs` field.
- Don't read a piped input past its end ([#1076](https://github.com/fulcrumgenomics/fgumi/pull/1076))
- Drain every pipe input so a coupled producer cannot deadlock the merge ([#1077](https://github.com/fulcrumgenomics/fgumi/pull/1077))

<!-- generated by git-cliff -->

## [0.8.0] - 2026-10-18

### Bug Fixes

- [**breaking**] Enforce --max-temp-files on the arena spill path ([#993](https://github.com/fulcrumgenomics/fgumi/pull/993))
  - fgumi-pipeline-io's SpillBlockEvent::Block gains a required key_kind field, and SpillWrite now emits SpillReady for its surviving runs at AllAnnounced (with slot_count set to their number) instead of as each run closes. RunMergerDyn::step takes a byte budget.
- Leave no output files behind when a chain fails to build ([#1006](https://github.com/fulcrumgenomics/fgumi/pull/1006))
- Sync and check close of output files ([#1047](https://github.com/fulcrumgenomics/fgumi/pull/1047))
- [**breaking**] Honour --sort-threads/--merge-threads as phase caps within --threads ([#1048](https://github.com/fulcrumgenomics/fgumi/pull/1048))
  - the sort's memory budget now follows the effective sort-phase count. `--memory-per-thread` multiplies `--max-memory` by `min(--sort-threads, pool)` (by `--threads` when `--sort-threads` is unset) instead of `max(--threads, --sort-threads)`. For standalone `fgumi sort` the pool is `--threads`: a `--sort-threads` below it shrinks the record buffer proportionally and spills sooner, one above it no longer enlarges the buffer (it warns and is clamped), and `--sort-threads 0` gives a 1x budget. In runall the pool is the chain's: an explicit `--sort::sort-threads` up to it (at least 4 with a zipper or subprocess aligner) sizes the budget, and unset keeps it at `--threads`. `--sort-threads` / `--merge-threads` above the pool now warn and are clamped instead of being honoured. A run that relied on `--sort-threads` above `--threads` to enlarge the buffer should raise `--threads` or `--max-memory` instead.
- Frame and push input BGZF blocks in batches ([#1072](https://github.com/fulcrumgenomics/fgumi/pull/1072))

### Features

- Typed-step pipeline foundation ([#870](https://github.com/fulcrumgenomics/fgumi/pull/870))
- Inline BAI indexer on the arena sink ([#883](https://github.com/fulcrumgenomics/fgumi/pull/883))
- Route the sort command onto the declarative chain builder ([#885](https://github.com/fulcrumgenomics/fgumi/pull/885))
- Restore --read-streams on the arena chain via a concurrent scatter reader ([#889](https://github.com/fulcrumgenomics/fgumi/pull/889))
- Thread --sort-stats diagnostics through the chain ([#913](https://github.com/fulcrumgenomics/fgumi/pull/913))
- Add --check-crc / --no-check-crc with the file-vs-stdin default ([#933](https://github.com/fulcrumgenomics/fgumi/pull/933))
- Expose --block-batch and --file-granularity as hidden flags ([#943](https://github.com/fulcrumgenomics/fgumi/pull/943))
- Thread-utilization and per-step bandwidth telemetry for the chain-builder engine ([#951](https://github.com/fulcrumgenomics/fgumi/pull/951))
- [**breaking**] Template key context/batch extraction and reader-excluding pool placement ([#1055](https://github.com/fulcrumgenomics/fgumi/pull/1055))
  - `ErasedStep` gains a required `pool_placement()` method with no default, so an external implementor must add it (the in-tree `TypedStep`, `TypedStep2` and `TypedStepK` adapters forward `Step::pool_placement`, which defaults to `PoolPlacement::AllWorkers`).

### Performance

- Don't fuse single-thread chains that declare Detached steps ([#884](https://github.com/fulcrumgenomics/fgumi/pull/884))
- Extend runs in the arena spill path (t16 parity) ([#886](https://github.com/fulcrumgenomics/fgumi/pull/886))
- Parallel gather for the in-memory sort fast path ([#966](https://github.com/fulcrumgenomics/fgumi/pull/966))
- Stop fdatasync-ing output files on close ([#1054](https://github.com/fulcrumgenomics/fgumi/pull/1054))
- [**breaking**] Directed wakes and parked cap refusals ([#1053](https://github.com/fulcrumgenomics/fgumi/pull/1053))
  - `PoolEventCount::notify_one` and `notify_all` return `NotifyOutcome` instead of `()`. `WaitOutcome::Returned` is replaced by `Notified` and `TimedOut` (the enum is exhaustive, so a `match` on it no longer compiles). `StepStats` and `StepStatsSnapshot` gain public counter fields (`notifies_issued`, `notifies_no_waiters`, `notifies_suppressed`, `unparks_issued`, `reverse_wakes`, `direct_fallbacks`, `gated_off`, `holds`, `held_retries`, `held_wait_ns`, `held_wait_max_ns`, `held_wait_hist`), and `StatsSnapshot` gains `worker_waits` and `detached_park_outcomes`, so a struct literal of any of them outside this crate no longer compiles. `ItemQueue` (`try_push_unlatched`, `note_stash_accepted`, `note_rejected_holder`) and `BoundedQueueHandle` (`enable_tracking`) gain required methods that take a crate-private token, so neither trait can be implemented outside this crate any more.  * perf(pipeline-core)!: directed wakes — WakePlan, driver/pinned-worker unpark, held-item reverse wake  Every `Progress` used to `notify_one` the pool whatever the consumer was, and nothing ever unparked a dedicated driver thread (10→500 µs timer). A per-chain `WakePlan`, built in `Pipeline::run` for every chain with a Detached step, routes each output branch to its consumer's thread: pool event-count, driver `unpark`, worker `unpark`, or nobody. Detached producers are push-gated on their direct byte-bounded branches. Every worker and driver registers its own handle before its first pass, so a push either finds the handle or is seen by that pass. `Finished` and cancel unpark every registered thread. `PARK_MAX_US` 500 → 2000 (the timer is self-heal only). Every worker the plan unparks directly idles on its timer: both come from the same per-step pins.  A held item wakes its holder. Every bounded edge the plan tracks (byte-bounded, count-bounded, and the unbounded transport behind a reorder stage) records the refusing thread through one protocol,
- [**breaking**] Wake the merge when its awaited block lands; request a pool worker while it is starved ([#1056](https://github.com/fulcrumgenomics/fgumi/pull/1056))
  - `StepCtx`, `StepCtx2`, `StepCtxK` and `ErasedStepCtx` gain the public field `pool`, so a struct literal of any of them outside this crate no longer compiles. `StepStats` and `StepStatsSnapshot` gain the public fields `pool_requests_woken`, `pool_requests_all_awake` and `pool_requests_pending`.  * perf(sort): wake the merge when its awaited block lands (MergeDemand)  The k-way merge sleeps on its driver's park timer whenever the next record's block is not decompressed yet, and nothing ever woke it early: on the template-coordinate t16 cell it parked ~1.23 M times (~195 s). A per-sort `MergeDemand` (fgumi-sort) now records which spill file the merge waits on and the consumer thread; `MergeDemand::await_slot` is the one consumer sequence (declare the slot awaited, then re-check it under the slot mutex), and `SortSpillDecompress` calls `notify_delivered` after every delivery, EOF or failure, which unparks the merge only when that file is the awaited one.
- [**breaking**] Positional reads and a demand-ordered, budgeted spill supply for the merge ([#1057](https://github.com/fulcrumgenomics/fgumi/pull/1057))
  - the `fgumi_bam_io::scatter_reader` module is now `fgumi_bam_io::pread`; its items keep their names.  * feat(bam-io)!: positional-read primitives, SliceBufferPool, ReadStreamsPolicy ratchet and the PreadSlices step (no caller)  The positional-read primitives the sort's input and spill paths are built on, with no caller yet.  - `fgumi_bam_io::pread`: `PositionalSource` and `read_at_exact`;   `ReadStreamsPolicy`, a monotone ratchet that starts `--read-streams auto` at   one stream and doubles at a window boundary when the device starved the   framer for more than a quarter of the window's wall (`Fixed(n)` pins it);   `SliceBufferPool`/`SliceLease`, a refcounted read-only buffer returned to   its pool on the last drop, reused only for a slice of exactly its size so a   lease's capacity is its length (the gauges charge capacity and count idle   buffers: `resident_bytes`, `idle_bytes`, `peak_held_bytes`);   `RawFrame::{Borrowed, Owned}` with a checked `RawFrame::borrowed`. - `fgumi_bgzf::BgzfSliceFramer` cuts BGZF blocks out of arbitrary slices as   ranges, carrying a block that straddles slices (including a cut inside the   18-byte header) in one allocation of the block's size; `finish()` on a   partial block is `UnexpectedEof`. - `fgumi_pipeline_io::pread::PreadSlices`, one `Parallel` step type for both   read paths, in a module neither `source` nor `sort` owns: it checks for a   request before taking its phase permit, reads each slice into a pooled   buffer and fails closed on a short read. A spill read carries its   read-ahead class on `ReadTarget::Spill { slot, class }`, so an input request   cannot carry a spill class. A queued slice is charged its buffer capacity.  `ScatterReader`, its per-read scoped threads and the stream-count probe are deleted, and with them the openers' `--read-streams` handling (`decide_reader`, `warn_read_streams_unavailable`, `is_scatter_capable`,
- [**breaking**] Merge keeps partial batches across stalls and emits records borrowed in place ([#1059](https://github.com/fulcrumgenomics/fgumi/pull/1059))
  - fgumi-sort removes MergeDemandStats::record_partial_flush and the MergeDemandSnapshot::partial_flushes field; MergeDemandSnapshot:: log_lines returns five lines instead of six.  * perf(sort)!: merge emits records borrowed in place — one copy per record  The slot-backed merge copied every record twice: from the decompressed block into a per-leaf scratch buffer, then from the scratch into the output batch. The shared in-memory residual was copied the same way, out of its arena.  A merge source now reports where its current record lives (RecLoc): a range of its current block, an index into the shared residual chunk, or the leaf's scratch, which holds only a record that spans blocks or an owned residual record (swapped in, as before). MergeStep::Produced borrows the winner's bytes from there. No unsafe: the borrow is sound by the existing deferred-refill protocol. A source's block is replaced only by that source's own read (its refill or priming), which runs only on a later try_step, and Produced borrows &mut self, so the caller has consumed the bytes before any read can replace them.  --sort-stats regains a `Merge output:` line, printed only when the merge ran through MergeDriver: `records borrowed B / assembled A`, which sum to the records merged. The in-memory fast path builds no driver and prints no such line. Production spill blocks hold whole records, so on a real sort every slot record is borrowed. The driver counts only assembled records; borrowed is records_merged minus assembled. The --sort-stats help and the performance guide document the line.  The new merge_driver bench (MergeDriver::from_slots over k slots fed through the slot API, 1 M interleaved 450-byte records, each produced record appended to a reused buffer; three interleaved copy/borrow pairs on a shared laptop): k = 2, 47.6 -> 31.7 ns/record (median; borrow faster in every pair); k = 27, 126.0 -> 102.7 ns/record.  Tests, each in both spill-key layouts (a separate key prefix, and a key embedded in the record as every production key is): produced_bytes_are_borrowed_from_the_block (pointer inside the slot's block, scratch never allocated); incremental_feed_merges_identically and its embedded-key twin (proptest: blocks cut mid-record, fed one at a time on each stall; the output equals a stable merge computed in the test, and the borrowed/assembled split equals the one computed from the cuts); memory_sources_borrow_or_swap (shared residual emitted from the arena's own addresses, owned residual via the scratch). Also empty_body_on_the_borrowed_path_is_the_same_error; fast_path_sort_prints_no_merge_output_line; and the integration check that borrowed + assembled is the merge's total and that the fixture's short records are all borrowed.  Docs updated: InMemoryChunk, MemorySources, MemoryShared, slot_try_next_record, SlotMergeSource::try_next_record, PendingRecord,
- [**breaking**] Phase 1 on a split arena front — pool key extraction, planned spill blocks, borrowed queryname refs ([#1060](https://github.com/fulcrumgenomics/fgumi/pull/1060))
  - `SortBuffer::from_sorter` and `SortBufferConfig::from_sorter` are removed; build a `SortBufferConfig` directly and call `SortBuffer::new`.  * perf(sort)!: arena-borrowed queryname refs — QnKey window + class table, 40 B per record, no allocation  A queryname run sorted 80-byte owned keys: every record copied its name into an inline `SmallVec` (a heap allocation past 44 bytes), and every comparison walked the whole name — for Illumina names the 22-byte
- [**breaking**] Consolidation on the chain, chain-native merge and simulate; delete the v0.7.0 engine ([#1065](https://github.com/fulcrumgenomics/fgumi/pull/1065))
  - fgumi-sort no longer provides RunMergeProgress, RunMergeSpec, RunMergerDyn or new_run_merger: run consolidation is a chain-native tail of the sort (ConsolidateRuns, WriteConsolidatedRun). SpillWrite takes its limit and its consolidation registry in one with_consolidation(limit, registry) call (with_max_temp_files is gone). fgumi-pipeline-core's Step::phase_cap, cap_label and bound_caps are replaced by the single Step::step_cap hook returning a StepCapRef. SpillKeyKind now lives in spill_block.rs and still resolves as fgumi_sort::SpillKeyKind.  * feat(merge)!: chain-native k-way merge over the spill planner  `fgumi merge` now runs on the sort's phase 2. AnnounceMergeInputs opens each input BAM as a body-keyed merge slot: its BGZF stream read from byte 0 through the spill read planner, its decompressed header skipped, its records keyed from their bodies. A regular BGZF file is read positionally; a pipe, FIFO, process substitution, SAM or plain-gzip input is read once, in order, through a SequentialSource (one read in flight per slot), normalized to BGZF as every other input reader does. SortMerge merges the slots with an input-order check (the unsorted-input error names the input and record) and a per-input record rewrite that renames conflicting RG/PG ids before the key is extracted, as the command did before. Each body-keyed record is held to the BAM layout (the 32-byte core and the variable-length fields it declares) before a key is extracted, so a malformed input record is an error naming the input and the record, not a panic. A regular file is classified (stat, then a full format prefix) by the same open_seekable_bgzf that the sort's native input path now uses, and is opened once. The merge builds its runtime through

### Refactor

- [**breaking**] Remove the legacy unified_pipeline engine ([#947](https://github.com/fulcrumgenomics/fgumi/pull/947))
- Stop configuring the chain sort through RawExternalSorter ([#999](https://github.com/fulcrumgenomics/fgumi/pull/999))

### Testing

- Speed up the slow-test tail without weakening invariants ([#881](https://github.com/fulcrumgenomics/fgumi/pull/881))

<!-- generated by git-cliff -->

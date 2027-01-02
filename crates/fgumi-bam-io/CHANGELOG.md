# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

## [0.10.0] - 2027-01-02

### Bug Fixes

- Key tc-tagged secondary and supplementary reads with their primaries ([#1091](https://github.com/fulcrumgenomics/fgumi/pull/1091))
- Key one-primary templates' tc-tagged reads with their primary ([#1092](https://github.com/fulcrumgenomics/fgumi/pull/1092))
- Refuse an unindexable --write-index before creating temp dirs ([#1197](https://github.com/fulcrumgenomics/fgumi/pull/1197))
- Write dedup output in template-coordinate order and group an unmapped read at its mapped mate ([#1227](https://github.com/fulcrumgenomics/fgumi/pull/1227))
- Group mapped reads without a CIGAR at their alignment start ([#1228](https://github.com/fulcrumgenomics/fgumi/pull/1228))
- Keep a cell's templates in one group when barcodes interleave ([#1246](https://github.com/fulcrumgenomics/fgumi/pull/1246))
- [**breaking**] Ignore hard clips in molecular 5' coordinates ([#1202](https://github.com/fulcrumgenomics/fgumi/pull/1202))
  - Hard clips no longer count toward 5' coordinates, so template-coordinate order, families, duplicate calls and paired-UMI orientation can change for hard-clipped input. Re-sort template-coordinate files written by an earlier release before running `group` or `dedup`. If their records carry `tc` tags from an earlier `zipper`, rerun `zipper` and then sort, because `dedup` can otherwise drop secondary and supplementary records and nothing detects it. `dedup --no-umi` no longer uses the same endpoints as Picard `MarkDuplicates` when primary alignments are hard-clipped.
- [**breaking**] Reconcile headers the same way as sort ([#1260](https://github.com/fulcrumgenomics/fgumi/pull/1260))
  - `fgumi merge` now combines @PG records that differ only in their command line (`CL`), keeping the first, unless they ran different fgumi or samtools subcommands, instead of writing later ones under a new ID and rewriting read tags. It also rejects inputs whose reference sequences have the same names but different lengths.

### Features

- Keep reading piped input while a run is sealed (--read-buffer) ([#1096](https://github.com/fulcrumgenomics/fgumi/pull/1096))
- [**breaking**] Add opt-in CRAM input and output ([#1121](https://github.com/fulcrumgenomics/fgumi/pull/1121))
  - Outputs named *.cram now require a build with --features cram instead of silently containing BAM. CRAM input older than version 2.1 is refused because truncation cannot be detected reliably.
- [**breaking**] Add --group::output to write the grouped BAM as an intermediate output ([#1183](https://github.com/fulcrumgenomics/fgumi/pull/1183))
  - fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform is now Arc<dyn Fn(Header) -> io::Result<Header> + Send + Sync> (was Box).  * feat(runall): add --group::output to write the grouped BAM as an intermediate output  * test(runall): cover --group::output identity, compression, CRAM and chain shape
- Build the inline BAI on deferred-creation and pending-header BAM sinks ([#1195](https://github.com/fulcrumgenomics/fgumi/pull/1195))
- [**breaking**] Accept repeated -i/--input to sort several inputs together ([#1219](https://github.com/fulcrumgenomics/fgumi/pull/1219))
  - `fgumi::commands::sort::Sort::input` is now `Vec<PathBuf>` (was `PathBuf`), `fgumi::commands::runall::RunAll::input` is now `Vec<PathBuf>` (was `Option<PathBuf>`), and the public enums `SourceSpec` and `InputSource` gain a variant.
- [**breaking**] Stamp half-mapped templates and cross-contig pairs to sort first on their contig ([#1208](https://github.com/fulcrumgenomics/fgumi/pull/1208))
  - zipper now stamps by default and its output sorts differently; pass --no-half-mapped-join for the previous output. fgumi 0.9.0 and earlier misread the new tc forms: their sort misplaces the secondary and supplementary records of a stamped template and their dedup drops them, so process stamped files with this version or later, or pass --no-half-mapped-join. The fgumi-sort and fgumi-raw-bam library APIs change as well: TemplateKey::new and extract_template_key_inline take a TidLayout (TidLayout::for_refs of the header's reference count), and TemplateCoordinateTag has a private form marker, so it is built with its constructors (from_values, from_primaries, one_primary_first, cross_first) rather than a struct literal.
- [**breaking**] Join half-mapped templates to the molecule they copy by default ([#1209](https://github.com/fulcrumgenomics/fgumi/pull/1209))
  - `group` and `dedup` stop with an error on an unmapped read whose mate is mapped but which has no MC tag, where they used to group the template or drop the read. Run `fgumi zipper` to add MC tags, then `fgumi sort --order template-coordinate`.  * feat(metrics): add grouping metrics with half-mapped join counts  Add UmiGroupingHalfMappedMetrics: fgbio's five grouping columns followed by counts of the half-mapped templates a join saw, joined at the lower or upper end, left ambiguous, matched to nothing, or found late, and how many of the joins were to a molecule across contigs. Add a fixed-order word form of TemplateFilterCounts so the counts can be stored outside memory.  * feat(group)!: join half-mapped templates to the molecule they copy by default  By default, group holds each contig's half-mapped templates (stamped first by zipper, its default) and gives each the MI of the molecule it copies, writing it inside that molecule with the molecule's tc. One that copies nothing, or is as close to two molecules, is written at the end of its contig with the one-primary tc.  Which molecule a half-mapped template copies is decided in one place, EndCopies, by the rule --strategy applies to full pairs: a UMI at an end links the closest UMI of the pairs there, within --edits and, under adjacency and paired, by the assigner's count test (now

### Miscellaneous Tasks

- Raise MSRV to 1.95 and bump parking_lot to 0.13 and sysinfo to 0.40 ([#1114](https://github.com/fulcrumgenomics/fgumi/pull/1114))

### Performance

- Rename clashing read groups and programs of several inputs in parallel ([#1239](https://github.com/fulcrumgenomics/fgumi/pull/1239))
- Parse several SAM inputs in parallel ([#1242](https://github.com/fulcrumgenomics/fgumi/pull/1242))
- Decode several CRAM inputs in parallel ([#1248](https://github.com/fulcrumgenomics/fgumi/pull/1248))

### Testing

- Fix flaky resumes_after_the_consumer_drains ([#1119](https://github.com/fulcrumgenomics/fgumi/pull/1119))
- Stabilize I/O fixtures without increasing timeouts ([#1217](https://github.com/fulcrumgenomics/fgumi/pull/1217))

### Build

- Bump noodles to 0.119 ([#1116](https://github.com/fulcrumgenomics/fgumi/pull/1116))

<!-- generated by git-cliff -->

## [0.9.0] - 2026-10-27

### Bug Fixes

- Drain every pipe input so a coupled producer cannot deadlock the merge ([#1077](https://github.com/fulcrumgenomics/fgumi/pull/1077))

<!-- generated by git-cliff -->

## [0.8.0] - 2026-10-18

### Bug Fixes

- Point empty stdin/pipe input at the upstream stage ([#866](https://github.com/fulcrumgenomics/fgumi/pull/866))
- Return an error instead of panicking on >65,535 libraries ([#956](https://github.com/fulcrumgenomics/fgumi/pull/956))
- Add one @PG per command instead of one per chain leaf ([#1023](https://github.com/fulcrumgenomics/fgumi/pull/1023))
- Propagate errors writing the final BGZF EOF block ([#1046](https://github.com/fulcrumgenomics/fgumi/pull/1046))
- Sync and check close of output files ([#1047](https://github.com/fulcrumgenomics/fgumi/pull/1047))
- Rename conflicting @RG/@PG IDs per input and rewrite read tags ([#1050](https://github.com/fulcrumgenomics/fgumi/pull/1050))

### Features

- Typed-step pipeline foundation ([#870](https://github.com/fulcrumgenomics/fgumi/pull/870))
- Inline BAI indexer on the arena sink ([#883](https://github.com/fulcrumgenomics/fgumi/pull/883))
- Restore --read-streams on the arena chain via a concurrent scatter reader ([#889](https://github.com/fulcrumgenomics/fgumi/pull/889))
- Add the bam-roundtrip subcommand ([#936](https://github.com/fulcrumgenomics/fgumi/pull/936))

### Performance

- Drop the discarded decode key and add skippable input CRC ([#960](https://github.com/fulcrumgenomics/fgumi/pull/960))
- Fold UMI-position cache into the group-key aux scan ([#976](https://github.com/fulcrumgenomics/fgumi/pull/976))
- Stop fdatasync-ing output files on close ([#1054](https://github.com/fulcrumgenomics/fgumi/pull/1054))
- [**breaking**] Positional reads and a demand-ordered, budgeted spill supply for the merge ([#1057](https://github.com/fulcrumgenomics/fgumi/pull/1057))
  - the `fgumi_bam_io::scatter_reader` module is now `fgumi_bam_io::pread`; its items keep their names.  * feat(bam-io)!: positional-read primitives, SliceBufferPool, ReadStreamsPolicy ratchet and the PreadSlices step (no caller)  The positional-read primitives the sort's input and spill paths are built on, with no caller yet.  - `fgumi_bam_io::pread`: `PositionalSource` and `read_at_exact`;   `ReadStreamsPolicy`, a monotone ratchet that starts `--read-streams auto` at   one stream and doubles at a window boundary when the device starved the   framer for more than a quarter of the window's wall (`Fixed(n)` pins it);   `SliceBufferPool`/`SliceLease`, a refcounted read-only buffer returned to   its pool on the last drop, reused only for a slice of exactly its size so a   lease's capacity is its length (the gauges charge capacity and count idle   buffers: `resident_bytes`, `idle_bytes`, `peak_held_bytes`);   `RawFrame::{Borrowed, Owned}` with a checked `RawFrame::borrowed`. - `fgumi_bgzf::BgzfSliceFramer` cuts BGZF blocks out of arbitrary slices as   ranges, carrying a block that straddles slices (including a cut inside the   18-byte header) in one allocation of the block's size; `finish()` on a   partial block is `UnexpectedEof`. - `fgumi_pipeline_io::pread::PreadSlices`, one `Parallel` step type for both   read paths, in a module neither `source` nor `sort` owns: it checks for a   request before taking its phase permit, reads each slice into a pooled   buffer and fails closed on a short read. A spill read carries its   read-ahead class on `ReadTarget::Spill { slot, class }`, so an input request   cannot carry a spill class. A queued slice is charged its buffer capacity.  `ScatterReader`, its per-read scoped threads and the stream-count probe are deleted, and with them the openers' `--read-streams` handling (`decide_reader`, `warn_read_streams_unavailable`, `is_scatter_capable`,
- [**breaking**] Consolidation on the chain, chain-native merge and simulate; delete the v0.7.0 engine ([#1065](https://github.com/fulcrumgenomics/fgumi/pull/1065))
  - fgumi-sort no longer provides RunMergeProgress, RunMergeSpec, RunMergerDyn or new_run_merger: run consolidation is a chain-native tail of the sort (ConsolidateRuns, WriteConsolidatedRun). SpillWrite takes its limit and its consolidation registry in one with_consolidation(limit, registry) call (with_max_temp_files is gone). fgumi-pipeline-core's Step::phase_cap, cap_label and bound_caps are replaced by the single Step::step_cap hook returning a StepCapRef. SpillKeyKind now lives in spill_block.rs and still resolves as fgumi_sort::SpillKeyKind.  * feat(merge)!: chain-native k-way merge over the spill planner  `fgumi merge` now runs on the sort's phase 2. AnnounceMergeInputs opens each input BAM as a body-keyed merge slot: its BGZF stream read from byte 0 through the spill read planner, its decompressed header skipped, its records keyed from their bodies. A regular BGZF file is read positionally; a pipe, FIFO, process substitution, SAM or plain-gzip input is read once, in order, through a SequentialSource (one read in flight per slot), normalized to BGZF as every other input reader does. SortMerge merges the slots with an input-order check (the unsorted-input error names the input and record) and a per-input record rewrite that renames conflicting RG/PG ids before the key is extracted, as the command did before. Each body-keyed record is held to the BAM layout (the 32-byte core and the variable-length fields it declares) before a key is extracted, so a malformed input record is an error naming the input and the record, not a panic. A regular file is classified (stat, then a full format prefix) by the same open_seekable_bgzf that the sort's native input path now uses, and is opened once. The merge builds its runtime through
- Restore v0.7.0 single-threaded speed for filter and consensus callers ([#1070](https://github.com/fulcrumgenomics/fgumi/pull/1070))

### Refactor

- [**breaking**] Remove the legacy unified_pipeline engine ([#947](https://github.com/fulcrumgenomics/fgumi/pull/947))

<!-- generated by git-cliff -->

## [0.7.0] - 2026-08-24

### Bug Fixes

- [**breaking**] Fail on data left unflushed at end of stream ([#783](https://github.com/fulcrumgenomics/fgumi/pull/783))

### Features

- Decode the single-threaded raw-BAM reader via fgumi-bgzf, honoring verify_crc ([#800](https://github.com/fulcrumgenomics/fgumi/pull/800)) ([#842](https://github.com/fulcrumgenomics/fgumi/pull/842))
- Honor --check-crc on correct/group single-threaded paths ([#800](https://github.com/fulcrumgenomics/fgumi/pull/800)) ([#805](https://github.com/fulcrumgenomics/fgumi/pull/805))

### Performance

- Skip BGZF CRC verification on trusted stdin input by default ([#786](https://github.com/fulcrumgenomics/fgumi/pull/786)) ([#798](https://github.com/fulcrumgenomics/fgumi/pull/798))
- Honor --check-crc for BGZF-compressed FASTQ input ([#819](https://github.com/fulcrumgenomics/fgumi/pull/819)) ([#820](https://github.com/fulcrumgenomics/fgumi/pull/820))

<!-- generated by git-cliff -->

## [0.6.0] - 2026-08-14

### Bug Fixes

- Stream `-o -` to stdout instead of creating a file named `-` ([#689](https://github.com/fulcrumgenomics/fgumi/pull/689))

<!-- generated by git-cliff -->

## [0.5.0] - 2026-07-28

### Bug Fixes

- Synthesize @HD when input lacks one ([#527](https://github.com/fulcrumgenomics/fgumi/pull/527))
- Write the BAI sidecar to the samtools path, not an extension-replaced one ([#607](https://github.com/fulcrumgenomics/fgumi/pull/607))
- Position-bin placed-but-unmapped reads in the BAI ([#651](https://github.com/fulcrumgenomics/fgumi/pull/651))

### Features

- Accept uncompressed SAM and stdin anywhere BAM is accepted ([#644](https://github.com/fulcrumgenomics/fgumi/pull/644))

### Miscellaneous Tasks

- [**breaking**] Honest MSRV in lockstep with the toolchain + let-chain adoption ([#575](https://github.com/fulcrumgenomics/fgumi/pull/575))

### Performance

- Remove three per-block and per-read allocations ([#614](https://github.com/fulcrumgenomics/fgumi/pull/614))
- Pool-integrate and optimize the coordinate --write-index merge ([#647](https://github.com/fulcrumgenomics/fgumi/pull/647))
- Compact the BAI to match htslib's index size ([#650](https://github.com/fulcrumgenomics/fgumi/pull/650))

### Refactor

- One BGZF header predicate, one open per compare input, and plain-gzip input ([#659](https://github.com/fulcrumgenomics/fgumi/pull/659))

<!-- generated by git-cliff -->

## [0.4.0] - 2026-06-20

<!-- generated by git-cliff -->

## [0.3.1] - 2026-06-17

### Bug Fixes

- Read process stdin directly in open_bgzf_reader ([#418](https://github.com/fulcrumgenomics/fgumi/pull/418))

<!-- generated by git-cliff -->

## [0.3.0] - 2026-06-10

### Bug Fixes

- Address remaining review feedback from PR #323 ([#325](https://github.com/fulcrumgenomics/fgumi/pull/325))
- Accept --compression-level 0 for uncompressed BAM ([#360](https://github.com/fulcrumgenomics/fgumi/pull/360)) ([#361](https://github.com/fulcrumgenomics/fgumi/pull/361))

### Miscellaneous Tasks

- Remove orphaned public-api.txt snapshots ([#376](https://github.com/fulcrumgenomics/fgumi/pull/376))

### Performance

- Cache next milestone threshold for log_if_needed fast path ([#345](https://github.com/fulcrumgenomics/fgumi/pull/345))

### Refactor

- Extract fgumi-bam-io and fgumi-sort workspace crates ([#323](https://github.com/fulcrumgenomics/fgumi/pull/323))

<!-- generated by git-cliff -->

### Refactor

- Extracted the BAM-pipeline I/O layer into the new `fgumi-bam-io` crate. The main `fgumi` binary now consumes it as a workspace dependency; behavior is unchanged.

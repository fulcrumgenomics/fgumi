# Changelog

All notable changes to this project will be documented in this file.

## [0.10.0] - 2027-01-02

### Bug Fixes

- Key tc-tagged secondary and supplementary reads with their primaries ([#1091](https://github.com/fulcrumgenomics/fgumi/pull/1091))
- Key one-primary templates' tc-tagged reads with their primary ([#1092](https://github.com/fulcrumgenomics/fgumi/pull/1092))
- Determine FR pair orientation from both records' alignments ([#1104](https://github.com/fulcrumgenomics/fgumi/pull/1104))
- [**breaking**] Compare library before cell barcode in template-coordinate order ([#1149](https://github.com/fulcrumgenomics/fgumi/pull/1149))
  - Template-coordinate sort order changed for input carrying both cell barcodes and multiple libraries at the same position, which now sorts by library before cell barcode (matching samtools). Such BAMs sorted by an earlier fgumi must be re-sorted before fgumi merge or --verify. Under auto key types, multi-library input whose first record has no MI no longer keeps the MI lane, so a later record with an MI fails the sort; pass --key-types mi for such input. The --key-types library token no longer keeps a lane. The fgumi-sort crate drops DroppedLaneViolation::Library and LibraryLookup::distinct_header_ordinals, select_template_variant no longer takes a header_library_varies argument, and the fgumi-raw-bam TemplateAuxTags mi field is now an Option.
- Group mapped reads without a CIGAR at their alignment start ([#1228](https://github.com/fulcrumgenomics/fgumi/pull/1228))
- Return errors for invalid CIGAR operations in mate tags ([#1215](https://github.com/fulcrumgenomics/fgumi/pull/1215))
- [**breaking**] Ignore hard clips in molecular 5' coordinates ([#1202](https://github.com/fulcrumgenomics/fgumi/pull/1202))
  - Hard clips no longer count toward 5' coordinates, so template-coordinate order, families, duplicate calls and paired-UMI orientation can change for hard-clipped input. Re-sort template-coordinate files written by an earlier release before running `group` or `dedup`. If their records carry `tc` tags from an earlier `zipper`, rerun `zipper` and then sort, because `dedup` can otherwise drop secondary and supplementary records and nothing detects it. `dedup --no-umi` no longer uses the same endpoints as Picard `MarkDuplicates` when primary alignments are hard-clipped.
- Document every unsafe block and enforce SAFETY comments ([#1189](https://github.com/fulcrumgenomics/fgumi/pull/1189))
- Trim half-mapped reads at their pairs' fragment end and prefer full pairs in alignment ties ([#1268](https://github.com/fulcrumgenomics/fgumi/pull/1268))

### Features

- [**breaking**] Stamp half-mapped templates and cross-contig pairs to sort first on their contig ([#1208](https://github.com/fulcrumgenomics/fgumi/pull/1208))
  - zipper now stamps by default and its output sorts differently; pass --no-half-mapped-join for the previous output. fgumi 0.9.0 and earlier misread the new tc forms: their sort misplaces the secondary and supplementary records of a stamped template and their dedup drops them, so process stamped files with this version or later, or pass --no-half-mapped-join. The fgumi-sort and fgumi-raw-bam library APIs change as well: TemplateKey::new and extract_template_key_inline take a TidLayout (TidLayout::for_refs of the header's reference count), and TemplateCoordinateTag has a private form marker, so it is built with its constructors (from_values, from_primaries, one_primary_first, cross_first) rather than a struct literal.
- [**breaking**] Join half-mapped templates to the molecule they copy by default ([#1209](https://github.com/fulcrumgenomics/fgumi/pull/1209))
  - `group` and `dedup` stop with an error on an unmapped read whose mate is mapped but which has no MC tag, where they used to group the template or drop the read. Run `fgumi zipper` to add MC tags, then `fgumi sort --order template-coordinate`.  * feat(metrics): add grouping metrics with half-mapped join counts  Add UmiGroupingHalfMappedMetrics: fgbio's five grouping columns followed by counts of the half-mapped templates a join saw, joined at the lower or upper end, left ambiguous, matched to nothing, or found late, and how many of the joins were to a molecule across contigs. Add a fixed-order word form of TemplateFilterCounts so the counts can be stored outside memory.  * feat(group)!: join half-mapped templates to the molecule they copy by default  By default, group holds each contig's half-mapped templates (stamped first by zipper, its default) and gives each the MI of the molecule it copies, writing it inside that molecule with the molecule's tc. One that copies nothing, or is as close to two molecules, is written at the end of its contig with the one-primary tc.  Which molecule a half-mapped template copies is decided in one place, EndCopies, by the rule --strategy applies to full pairs: a UMI at an end links the closest UMI of the pairs there, within --edits and, under adjacency and paired, by the assigner's count test (now
- [**breaking**] Mark half-mapped copies of a mapped pair by default ([#1210](https://github.com/fulcrumgenomics/fgumi/pull/1210))
  - fgumi dedup now marks half-mapped copies of a mapped pair as duplicates by default on input stamped by fgumi zipper, at either end of a pair whose reads map to two contigs, which changes its output and metrics. Input that is not stamped is deduplicated as before, with a warning, until it is run through fgumi zipper and fgumi sort again. Pass --no-half-mapped-join (in runall, the dedup stage's option of that name) to keep the previous output.  * docs: describe marking half-mapped copies in dedup  Say in the guide how dedup marks half-mapped copies of a mapped pair, how that differs from what group joins, what dedup on group's output marks, why to merge files before deduplicating them, and what the join keeps in memory.

### Miscellaneous Tasks

- Raise MSRV to 1.95 and bump parking_lot to 0.13 and sysinfo to 0.40 ([#1114](https://github.com/fulcrumgenomics/fgumi/pull/1114))

### Build

- Bump noodles to 0.119 ([#1116](https://github.com/fulcrumgenomics/fgumi/pull/1116))

<!-- generated by git-cliff -->

## [0.9.0] - 2026-10-27

### Features

- Re-align consensus reads, keeping the primary inside the raw reads' window ([#1081](https://github.com/fulcrumgenomics/fgumi/pull/1081))

<!-- generated by git-cliff -->

## [0.8.0] - 2026-10-18

### Bug Fixes

- Replace deprecated wide swizzle_relaxed with shuffle ([#992](https://github.com/fulcrumgenomics/fgumi/pull/992))
- [**breaking**] Give each methylation consensus caller one SEQ convention and make filters, simulate and docs follow it ([#1010](https://github.com/fulcrumgenomics/fgumi/pull/1010))
  - methylation::query_to_ref_positions takes the CIGAR as aligned (with its clips) and no longer takes the simplified CIGAR.  * fix(consensus)!: emit observed bases from simplex methylation consensus  Simplex EM-seq/TAPs consensus rewrote converted bases in the source reads (T->C / A->G at reference cytosines) before calling, so the emitted SEQ reported every site as unconverted. SEQ-based methylation callers and bisulfite-aware aligners read methylation from SEQ and saw every cytosine as methylated. The rewrite also hid real disagreements: all reads of a single-strand family copy one converted strand, so a C/T split is an error (or a UMI collision) and must lower quality like any other.  Consensus is now always called on the observed bases, and simplex emits them as they are, with the evidence in cu/ct. MM/ML are no longer emitted for simplex: MM can only describe bases present in SEQ, and a converted cytosine is not one. A simplex consensus also cannot tell a converted cytosine from a C>T mutation, so restoring it would assert a base the molecule may not have.  The shared MM builder now writes the SAM-spec '?' flag (unlisted bases are unknown), takes the conversion pattern from the read type (R1 C->T, R2 G->A) instead of the alignment strand, encodes each ML probability p as floor(256 p) capped at 255 (the SAM spec's [N/256, (N+1)/256) bins; it used floor(255 p), which put 1/2 and 3/4 in the bin below), and MN is available as a tag constant.
- Classify dovetail FR pairs with coincident 5' ends as FR ([#1022](https://github.com/fulcrumgenomics/fgumi/pull/1022))
- Truncate source-read cigars before converting hard clips, like fgbio ([#1042](https://github.com/fulcrumgenomics/fgumi/pull/1042))
- Trim read-through bases when the mate cigar tag is missing ([#1041](https://github.com/fulcrumgenomics/fgumi/pull/1041))
- Write only variant-overlapping reads to the grouped BAM ([#1027](https://github.com/fulcrumgenomics/fgumi/pull/1027))
- Error on reads with bases but no base qualities ([#1044](https://github.com/fulcrumgenomics/fgumi/pull/1044))

### Features

- Typed-step pipeline foundation ([#870](https://github.com/fulcrumgenomics/fgumi/pull/870))
- Declarative chain-builder layer + group --threads pilot ([#872](https://github.com/fulcrumgenomics/fgumi/pull/872))

### Performance

- Single-pass aux-tag rebuild (RawTagsEditor::rebuild_with) for zipper merge and NM/UQ/MD strip ([#962](https://github.com/fulcrumgenomics/fgumi/pull/962))
- Fold per-record PG/AS/XS aux scans into single-pass walks ([#964](https://github.com/fulcrumgenomics/fgumi/pull/964))
- Reduce serial-merge CPU and allocations at 1-2 threads ([#971](https://github.com/fulcrumgenomics/fgumi/pull/971))
- [**breaking**] Phase 1 on a split arena front — pool key extraction, planned spill blocks, borrowed queryname refs ([#1060](https://github.com/fulcrumgenomics/fgumi/pull/1060))
  - `SortBuffer::from_sorter` and `SortBufferConfig::from_sorter` are removed; build a `SortBufferConfig` directly and call `SortBuffer::new`.  * perf(sort)!: arena-borrowed queryname refs — QnKey window + class table, 40 B per record, no allocation  A queryname run sorted 80-byte owned keys: every record copied its name into an inline `SmallVec` (a heap allocation past 44 bytes), and every comparison walked the whole name — for Illumina names the 22-byte
- [**breaking**] Consolidation on the chain, chain-native merge and simulate; delete the v0.7.0 engine ([#1065](https://github.com/fulcrumgenomics/fgumi/pull/1065))
  - fgumi-sort no longer provides RunMergeProgress, RunMergeSpec, RunMergerDyn or new_run_merger: run consolidation is a chain-native tail of the sort (ConsolidateRuns, WriteConsolidatedRun). SpillWrite takes its limit and its consolidation registry in one with_consolidation(limit, registry) call (with_max_temp_files is gone). fgumi-pipeline-core's Step::phase_cap, cap_label and bound_caps are replaced by the single Step::step_cap hook returning a StepCapRef. SpillKeyKind now lives in spill_block.rs and still resolves as fgumi_sort::SpillKeyKind.  * feat(merge)!: chain-native k-way merge over the spill planner  `fgumi merge` now runs on the sort's phase 2. AnnounceMergeInputs opens each input BAM as a body-keyed merge slot: its BGZF stream read from byte 0 through the spill read planner, its decompressed header skipped, its records keyed from their bodies. A regular BGZF file is read positionally; a pipe, FIFO, process substitution, SAM or plain-gzip input is read once, in order, through a SequentialSource (one read in flight per slot), normalized to BGZF as every other input reader does. SortMerge merges the slots with an input-order check (the unsorted-input error names the input and record) and a per-input record rewrite that renames conflicting RG/PG ids before the key is extracted, as the command did before. Each body-keyed record is held to the BAM layout (the 32-byte core and the variable-length fields it declares) before a key is extracted, so a malformed input record is an error naming the input and the record, not a panic. A regular file is classified (stat, then a full format prefix) by the same open_seekable_bgzf that the sort's native input path now uses, and is opened once. The merge builds its runtime through

<!-- generated by git-cliff -->

## [0.7.0] - 2026-08-24

### Bug Fixes

- Clip overlapping reads by query distance, not reference distance ([#759](https://github.com/fulcrumgenomics/fgumi/pull/759))
- Clip past-mate reads by query distance, not reference distance ([#760](https://github.com/fulcrumgenomics/fgumi/pull/760)) ([#840](https://github.com/fulcrumgenomics/fgumi/pull/840))
- Capture overlapping selected aux tags independently ([#851](https://github.com/fulcrumgenomics/fgumi/pull/851))
- Trim read-through on dovetail FR pairs in the MC-tag path ([#853](https://github.com/fulcrumgenomics/fgumi/pull/853))
- Clip dovetail FR overlaps and make the TLEN FR check crate-internal ([#857](https://github.com/fulcrumgenomics/fgumi/pull/857))

### Features

- Add retag command to rewrite SAM tags (copy/move/delete) ([#824](https://github.com/fulcrumgenomics/fgumi/pull/824))

### Performance

- Skip the record-read zero-fill via a spare-capacity read ([#786](https://github.com/fulcrumgenomics/fgumi/pull/786)) ([#797](https://github.com/fulcrumgenomics/fgumi/pull/797))
- [**breaking**] Cut the Phase 1 ingest thread's per-record cost ([#829](https://github.com/fulcrumgenomics/fgumi/pull/829))

### Refactor

- Remove dead SamRecordClipper, port its tests to RawRecordClipper ([#854](https://github.com/fulcrumgenomics/fgumi/pull/854))

<!-- generated by git-cliff -->

## [0.6.0] - 2026-08-14

### Bug Fixes

- [**breaking**] Make consensus read downsampling deterministic ([#727](https://github.com/fulcrumgenomics/fgumi/pull/727))
- [**breaking**] Report per-reason filtered template counts ([#740](https://github.com/fulcrumgenomics/fgumi/pull/740))

### Documentation

- Name the `tc` tag in comments that still say `pa` ([#695](https://github.com/fulcrumgenomics/fgumi/pull/695))

<!-- generated by git-cliff -->

## [0.5.0] - 2026-07-28

### Bug Fixes

- IUPAC-aware, case-preserving complement via shared 256-byte LUT ([#491](https://github.com/fulcrumgenomics/fgumi/pull/491))
- Symmetric per-pair FR classification + NotPrimaryFrPair reject metric (CODEC-01, R2-CODEC-01) ([#505](https://github.com/fulcrumgenomics/fgumi/pull/505))
- Place secondary/supplementary reads at exact template coordinate via tc ([#529](https://github.com/fulcrumgenomics/fgumi/pull/529))
- Soft-only overlap-clip boundary, MC-independent codec clip, fgbio-faithful quality masking ([#533](https://github.com/fulcrumgenomics/fgumi/pull/533))
- Recompute the BAM bin field after raw POS/CIGAR mutations (clip, zipper) ([#591](https://github.com/fulcrumgenomics/fgumi/pull/591))
- Error on an over-long consensus read name instead of panicking ([#611](https://github.com/fulcrumgenomics/fgumi/pull/611))
- Stop MC CIGAR parsing from panicking and wrapping ([#640](https://github.com/fulcrumgenomics/fgumi/pull/640))

### Documentation

- Fix broken intra-doc links and gate rustdoc in CI ([#574](https://github.com/fulcrumgenomics/fgumi/pull/574))

### Miscellaneous Tasks

- [**breaking**] Honest MSRV in lockstep with the toolchain + let-chain adoption ([#575](https://github.com/fulcrumgenomics/fgumi/pull/575))

### Performance

- Stream consensus-read extraction via multi-interval query ([#584](https://github.com/fulcrumgenomics/fgumi/pull/584))
- Narrow radix passes, reuse the stored queryname NUL, and borrow record bytes on ingest ([#606](https://github.com/fulcrumgenomics/fgumi/pull/606))

### Testing

- Pin the aux-tag walker against every BAM type code ([#618](https://github.com/fulcrumgenomics/fgumi/pull/618))

<!-- generated by git-cliff -->

## [0.4.0] - 2026-06-20

### Bug Fixes

- Clamp consensus depth at i16::MAX instead of wrapping u16 ([#448](https://github.com/fulcrumgenomics/fgumi/pull/448))

<!-- generated by git-cliff -->

## [0.3.1] - 2026-06-17

<!-- generated by git-cliff -->

## [0.3.0] - 2026-06-10

### Performance

- Cache UMI tag position in DecodedRecord to avoid duplicate aux scan ([#343](https://github.com/fulcrumgenomics/fgumi/pull/343))
- Single-pass aux scan captures UMI position ([#334](https://github.com/fulcrumgenomics/fgumi/pull/334)) ([#351](https://github.com/fulcrumgenomics/fgumi/pull/351))

### Refactor

- Validate and consolidate SAM tag identifiers via SamTag ([#316](https://github.com/fulcrumgenomics/fgumi/pull/316))

<!-- generated by git-cliff -->

## [0.2.0] - 2026-04-22

### Bug Fixes

- [**breaking**] Rename sort-key tag from pa to tc to avoid bwa-mem pa:f collision ([#270](https://github.com/fulcrumgenomics/fgumi/pull/270))

### Features

- Add EM-Seq methylation-aware consensus calling ([#168](https://github.com/fulcrumgenomics/fgumi/pull/168))
- Add EM-Seq methylation filters and performance improvements ([#169](https://github.com/fulcrumgenomics/fgumi/pull/169))
- Add --restore-unconverted-bases flag for EM-seq ([#170](https://github.com/fulcrumgenomics/fgumi/pull/170))
- Unified view/editor API + close #272 gaps ([#278](https://github.com/fulcrumgenomics/fgumi/pull/278))
- Additive API surface ([#288](https://github.com/fulcrumgenomics/fgumi/pull/288))
- Raw-byte record_utils + RawRecordClipper ([#289](https://github.com/fulcrumgenomics/fgumi/pull/289))

### Performance

- Follow-up speedups + SIMD nibble2base ([#282](https://github.com/fulcrumgenomics/fgumi/pull/282))

### Refactor

- Migrate fgumi to new raw-bam view/editor API ([#279](https://github.com/fulcrumgenomics/fgumi/pull/279))
- [**breaking**] Narrow re-exports + partial free-fn demotion ([#280](https://github.com/fulcrumgenomics/fgumi/pull/280))
- Migrate commands, storage, and pipeline to raw-byte records ([#292](https://github.com/fulcrumgenomics/fgumi/pull/292))
- [**breaking**] Delete vendored bam_codec; migrate simulate; propagate all remaining 48-commit work ([#296](https://github.com/fulcrumgenomics/fgumi/pull/296))

### Testing

- Benchmarks + proptests + edge cases ([#281](https://github.com/fulcrumgenomics/fgumi/pull/281))

<!-- generated by git-cliff -->

## [0.1.3] - 2026-04-11

### Bug Fixes

- Use minimal unsigned BAM integer types for non-negative tag values ([#213](https://github.com/fulcrumgenomics/fgumi/pull/213))

### Performance

- Optimize sort pipeline with LoserTree merge, EMBEDDED_IN_RECORD, and queryname specifiers ([#217](https://github.com/fulcrumgenomics/fgumi/pull/217))
- Eliminate RecordBuf re-encode bottleneck with raw-byte merge ([#228](https://github.com/fulcrumgenomics/fgumi/pull/228))

### Refactor

- Replace all unwrap() calls in crates/ with expect() ([#225](https://github.com/fulcrumgenomics/fgumi/pull/225))

<!-- generated by git-cliff -->

## [0.1.2] - 2026-03-06

### Bug Fixes

- Expand ci-fmt and ci-lint to all workspace crates ([#162](https://github.com/fulcrumgenomics/fgumi/pull/162))

### Documentation

- Add noodles PR links to vendored/raw-record comments ([#159](https://github.com/fulcrumgenomics/fgumi/pull/159))

### Miscellaneous Tasks

- Lockstep workspace versions and fix publish workflow ([#132](https://github.com/fulcrumgenomics/fgumi/pull/132))
- Bump noodles in the all-cargo-deps group ([#131](https://github.com/fulcrumgenomics/fgumi/pull/131))

### Refactor

- Deduplicate aux iteration, use field accessors, consolidate decode tables ([#135](https://github.com/fulcrumgenomics/fgumi/pull/135))
- Extract shared aux traversal and CIGAR op helpers ([#144](https://github.com/fulcrumgenomics/fgumi/pull/144))
- Remove dead TemplateCoordinateKey and compare_template_coordinate_raw ([#161](https://github.com/fulcrumgenomics/fgumi/pull/161))

<!-- generated by git-cliff -->

## [0.1.1] - 2026-02-27

### Miscellaneous Tasks

- Bump the all-cargo-deps group with 6 updates ([#120](https://github.com/fulcrumgenomics/fgumi/pull/120))

### Refactor

- Move RawRecord/RawBamReader to fgumi-raw-bam crate ([#124](https://github.com/fulcrumgenomics/fgumi/pull/124))

<!-- generated by git-cliff -->

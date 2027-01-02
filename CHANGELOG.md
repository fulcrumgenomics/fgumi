# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

## [0.10.0] - 2027-01-02

### Bug Fixes

- Key tc-tagged secondary and supplementary reads with their primaries ([#1091](https://github.com/fulcrumgenomics/fgumi/pull/1091))
- Key one-primary templates' tc-tagged reads with their primary ([#1092](https://github.com/fulcrumgenomics/fgumi/pull/1092))
- Determine FR pair orientation from both records' alignments ([#1104](https://github.com/fulcrumgenomics/fgumi/pull/1104))
- Fully clip the reverse read when overlapping reads share a 5' end ([#1106](https://github.com/fulcrumgenomics/fgumi/pull/1106))
- Accept a bwa-mem3 --meth-only index under --methylation-mode em-seq ([#1122](https://github.com/fulcrumgenomics/fgumi/pull/1122))
- Never block the align stage indefinitely on a full in-flight budget ([#1138](https://github.com/fulcrumgenomics/fgumi/pull/1138))
- Report the aligner-output error, not the broken pipe it causes ([#1143](https://github.com/fulcrumgenomics/fgumi/pull/1143))
- Send each batch's pairing token before writing it to the aligner ([#1144](https://github.com/fulcrumgenomics/fgumi/pull/1144))
- [**breaking**] Filter by duplex-supported consensus bases ([#1147](https://github.com/fulcrumgenomics/fgumi/pull/1147))
  - in the default overlap mode, --min-duplex-length now counts positions called by both single-strand consensuses instead of the length of the aligned reference intersection. Pairs whose soft-clipped bases are called by both strands can now pass a higher threshold, while pairs with single-strand no-calls can now fail it. Phase and consensus-length checks now run before this threshold, so some rejections move from raw_reads_rejected_for_r1_r2_overlap_too_short to the indel-error or clip-overlap-failed rows in --stats. --legacy-overlap-window keeps the previous behavior.
- Kill the aligner's process group on teardown ([#1140](https://github.com/fulcrumgenomics/fgumi/pull/1140))
- [**breaking**] Compare library before cell barcode in template-coordinate order ([#1149](https://github.com/fulcrumgenomics/fgumi/pull/1149))
  - Template-coordinate sort order changed for input carrying both cell barcodes and multiple libraries at the same position, which now sorts by library before cell barcode (matching samtools). Such BAMs sorted by an earlier fgumi must be re-sorted before fgumi merge or --verify. Under auto key types, multi-library input whose first record has no MI no longer keeps the MI lane, so a later record with an MI fails the sort; pass --key-types mi for such input. The --key-types library token no longer keeps a lane. The fgumi-sort crate drops DroppedLaneViolation::Library and LibraryLookup::distinct_header_ordinals, select_template_variant no longer takes a header_library_varies argument, and the fgumi-raw-bam TemplateAuxTags mi field is now an Option.
- Bound the stderr-relay join after the aligner exits ([#1146](https://github.com/fulcrumgenomics/fgumi/pull/1146))
- Clean up and stop the aligner when fgumi is interrupted ([#1150](https://github.com/fulcrumgenomics/fgumi/pull/1150))
- Poll for the aligner's exit instead of waiting in finalize ([#1155](https://github.com/fulcrumgenomics/fgumi/pull/1155))
- Warn when UMIs are too long to error-correct ([#1156](https://github.com/fulcrumgenomics/fgumi/pull/1156))
- Never compare UMIs across dash layouts in edit and adjacency grouping ([#1160](https://github.com/fulcrumgenomics/fgumi/pull/1160))
- Upgrade serde_json to 1.0.157 ([#1179](https://github.com/fulcrumgenomics/fgumi/pull/1179))
- Remove unsound, unused radix_sort_coordinate_adaptive ([#1187](https://github.com/fulcrumgenomics/fgumi/pull/1187))
- Prevent ordered-output stalls under backpressure ([#1184](https://github.com/fulcrumgenomics/fgumi/pull/1184))
- Initialise the radix scratch buffers ([#1207](https://github.com/fulcrumgenomics/fgumi/pull/1207))
- Keep the .bai when an indexed BAM cannot be created ([#1196](https://github.com/fulcrumgenomics/fgumi/pull/1196))
- Refresh template coordinates after clipping primaries ([#1218](https://github.com/fulcrumgenomics/fgumi/pull/1218))
- Refuse an unindexable --write-index before creating temp dirs ([#1197](https://github.com/fulcrumgenomics/fgumi/pull/1197))
- [**breaking**] Key template-coordinate order on headers with more than 65,535 references ([#1220](https://github.com/fulcrumgenomics/fgumi/pull/1220))
  - Template-coordinate BAMs whose header has more than 65,535 reference sequences, sorted by an earlier fgumi, were misordered and must be re-sorted before fgumi merge or --verify. On such headers every --key-types setting keeps the cell-barcode lane. In the fgumi-sort crate, TemplateKey::new, TemplateKey::unmapped, extract_template_key_inline and select_template_variant take a new TidLayout argument, built from the header with TidLayout::for_header.
- Explain a pair that the aligner wrote as two unpaired reads ([#1170](https://github.com/fulcrumgenomics/fgumi/pull/1170))
- Write dedup output in template-coordinate order and group an unmapped read at its mapped mate ([#1227](https://github.com/fulcrumgenomics/fgumi/pull/1227))
- Call molecules with half-mapped pairs from their mapped reads ([#1171](https://github.com/fulcrumgenomics/fgumi/pull/1171))
- Group mapped reads without a CIGAR at their alignment start ([#1228](https://github.com/fulcrumgenomics/fgumi/pull/1228))
- Keep output in template-coordinate order when a position group mixes sort keys ([#1229](https://github.com/fulcrumgenomics/fgumi/pull/1229))
- Call each end from the strands left after filtering, without swapping R1 and R2 ([#1221](https://github.com/fulcrumgenomics/fgumi/pull/1221))
- Keep a cell's templates in one group when barcodes interleave ([#1246](https://github.com/fulcrumgenomics/fgumi/pull/1246))
- Share descriptor budgets with trailing realignment sorts ([#1201](https://github.com/fulcrumgenomics/fgumi/pull/1201))
- Return errors for invalid CIGAR operations in mate tags ([#1215](https://github.com/fulcrumgenomics/fgumi/pull/1215))
- Reject fully unmapped reads without holding them all in memory ([#1251](https://github.com/fulcrumgenomics/fgumi/pull/1251))
- [**breaking**] Ignore hard clips in molecular 5' coordinates ([#1202](https://github.com/fulcrumgenomics/fgumi/pull/1202))
  - Hard clips no longer count toward 5' coordinates, so template-coordinate order, families, duplicate calls and paired-UMI orientation can change for hard-clipped input. Re-sort template-coordinate files written by an earlier release before running `group` or `dedup`. If their records carry `tc` tags from an earlier `zipper`, rerun `zipper` and then sort, because `dedup` can otherwise drop secondary and supplementary records and nothing detects it. `dedup --no-umi` no longer uses the same endpoints as Picard `MarkDuplicates` when primary alignments are hard-clipped.
- Document every unsafe block and enforce SAFETY comments ([#1189](https://github.com/fulcrumgenomics/fgumi/pull/1189))
- [**breaking**] Reconcile headers the same way as sort ([#1260](https://github.com/fulcrumgenomics/fgumi/pull/1260))
  - `fgumi merge` now combines @PG records that differ only in their command line (`CL`), keeping the first, unless they ran different fgumi or samtools subcommands, instead of writing later ones under a new ID and rewriting read tags. It also rejects inputs whose reference sequences have the same names but different lengths.
- Report a corrupt BGZF block size in a streamed BAM instead of panicking ([#1265](https://github.com/fulcrumgenomics/fgumi/pull/1265))
- Name --sort::max-memory in messages about sort memory ([#1266](https://github.com/fulcrumgenomics/fgumi/pull/1266))
- Trim half-mapped reads at their pairs' fragment end and prefer full pairs in alignment ties ([#1268](https://github.com/fulcrumgenomics/fgumi/pull/1268))

### Documentation

- Fix extract --inputs examples and adjacency count-rule wording ([#1137](https://github.com/fulcrumgenomics/fgumi/pull/1137))
- Note adjacency's fgbio count rule and fix runall extract flag names ([#1145](https://github.com/fulcrumgenomics/fgumi/pull/1145))
- Say how to size --read-buffer ([#1158](https://github.com/fulcrumgenomics/fgumi/pull/1158))
- Move CLAUDE.md detail next to the code it describes ([#1186](https://github.com/fulcrumgenomics/fgumi/pull/1186))
- Remove incomplete-link warnings from the generated guide ([#1216](https://github.com/fulcrumgenomics/fgumi/pull/1216))

### Features

- Keep reading piped input while a run is sealed (--read-buffer) ([#1096](https://github.com/fulcrumgenomics/fgumi/pull/1096))
- Add --keep-aligner-qc-fail to keep an aligner-set QC-fail flag ([#1123](https://github.com/fulcrumgenomics/fgumi/pull/1123))
- Add --include-invalid-umis to pass through templates with unusable UMIs ([#1124](https://github.com/fulcrumgenomics/fgumi/pull/1124))
- [**breaking**] Link bwa-mem3 v0.18.0 and follow its genomic EM-seq scoring ([#1127](https://github.com/fulcrumgenomics/fgumi/pull/1127))
  - With --methylation-mode em-seq, the bwa-mem3 and bwa-mem3-inproc presets align with genomic scoring (-B 4) instead of collapsed (-B 2), whatever the bwa-mem3 version, which changes AS, MAPQ, NM and some placements; realign rescores promoted hits accordingly, and reads a bare --meth in an --aligner::command as genomic. Pass `--aligner::command` with `bwa-mem3 mem --meth --meth-scoring collapsed ...` to keep the previous scoring.
- [**breaking**] Add opt-in CRAM input and output ([#1121](https://github.com/fulcrumgenomics/fgumi/pull/1121))
  - Outputs named *.cram now require a build with --features cram instead of silently containing BAM. CRAM input older than version 2.1 is refused because truncation cannot be detected reliably.
- [**breaking**] Align TAPS reads with bwa-mem3 --meth=taps ([#1126](https://github.com/fulcrumgenomics/fgumi/pull/1126))
  - With --methylation-mode taps, the bwa-mem3 and bwa-mem3-inproc presets of runall and realign align with bwa-mem3 mem --meth=taps instead of plain bwa-mem3 mem (the presets pass --meth=taps --meth-scoring neutral), which changes alignments (and the aligner emits XR, XG and XM tags), and they now require the index built by bwa-mem3 index --meth beside the reference. Build it once with that command, or use --aligner::command to keep plain alignment. A subprocess aligner command that passes --meth and whose bwa-mem3 @PG reports a release before 0.8.0 now fails instead of writing NM (and realign scores) that count conversions as mismatches.
- Add unaligned SAM output for SAM-input aligners ([#1139](https://github.com/fulcrumgenomics/fgumi/pull/1139))
- Add a dedup stage ([#1141](https://github.com/fulcrumgenomics/fgumi/pull/1141))
- Add a star aligner preset ([#1142](https://github.com/fulcrumgenomics/fgumi/pull/1142))
- [**breaking**] Add --group::output to write the grouped BAM as an intermediate output ([#1183](https://github.com/fulcrumgenomics/fgumi/pull/1183))
  - fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform is now Arc<dyn Fn(Header) -> io::Result<Header> + Send + Sync> (was Box).  * feat(runall): add --group::output to write the grouped BAM as an intermediate output  * test(runall): cover --group::output identity, compression, CRAM and chain shape
- Add --consensus::output to write the unfiltered consensus BAM as an intermediate output ([#1185](https://github.com/fulcrumgenomics/fgumi/pull/1185))
- Add --explain to print the equivalent standalone commands ([#1188](https://github.com/fulcrumgenomics/fgumi/pull/1188))
- Build the inline BAI on deferred-creation and pending-header BAM sinks ([#1195](https://github.com/fulcrumgenomics/fgumi/pull/1195))
- [**breaking**] Draw simplex-metrics and duplex-metrics QC plots without R ([#1193](https://github.com/fulcrumgenomics/fgumi/pull/1193))
  - The library functions `is_r_available`, `is_r_pdf_reproducible` and `execute_r_script` are removed from `commands::shared_metrics`; the commands no longer need R, ggplot2 or scales. `SimplexMetricsOptions` and `DuplexMetricsOptions` gain a public `description` field, so code that builds them with a struct literal must set it (`None` keeps the default titles).  * feat(metrics): write the QC PDF from simplex-metrics and duplex-metrics --threads  The parallel `--threads` path now writes `<prefix>.simplex_qc.pdf` / `<prefix>.duplex_qc.pdf` and honours `--description`, byte-identical to the serial path, instead of writing only the metrics TSVs. Inline `--metrics` on the consensus commands still writes the TSVs alone.  `SimplexMetricsOptions` and `DuplexMetricsOptions` gain a `description` field.  * fix(metrics): end the axis break search on near-constant data and drop stale QC PDFs  Axis breaks treat a span within rounding of zero as one value, as `scales::zero_range` does, and count break candidates with an integer, so near-constant values far from zero no longer loop forever. A failed QC PDF no longer leaves a partial file or one from an earlier run beside the new metrics files. The help text and guide no longer call the PDF optional.  * fix(metrics): keep QC PDFs drawable on large inputs and label the colourbar in whole counts  A sample with about a million distinct UMIs, or a family of about two million reads, put more than a million elements on one page, past the renderer's limit, so the whole PDF was lost. The UMI page now draws each distinct (raw, unique) point once, and the log2 family-size pages keep at most about 1000 minor gridlines, dropping only lines under a pixel apart.  The AB/BA heatmap colourbar no longer labels counts that cannot exist (2.83, 22.6): only whole powers of 8 are labelled when the range holds one, and a narrower range shows counts to two significant digits. A heatmap of one count is drawn in the midpoint colour, as scales::rescale_mid does, and since its colourbar would have no range to label, that count is shown as one labelled swatch in its place. A page title prints a --description containing `$` as typed, and one with control characters no longer fails the PDF. A heatmap whose families all lie past its grid is left out with a warning.  The PDF is drawn once, inside the shared simplex/duplex metrics writers, for the serial and --threads paths alike, from the metrics the TSVs were written from; its path lives with the other derived file names, and the default "Sample" title in one constant. The plotting call is gated on the consensus feature, as the plotting module is. The docs now say the PDF is not fatal and that inline --metrics writes none.  An output (a TSV or the PDF) that is the input BAM or the --intervals file, by hard link or symlink, is refused before anything is read, both by the commands and by chain validation for a direct Stage::Metrics caller. <prefix>.duplex_umi_counts.txt is checked only with --duplex-umi-counts, the only time it is written.
- Add a coordinate-sorted, indexed grouped side output ([#1200](https://github.com/fulcrumgenomics/fgumi/pull/1200))
- [**breaking**] Accept repeated -i/--input to sort several inputs together ([#1219](https://github.com/fulcrumgenomics/fgumi/pull/1219))
  - `fgumi::commands::sort::Sort::input` is now `Vec<PathBuf>` (was `PathBuf`), `fgumi::commands::runall::RunAll::input` is now `Vec<PathBuf>` (was `Option<PathBuf>`), and the public enums `SourceSpec` and `InputSource` gain a variant.
- Write QC PDFs from inline consensus --metrics ([#1194](https://github.com/fulcrumgenomics/fgumi/pull/1194))
- [**breaking**] Stamp half-mapped templates and cross-contig pairs to sort first on their contig ([#1208](https://github.com/fulcrumgenomics/fgumi/pull/1208))
  - zipper now stamps by default and its output sorts differently; pass --no-half-mapped-join for the previous output. fgumi 0.9.0 and earlier misread the new tc forms: their sort misplaces the secondary and supplementary records of a stamped template and their dedup drops them, so process stamped files with this version or later, or pass --no-half-mapped-join. The fgumi-sort and fgumi-raw-bam library APIs change as well: TemplateKey::new and extract_template_key_inline take a TidLayout (TidLayout::for_refs of the header's reference count), and TemplateCoordinateTag has a private form marker, so it is built with its constructors (from_values, from_primaries, one_primary_first, cross_first) rather than a struct literal.
- [**breaking**] Join half-mapped templates to the molecule they copy by default ([#1209](https://github.com/fulcrumgenomics/fgumi/pull/1209))
  - `group` and `dedup` stop with an error on an unmapped read whose mate is mapped but which has no MC tag, where they used to group the template or drop the read. Run `fgumi zipper` to add MC tags, then `fgumi sort --order template-coordinate`.  * feat(metrics): add grouping metrics with half-mapped join counts  Add UmiGroupingHalfMappedMetrics: fgbio's five grouping columns followed by counts of the half-mapped templates a join saw, joined at the lower or upper end, left ambiguous, matched to nothing, or found late, and how many of the joins were to a molecule across contigs. Add a fixed-order word form of TemplateFilterCounts so the counts can be stored outside memory.  * feat(group)!: join half-mapped templates to the molecule they copy by default  By default, group holds each contig's half-mapped templates (stamped first by zipper, its default) and gives each the MI of the molecule it copies, writing it inside that molecule with the molecule's tc. One that copies nothing, or is as close to two molecules, is written at the end of its contig with the one-primary tc.  Which molecule a half-mapped template copies is decided in one place, EndCopies, by the rule --strategy applies to full pairs: a UMI at an end links the closest UMI of the pairs there, within --edits and, under adjacency and paired, by the assigner's count test (now
- [**breaking**] Mark half-mapped copies of a mapped pair by default ([#1210](https://github.com/fulcrumgenomics/fgumi/pull/1210))
  - fgumi dedup now marks half-mapped copies of a mapped pair as duplicates by default on input stamped by fgumi zipper, at either end of a pair whose reads map to two contigs, which changes its output and metrics. Input that is not stamped is deduplicated as before, with a warning, until it is run through fgumi zipper and fgumi sort again. Pass --no-half-mapped-join (in runall, the dedup stage's option of that name) to keep the previous output.  * docs: describe marking half-mapped copies in dedup  Say in the guide how dedup marks half-mapped copies of a mapped pair, how that differs from what group joins, what dedup on group's output marks, why to merge files before deduplicating them, and what the join keeps in memory.

### Miscellaneous Tasks

- Bump the all-actions group across 1 directory with 2 updates ([#1025](https://github.com/fulcrumgenomics/fgumi/pull/1025))
- Raise MSRV to 1.95 and bump parking_lot to 0.13 and sysinfo to 0.40 ([#1114](https://github.com/fulcrumgenomics/fgumi/pull/1114))
- Bump taiki-e/install-action ([#1128](https://github.com/fulcrumgenomics/fgumi/pull/1128))
- Open nightly bwa-mem3-rs updates with matching aligner pins ([#1120](https://github.com/fulcrumgenomics/fgumi/pull/1120))
- Pin sccache to v0.19.0 and build uncached if its server cannot start ([#1135](https://github.com/fulcrumgenomics/fgumi/pull/1135))
- Raise the test job's time limit to 30 minutes ([#1240](https://github.com/fulcrumgenomics/fgumi/pull/1240))
- Stop merge queue runs from saving to the compilation cache ([#1247](https://github.com/fulcrumgenomics/fgumi/pull/1247))
- Run the full test suite once per feature set ([#1277](https://github.com/fulcrumgenomics/fgumi/pull/1277))
- Lightly optimize the heavy crates in the test job ([#1243](https://github.com/fulcrumgenomics/fgumi/pull/1243))
- Restore the test job's compilation cache as one archive ([#1250](https://github.com/fulcrumgenomics/fgumi/pull/1250))

### Performance

- Time default pipeline stats on a coarse clock ([#1095](https://github.com/fulcrumgenomics/fgumi/pull/1095))
- Cut serial work in a spilled coordinate sort's final merge ([#1094](https://github.com/fulcrumgenomics/fgumi/pull/1094))
- Run the in-memory parallel gather on the pipeline pool, not a private thread pool ([#1098](https://github.com/fulcrumgenomics/fgumi/pull/1098))
- Merge spilled coordinate and template-coordinate sorts by key range in parallel ([#1099](https://github.com/fulcrumgenomics/fgumi/pull/1099))
- Cap CRAM record parsing with the sort's phase-1 counter ([#1134](https://github.com/fulcrumgenomics/fgumi/pull/1134))
- Find edit and adjacency neighbours by enumeration for large position groups ([#1166](https://github.com/fulcrumgenomics/fgumi/pull/1166))
- [**breaking**] Run large k>=2 neighbour discovery on a shared thread pool ([#1167](https://github.com/fulcrumgenomics/fgumi/pull/1167))
  - the fgumi-umi assigners no longer take a thread count. The constructor AdjacencyUmiAssigner::new and the factory Strategy::new_assigner_full drop the argument; the constructor PairedUmiAssigner::new_with_threads becomes new_with_index_threshold without it; and the removed factory Strategy::new_assigner_with_threads has no direct equivalent. To share threads, build one AssignerPool::new(n) per run and pass it to the factory Strategy::new_assigner_with_pool, or attach it with .with_pool(pool) to a SimpleErrorUmiAssigner or AdjacencyUmiAssigner. The pool parallelises only large neighbour-hash edge discovery at two or more mismatches; the threaded adjacency scan and the paired assigner's private pool have no replacement, and that work now runs on the calling thread. Output is identical at every thread count, so in fgumi group and dedup, flagged --strategy edit, adjacency and identity runs at --threads > 1 now get the sequential MI numbering, which can differ from earlier releases.  * perf(umi): choose neighbour-hash for adjacency at k>=2 by the scan's pair count  Adjacency at two or more mismatches now compares the pairs its count-gated scan would visit (scan_pairs, computed from the position's counts) with neighbour-hash's U * N probes: neighbour-hash is chosen when 5 * N * U < P and the existing k>=2 density guard holds, shared with Edit through MultiMismatchCost. k=1 never computes the pair count.  Fit on the adjacency k=2 rows of EC2 c6a.8xlarge runs 1 to 3, with P from the bench's new FGUMI_BENCH_PAIRS mode: L12 rows where neighbour-hash lost by more than 8% have P / (N * U) <= 4.33, and the wins to take (L12 7,268 distinct, singleton-heavy 5,540, the run 2 deep pool at 8,361 to 11,185) have >= 5.79, so ADJ_NH_PAIR_COST = 5 (no power of two fits). With the density guard no losing row is admitted and 13 of 14 winning rows are; the guard keeps every L8 k=2 row above 3,237 distinct (1.14 to 3.04x slower) off neighbour-hash, forgoing one L8 win (38,134 distinct, 0.83x). The run 2 deep row at 4,101 distinct is admitted at 1.07x, within noise. k=3 adjacency is unmeasured.  * perf(umi): run large k>=2 neighbour-hash discovery on a shared pool  * perf(group): build one assigner pool per run and route only paired through the parallel flags  `group` and `dedup` now build one `--threads`-sized `AssignerPool` per stage and hand it to every batch's assigner via `new_assigner_with_pool`, so large k>=2 neighbour-hash discovery shares a single lazily built pool.  `--allow-unmapped` and `--parallel-group-min-templates` now select the parallel assigner for `--strategy paired` only; `should_use_parallel` returns false for every other strategy and `create_umi_assigner`'s parallel arm is `ParallelPairedAssigner` alone. Paired behaviour is unchanged.  Flagged `-s edit` and `-s adjacency` runs at `--threads > 1` now get the sequential MI numbering; the partitions are unchanged. For edit, adjacency and identity, `--parallel-group-min-templates` no longer changes the assigner, and setting it logs a warning; `--allow-unmapped` still controls unmapped filtering. A new test confirms that `ParallelIdentityAssigner` already hands out the same molecule ids as the sequential identity assigner (plain, dashed, mixed-case and invalid UMIs), so flagged identity runs keep their MI numbering.  * test(umi): bench the shared-pool discovery arms  * perf(umi): number edit components by index rather than by string  When the edit assigner rebuilds a large group by neighbour-hash or the N-gram index, the post-discovery work ran serially on strings: it cloned every distinct UMI into a per-component BTreeSet, sorted the sets by their smallest string, and looked each input up in a String-keyed map. On large groups at --edits 2 this serial tail left the discovery pool idle.  The rebuild now yields a union-find root per distinct index, ranks the distinct UMIs once by string (sorting on an inline 8-byte prefix, falling back to the whole string on ties), numbers each component from next_id() at its smallest member, and maps each input position to its id through the distinct index recorded when the UMI was first seen. The ids and their order are unchanged; the incremental set-merge path is untouched. A new test pins the rebuilt ids to the merge path's, with invalid and mixed-case UMIs.  Bound retained adjacency neighbour lists across concurrent positions sharing one AssignerPool. A non-blocking lease admits one retained-list position and stays with its lists through the graph walk; contenders use complete on-demand lookups. Cap-trip and failed-build fallbacks return admission. Document the aggregate 2^24-entry cap, conservative 512 MiB capacity bound on 64-bit targets, per-position headers, and separate working allocations. Concurrent live-list and exact-ID parity tests cover admission and refunds.  Make shared-pool concurrency tests unwind-safe on worker startup and discovery failures while preserving concurrent execution and live-list admission checks.
- [**breaking**] Thread every UMI strategy on the shared pool and delete the parallel assigners ([#1168](https://github.com/fulcrumgenomics/fgumi/pull/1168))
  - the group option parallel-group-min-templates is still accepted but is ignored, with a warning logged once per run. The allow-unmapped option no longer selects a UMI assigner; it controls unmapped-read filtering and allows query-grouped input that is rejected without it. Runs with --strategy paired at --threads above 1 that used either option now get the MI numbering of a --threads 1 run, which can differ from earlier releases.  * test(umi): port the parallel-assigner tests to the unified assigners  Port the parallel assigners' tests to the sequential assigners with a shared pool. Each former parallel-vs-sequential scenario now requires neighbour-hash forced onto a 2-thread pool (and the production pooled builder) to give exactly the NeighbourHash::Never molecule ids, plus the fgbio paired oracle table and the dash-layout naive fgbio oracle where they apply. The dash_parity module moves to fgumi-umi, the paired parity proptests now re-run each pooled assigner, and the umi::assign_umis tests use Pooled assigners in place of the parallel ones. Tests of the parallel union-find and edge-discovery wrappers are not ported; those internals go with the parallel module.  * refactor(umi)!: delete the parallel UMI assigners  Every strategy now builds its sequential assigner on the run's shared pool through Strategy::new_assigner_with_pool, and the parallel assigners' tests were ported to fgumi-umi, so src/lib/umi/parallel_assigner.rs had no callers.  Also remove neighbour_hash::discover_edges_par, which only its own tests called; drop the unused no_umi argument from the --parallel-group-min-templates deprecation warning; and rewrite the umi_assigner_threshold bench around the sequential and pooled arms, adding pooled arms for the 9+9 prefixed paired sweep shape.
- Fit the shared-pool routing thresholds on EC2 ([#1169](https://github.com/fulcrumgenomics/fgumi/pull/1169))
- Send k>=2 discovery to pooled neighbour-hash when it is cheaper there ([#1173](https://github.com/fulcrumgenomics/fgumi/pull/1173))
- Rename clashing read groups and programs of several inputs in parallel ([#1239](https://github.com/fulcrumgenomics/fgumi/pull/1239))
- Parse several SAM inputs in parallel ([#1242](https://github.com/fulcrumgenomics/fgumi/pull/1242))
- Decode several CRAM inputs in parallel ([#1248](https://github.com/fulcrumgenomics/fgumi/pull/1248))

### Refactor

- Give --min-map-q a clap default in group and dedup ([#1125](https://github.com/fulcrumgenomics/fgumi/pull/1125))
- [**breaking**] Remove the deprecated --parallel-group-min-templates option ([#1174](https://github.com/fulcrumgenomics/fgumi/pull/1174))
  - `fgumi group --parallel-group-min-templates` and `fgumi runall --group::parallel-group-min-templates` are removed, so command lines that pass either now fail to parse; remove the option from them. In the library, the ParallelMinTemplates type and the parallel_group_min_templates fields of GroupReadsByUmi and GroupOptions are removed.
- Have a terminal sort wire its own output writer ([#1190](https://github.com/fulcrumgenomics/fgumi/pull/1190))

### Security

- Bump libz-sys to 1.1.33 for RUSTSEC-2026-0544 ([#1110](https://github.com/fulcrumgenomics/fgumi/pull/1110))

### Testing

- Wait for the input FIFO to be read before signalling during setup ([#1162](https://github.com/fulcrumgenomics/fgumi/pull/1162))
- Add assigner thread-sweep benches and a group assign-call census ([#1165](https://github.com/fulcrumgenomics/fgumi/pull/1165))
- Stop the kill test's sleeper from racing the SIGTERM trap ([#1192](https://github.com/fulcrumgenomics/fgumi/pull/1192))
- Give the failed-write test a pipe that is already closed ([#1238](https://github.com/fulcrumgenomics/fgumi/pull/1238))
- Stabilize I/O fixtures without increasing timeouts ([#1217](https://github.com/fulcrumgenomics/fgumi/pull/1217))
- Accept a signal notice printed just before fgumi exits ([#1283](https://github.com/fulcrumgenomics/fgumi/pull/1283))

### Build

- Bump read-structure to 0.3 ([#1111](https://github.com/fulcrumgenomics/fgumi/pull/1111))
- Bump noodles to 0.119 ([#1116](https://github.com/fulcrumgenomics/fgumi/pull/1116))
- Bump syn to 3 in fgumi-cli-macros ([#1113](https://github.com/fulcrumgenomics/fgumi/pull/1113))
- Bump fgoxide, itertools, rstest, statrs, lru and mach2 ([#1112](https://github.com/fulcrumgenomics/fgumi/pull/1112))

<!-- generated by git-cliff -->

## [0.9.0] - 2026-10-27

### Bug Fixes

- [**breaking**] Don't fail runs blocked on slow I/O, and expose --deadlock-timeout on every command ([#1075](https://github.com/fulcrumgenomics/fgumi/pull/1075))
  - In the library, `SchedulerOptions::deadlock_timeout` moves to `SchedulerOptions::deadlock.deadlock_timeout` (read it through `deadlock_timeout_secs()`), `SORT_CHAIN_DEADLOCK_TIMEOUT_SECS` is replaced by `DEFAULT_DEADLOCK_TIMEOUT_SECS`, and `MergeSpec` gains a required `deadlock_timeout_secs` field.
- Drain every pipe input so a coupled producer cannot deadlock the merge ([#1077](https://github.com/fulcrumgenomics/fgumi/pull/1077))
- Bump zstd to 0.14 to clear RUSTSEC-2026-0391/0398/0403 ([#1084](https://github.com/fulcrumgenomics/fgumi/pull/1084))
- Uppercase promoted MD, and keep proper pairs together ([#1083](https://github.com/fulcrumgenomics/fgumi/pull/1083))
- Write byte-identical QC plot PDFs across reruns ([#1078](https://github.com/fulcrumgenomics/fgumi/pull/1078))

### Documentation

- Document fgumi realign across the guides ([#1082](https://github.com/fulcrumgenomics/fgumi/pull/1082))

### Features

- Re-align consensus reads, keeping the primary inside the raw reads' window ([#1081](https://github.com/fulcrumgenomics/fgumi/pull/1081))

### Miscellaneous Tasks

- Smoke-test the bwa-mem3 build on AVX2 without AVX-512; document the cargo feature install ([#1079](https://github.com/fulcrumgenomics/fgumi/pull/1079))

<!-- generated by git-cliff -->

## [0.8.0] - 2026-10-18

### Bug Fixes

- Fall back to a name-only group key on an unreadable aux offset ([#880](https://github.com/fulcrumgenomics/fgumi/pull/880))
- Thread --max-memory into the pipeline queue budget ([#888](https://github.com/fulcrumgenomics/fgumi/pull/888))
- Resolve --max-temp-files once and bake it into the chain spec ([#891](https://github.com/fulcrumgenomics/fgumi/pull/891))
- Filter secondary/supplementary reads by flag, not UNKNOWN_REF ([#903](https://github.com/fulcrumgenomics/fgumi/pull/903))
- Group by molecule by default, add --per-strand opt-out ([#904](https://github.com/fulcrumgenomics/fgumi/pull/904)) ([#906](https://github.com/fulcrumgenomics/fgumi/pull/906))
- Restore chain-path diagnostic parity (dedup index-threshold banner, copy_umi unwired-flags warning, pair_fastq docstring) ([#914](https://github.com/fulcrumgenomics/fgumi/pull/914))
- Log the missing/wrong-length-UMI banner at error level on the chain path ([#912](https://github.com/fulcrumgenomics/fgumi/pull/912))
- Error on --min-corrected with empty input on the legacy paths (parity with the chain/fgbio) ([#919](https://github.com/fulcrumgenomics/fgumi/pull/919))
- Write --metrics only on success on the chain path (match clip/retag) ([#921](https://github.com/fulcrumgenomics/fgumi/pull/921))
- Consult the UMI-position cache by assigning UMI groups before clearing duplicate flags ([#918](https://github.com/fulcrumgenomics/fgumi/pull/918))
- Wire --methylation-mode/--ref into the fused filter stage ([#944](https://github.com/fulcrumgenomics/fgumi/pull/944))
- Restore the === Sort Phase Timing === per-phase diagnostic ([#945](https://github.com/fulcrumgenomics/fgumi/pull/945))
- Return an error instead of panicking on >65,535 libraries ([#956](https://github.com/fulcrumgenomics/fgumi/pull/956))
- Honor --check-crc/--no-check-crc on the BGZF FASTQ split decode ([#959](https://github.com/fulcrumgenomics/fgumi/pull/959))
- Replace deprecated wide swizzle_relaxed with shuffle ([#992](https://github.com/fulcrumgenomics/fgumi/pull/992))
- Honor --correct::rejects when correct is fused mid-chain ([#995](https://github.com/fulcrumgenomics/fgumi/pull/995))
- [**breaking**] Enforce --max-temp-files on the arena spill path ([#993](https://github.com/fulcrumgenomics/fgumi/pull/993))
  - fgumi-pipeline-io's SpillBlockEvent::Block gains a required key_kind field, and SpillWrite now emits SpillReady for its surviving runs at AllAnnounced (with slot_count set to their number) instead of as each run closes. RunMergerDyn::step takes a byte budget.
- Honor --extract::no-check-crc on BGZF FASTQ input ([#996](https://github.com/fulcrumgenomics/fgumi/pull/996))
- [**breaking**] Reject duplex/codec flags the callers never honor ([#997](https://github.com/fulcrumgenomics/fgumi/pull/997))
  - `fgumi duplex --min-consensus-base-quality`, `fgumi codec --min-consensus-base-quality`, `fgumi codec --trim` and their `runall` forms are removed. `ConsensusCallingOptions` loses `trim` and `min_consensus_base_quality` (now in `QualityTrimOptions` / `MinConsensusBaseQualityOptions`); `DuplexOptions` loses `min_consensus_base_quality`; `CodecOptions` and
- [**breaking**] Reject the zipper flags the chain never reads ([#998](https://github.com/fulcrumgenomics/fgumi/pull/998))
  - `fgumi runall --zipper::buffer` and
- [**breaking**] Enforce the shared consensus Phred bounds ([#1001](https://github.com/fulcrumgenomics/fgumi/pull/1001))
- Honor both async-reader flags on both FASTQ paths ([#1000](https://github.com/fulcrumgenomics/fgumi/pull/1000))
- [**breaking**] Reject --clipping-attribute, which extract never honors ([#1004](https://github.com/fulcrumgenomics/fgumi/pull/1004))
  - `fgumi extract --clipping-attribute` and `fgumi runall --extract::clipping-attribute` are removed. `ExtractRunallOptions` loses the public `clipping_attribute` field.
- Honor the --zipper:: merge rules on fused align chains ([#1005](https://github.com/fulcrumgenomics/fgumi/pull/1005))
- Leave no output files behind when a chain fails to build ([#1006](https://github.com/fulcrumgenomics/fgumi/pull/1006))
- Accept bwa's mid-pair -K split; emit BAM from the bwa-mem3 preset; keep mimalloc from purging ([#988](https://github.com/fulcrumgenomics/fgumi/pull/988))
- [**breaking**] Store reverse-strand reads in reference orientation ([#1008](https://github.com/fulcrumgenomics/fgumi/pull/1008))
  - for a given seed, simulate mapped-reads, grouped-reads and consensus-reads now write reverse-strand SEQ and QUAL in reference orientation, soft-clip read-through padding when the insert is shorter than the read (changing CIGAR, MC and bin for those records), and consensus-reads writes reverse-strand per-base arrays reversed.
- [**breaking**] Give each methylation consensus caller one SEQ convention and make filters, simulate and docs follow it ([#1010](https://github.com/fulcrumgenomics/fgumi/pull/1010))
  - methylation::query_to_ref_positions takes the CIGAR as aligned (with its clips) and no longer takes the simplified CIGAR.  * fix(consensus)!: emit observed bases from simplex methylation consensus  Simplex EM-seq/TAPs consensus rewrote converted bases in the source reads (T->C / A->G at reference cytosines) before calling, so the emitted SEQ reported every site as unconverted. SEQ-based methylation callers and bisulfite-aware aligners read methylation from SEQ and saw every cytosine as methylated. The rewrite also hid real disagreements: all reads of a single-strand family copy one converted strand, so a C/T split is an error (or a UMI collision) and must lower quality like any other.  Consensus is now always called on the observed bases, and simplex emits them as they are, with the evidence in cu/ct. MM/ML are no longer emitted for simplex: MM can only describe bases present in SEQ, and a converted cytosine is not one. A simplex consensus also cannot tell a converted cytosine from a C>T mutation, so restoring it would assert a base the molecule may not have.  The shared MM builder now writes the SAM-spec '?' flag (unlisted bases are unknown), takes the conversion pattern from the read type (R1 C->T, R2 G->A) instead of the alignment strand, encodes each ML probability p as floor(256 p) capped at 255 (the SAM spec's [N/256, (N+1)/256) bins; it used floor(255 p), which put 1/2 and 3/4 in the bin below), and MN is available as a tag constant.
- [**breaking**] Reverse the methylation counts with the Consensus tag set ([#1011](https://github.com/fulcrumgenomics/fgumi/pull/1011))
  - zipper --tags-to-reverse Consensus now also reverses cu, ct, au, at, bu and bt, and fgumi_umi::TagSets::CONSENSUS_REVERSE lists those six tags after fgbio's eight; a pipeline that reverses with both zipper Consensus and filter --reverse-per-base-tags now reverses those counts twice as well, so reverse in only one of the two.
- Keep MM/ML in step with hard-clipped and unmapped reads ([#1012](https://github.com/fulcrumgenomics/fgumi/pull/1012))
- Label paired strands by read orientation in the parallel assigner ([#1013](https://github.com/fulcrumgenomics/fgumi/pull/1013))
- Bound the mimalloc purge delay instead of never purging ([#1017](https://github.com/fulcrumgenomics/fgumi/pull/1017))
- Never auto-clip RG, MI and other non-per-base tags ([#1019](https://github.com/fulcrumgenomics/fgumi/pull/1019))
- Classify dovetail FR pairs with coincident 5' ends as FR ([#1022](https://github.com/fulcrumgenomics/fgumi/pull/1022))
- Add one @PG per command instead of one per chain leaf ([#1023](https://github.com/fulcrumgenomics/fgumi/pull/1023))
- Accept empty input and sample an unterminated final FASTQ record ([#1024](https://github.com/fulcrumgenomics/fgumi/pull/1024))
- Keep dotted output prefixes intact ([#1026](https://github.com/fulcrumgenomics/fgumi/pull/1026))
- Decide read-level rejection before masking, and short-circuit templates like fgbio ([#1028](https://github.com/fulcrumgenomics/fgumi/pull/1028))
- Report mixed UMI lengths as an error instead of panicking ([#1030](https://github.com/fulcrumgenomics/fgumi/pull/1030))
- Pair duplex UMI halves by /A,/B strand family ([#1031](https://github.com/fulcrumgenomics/fgumi/pull/1031))
- Validate UMI lengths before reading input ([#1035](https://github.com/fulcrumgenomics/fgumi/pull/1035))
- Truncate read names at any whitespace and validate UMI field count ([#1040](https://github.com/fulcrumgenomics/fgumi/pull/1040))
- Trim read-through bases when the mate cigar tag is missing ([#1041](https://github.com/fulcrumgenomics/fgumi/pull/1041))
- Write only variant-overlapping reads to the grouped BAM ([#1027](https://github.com/fulcrumgenomics/fgumi/pull/1027))
- Handle empty-sequence records ([#1043](https://github.com/fulcrumgenomics/fgumi/pull/1043))
- Sync and check close of output files ([#1047](https://github.com/fulcrumgenomics/fgumi/pull/1047))
- Count UMIs for MIs without an /A,/B suffix ([#1032](https://github.com/fulcrumgenomics/fgumi/pull/1032))
- Error on reads with bases but no base qualities ([#1044](https://github.com/fulcrumgenomics/fgumi/pull/1044))
- Rename a conflicting unmapped @PG instead of dropping it ([#1045](https://github.com/fulcrumgenomics/fgumi/pull/1045))
- Rename conflicting @RG/@PG IDs per input and rewrite read tags ([#1050](https://github.com/fulcrumgenomics/fgumi/pull/1050))
- [**breaking**] Honour --sort-threads/--merge-threads as phase caps within --threads ([#1048](https://github.com/fulcrumgenomics/fgumi/pull/1048))
  - the sort's memory budget now follows the effective sort-phase count. `--memory-per-thread` multiplies `--max-memory` by `min(--sort-threads, pool)` (by `--threads` when `--sort-threads` is unset) instead of `max(--threads, --sort-threads)`. For standalone `fgumi sort` the pool is `--threads`: a `--sort-threads` below it shrinks the record buffer proportionally and spills sooner, one above it no longer enlarges the buffer (it warns and is clamped), and `--sort-threads 0` gives a 1x budget. In runall the pool is the chain's: an explicit `--sort::sort-threads` up to it (at least 4 with a zipper or subprocess aligner) sizes the budget, and unset keeps it at `--threads`. `--sort-threads` / `--merge-threads` above the pool now warn and are clamped instead of being honoured. A run that relied on `--sort-threads` above `--threads` to enlarge the buffer should raise `--threads` or `--max-memory` instead.
- Stop in-process bwa-mem3 alignment crashing on x86 CPUs without AVX-512 ([#1063](https://github.com/fulcrumgenomics/fgumi/pull/1063))

### Documentation

- Add NanoSeq (Duplex-Seq) pipeline guide ([#910](https://github.com/fulcrumgenomics/fgumi/pull/910))
- Remove in-tree design docs and gitignore docs/design/ ([#934](https://github.com/fulcrumgenomics/fgumi/pull/934))
- Document fgumi runall and add Reference guide pages ([#938](https://github.com/fulcrumgenomics/fgumi/pull/938))
- Stop calling the duplication ladder a saturation curve ([#980](https://github.com/fulcrumgenomics/fgumi/pull/980))
- Leave CHANGELOG.md to release-plz ([#1003](https://github.com/fulcrumgenomics/fgumi/pull/1003))

### Features

- Add --threads and route through the unified pipeline ([#871](https://github.com/fulcrumgenomics/fgumi/pull/871))
- Accept interleaved FASTQ input via --interleaved ([#874](https://github.com/fulcrumgenomics/fgumi/pull/874))
- Typed-step pipeline foundation ([#870](https://github.com/fulcrumgenomics/fgumi/pull/870))
- Warn when an explicit memory budget crowds the host ([#867](https://github.com/fulcrumgenomics/fgumi/pull/867))
- Declarative chain-builder layer + group --threads pilot ([#872](https://github.com/fulcrumgenomics/fgumi/pull/872))
- Wire dedup --threads onto the declarative chain builder ([#876](https://github.com/fulcrumgenomics/fgumi/pull/876))
- Add command to copy the read-name UMI into the RX tag ([#873](https://github.com/fulcrumgenomics/fgumi/pull/873))
- Inline BAI indexer on the arena sink ([#883](https://github.com/fulcrumgenomics/fgumi/pull/883))
- Route the sort command onto the declarative chain builder ([#885](https://github.com/fulcrumgenomics/fgumi/pull/885))
- Restore --read-streams on the arena chain via a concurrent scatter reader ([#889](https://github.com/fulcrumgenomics/fgumi/pull/889))
- Route the correct command onto the declarative chain builder ([#893](https://github.com/fulcrumgenomics/fgumi/pull/893))
- Route the filter command onto the declarative chain builder ([#892](https://github.com/fulcrumgenomics/fgumi/pull/892))
- Route the simplex command onto the declarative chain builder ([#894](https://github.com/fulcrumgenomics/fgumi/pull/894))
- Route the clip command onto the declarative chain builder ([#897](https://github.com/fulcrumgenomics/fgumi/pull/897))
- Route the codec command onto the declarative chain builder ([#895](https://github.com/fulcrumgenomics/fgumi/pull/895))
- Route the duplex command onto the declarative chain builder ([#896](https://github.com/fulcrumgenomics/fgumi/pull/896))
- Route the retag command onto the declarative chain builder ([#898](https://github.com/fulcrumgenomics/fgumi/pull/898))
- Route the copy-umi command onto the declarative chain builder ([#899](https://github.com/fulcrumgenomics/fgumi/pull/899))
- Route the extract command onto the declarative chain builder ([#900](https://github.com/fulcrumgenomics/fgumi/pull/900))
- Add opt-in --verify for strict template-coordinate order ([#909](https://github.com/fulcrumgenomics/fgumi/pull/909))
- Thread --sort-stats diagnostics through the chain ([#913](https://github.com/fulcrumgenomics/fgumi/pull/913))
- Give stage option structs a clap::Args surface for runall (PR A) ([#907](https://github.com/fulcrumgenomics/fgumi/pull/907))
- Fused multi-stage `fgumi runall` command ([#911](https://github.com/fulcrumgenomics/fgumi/pull/911))
- Produce --metrics on the multi-threaded chain path ([#915](https://github.com/fulcrumgenomics/fgumi/pull/915))
- Add --check-crc / --no-check-crc with the file-vs-stdin default ([#933](https://github.com/fulcrumgenomics/fgumi/pull/933))
- Add the aligner replay subcommand ([#935](https://github.com/fulcrumgenomics/fgumi/pull/935))
- Add the bam-roundtrip subcommand ([#936](https://github.com/fulcrumgenomics/fgumi/pull/936))
- Wire --pipeline-trace through the chain builder ([#937](https://github.com/fulcrumgenomics/fgumi/pull/937))
- Add hidden --pool-scheduler override for A/B benchmarking ([#942](https://github.com/fulcrumgenomics/fgumi/pull/942))
- Run BAM→FASTQ on the typed-step chain and add paired split output ([#939](https://github.com/fulcrumgenomics/fgumi/pull/939))
- Expose --block-batch and --file-granularity as hidden flags ([#943](https://github.com/fulcrumgenomics/fgumi/pull/943))
- Compute consensus QC metrics inline in fused runall and standalone consensus ([#948](https://github.com/fulcrumgenomics/fgumi/pull/948))
- Thread-utilization and per-step bandwidth telemetry for the chain-builder engine ([#951](https://github.com/fulcrumgenomics/fgumi/pull/951))
- Park idle pool workers to fix the thread-oversubscription cliff ([#955](https://github.com/fulcrumgenomics/fgumi/pull/955))
- Add --threads to simplex-metrics and duplex-metrics ([#968](https://github.com/fulcrumgenomics/fgumi/pull/968))
- [**breaking**] Publish metric column manifest; headered filter --stats ([#979](https://github.com/fulcrumgenomics/fgumi/pull/979))
  - `fgumi filter --stats` now writes a headered fgbio-Metric TSV (a total_reads/passed_reads/failed_reads/pass_rate header row plus one data row) instead of the previous headerless two-column key/value layout. Column names and semantics are unchanged; downstream parsers of the old vertical format must be updated.  * test(metrics): round-trip conformance tests for all emitters  * feat(metrics): publish metric column manifest with contract tests  Adds crates/fgumi-metrics/metric_columns.json, the ordered column contract for every metric file fgumi emits, keyed <namespace>.<file> because group, simplex, duplex and dedup each write a differently shaped *.family_sizes.txt. tests/integration/test_metric_contract.rs parses the workspace with syn and fails in three cases: the manifest drifts from the live structs; a struct deriving serde's Serialize is neither listed nor explicitly allowlisted; or a serialized f64 field lacks the fgbio float encoding (Infinity/NaN rather than inf).  downsample's --histogram-kept/--histogram-rejected were hand-formatted with writeln!. They now serialize a DownsampleHistogramMetric through the shared writer, so they are covered by the contract. The output is byte-identical.  * fix(metrics): write headers for empty group and dedup histogram outputs  group (--family-size-histogram, and the --metrics family- and position-group-size histograms) and dedup (--metrics, --family-size-histogram, --duplication-ladder) wrote through a bare DelimFile, which emits the header lazily. An empty histogram or ladder was therefore a 0-byte file that fgbio's Metric.read rejects ("No header found"). Route them through the shared write_metrics, which always writes the header.  * docs(changelog): note filter --stats format break and metrics fixes  * fix(metrics): honor .gz, special-file and symlink destinations in write_metrics  write_metrics wrote rows to an extension-less temp file and renamed it into place. That had three problems. A .gz destination received plain text under a .gz name, which the metrics reader then failed to decompress. A non-regular destination such as /dev/stdout, a FIFO or a >(...) process substitution failed at rename time, after the whole run. A symlinked destination was replaced by a regular file.  The temp file now carries the destination's extension so compression follows it. Non-regular destinations are written in place. Symlinks are resolved before the atomic rename. Empty outputs derive their header from a plain scratch file, so the gzip path keeps its header too.
- [**breaking**] Add pair op to build a paired UMI from own/mate tags ([#985](https://github.com/fulcrumgenomics/fgumi/pull/985))
  - `RetagOp` gains a `Pair` variant, and its public `src()` accessor is replaced by a crate-private `sources()`.
- Add the aligner-bwa-mem3 feature, cohort math and the AlignEngine abstraction ([#989](https://github.com/fulcrumgenomics/fgumi/pull/989))
- Align in process with bwa-mem3 (--aligner::preset bwa-mem3-inproc) ([#990](https://github.com/fulcrumgenomics/fgumi/pull/990))
- Align EM-seq bisulfite-aware under --methylation-mode; bump bwa-mem3-rs to 0.4.2 ([#1016](https://github.com/fulcrumgenomics/fgumi/pull/1016))
- [**breaking**] Template key context/batch extraction and reader-excluding pool placement ([#1055](https://github.com/fulcrumgenomics/fgumi/pull/1055))
  - `ErasedStep` gains a required `pool_placement()` method with no default, so an external implementor must add it (the in-tree `TypedStep`, `TypedStep2` and `TypedStepK` adapters forward `Step::pool_placement`, which defaults to `PoolPlacement::AllWorkers`).

### Miscellaneous Tasks

- Mark the BGZF CRC verification policy as intentional ([#932](https://github.com/fulcrumgenomics/fgumi/pull/932))
- Publish only when a push bumps the workspace version ([#983](https://github.com/fulcrumgenomics/fgumi/pull/983))
- Bump codecov/codecov-action to v7.1.1 ([#1020](https://github.com/fulcrumgenomics/fgumi/pull/1020))

### Performance

- Use fixed-seed ahash on hot per-item maps to remove RandomState global-counter contention ([#865](https://github.com/fulcrumgenomics/fgumi/pull/865))
- Skip per-record group-key computation for key-agnostic groupers ([#875](https://github.com/fulcrumgenomics/fgumi/pull/875))
- Build the merge tag bitsets once per batch, not per template ([#917](https://github.com/fulcrumgenomics/fgumi/pull/917))
- Skip the discarded group key on the chain filter path ([#916](https://github.com/fulcrumgenomics/fgumi/pull/916))
- Use DrainFirstScheduler for terminal grouping chains ([#941](https://github.com/fulcrumgenomics/fgumi/pull/941))
- Single-pass aux-tag rebuild (RawTagsEditor::rebuild_with) for zipper merge and NM/UQ/MD strip ([#962](https://github.com/fulcrumgenomics/fgumi/pull/962))
- Parallel queryname grouping for the correct/align/filter chains ([#957](https://github.com/fulcrumgenomics/fgumi/pull/957))
- Resolve the template UMI from the primary read ([#958](https://github.com/fulcrumgenomics/fgumi/pull/958))
- Fold per-record PG/AS/XS aux scans into single-pass walks ([#964](https://github.com/fulcrumgenomics/fgumi/pull/964))
- Drop the discarded decode key and add skippable input CRC ([#960](https://github.com/fulcrumgenomics/fgumi/pull/960))
- Decode-free BAM fast path for single-record filter ([#961](https://github.com/fulcrumgenomics/fgumi/pull/961))
- Decode-free BAM fast path for copy-umi ([#963](https://github.com/fulcrumgenomics/fgumi/pull/963))
- Parallel gather for the in-memory sort fast path ([#966](https://github.com/fulcrumgenomics/fgumi/pull/966))
- Reduce per-record allocation (zero-copy segment views + reused Phred scratch) ([#967](https://github.com/fulcrumgenomics/fgumi/pull/967))
- Decode-free BAM fast path for retag ([#965](https://github.com/fulcrumgenomics/fgumi/pull/965))
- Single-pass scalar consensus-tag extraction ([#969](https://github.com/fulcrumgenomics/fgumi/pull/969))
- Reduce serial-merge CPU and allocations at 1-2 threads ([#971](https://github.com/fulcrumgenomics/fgumi/pull/971))
- Gated multi-base fast path for simplex consensus ([#973](https://github.com/fulcrumgenomics/fgumi/pull/973))
- Scale the per-template merge past ~4.5 cores at 4+ threads ([#975](https://github.com/fulcrumgenomics/fgumi/pull/975))
- Fold UMI-position cache into the group-key aux scan ([#976](https://github.com/fulcrumgenomics/fgumi/pull/976))
- Stop fdatasync-ing output files on close ([#1054](https://github.com/fulcrumgenomics/fgumi/pull/1054))
- [**breaking**] Directed wakes and parked cap refusals ([#1053](https://github.com/fulcrumgenomics/fgumi/pull/1053))
  - `PoolEventCount::notify_one` and `notify_all` return `NotifyOutcome` instead of `()`. `WaitOutcome::Returned` is replaced by `Notified` and `TimedOut` (the enum is exhaustive, so a `match` on it no longer compiles). `StepStats` and `StepStatsSnapshot` gain public counter fields (`notifies_issued`, `notifies_no_waiters`, `notifies_suppressed`, `unparks_issued`, `reverse_wakes`, `direct_fallbacks`, `gated_off`, `holds`, `held_retries`, `held_wait_ns`, `held_wait_max_ns`, `held_wait_hist`), and `StatsSnapshot` gains `worker_waits` and `detached_park_outcomes`, so a struct literal of any of them outside this crate no longer compiles. `ItemQueue` (`try_push_unlatched`, `note_stash_accepted`, `note_rejected_holder`) and `BoundedQueueHandle` (`enable_tracking`) gain required methods that take a crate-private token, so neither trait can be implemented outside this crate any more.  * perf(pipeline-core)!: directed wakes — WakePlan, driver/pinned-worker unpark, held-item reverse wake  Every `Progress` used to `notify_one` the pool whatever the consumer was, and nothing ever unparked a dedicated driver thread (10→500 µs timer). A per-chain `WakePlan`, built in `Pipeline::run` for every chain with a Detached step, routes each output branch to its consumer's thread: pool event-count, driver `unpark`, worker `unpark`, or nobody. Detached producers are push-gated on their direct byte-bounded branches. Every worker and driver registers its own handle before its first pass, so a push either finds the handle or is seen by that pass. `Finished` and cancel unpark every registered thread. `PARK_MAX_US` 500 → 2000 (the timer is self-heal only). Every worker the plan unparks directly idles on its timer: both come from the same per-step pins.  A held item wakes its holder. Every bounded edge the plan tracks (byte-bounded, count-bounded, and the unbounded transport behind a reorder stage) records the refusing thread through one protocol,
- [**breaking**] Wake the merge when its awaited block lands; request a pool worker while it is starved ([#1056](https://github.com/fulcrumgenomics/fgumi/pull/1056))
  - `StepCtx`, `StepCtx2`, `StepCtxK` and `ErasedStepCtx` gain the public field `pool`, so a struct literal of any of them outside this crate no longer compiles. `StepStats` and `StepStatsSnapshot` gain the public fields `pool_requests_woken`, `pool_requests_all_awake` and `pool_requests_pending`.  * perf(sort): wake the merge when its awaited block lands (MergeDemand)  The k-way merge sleeps on its driver's park timer whenever the next record's block is not decompressed yet, and nothing ever woke it early: on the template-coordinate t16 cell it parked ~1.23 M times (~195 s). A per-sort `MergeDemand` (fgumi-sort) now records which spill file the merge waits on and the consumer thread; `MergeDemand::await_slot` is the one consumer sequence (declare the slot awaited, then re-check it under the slot mutex), and `SortSpillDecompress` calls `notify_delivered` after every delivery, EOF or failure, which unparks the merge only when that file is the awaited one.
- [**breaking**] Positional reads and a demand-ordered, budgeted spill supply for the merge ([#1057](https://github.com/fulcrumgenomics/fgumi/pull/1057))
  - the `fgumi_bam_io::scatter_reader` module is now `fgumi_bam_io::pread`; its items keep their names.  * feat(bam-io)!: positional-read primitives, SliceBufferPool, ReadStreamsPolicy ratchet and the PreadSlices step (no caller)  The positional-read primitives the sort's input and spill paths are built on, with no caller yet.  - `fgumi_bam_io::pread`: `PositionalSource` and `read_at_exact`;   `ReadStreamsPolicy`, a monotone ratchet that starts `--read-streams auto` at   one stream and doubles at a window boundary when the device starved the   framer for more than a quarter of the window's wall (`Fixed(n)` pins it);   `SliceBufferPool`/`SliceLease`, a refcounted read-only buffer returned to   its pool on the last drop, reused only for a slice of exactly its size so a   lease's capacity is its length (the gauges charge capacity and count idle   buffers: `resident_bytes`, `idle_bytes`, `peak_held_bytes`);   `RawFrame::{Borrowed, Owned}` with a checked `RawFrame::borrowed`. - `fgumi_bgzf::BgzfSliceFramer` cuts BGZF blocks out of arbitrary slices as   ranges, carrying a block that straddles slices (including a cut inside the   18-byte header) in one allocation of the block's size; `finish()` on a   partial block is `UnexpectedEof`. - `fgumi_pipeline_io::pread::PreadSlices`, one `Parallel` step type for both   read paths, in a module neither `source` nor `sort` owns: it checks for a   request before taking its phase permit, reads each slice into a pooled   buffer and fails closed on a short read. A spill read carries its   read-ahead class on `ReadTarget::Spill { slot, class }`, so an input request   cannot carry a spill class. A queued slice is charged its buffer capacity.  `ScatterReader`, its per-read scoped threads and the stream-count probe are deleted, and with them the openers' `--read-streams` handling (`decide_reader`, `warn_read_streams_unavailable`, `is_scatter_capable`,
- Push-gated pool notifies for every producer ([#1058](https://github.com/fulcrumgenomics/fgumi/pull/1058))
- [**breaking**] Merge keeps partial batches across stalls and emits records borrowed in place ([#1059](https://github.com/fulcrumgenomics/fgumi/pull/1059))
  - fgumi-sort removes MergeDemandStats::record_partial_flush and the MergeDemandSnapshot::partial_flushes field; MergeDemandSnapshot:: log_lines returns five lines instead of six.  * perf(sort)!: merge emits records borrowed in place — one copy per record  The slot-backed merge copied every record twice: from the decompressed block into a per-leaf scratch buffer, then from the scratch into the output batch. The shared in-memory residual was copied the same way, out of its arena.  A merge source now reports where its current record lives (RecLoc): a range of its current block, an index into the shared residual chunk, or the leaf's scratch, which holds only a record that spans blocks or an owned residual record (swapped in, as before). MergeStep::Produced borrows the winner's bytes from there. No unsafe: the borrow is sound by the existing deferred-refill protocol. A source's block is replaced only by that source's own read (its refill or priming), which runs only on a later try_step, and Produced borrows &mut self, so the caller has consumed the bytes before any read can replace them.  --sort-stats regains a `Merge output:` line, printed only when the merge ran through MergeDriver: `records borrowed B / assembled A`, which sum to the records merged. The in-memory fast path builds no driver and prints no such line. Production spill blocks hold whole records, so on a real sort every slot record is borrowed. The driver counts only assembled records; borrowed is records_merged minus assembled. The --sort-stats help and the performance guide document the line.  The new merge_driver bench (MergeDriver::from_slots over k slots fed through the slot API, 1 M interleaved 450-byte records, each produced record appended to a reused buffer; three interleaved copy/borrow pairs on a shared laptop): k = 2, 47.6 -> 31.7 ns/record (median; borrow faster in every pair); k = 27, 126.0 -> 102.7 ns/record.  Tests, each in both spill-key layouts (a separate key prefix, and a key embedded in the record as every production key is): produced_bytes_are_borrowed_from_the_block (pointer inside the slot's block, scratch never allocated); incremental_feed_merges_identically and its embedded-key twin (proptest: blocks cut mid-record, fed one at a time on each stall; the output equals a stable merge computed in the test, and the borrowed/assembled split equals the one computed from the cuts); memory_sources_borrow_or_swap (shared residual emitted from the arena's own addresses, owned residual via the scratch). Also empty_body_on_the_borrowed_path_is_the_same_error; fast_path_sort_prints_no_merge_output_line; and the integration check that borrowed + assembled is the merge's total and that the fixture's short records are all borrowed.  Docs updated: InMemoryChunk, MemorySources, MemoryShared, slot_try_next_record, SlotMergeSource::try_next_record, PendingRecord,
- [**breaking**] Phase 1 on a split arena front — pool key extraction, planned spill blocks, borrowed queryname refs ([#1060](https://github.com/fulcrumgenomics/fgumi/pull/1060))
  - `SortBuffer::from_sorter` and `SortBufferConfig::from_sorter` are removed; build a `SortBufferConfig` directly and call `SortBuffer::new`.  * perf(sort)!: arena-borrowed queryname refs — QnKey window + class table, 40 B per record, no allocation  A queryname run sorted 80-byte owned keys: every record copied its name into an inline `SmallVec` (a heap allocation past 44 bytes), and every comparison walked the whole name — for Illumina names the 22-byte
- Directed wakes for every chain; unpark only a parked thread ([#1061](https://github.com/fulcrumgenomics/fgumi/pull/1061))
- Link bwa-mem3 v0.15.0 for faster in-process alignment ([#1066](https://github.com/fulcrumgenomics/fgumi/pull/1066))
- [**breaking**] Consolidation on the chain, chain-native merge and simulate; delete the v0.7.0 engine ([#1065](https://github.com/fulcrumgenomics/fgumi/pull/1065))
  - fgumi-sort no longer provides RunMergeProgress, RunMergeSpec, RunMergerDyn or new_run_merger: run consolidation is a chain-native tail of the sort (ConsolidateRuns, WriteConsolidatedRun). SpillWrite takes its limit and its consolidation registry in one with_consolidation(limit, registry) call (with_max_temp_files is gone). fgumi-pipeline-core's Step::phase_cap, cap_label and bound_caps are replaced by the single Step::step_cap hook returning a StepCapRef. SpillKeyKind now lives in spill_block.rs and still resolves as fgumi_sort::SpillKeyKind.  * feat(merge)!: chain-native k-way merge over the spill planner  `fgumi merge` now runs on the sort's phase 2. AnnounceMergeInputs opens each input BAM as a body-keyed merge slot: its BGZF stream read from byte 0 through the spill read planner, its decompressed header skipped, its records keyed from their bodies. A regular BGZF file is read positionally; a pipe, FIFO, process substitution, SAM or plain-gzip input is read once, in order, through a SequentialSource (one read in flight per slot), normalized to BGZF as every other input reader does. SortMerge merges the slots with an input-order check (the unsorted-input error names the input and record) and a per-input record rewrite that renames conflicting RG/PG ids before the key is extracted, as the command did before. Each body-keyed record is held to the BAM layout (the 32-byte core and the variable-length fields it declares) before a key is extracted, so a malformed input record is an error naming the input and the record, not a panic. A regular file is classified (stat, then a full format prefix) by the same open_seekable_bgzf that the sort's native input path now uses, and is opened once. The merge builds its runtime through
- Restore v0.7.0 single-threaded speed for filter and consensus callers ([#1070](https://github.com/fulcrumgenomics/fgumi/pull/1070))

### Refactor

- Delete the CLI's throwaway sorter construction ([#890](https://github.com/fulcrumgenomics/fgumi/pull/890))
- Retire the legacy single-threaded path; the chain is the only path ([#920](https://github.com/fulcrumgenomics/fgumi/pull/920))
- Retire the legacy single-threaded path; the chain is the only path ([#922](https://github.com/fulcrumgenomics/fgumi/pull/922))
- Retire the legacy single-threaded path; the chain is the only path ([#923](https://github.com/fulcrumgenomics/fgumi/pull/923))
- Retire the legacy single-threaded path; the chain is the only path ([#924](https://github.com/fulcrumgenomics/fgumi/pull/924))
- Retire the legacy single-threaded path; the chain is the only path ([#925](https://github.com/fulcrumgenomics/fgumi/pull/925))
- [**breaking**] Collapse simplex/duplex/codec into a single consensus feature and retire the legacy single-threaded paths ([#926](https://github.com/fulcrumgenomics/fgumi/pull/926))
- Retire the legacy single-threaded path; the chain is the only path ([#927](https://github.com/fulcrumgenomics/fgumi/pull/927))
- Retire the legacy single-threaded paths; the chain is the only path ([#928](https://github.com/fulcrumgenomics/fgumi/pull/928))
- Relocate reusable types out of unified_pipeline (R6a) ([#929](https://github.com/fulcrumgenomics/fgumi/pull/929))
- [**breaking**] Remove the legacy unified_pipeline engine ([#947](https://github.com/fulcrumgenomics/fgumi/pull/947))
- Split align+merge into a backend trait and a shared merge ([#987](https://github.com/fulcrumgenomics/fgumi/pull/987))
- Stop configuring the chain sort through RawExternalSorter ([#999](https://github.com/fulcrumgenomics/fgumi/pull/999))

### Testing

- Speed up the slow-test tail without weakening invariants ([#881](https://github.com/fulcrumgenomics/fgumi/pull/881))
- Pin TLEN + pair orientation against htsjdk across a broad matrix ([#905](https://github.com/fulcrumgenomics/fgumi/pull/905))
- Fix inconsistent mate-strand flags in duplicate-group fixtures ([#908](https://github.com/fulcrumgenomics/fgumi/pull/908))
- Consolidate the byte-identity file-compare idiom into a shared helper ([#950](https://github.com/fulcrumgenomics/fgumi/pull/950))
- Close --all-metrics and group-metrics integration coverage gaps ([#949](https://github.com/fulcrumgenomics/fgumi/pull/949))
- Shrink the BGZF no-check-crc fixture below the slow timeout ([#1007](https://github.com/fulcrumgenomics/fgumi/pull/1007))
- Port missing fgbio SamRecordClipper and ClipBam tests ([#1018](https://github.com/fulcrumgenomics/fgumi/pull/1018))
- Pin read-order independence of alignment grouping ([#1037](https://github.com/fulcrumgenomics/fgumi/pull/1037))
- Pin output order on every path ([#1038](https://github.com/fulcrumgenomics/fgumi/pull/1038))

<!-- generated by git-cliff -->

## [0.7.0] - 2026-08-24

### Bug Fixes

- Emit the five codec stats rows fgbio reports ([#754](https://github.com/fulcrumgenomics/fgumi/pull/754))
- Qualify the content-mode diff count when pairing stopped early ([#750](https://github.com/fulcrumgenomics/fgumi/pull/750))
- Reconcile single-strand rejections with --stats and --rejects ([#758](https://github.com/fulcrumgenomics/fgumi/pull/758))
- Route per-read rejections to the --rejects output ([#756](https://github.com/fulcrumgenomics/fgumi/pull/756))
- Clip overlapping reads by query distance, not reference distance ([#759](https://github.com/fulcrumgenomics/fgumi/pull/759))
- Treat spec-equivalent @HD SO/GO spellings as compatible ([#784](https://github.com/fulcrumgenomics/fgumi/pull/784))
- [**breaking**] Reject FASTQ inputs with different record counts ([#776](https://github.com/fulcrumgenomics/fgumi/pull/776))
- [**breaking**] Fail on data left unflushed at end of stream ([#783](https://github.com/fulcrumgenomics/fgumi/pull/783))
- Enforce the queue memory budget at the Read step ([#764](https://github.com/fulcrumgenomics/fgumi/pull/764))
- Admit the gap-filler serial to Decode under memory-high ([#746](https://github.com/fulcrumgenomics/fgumi/pull/746)) ([#787](https://github.com/fulcrumgenomics/fgumi/pull/787))
- Enforce the queue memory budget at the FASTQ Read step ([#772](https://github.com/fulcrumgenomics/fgumi/pull/772))
- Separate the per-stage high-water mark from --max-memory ([#775](https://github.com/fulcrumgenomics/fgumi/pull/775))
- [**breaking**] Count and route reads that trim to zero length ([#793](https://github.com/fulcrumgenomics/fgumi/pull/793))
- Saturate queue-byte debits so queue_bytes_in_flight cannot overflow ([#811](https://github.com/fulcrumgenomics/fgumi/pull/811))
- [**breaking**] Cap simplex --max-reads per end, not per group ([#723](https://github.com/fulcrumgenomics/fgumi/pull/723)) ([#812](https://github.com/fulcrumgenomics/fgumi/pull/812))
- Renumber grouped-reads MI ids into monotonic file order ([#844](https://github.com/fulcrumgenomics/fgumi/pull/844))
- Clip past-mate reads by query distance, not reference distance ([#760](https://github.com/fulcrumgenomics/fgumi/pull/760)) ([#840](https://github.com/fulcrumgenomics/fgumi/pull/840))
- Reject colliding output paths across every command output ([#845](https://github.com/fulcrumgenomics/fgumi/pull/845))
- Charge queue bytes before publishing on the processed queue ([#850](https://github.com/fulcrumgenomics/fgumi/pull/850))
- Clip dovetail FR overlaps and make the TLEN FR check crate-internal ([#857](https://github.com/fulcrumgenomics/fgumi/pull/857))
- Bound Q3 decode admission by serial skew, not bytes ([#860](https://github.com/fulcrumgenomics/fgumi/pull/860))

### Documentation

- Correct the TieRuleArg default and pin it with a test ([#753](https://github.com/fulcrumgenomics/fgumi/pull/753))
- Use shortcut intra-doc links for backpressure constants ([#822](https://github.com/fulcrumgenomics/fgumi/pull/822))

### Features

- Per-library complexity metrics and duplication saturation ladder ([#786](https://github.com/fulcrumgenomics/fgumi/pull/786)) ([#799](https://github.com/fulcrumgenomics/fgumi/pull/799))
- Decode the single-threaded raw-BAM reader via fgumi-bgzf, honoring verify_crc ([#800](https://github.com/fulcrumgenomics/fgumi/pull/800)) ([#842](https://github.com/fulcrumgenomics/fgumi/pull/842))
- Add sample column and marginal duplication-ladder columns ([#802](https://github.com/fulcrumgenomics/fgumi/pull/802)) ([#841](https://github.com/fulcrumgenomics/fgumi/pull/841))
- Add Picard pair/orphan duplicate breakdown to --metrics ([#804](https://github.com/fulcrumgenomics/fgumi/pull/804)) ([#815](https://github.com/fulcrumgenomics/fgumi/pull/815))
- Honor --check-crc on correct/group single-threaded paths ([#800](https://github.com/fulcrumgenomics/fgumi/pull/800)) ([#805](https://github.com/fulcrumgenomics/fgumi/pull/805))
- [**breaking**] Put the performance diagnostics behind --sort-stats ([#826](https://github.com/fulcrumgenomics/fgumi/pull/826))
- Add retag command to rewrite SAM tags (copy/move/delete) ([#824](https://github.com/fulcrumgenomics/fgumi/pull/824))
- Add --legacy-overlap-window for fgbio-parity output ([#861](https://github.com/fulcrumgenomics/fgumi/pull/861))

### Miscellaneous Tasks

- Run checks in the merge queue and cap job runtimes ([#848](https://github.com/fulcrumgenomics/fgumi/pull/848))
- Harden samtools install against apt mirror stalls ([#825](https://github.com/fulcrumgenomics/fgumi/pull/825))

### Performance

- Skip the record-read zero-fill via a spare-capacity read ([#786](https://github.com/fulcrumgenomics/fgumi/pull/786)) ([#797](https://github.com/fulcrumgenomics/fgumi/pull/797))
- Skip BGZF CRC verification on trusted stdin input by default ([#786](https://github.com/fulcrumgenomics/fgumi/pull/786)) ([#798](https://github.com/fulcrumgenomics/fgumi/pull/798))
- Probe tag membership with a 256x256 bitset ([#830](https://github.com/fulcrumgenomics/fgumi/pull/830))
- Batch the interim progress counter out of the per-record path ([#831](https://github.com/fulcrumgenomics/fgumi/pull/831))
- Avoid three per-record heap allocations (group / downsample / overlapping consensus) ([#832](https://github.com/fulcrumgenomics/fgumi/pull/832))
- Make the single-thread path lightweight and CPU-efficient ([#762](https://github.com/fulcrumgenomics/fgumi/pull/762)) ([#836](https://github.com/fulcrumgenomics/fgumi/pull/836))
- Honor --check-crc for BGZF-compressed FASTQ input ([#819](https://github.com/fulcrumgenomics/fgumi/pull/819)) ([#820](https://github.com/fulcrumgenomics/fgumi/pull/820))
- [**breaking**] Cut the Phase 1 ingest thread's per-record cost ([#829](https://github.com/fulcrumgenomics/fgumi/pull/829))
- Overlap key extraction, reuse arena pages, and read with real queue depth ([#846](https://github.com/fulcrumgenomics/fgumi/pull/846))
- Make parallel paired assigner dash-aware for asymmetric halves ([#852](https://github.com/fulcrumgenomics/fgumi/pull/852))

### Refactor

- Resolve clippy::pedantic cast-precision lints in base.rs ([#790](https://github.com/fulcrumgenomics/fgumi/pull/790))
- Make --sort-stats run-scoped instead of a process-global static ([#855](https://github.com/fulcrumgenomics/fgumi/pull/855))

### Testing

- Assert the bases the CODEC consensus tests are named for ([#770](https://github.com/fulcrumgenomics/fgumi/pull/770))
- Stabilize read-ahead backpressure assertion ([#809](https://github.com/fulcrumgenomics/fgumi/pull/809)) ([#827](https://github.com/fulcrumgenomics/fgumi/pull/827))
- Enforce backpressure fixture headroom centrally ([#789](https://github.com/fulcrumgenomics/fgumi/pull/789)) ([#828](https://github.com/fulcrumgenomics/fgumi/pull/828))

<!-- generated by git-cliff -->

### Breaking Changes

- **fgumi simplex:** `--max-reads` now caps each end (Fragment, R1, R2) independently rather
  than the whole MI group ([#723](https://github.com/fulcrumgenomics/fgumi/issues/723)). A family
  with 6 R1 + 6 R2 reads and `--max-reads 3` previously produced a single consensus with depth 3;
  it now produces two consensus records (one per strand), each with depth 3. This matches fgbio's
  `CallMolecularConsensusReads`, which applies the cap independently to each end of the family.

### Features

- **Breaking:** `fgumi sort`'s performance diagnostics are now opt-in behind `--sort-stats` (off by
  default) instead of printed on every run. A plain `fgumi sort` previously emitted roughly a
  hundred lines of spill geometry, per-phase timing, merge-floor attribution, and park statistics
  at `info` level; those lines are now suppressed unless `--sort-stats` is passed, so any script or
  harness that parsed them out of the default log must add the flag to keep collecting them. The
  flag is hidden from the generated help and documented under Advanced Pipeline Options in the
  performance-tuning guide ([#826](https://github.com/fulcrumgenomics/fgumi/pull/826)).

### Bug Fixes

- **Breaking:** end-of-stream flush paths now fail instead of discarding what they were holding,
  so an input that used to produce a short output and exit 0 now exits non-zero. A BAM whose last
  record is truncated is the case a user can hit: the boundary finder dropped a 1-3 byte record
  fragment at EOF (though its own documentation promised an error), and in `--threads` mode
  nothing checked its leftover bytes at all. The other four paths report an internal invariant
  that a correct run never reaches: `simulate`'s parallel gzip writer emitted whatever blocks
  were left without checking the serial sequence, so a block that never arrived produced a valid
  gzip file with a hole in it; `RecordPositionGrouper::finish` guarded its flush with a
  `debug_assert!`, so release builds dropped the buffered records while `has_pending()` went on
  reporting them; the BAM pipeline's completion validation checked none of the three internal
  buffers it is documented to cover (the grouper's partial group, groups never pushed to Q4, and
  the boundary finder's leftover bytes); and `simulate`'s record sink lost its last partial batch
  if it was dropped without `finish()`. Each now reports what was left unflushed
  ([#782](https://github.com/fulcrumgenomics/fgumi/issues/782)).

- The pipeline's reorder buffer now rejects a duplicate serial, and a serial below its base, in
  every build rather than only in debug. Both were `debug_assert!`s, so a release build silently
  overwrote the buffered batch in the first case — losing its records while double-counting them
  in the memory accounting — and underflowed the `u64` index computation in the second
  ([#782](https://github.com/fulcrumgenomics/fgumi/issues/782)).

## [0.6.0] - 2026-08-14

### Bug Fixes

- Count consensus reads, not templates, in --threads mode ([#681](https://github.com/fulcrumgenomics/fgumi/pull/681))
- Bring the SIMD lexer under the crate-wide unsafe policy ([#676](https://github.com/fulcrumgenomics/fgumi/pull/676))
- Report the thread counts each phase actually uses ([#691](https://github.com/fulcrumgenomics/fgumi/pull/691))
- Scale the per-thread memory budget by the sort phase ([#692](https://github.com/fulcrumgenomics/fgumi/pull/692))
- Compute supplementary TLEN instead of copying the mate primary's ([#684](https://github.com/fulcrumgenomics/fgumi/pull/684))
- Restore single-strand consensus via --min-reads 1,1,0 ([#683](https://github.com/fulcrumgenomics/fgumi/pull/683))
- Stream `-o -` to stdout instead of creating a file named `-` ([#689](https://github.com/fulcrumgenomics/fgumi/pull/689))
- Compare a displaced sort-key run by digest instead of aborting ([#700](https://github.com/fulcrumgenomics/fgumi/pull/700))
- [**breaking**] Make consensus read downsampling deterministic ([#727](https://github.com/fulcrumgenomics/fgumi/pull/727))
- [**breaking**] Downsample after filtering to the most common alignment ([#731](https://github.com/fulcrumgenomics/fgumi/pull/731))
- [**breaking**] Report per-reason filtered template counts ([#740](https://github.com/fulcrumgenomics/fgumi/pull/740))
- [**breaking**] Require mapped reads for consensus unless --allow-unmapped ([#737](https://github.com/fulcrumgenomics/fgumi/pull/737))

### Documentation

- Mark fgumi production ready as of v0.5.0 ([#669](https://github.com/fulcrumgenomics/fgumi/pull/669))
- Keep the binary name out of per-argument help ([#670](https://github.com/fulcrumgenomics/fgumi/pull/670))
- Name the accepted values for sort's boolean flags ([#690](https://github.com/fulcrumgenomics/fgumi/pull/690))
- Stop denying that the `pa` tag was ever written ([#682](https://github.com/fulcrumgenomics/fgumi/pull/682))
- Name the `tc` tag in comments that still say `pa` ([#695](https://github.com/fulcrumgenomics/fgumi/pull/695))
- Clarify mate tags and update aligner recommendations ([#717](https://github.com/fulcrumgenomics/fgumi/pull/717))

### Features

- Accept on/off/1/0 for boolean flags via BoolishValueParser ([#703](https://github.com/fulcrumgenomics/fgumi/pull/703))
- [**breaking**] Size the temp-file limit to the process fd budget ([#705](https://github.com/fulcrumgenomics/fgumi/pull/705))

### Miscellaneous Tasks

- Disable Miri isolation so the raw-bam proptest can run ([#701](https://github.com/fulcrumgenomics/fgumi/pull/701))
- Retarget CodeRabbit config on measured review evidence ([#675](https://github.com/fulcrumgenomics/fgumi/pull/675))
- Report scheduled-workflow failures as a tracking issue ([#702](https://github.com/fulcrumgenomics/fgumi/pull/702))
- Gate the publish list per-PR and skip on exact version ([#721](https://github.com/fulcrumgenomics/fgumi/pull/721))
- Gate PRs that touch the Miri-scoped crate ([#712](https://github.com/fulcrumgenomics/fgumi/pull/712))
- Add cargo ci-publish-order to the local gate ([#733](https://github.com/fulcrumgenomics/fgumi/pull/733))

### Performance

- Make `compare bams` faster than the sort it validates ([#696](https://github.com/fulcrumgenomics/fgumi/pull/696))
- Stop the k-way merge idling when the input is already sorted ([#709](https://github.com/fulcrumgenomics/fgumi/pull/709))

### Testing

- Sweep SIMD/scalar lexer agreement with proptest ([#677](https://github.com/fulcrumgenomics/fgumi/pull/677))
- Pin reported consensus reads to records written ([#685](https://github.com/fulcrumgenomics/fgumi/pull/685))
- Reap the `cat` children the streaming tests spawn ([#716](https://github.com/fulcrumgenomics/fgumi/pull/716))
- Guard boolean-flag help across every command ([#704](https://github.com/fulcrumgenomics/fgumi/pull/704))

<!-- generated by git-cliff -->

### Changed

- **Breaking:** `dedup --metrics` gains eleven columns: one `filtered_*` column per template
  filter reason, `filtered_templates` for the total, and `passthrough_templates` for the
  `--include-unmapped` templates that bypass the filter. Consumers that parse the file
  positionally must be updated; consumers keyed on column names are unaffected. Note that
  `fgumi compare metrics` treats a column-set difference as `DIFFER`, so comparing a
  pre-change dedup metrics file against a post-change one will fail by design.

  These columns count *templates*, whereas the `discarded_*` columns of `group`'s
  fgbio-shaped `.grouping_metrics.txt` count *primary records*. `group`'s output is unchanged.

- **Breaking:** consensus downsampling now selects which reads to retain by a hash of the read
  name rather than by shuffling a seeded random number generator. This affects `simplex
  --max-reads`, `duplex --max-reads-per-strand`, and `codec --max-reads`.

  The retained subset is now a pure function of the tag family, so it is reproducible across
  runs, thread counts, and execution modes. Mates share a read name and therefore a rank, so
  the two ends of a template rank together, but none of the three commands guarantees that both
  ends survive: `simplex --max-reads` caps the whole family by record count (fgumi#723), and
  `duplex --max-reads-per-strand` and `codec --max-reads` cap each end independently, so a
  template can be retained on one end and dropped on the other. Previously the surviving
  reads depended on how many families the
  consensus caller had already processed, so `--threads N` and the no-`--threads` path could
  produce different consensus reads from the same input — measured at 566 of 77,804 records
  (0.73%) on one library at `--max-reads-per-strand 2`.

  **Which reads are retained differs from previous releases** for any run that sets a cap.
  There is no way to fix the reproducibility bug while preserving the old selection, since the
  old selection was the bug. Runs that do not set a cap are unaffected and remain
  byte-identical. Ports [fgbio#1166](https://github.com/fulcrumgenomics/fgbio/pull/1166).

- **Breaking:** `codec --max-reads` now downsamples *after* filtering each strand to its most
  common alignment, and independently per strand, matching fgbio's
  `CodecConsensusCaller`. Previously the cap ran first, across a family that still mixed
  alignment patterns, so the majority pattern among the sampled reads could differ from the
  majority in the full family — the alignment filter then cut the family a second time and could
  push it below `--min-reads`, rejecting a family fgbio consenses. On a CODEC library this
  recovered 397 consensus records at `--max-reads 2` (103,144 → 103,541) and 61 at
  `--max-reads 3` (105,478 → 105,539). Runs that do not set `--max-reads` are unaffected.

### Bug Fixes

- `codec --stats` now writes the five codec-specific rows fgbio's `CallCodecConsensusReads
  --stats` writes — `consensus_reads_rejected_hdd`, `consensus_bases_emitted`,
  `consensus_duplex_bases_emitted`, `duplex_disagreement_base_count` and
  `duplex_disagreement_rate` — using fgbio's key names, descriptions and row order, so a diff
  of the two tools' stats files reports value differences rather than absent keys.
  `duplex_disagreement_rate` is the headline strand-concordance signal for a duplex run and
  previously had to be reconstructed by hand from per-read `ac`/`bc` tags
  ([#748](https://github.com/fulcrumgenomics/fgumi/issues/748)).

  Two counters behind those rows were also wrong. `consensus_bases_emitted` was never
  incremented and so reported 0 everywhere it was surfaced, including the run log. And
  `consensus_duplex_bases_emitted` / `duplex_disagreement_base_count` were accumulated before
  the high-duplex-disagreement check rather than after it, so molecules that were *rejected*
  for disagreeing were counted as emitted — inflating the logged `duplex_disagreement_rate` by
  exactly the templates it is meant to exclude. All three now count only emitted consensus
  reads, matching fgbio.

- Overlap clipping — how far a read is trimmed back for extending past its mate, in `simplex`,
  `duplex` and `codec` — now measures that distance in query bases rather than mixing query and
  reference distances. The mate boundary it clipped against was a *reference* coordinate built
  by adding the mate's trailing soft clip, a *query* distance, to the mate's alignment end.
  Those two spaces only agree across an ungapped alignment, so a pair that sequenced through
  into the adapter with an indel near the read's 3' end was mis-clipped: with a deletion at the
  boundary the read had no position there at all and the computed clip became the read's
  **entire length**, and with an insertion it under-clipped by the insertion's length. The clip
  is now the number of query bases the read has past the last reference position it shares with
  its mate, less the number the mate has, which is exact in the presence of indels and
  unchanged for every ungapped overlap
  ([#752](https://github.com/fulcrumgenomics/fgumi/issues/752), the fgumi side of
  [fgbio#1090](https://github.com/fulcrumgenomics/fgbio/issues/1090)).

  This changes consensus output on affected templates. A read that was clipped to nothing was
  banked under `raw_reads_rejected_for_zero_bases_post_trimming` and could orphan its mate; on
  a read-through family with a 1-base deletion three bases from the positive read's 3' end,
  `simplex` went from 6 of 6 raw reads rejected and no consensus emitted, to 6 of 6 used and
  both strands emitted.

- **Breaking:** `extract --threads N` now fails when the input FASTQs hold different numbers of
  records, matching the no-`--threads` path, which has always failed with "FASTQ sources out of
  sync". The threaded pipeline instead exited 0 on such a pair. On gzip and plain inputs the
  surplus records that shared a batch index with the shorter stream were silently discarded, and
  the rest were written as single-end fragments; measured on a synthetic pair of 100,150 and
  100,050 records, 100 records vanished with no warning and no non-zero exit. On BGZF inputs the
  surplus records were parked in the block merger and never released, so the run spun forever
  without producing output. A mismatched pair is what a truncated download or an interrupted
  upstream tool produces, so it is now rejected with a message naming which input ended first
  and how many records were left unmated. Matched inputs are unaffected and byte-identical
  ([#773](https://github.com/fulcrumgenomics/fgumi/issues/773)).

- `dedup --metrics` now reports the templates dropped by its template filter, broken out by
  reason. `dedup` is a read filter as well as a duplicate marker, but the drop counts were
  collected, merged across workers, and then discarded at the serialization boundary: a run
  that filtered out every input template wrote a row of zeros and logged only "Deduplication
  complete: 0 templates", with nothing to indicate records had been dropped or why. A
  per-reason summary is now also logged, so the drops are visible without `--metrics`
  ([#739](https://github.com/fulcrumgenomics/fgumi/issues/739)).

- `duplex --max-reads-per-strand 0` is now rejected at startup. It previously exited 0 having
  written an empty BAM, because a cap of zero empties every strand. `simplex` and `codec`
  already validated their equivalents.

### Features

- Boolean command-line flags now additionally accept `on`, `off`, `1`, and `0`, alongside the
  existing `true`/`false`/`yes`/`no`/`y`/`n`/`t`/`f`. All spellings remain case-insensitive, and
  values outside that set are still rejected.
- Boolean command-line flags now render a `true|false` placeholder in help, so `fgumi filter -h`
  shows `--memory-per-thread [<true|false>]` rather than `--memory-per-thread
  [<MEMORY_PER_THREAD>]`, which read as a request for a per-thread memory size.

## [0.5.0] - 2026-07-28

### Bug Fixes

- Write tool/metric index as index.md to fix broken readthedocs link ([#456](https://github.com/fulcrumgenomics/fgumi/pull/456))
- Make sequential and parallel assigners agree on UMI case ([#455](https://github.com/fulcrumgenomics/fgumi/pull/455))
- Pair duplex strands sharing an unclipped 5' coordinate ([#485](https://github.com/fulcrumgenomics/fgumi/pull/485))
- Correct consensus reverse/revcomp tag sets to match fgbio ConsensusTags ([#488](https://github.com/fulcrumgenomics/fgumi/pull/488))
- Score duplicates by Picard SUM_OF_BASE_QUALITIES (DEDUP-02)
- Match fgbio FilterConsensusReads parity (FILT-01/02/03/04)
- Match fgbio strict read-name UMI extraction (EXT-01/03/04) ([#489](https://github.com/fulcrumgenomics/fgumi/pull/489))
- Unmap reads when clipping consumes the whole alignment ([#492](https://github.com/fulcrumgenomics/fgumi/pull/492))
- Require both aD and bD to treat a read as duplex ([#495](https://github.com/fulcrumgenomics/fgumi/pull/495))
- IUPAC-aware, case-preserving complement via shared 256-byte LUT ([#491](https://github.com/fulcrumgenomics/fgumi/pull/491))
- Match fgbio CorrectUmis metrics and log level (COR-01/02/03/04) ([#503](https://github.com/fulcrumgenomics/fgumi/pull/503))
- Count empty molecule-end halves, orient duplex UMIs by R1 strand, guard malformed UMIs (DXM-01/02/03, SIM-01) ([#506](https://github.com/fulcrumgenomics/fgumi/pull/506))
- Match fgbio ReviewConsensusVariants output and MI handling (REV-01/02/03/04/05) ([#500](https://github.com/fulcrumgenomics/fgumi/pull/500))
- Accept non-terminal + and reject over-long reads in read structures (R2-RS-01, R2-RS-02) ([#496](https://github.com/fulcrumgenomics/fgumi/pull/496))
- Emit review rows in fgbio coordinate + MI/read-number order ([#501](https://github.com/fulcrumgenomics/fgumi/pull/501))
- Clip chimeric templates, soft-only mate window, drop --sort-order (R2-CLIP-02/03/04) ([#502](https://github.com/fulcrumgenomics/fgumi/pull/502))
- Narrow read-name sync suffix strip to fgbio parity ([#512](https://github.com/fulcrumgenomics/fgumi/pull/512))
- Panic in aOrNotB/ln_a_minus_b when a < b (R2-NUM-01) ([#507](https://github.com/fulcrumgenomics/fgumi/pull/507))
- Sort-order + error-rate guards and duplex rejection rows (CONS-01, DUP-01, R2-MET-05, R2-UCC-01) ([#508](https://github.com/fulcrumgenomics/fgumi/pull/508))
- Align TSV metric output with fgbio Metric format ([#498](https://github.com/fulcrumgenomics/fgumi/pull/498)) ([#504](https://github.com/fulcrumgenomics/fgumi/pull/504))
- Write SS sub-sort tag as <sort-order>:<sub-sort> for fgbio/samtools parity ([#514](https://github.com/fulcrumgenomics/fgumi/pull/514))
- Require query-grouped input (FILT3-02, CLIP3-05) ([#517](https://github.com/fulcrumgenomics/fgumi/pull/517))
- Finish fgbio float format + reads-threshold guards (DXM3-04, DXM3-06, SIMM3-02) ([#520](https://github.com/fulcrumgenomics/fgumi/pull/520))
- Emit fgbio KV metrics format instead of the wide table ([#513](https://github.com/fulcrumgenomics/fgumi/pull/513))
- Reject UMIs of differing length in all assigners (GRP-01) ([#510](https://github.com/fulcrumgenomics/fgumi/pull/510))
- Match fgbio ReviewConsensusVariants parity (REV3-01..15) ([#522](https://github.com/fulcrumgenomics/fgumi/pull/522))
- Count masked bases only for retained primary reads (FILT-05) ([#523](https://github.com/fulcrumgenomics/fgumi/pull/523))
- Emit @HD SO:unsorted to match fgbio ([#526](https://github.com/fulcrumgenomics/fgumi/pull/526))
- [**breaking**] Apply fgbio pre-group filter to simplex/codec, add --allow-unmapped ([#509](https://github.com/fulcrumgenomics/fgumi/pull/509))
- Synthesize @HD when input lacks one ([#527](https://github.com/fulcrumgenomics/fgumi/pull/527))
- Validate input sort order to prevent silent corruption (MERGE3-01) ([#519](https://github.com/fulcrumgenomics/fgumi/pull/519))
- Place secondary/supplementary reads at exact template coordinate via tc ([#529](https://github.com/fulcrumgenomics/fgumi/pull/529))
- Write SS sub-sort tag via SortOrder accessors (R2-HDR-01) ([#531](https://github.com/fulcrumgenomics/fgumi/pull/531))
- Grouping-key correctness — strand tie-break, unsuffixed MI, library/cell partition, reject duplex-to-simplex (DXM3-02/03/05/07, SIMM3-01) ([#532](https://github.com/fulcrumgenomics/fgumi/pull/532))
- Add reverse-orientation edges to the parallel paired assigner (GRP3-01) ([#525](https://github.com/fulcrumgenomics/fgumi/pull/525))
- Upgrade clipping on all template reads, not just the primary pair ([#570](https://github.com/fulcrumgenomics/fgumi/pull/570))
- Strand-normalize overlap clipping, count existing fixed clipping, honor SoftWithMask upgrade (CLIP3-01/02/03) ([#528](https://github.com/fulcrumgenomics/fgumi/pull/528))
- Detect quality encoding from all input FASTQs, not just the first (EXT3-01) ([#550](https://github.com/fulcrumgenomics/fgumi/pull/550))
- Honest missing-quality default + singleton desync warning (FASTQ3-02/03) ([#560](https://github.com/fulcrumgenomics/fgumi/pull/560))
- [**breaking**] Clamp codec/duplex scalar depth+error tags to fgbio's Short ceiling ([#552](https://github.com/fulcrumgenomics/fgumi/pull/552))
- Accept CRLF and unterminated final records (W9b: EXT3-06/07) ([#554](https://github.com/fulcrumgenomics/fgumi/pull/554))
- Align reject-reason labels with fgbio wording (CODEC3-08) ([#566](https://github.com/fulcrumgenomics/fgumi/pull/566))
- Soft-only overlap-clip boundary, MC-independent codec clip, fgbio-faithful quality masking ([#533](https://github.com/fulcrumgenomics/fgumi/pull/533))
- Emit spec sub-sort spelling `lexicographical` in @HD SS (SORT3-10) ([#567](https://github.com/fulcrumgenomics/fgumi/pull/567))
- Template-coordinate order via canonical fgumi-sort + hermetic tests ([#576](https://github.com/fulcrumgenomics/fgumi/pull/576))
- Recompute the BAM bin field after raw POS/CIGAR mutations (clip, zipper) ([#591](https://github.com/fulcrumgenomics/fgumi/pull/591))
- Count final FASTQ batch before publishing read_done ([#598](https://github.com/fulcrumgenomics/fgumi/pull/598))
- Reject degenerate CLI values instead of silently misbehaving ([#601](https://github.com/fulcrumgenomics/fgumi/pull/601))
- Reserve Phase-1 input serials under the input lock ([#600](https://github.com/fulcrumgenomics/fgumi/pull/600))
- Emit faithful duplex consensus tags ([#603](https://github.com/fulcrumgenomics/fgumi/pull/603))
- Do not count a failed UMI-assignment group as accepted ([#610](https://github.com/fulcrumgenomics/fgumi/pull/610))
- Write the BAI sidecar to the samtools path, not an extension-replaced one ([#607](https://github.com/fulcrumgenomics/fgumi/pull/607))
- Emit unmapped consensus header on the single-threaded path ([#602](https://github.com/fulcrumgenomics/fgumi/pull/602))
- Accept EB/EiB memory sizes instead of rejecting them as scientific notation ([#615](https://github.com/fulcrumgenomics/fgumi/pull/615))
- Name the tag-skipping flag after the tag it actually writes ([#617](https://github.com/fulcrumgenomics/fgumi/pull/617))
- Give parallel UMI assigners a persistent molecule-id counter ([#630](https://github.com/fulcrumgenomics/fgumi/pull/630))
- Fail the run when UMI assignment fails ([#631](https://github.com/fulcrumgenomics/fgumi/pull/631))
- [**breaking**] Group --no-umi orientation-agnostically like Picard MarkDuplicates ([#649](https://github.com/fulcrumgenomics/fgumi/pull/649))
- Position-bin placed-but-unmapped reads in the BAI ([#651](https://github.com/fulcrumgenomics/fgumi/pull/651))
- Error on an over-long read name instead of panicking ([#629](https://github.com/fulcrumgenomics/fgumi/pull/629))
- Don't declare a stage done while its items are still in flight ([#656](https://github.com/fulcrumgenomics/fgumi/pull/656))
- Join writer threads on every exit path ([#662](https://github.com/fulcrumgenomics/fgumi/pull/662))
- [**breaking**] Restore fgbio-identical near-tie calls by default ([#666](https://github.com/fulcrumgenomics/fgumi/pull/666))

### Documentation

- Correct --write-index threading note ([#464](https://github.com/fulcrumgenomics/fgumi/pull/464))
- Document MI tag value divergence between fgumi group and fgbio GroupReadsByUmi ([#499](https://github.com/fulcrumgenomics/fgumi/pull/499))
- Clear fgbio-parity doc tail across commands (W11) ([#558](https://github.com/fulcrumgenomics/fgumi/pull/558))
- Document that dedup filters templates like fgbio GroupReadsByUmi (DEDUP3-01) ([#565](https://github.com/fulcrumgenomics/fgumi/pull/565))
- Fix stale doctest crate paths in consensus/umi and gate doctests in CI ([#573](https://github.com/fulcrumgenomics/fgumi/pull/573))
- Fix broken intra-doc links and gate rustdoc in CI ([#574](https://github.com/fulcrumgenomics/fgumi/pull/574))
- Document EXT3-03 encoding-failure parity with fgbio ([#587](https://github.com/fulcrumgenomics/fgumi/pull/587))
- Fix private intra-doc link breaking the docs build ([#597](https://github.com/fulcrumgenomics/fgumi/pull/597))
- Point Zenodo DOI badge at the concept DOI ([#596](https://github.com/fulcrumgenomics/fgumi/pull/596))
- Correct four statements that are false of the current behavior ([#619](https://github.com/fulcrumgenomics/fgumi/pull/619))
- Document the CODEC model and its quality-masking options ([#616](https://github.com/fulcrumgenomics/fgumi/pull/616))
- Document that --no-umi still splits by strand of origin ([#648](https://github.com/fulcrumgenomics/fgumi/pull/648))

### Features

- Strip old-style /1 and /2 read-number suffixes from QNAME ([#486](https://github.com/fulcrumgenomics/fgumi/pull/486))
- Body error injection, template-coordinate sort fix, and correctness guards ([#541](https://github.com/fulcrumgenomics/fgumi/pull/541))
- Add --include-unmapped to pass through no-mapped-read templates ([#589](https://github.com/fulcrumgenomics/fgumi/pull/589))
- [**breaking**] Harden fgumi compare into a sound, faithful fgbio-parity oracle ([#530](https://github.com/fulcrumgenomics/fgumi/pull/530))
- Add clip preset and lock review-.txt comparison (CMP3-02/03) ([#548](https://github.com/fulcrumgenomics/fgumi/pull/548))
- UMI-in-read-name output and real BGZF for .gz paths ([#605](https://github.com/fulcrumgenomics/fgumi/pull/605))
- Add per-phase --sort-threads / --merge-threads ([#608](https://github.com/fulcrumgenomics/fgumi/pull/608))
- Accept query-grouped input with --allow-unmapped ([#620](https://github.com/fulcrumgenomics/fgumi/pull/620))
- Add --max-temp-files to tune the spill-file consolidation limit ([#643](https://github.com/fulcrumgenomics/fgumi/pull/643))
- Add -t/--target {umi,barcode} to correct RX or BC ([#624](https://github.com/fulcrumgenomics/fgumi/pull/624))
- Accept uncompressed SAM and stdin anywhere BAM is accepted ([#644](https://github.com/fulcrumgenomics/fgumi/pull/644))
- Accept --index-threshold always|never, reject unsatisfiable requests ([#632](https://github.com/fulcrumgenomics/fgumi/pull/632))

### Miscellaneous Tasks

- Auto-review stacked PRs on non-default base branches ([#453](https://github.com/fulcrumgenomics/fgumi/pull/453))
- Fail the docs build on dead internal links via mdbook-linkcheck2 ([#457](https://github.com/fulcrumgenomics/fgumi/pull/457))
- Run the whole workspace in tests + fix stale fgumi-sam revcomp assertions ([#569](https://github.com/fulcrumgenomics/fgumi/pull/569))
- [**breaking**] Honest MSRV in lockstep with the toolchain + let-chain adoption ([#575](https://github.com/fulcrumgenomics/fgumi/pull/575))
- Gate sort correctness against samtools ([#577](https://github.com/fulcrumgenomics/fgumi/pull/577))
- Compile-gate all features + nightly stress-tests ([#578](https://github.com/fulcrumgenomics/fgumi/pull/578))
- Add a Miri gate for the raw-pointer comparator unsafe ([#581](https://github.com/fulcrumgenomics/fgumi/pull/581))
- Remove two dead pipeline completion flags ([#657](https://github.com/fulcrumgenomics/fgumi/pull/657))

### Performance

- Stream consensus-read extraction via multi-interval query ([#584](https://github.com/fulcrumgenomics/fgumi/pull/584))
- Verify sort order in a single streaming pass ([#568](https://github.com/fulcrumgenomics/fgumi/pull/568))
- Stream records into the sort instead of an intermediate BAM ([#593](https://github.com/fulcrumgenomics/fgumi/pull/593))
- Bound sort-verify run comparison to O(order divergence) ([#594](https://github.com/fulcrumgenomics/fgumi/pull/594))
- Borrow reference bases in regenerate_alignment_tags ([#604](https://github.com/fulcrumgenomics/fgumi/pull/604))
- Narrow radix passes, reuse the stored queryname NUL, and borrow record bytes on ingest ([#606](https://github.com/fulcrumgenomics/fgumi/pull/606))
- Remove three per-block and per-read allocations ([#614](https://github.com/fulcrumgenomics/fgumi/pull/614))
- Derive the radix bound inside the first counting pass ([#622](https://github.com/fulcrumgenomics/fgumi/pull/622))
- Pool-integrate and optimize the coordinate --write-index merge ([#647](https://github.com/fulcrumgenomics/fgumi/pull/647))
- Validate mate CIGARs from the decoded key, not a second aux walk ([#639](https://github.com/fulcrumgenomics/fgumi/pull/639))
- Index the edit assigner's neighbour search ([#645](https://github.com/fulcrumgenomics/fgumi/pull/645))

### Refactor

- Consolidate read-name suffix stripping and assert cross-parser parity ([#572](https://github.com/fulcrumgenomics/fgumi/pull/572))
- Unify per-template clip/mate-repair across threading paths ([#582](https://github.com/fulcrumgenomics/fgumi/pull/582))
- Guard FASTQ boundaries completion on empty input queue ([#599](https://github.com/fulcrumgenomics/fgumi/pull/599))
- One BGZF header predicate, one open per compare input, and plain-gzip input ([#659](https://github.com/fulcrumgenomics/fgumi/pull/659))

### Testing

- Read stats as fgbio KV metrics in pre-group-filter test ([#585](https://github.com/fulcrumgenomics/fgumi/pull/585))
- Gate command output against its @HD sort-order claim ([#580](https://github.com/fulcrumgenomics/fgumi/pull/580))
- Skip float-parseable garbage in AF-fallback proptest ([#592](https://github.com/fulcrumgenomics/fgumi/pull/592))
- Make the SAM/stdin comparisons non-vacuous ([#663](https://github.com/fulcrumgenomics/fgumi/pull/663))

<!-- generated by git-cliff -->

## [0.4.0] - 2026-06-20

### Miscellaneous Tasks

- Ignore RUSTSEC-2024-0436 (paste unmaintained, tracked in #26) ([#444](https://github.com/fulcrumgenomics/fgumi/pull/444))

### Refactor

- [**breaking**] Remove deprecated --queue-memory* aliases ([#445](https://github.com/fulcrumgenomics/fgumi/pull/445))

<!-- generated by git-cliff -->

## [0.3.1] - 2026-06-17

### Bug Fixes

- Read process stdin directly in open_bgzf_reader ([#418](https://github.com/fulcrumgenomics/fgumi/pull/418))
- Emit per-base arrays and float error rates in consensus-reads ([#423](https://github.com/fulcrumgenomics/fgumi/pull/423))

### Features

- Support reading BAM input from stdin ([#415](https://github.com/fulcrumgenomics/fgumi/pull/415))
- Support reading BAM input from stdin for correct, codec, duplex, filter ([#419](https://github.com/fulcrumgenomics/fgumi/pull/419))

### Miscellaneous Tasks

- Add CodeRabbit config (assertive profile + path instructions) ([#392](https://github.com/fulcrumgenomics/fgumi/pull/392))

### Refactor

- Route group/dedup/clip stdin gate through BamIoOptions::validate ([#428](https://github.com/fulcrumgenomics/fgumi/pull/428))

### Styling

- Clear clippy --all-features --all-targets warnings ([#427](https://github.com/fulcrumgenomics/fgumi/pull/427))

<!-- generated by git-cliff -->

## [0.3.0] - 2026-06-10

### Bug Fixes

- Make root crate build cleanly with `--no-default-features` ([#314](https://github.com/fulcrumgenomics/fgumi/pull/314))
- Deterministic MoleculeId numbering via opt-in MI Assign stage ([#319](https://github.com/fulcrumgenomics/fgumi/pull/319))
- Address remaining review feedback from PR #323 ([#325](https://github.com/fulcrumgenomics/fgumi/pull/325))
- [**breaking**] Require SS:template-coordinate ([#337](https://github.com/fulcrumgenomics/fgumi/pull/337))
- Drop dense (max_ab × max_ba) grid that OOMs on cfDNA hot spots ([#359](https://github.com/fulcrumgenomics/fgumi/pull/359))
- Accept --compression-level 0 for uncompressed BAM ([#360](https://github.com/fulcrumgenomics/fgumi/pull/360)) ([#361](https://github.com/fulcrumgenomics/fgumi/pull/361))
- Use 128-bit composite hash for read-name keys ([#369](https://github.com/fulcrumgenomics/fgumi/pull/369))

### Documentation

- Use absolute URLs for logo images ([#324](https://github.com/fulcrumgenomics/fgumi/pull/324))
- Recommend uncompressed BAM input for streaming pipelines ([#362](https://github.com/fulcrumgenomics/fgumi/pull/362))

### Features

- Zstd as the default temp-spill codec ([#341](https://github.com/fulcrumgenomics/fgumi/pull/341))
- --parallel-group-min-templates with per-strategy auto thresholds ([#371](https://github.com/fulcrumgenomics/fgumi/pull/371))
- Variable-width template-coordinate sort key, zero-copy merge, and slimmer arena ([#375](https://github.com/fulcrumgenomics/fgumi/pull/375))
- Add host-aware --max-memory to pipeline commands ([#381](https://github.com/fulcrumgenomics/fgumi/pull/381))

### Miscellaneous Tasks

- Add publish dry-run to catch release-blocking bugs pre-merge ([#312](https://github.com/fulcrumgenomics/fgumi/pull/312))
- Add codecov.yml with project coverage threshold ([#374](https://github.com/fulcrumgenomics/fgumi/pull/374))
- Bump codecov-action to v6.0.2 to fix upload GPG verification ([#383](https://github.com/fulcrumgenomics/fgumi/pull/383))

### Performance

- Cache UMI tag position in DecodedRecord to avoid duplicate aux scan ([#343](https://github.com/fulcrumgenomics/fgumi/pull/343))
- Single-pass aux scan captures UMI position ([#334](https://github.com/fulcrumgenomics/fgumi/pull/334)) ([#351](https://github.com/fulcrumgenomics/fgumi/pull/351))
- Bypass libdeflater for deflate stored blocks ([#366](https://github.com/fulcrumgenomics/fgumi/pull/366))
- Pin flate2 zlib-rs backend to restore fast FASTQ decompression ([#387](https://github.com/fulcrumgenomics/fgumi/pull/387))

### Refactor

- Validate and consolidate SAM tag identifiers via SamTag ([#316](https://github.com/fulcrumgenomics/fgumi/pull/316))
- Extract fgumi-bam-io and fgumi-sort workspace crates ([#323](https://github.com/fulcrumgenomics/fgumi/pull/323))
- Migrate hand-rolled rejects writers to first-class secondary_output ([#332](https://github.com/fulcrumgenomics/fgumi/pull/332))
- Typed CodecConsensusError replaces substring matching ([#342](https://github.com/fulcrumgenomics/fgumi/pull/342))
- Replace dead Binomial::new Err arm with expect ([#363](https://github.com/fulcrumgenomics/fgumi/pull/363))
- Delegate ConsensusOutput heap-size estimate to owning type ([#368](https://github.com/fulcrumgenomics/fgumi/pull/368))
- Demote algorithm-internal info! logs to debug ([#367](https://github.com/fulcrumgenomics/fgumi/pull/367))

### Testing

- In-process Command::execute for Phase 1 commands ([#352](https://github.com/fulcrumgenomics/fgumi/pull/352)) ([#353](https://github.com/fulcrumgenomics/fgumi/pull/353))
- In-process Command::execute for Phase 2 commands ([#352](https://github.com/fulcrumgenomics/fgumi/pull/352)) ([#354](https://github.com/fulcrumgenomics/fgumi/pull/354))
- In-process Command::execute for Phase 4 commands ([#352](https://github.com/fulcrumgenomics/fgumi/pull/352)) ([#356](https://github.com/fulcrumgenomics/fgumi/pull/356))
- In-process follow-ups from Opus/Sonnet review of #352 ([#357](https://github.com/fulcrumgenomics/fgumi/pull/357))

<!-- generated by git-cliff -->

### Documentation

- Recommend uncompressed BAM (`bwa-mem3 mem --bam=0`) as the preferred `fgumi zipper` input format for streaming pipelines, with SAM kept as a fallback for aligners that can't emit BAM. Replaced the misleading "BAM input is discouraged" `warn!` on the stdin-BAM path with a neutral `info!`, and dropped the equivalent warning on the file-BAM path. Updated `zipper` CLI help/long_about and the getting-started, best-practices, performance-tuning, and migration-from-fgbio guides accordingly.

### Bug Fixes

- [**breaking**] `fgumi group`, `fgumi dedup`, and `fgumi downsample` now strictly require template-coordinate sorted input — the header must advertise `SO:unsorted`, `GO:query`, **and** `SS:template-coordinate`. The previous implementation accepted any `SO:unsorted GO:query` header even without `SS:template-coordinate`, which caused `fgumi extract` output (FASTQ-order, no `SS`) and other queryname-grouped BAMs to be silently treated as template-coordinate sorted. Because the streaming `RecordPositionGrouper` requires records sharing a position key to be consecutive, this could split a single true molecule across multiple position groups and assign distinct `MI` tags to reads that should share one. The `--allow-unmapped` queryname-sort shortcut has also been removed for the same reason. To migrate: insert `fgumi sort --order template-coordinate` between extract (or any non-TC source) and `fgumi group`/`dedup`/`downsample`.

### Refactor

- Extracted the sort engine into the new `fgumi-sort` crate and the BAM-pipeline I/O layer into the new `fgumi-bam-io` crate. The main `fgumi` binary now consumes both as workspace dependencies; behavior is unchanged.

## [0.2.0] - 2026-04-22

### Bug Fixes

- Add fgumi-simd-fastq to publish list and verify completeness ([#257](https://github.com/fulcrumgenomics/fgumi/pull/257))
- Take last `:`-separated field as UMI from read name ([#264](https://github.com/fulcrumgenomics/fgumi/pull/264))
- [**breaking**] Rename sort-key tag from pa to tc to avoid bwa-mem pa:f collision ([#270](https://github.com/fulcrumgenomics/fgumi/pull/270))
- Emit consecutive MI integers 0..N-1 ([#273](https://github.com/fulcrumgenomics/fgumi/pull/273))
- Cap metric memory with per-thread accumulators ([#285](https://github.com/fulcrumgenomics/fgumi/pull/285)) ([#287](https://github.com/fulcrumgenomics/fgumi/pull/287))
- Suppress deadlock false positive when all queues empty ([#297](https://github.com/fulcrumgenomics/fgumi/pull/297))
- Stream rejects to disk in simplex/duplex/codec/correct ([#293](https://github.com/fulcrumgenomics/fgumi/pull/293))
- Apply --unmapped-fraction to mapped-reads output ([#304](https://github.com/fulcrumgenomics/fgumi/pull/304))
- Use htsjdk-compatible Murmur3 for downsample selection ([#306](https://github.com/fulcrumgenomics/fgumi/pull/306))
- Preserve /A /B strand suffix in paired-UMI MI keys ([#308](https://github.com/fulcrumgenomics/fgumi/pull/308))

### Documentation

- Add EM-Seq user guide ([#171](https://github.com/fulcrumgenomics/fgumi/pull/171))
- Add TAPs guide and update EM-Seq guide for --methylation-mode ([#174](https://github.com/fulcrumgenomics/fgumi/pull/174))
- Correct insert complexity and add micro-bench ([#265](https://github.com/fulcrumgenomics/fgumi/pull/265))
- Fix broken doctests in commands modules ([#300](https://github.com/fulcrumgenomics/fgumi/pull/300))

### Features

- Add EM-Seq methylation-aware consensus calling ([#168](https://github.com/fulcrumgenomics/fgumi/pull/168))
- Add EM-Seq methylation filters and performance improvements ([#169](https://github.com/fulcrumgenomics/fgumi/pull/169))
- Add --restore-unconverted-bases flag for EM-seq ([#170](https://github.com/fulcrumgenomics/fgumi/pull/170))
- Add --methylation-mode for EM-Seq/TAPs consensus ([#172](https://github.com/fulcrumgenomics/fgumi/pull/172))
- Add --methylation-mode to filter for conversion fraction ([#173](https://github.com/fulcrumgenomics/fgumi/pull/173))
- Add --methylation-mode to simulate subcommands ([#263](https://github.com/fulcrumgenomics/fgumi/pull/263))
- Auto-detect BAM input on stdin via BGZF magic ([#267](https://github.com/fulcrumgenomics/fgumi/pull/267))
- Replace --mode with orthogonal flags + add --command preset ([#276](https://github.com/fulcrumgenomics/fgumi/pull/276))
- Add --async-reader flag for prefetch I/O on input BAM ([#261](https://github.com/fulcrumgenomics/fgumi/pull/261))
- Distribute spill files across multiple temp dirs ([#284](https://github.com/fulcrumgenomics/fgumi/pull/284))
- Additive API surface ([#288](https://github.com/fulcrumgenomics/fgumi/pull/288))
- Restore --command preset for per-stage compare defaults ([#307](https://github.com/fulcrumgenomics/fgumi/pull/307))

### Performance

- Speed up --restore-unconverted-bases hot path ([#271](https://github.com/fulcrumgenomics/fgumi/pull/271))
- Async prefetch reader + POSIX_FADV_SEQUENTIAL for BAM/FASTQ inputs ([#258](https://github.com/fulcrumgenomics/fgumi/pull/258))
- Restore unconverted bases on raw BAM bytes ([#274](https://github.com/fulcrumgenomics/fgumi/pull/274))
- Follow-up speedups + SIMD nibble2base ([#282](https://github.com/fulcrumgenomics/fgumi/pull/282))
- Migrate RecordBuf hot paths to raw-byte accessors ([#305](https://github.com/fulcrumgenomics/fgumi/pull/305))

### Refactor

- Migrate fgumi to new raw-bam view/editor API ([#279](https://github.com/fulcrumgenomics/fgumi/pull/279))
- [**breaking**] Narrow re-exports + partial free-fn demotion ([#280](https://github.com/fulcrumgenomics/fgumi/pull/280))
- Use RawRecord methods in restore_unconverted_bases_in_raw_record ([#286](https://github.com/fulcrumgenomics/fgumi/pull/286))
- PerThreadAccumulator for all per-batch metric collection ([#290](https://github.com/fulcrumgenomics/fgumi/pull/290))
- Migrate internals to RawRecord; drop RecordBuf variants ([#291](https://github.com/fulcrumgenomics/fgumi/pull/291))
- Migrate commands, storage, and pipeline to raw-byte records ([#292](https://github.com/fulcrumgenomics/fgumi/pull/292))
- [**breaking**] Collapse Template/DecodedRecord to raw-only; drop dead RecordBuf helpers ([#294](https://github.com/fulcrumgenomics/fgumi/pull/294))
- Migrate workspace tests to fgumi_raw_bam SamBuilder ([#295](https://github.com/fulcrumgenomics/fgumi/pull/295))
- [**breaking**] Delete vendored bam_codec; migrate simulate; propagate all remaining 48-commit work ([#296](https://github.com/fulcrumgenomics/fgumi/pull/296))

### Testing

- Benchmarks + proptests + edge cases ([#281](https://github.com/fulcrumgenomics/fgumi/pull/281))

<!-- generated by git-cliff -->

### Bug Fixes

- Cap `fgumi group` metric memory by merging per-position-group counts into per-thread accumulators instead of a `SegQueue` that grew one `AHashMap` per position group ([#285](https://github.com/fulcrumgenomics/fgumi/issues/285)).
- Replace unbounded `SegQueue<CollectedXxxMetrics>` buffering in `filter`, `clip`, `correct`, `simplex`, `duplex`, and `codec` with a shared `PerThreadAccumulator` helper, capping retained metric memory at `O(threads × distinct keys)` across all pipeline commands. Rejects buffering in the consensus commands is unchanged and tracked separately.

### Breaking Changes

- Rename the template-coordinate sort-key tag written by `fgumi zipper` from `pa` to `tc` to avoid collision with bwa-mem's `pa:f` (primary-alignment score fraction) ([#268](https://github.com/fulcrumgenomics/fgumi/issues/268)). The `missing_pa_tag` dedup metric field is renamed to `missing_tc_tag`. Pre-0.2.0 fgumi-zippered BAMs carrying the legacy `pa` tag must be re-zippered before `fgumi dedup` will accept them; BAMs zippered by 0.2.0 or later carry `tc` by default and need no migration. Renaming the tag by hand is an alternative to re-zippering, but only the legacy sort key itself — the six-element `pa:B:i` array on secondary and supplementary reads — may be renamed to `tc`: bwa-mem's `pa:f` on primary reads is a different tag, and renaming it destroys alignment metadata and leaves a `tc` of the wrong type. Zippering with the skip flag (`--skip-pa-tags` before 0.5.0, `--skip-tc-tags` from 0.5.0) only stops zipper from adding a sort-key tag of its own on any release; it does not strip a tag the input already carries. Unless the input supplied one, the secondary and supplementary reads come out with no `tc`, which is what `fgumi dedup` checks on those reads, so it rejects that output too — re-zipper without the flag. Note this release renamed only the tag and the metric: the `fgumi zipper` flag stayed spelled `--skip-pa-tags` through 0.4.0 and was renamed to `--skip-tc-tags` in 0.5.0 ([#617](https://github.com/fulcrumgenomics/fgumi/pull/617)). This entry originally claimed the flag rename landed here; corrected in [#679](https://github.com/fulcrumgenomics/fgumi/issues/679).

## [0.1.3] - 2026-04-11

### Bug Fixes

- Use monotonic counter for chunk file naming during consolidation ([#178](https://github.com/fulcrumgenomics/fgumi/pull/178))
- Exclude BAM bin field from core field comparison ([#208](https://github.com/fulcrumgenomics/fgumi/pull/208))
- Remove unused --sort-order flag from codec and simplex ([#209](https://github.com/fulcrumgenomics/fgumi/pull/209))
- Allow explicit true/false values on all boolean flags ([#210](https://github.com/fulcrumgenomics/fgumi/pull/210))
- Use semantic integer comparison for BAM tag values ([#214](https://github.com/fulcrumgenomics/fgumi/pull/214))
- Dedup --no-umi OOM on production WES data ([#231](https://github.com/fulcrumgenomics/fgumi/pull/231))
- Replace panic!() with graceful error handling in production code ([#223](https://github.com/fulcrumgenomics/fgumi/pull/223))
- Correct Zenodo DOI badge link in README ([#250](https://github.com/fulcrumgenomics/fgumi/pull/250))
- Abort pipeline on deadlock detection when recovery is disabled ([#252](https://github.com/fulcrumgenomics/fgumi/pull/252))
- Prevent pipeline deadlock when held items block reorder buffer progress ([#251](https://github.com/fulcrumgenomics/fgumi/pull/251))
- Prevent OOM and group flush timeout in unified pipeline ([#253](https://github.com/fulcrumgenomics/fgumi/pull/253))

### Documentation

- Improve cell barcode documentation for group and dedup commands ([#177](https://github.com/fulcrumgenomics/fgumi/pull/177))
- Update bam_codec comments to reflect noodles#364 closure ([#182](https://github.com/fulcrumgenomics/fgumi/pull/182))
- Update fulcrum genomics logo with light/dark theme support ([#194](https://github.com/fulcrumgenomics/fgumi/pull/194))
- Add trait overview table and extension guide for unified pipeline ([#222](https://github.com/fulcrumgenomics/fgumi/pull/222))
- Add mdBook documentation site with FG branding ([#243](https://github.com/fulcrumgenomics/fgumi/pull/243))
- Describe fgumi as a research preview instead of alpha ([#248](https://github.com/fulcrumgenomics/fgumi/pull/248))

### Features

- Add CB (cellular barcode) to template-coordinate sort key ([#160](https://github.com/fulcrumgenomics/fgumi/pull/160))
- Accept BAM input for mapped reads ([#181](https://github.com/fulcrumgenomics/fgumi/pull/181)) ([#183](https://github.com/fulcrumgenomics/fgumi/pull/183))
- Add SIMD-accelerated FASTQ parsing via fgumi-simd-fastq crate ([#180](https://github.com/fulcrumgenomics/fgumi/pull/180))
- Add fgumi merge command with loser tree ([#186](https://github.com/fulcrumgenomics/fgumi/pull/186))
- Add --includelist option to simulate fastq-reads ([#198](https://github.com/fulcrumgenomics/fgumi/pull/198))
- Add simplex-metrics command for simplex sequencing QC ([#195](https://github.com/fulcrumgenomics/fgumi/pull/195))
- Add position group size metrics and --metrics prefix output ([#232](https://github.com/fulcrumgenomics/fgumi/pull/232))
- Accept yes/no/y/n/t/f as boolean flag values ([#235](https://github.com/fulcrumgenomics/fgumi/pull/235))
- Add --max-memory=auto with system memory detection ([#236](https://github.com/fulcrumgenomics/fgumi/pull/236))

### Miscellaneous Tasks

- Pin GitHub Actions to full-length commit SHAs ([#215](https://github.com/fulcrumgenomics/fgumi/pull/215))
- Add cargo-audit security job to CI workflow ([#221](https://github.com/fulcrumgenomics/fgumi/pull/221))

### Performance

- Improve multi-threaded sort scaling ([#187](https://github.com/fulcrumgenomics/fgumi/pull/187))
- Replace LSD with MSD hybrid radix sort for template-coordinate ([#191](https://github.com/fulcrumgenomics/fgumi/pull/191))
- Replace RecordBuf with raw byte comparison for compare-bams ([#197](https://github.com/fulcrumgenomics/fgumi/pull/197))
- Reuse buffers in merge phase to reduce allocations ([#219](https://github.com/fulcrumgenomics/fgumi/pull/219))
- Optimize sort pipeline with LoserTree merge, EMBEDDED_IN_RECORD, and queryname specifiers ([#217](https://github.com/fulcrumgenomics/fgumi/pull/217))
- Eliminate RecordBuf re-encode bottleneck with raw-byte merge ([#228](https://github.com/fulcrumgenomics/fgumi/pull/228))
- Implement N+2 worker-pool model for parallel sort I/O ([#242](https://github.com/fulcrumgenomics/fgumi/pull/242))
- Redesign phase 2 work stealing and bound rayon to --threads ([#247](https://github.com/fulcrumgenomics/fgumi/pull/247))
- Add memory probes and force mimalloc arena collection ([#249](https://github.com/fulcrumgenomics/fgumi/pull/249))
- Bounded BGZF FASTQ pipeline with memory backpressure ([#244](https://github.com/fulcrumgenomics/fgumi/pull/244))

### Refactor

- Introduce ChunkNamer to centralize temp file naming ([#179](https://github.com/fulcrumgenomics/fgumi/pull/179))
- Remove vendored BAM decoder, use noodles Reader API ([#185](https://github.com/fulcrumgenomics/fgumi/pull/185))
- Use ClippingMode enum instead of String for --clipping-mode ([#218](https://github.com/fulcrumgenomics/fgumi/pull/218))
- Eliminate RecordBuf duplication by converting to raw-byte processing ([#229](https://github.com/fulcrumgenomics/fgumi/pull/229))
- Replace all unwrap() calls in src/commands/ with expect() ([#224](https://github.com/fulcrumgenomics/fgumi/pull/224))
- Replace all unwrap() calls in src/lib/ with expect() ([#226](https://github.com/fulcrumgenomics/fgumi/pull/226))
- Remove customizable tag options in favor of SAM spec standard tags ([#240](https://github.com/fulcrumgenomics/fgumi/pull/240))
- Remove dead rayon code paths superseded by N+2 pool ([#246](https://github.com/fulcrumgenomics/fgumi/pull/246))
- Introduce SamTag newtype for two-character BAM tag fields ([#241](https://github.com/fulcrumgenomics/fgumi/pull/241))

### Revert

- Restore --max-memory default to 768M ([#245](https://github.com/fulcrumgenomics/fgumi/pull/245))

### Testing

- Add end-to-end regression tests using simulate and compare ([#227](https://github.com/fulcrumgenomics/fgumi/pull/227))

<!-- generated by git-cliff -->

## [0.1.2] - 2026-03-06

### Bug Fixes

- Clamp compute_position fallback and validate sort-order ([#156](https://github.com/fulcrumgenomics/fgumi/pull/156))
- Expand ci-fmt and ci-lint to all workspace crates ([#162](https://github.com/fulcrumgenomics/fgumi/pull/162))

### Documentation

- Add noodles PR links to vendored/raw-record comments ([#159](https://github.com/fulcrumgenomics/fgumi/pull/159))

### Features

- Add --allow-unmapped flag for grouping unmapped reads by UMI ([#39](https://github.com/fulcrumgenomics/fgumi/pull/39))

### Miscellaneous Tasks

- Lockstep workspace versions and fix publish workflow ([#132](https://github.com/fulcrumgenomics/fgumi/pull/132))
- Bump noodles in the all-cargo-deps group ([#131](https://github.com/fulcrumgenomics/fgumi/pull/131))

### Refactor

- Improve code reuse, quality, and efficiency in fgumi-metrics ([#130](https://github.com/fulcrumgenomics/fgumi/pull/130))
- Remove dead code and unify duplicated logic in fgumi-consensus ([#139](https://github.com/fulcrumgenomics/fgumi/pull/139))
- Consolidate duplicated hash logic and remove dead code ([#140](https://github.com/fulcrumgenomics/fgumi/pull/140))
- Remove dead code and improve efficiency in consensus commands ([#154](https://github.com/fulcrumgenomics/fgumi/pull/154))
- Extract complement_base_preserve_case and remove unnecessary binding ([#142](https://github.com/fulcrumgenomics/fgumi/pull/142))
- Deduplicate core lib modules and remove redundant state ([#151](https://github.com/fulcrumgenomics/fgumi/pull/151))
- Extract generic verify helper and deduplicate test code ([#152](https://github.com/fulcrumgenomics/fgumi/pull/152))
- Deduplicate simulate utilities and clip header logic ([#155](https://github.com/fulcrumgenomics/fgumi/pull/155))
- Deduplicate utilities and hoist per-record hasher construction ([#149](https://github.com/fulcrumgenomics/fgumi/pull/149))
- Deduplicate scheduler constants and shared functions ([#150](https://github.com/fulcrumgenomics/fgumi/pull/150))
- Replace TagFamilySizeMetric with FamilySizeMetrics and remove dead parameter ([#153](https://github.com/fulcrumgenomics/fgumi/pull/153))
- Remove dead TemplateCoordinateKey and compare_template_coordinate_raw ([#161](https://github.com/fulcrumgenomics/fgumi/pull/161))

<!-- generated by git-cliff -->

## [0.1.1] - 2026-02-27

### Bug Fixes

- Write BGZF EOF explicitly in pipeline instead of EofWriter ([#126](https://github.com/fulcrumgenomics/fgumi/pull/126))
- Collapse input read group attributes into consensus output header ([#128](https://github.com/fulcrumgenomics/fgumi/pull/128))
- Replace no-op writer.finish(&header) with proper BAM writer finalization ([#127](https://github.com/fulcrumgenomics/fgumi/pull/127))

### Documentation

- Add Zenodo DOI badge to README ([#119](https://github.com/fulcrumgenomics/fgumi/pull/119))
- Add Bioconda badge to README ([#123](https://github.com/fulcrumgenomics/fgumi/pull/123))

### Features

- Make --ref optional to skip reference loading for unmapped reads ([#122](https://github.com/fulcrumgenomics/fgumi/pull/122))
- Add --no-umi mode for position-only grouping ([#56](https://github.com/fulcrumgenomics/fgumi/pull/56))

### Miscellaneous Tasks

- Remove temporary publish=false overrides from release-plz config ([#116](https://github.com/fulcrumgenomics/fgumi/pull/116))
- Bump the all-cargo-deps group with 6 updates ([#120](https://github.com/fulcrumgenomics/fgumi/pull/120))

### Refactor

- Move RawRecord/RawBamReader to fgumi-raw-bam crate ([#124](https://github.com/fulcrumgenomics/fgumi/pull/124))

### Testing

- Add integration tests for review and zipper commands ([#117](https://github.com/fulcrumgenomics/fgumi/pull/117))

<!-- generated by git-cliff -->

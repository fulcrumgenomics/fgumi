# Changelog

All notable changes to this project will be documented in this file.

## [0.10.0] - 2027-01-02

### Bug Fixes

- Never compare UMIs across dash layouts in edit and adjacency grouping ([#1160](https://github.com/fulcrumgenomics/fgumi/pull/1160))

### Documentation

- Fix extract --inputs examples and adjacency count-rule wording ([#1137](https://github.com/fulcrumgenomics/fgumi/pull/1137))
- Note adjacency's fgbio count rule and fix runall extract flag names ([#1145](https://github.com/fulcrumgenomics/fgumi/pull/1145))

### Features

- [**breaking**] Join half-mapped templates to the molecule they copy by default ([#1209](https://github.com/fulcrumgenomics/fgumi/pull/1209))
  - `group` and `dedup` stop with an error on an unmapped read whose mate is mapped but which has no MC tag, where they used to group the template or drop the read. Run `fgumi zipper` to add MC tags, then `fgumi sort --order template-coordinate`.  * feat(metrics): add grouping metrics with half-mapped join counts  Add UmiGroupingHalfMappedMetrics: fgbio's five grouping columns followed by counts of the half-mapped templates a join saw, joined at the lower or upper end, left ambiguous, matched to nothing, or found late, and how many of the joins were to a molecule across contigs. Add a fixed-order word form of TemplateFilterCounts so the counts can be stored outside memory.  * feat(group)!: join half-mapped templates to the molecule they copy by default  By default, group holds each contig's half-mapped templates (stamped first by zipper, its default) and gives each the MI of the molecule it copies, writing it inside that molecule with the molecule's tc. One that copies nothing, or is as close to two molecules, is written at the end of its contig with the one-primary tc.  Which molecule a half-mapped template copies is decided in one place, EndCopies, by the rule --strategy applies to full pairs: a UMI at an end links the closest UMI of the pairs there, within --edits and, under adjacency and paired, by the assigner's count test (now

### Performance

- Index single-layout dashed UMI pools on their bases ([#1164](https://github.com/fulcrumgenomics/fgumi/pull/1164))
- Find edit and adjacency neighbours by enumeration for large position groups ([#1166](https://github.com/fulcrumgenomics/fgumi/pull/1166))
- [**breaking**] Run large k>=2 neighbour discovery on a shared thread pool ([#1167](https://github.com/fulcrumgenomics/fgumi/pull/1167))
  - the fgumi-umi assigners no longer take a thread count. The constructor AdjacencyUmiAssigner::new and the factory Strategy::new_assigner_full drop the argument; the constructor PairedUmiAssigner::new_with_threads becomes new_with_index_threshold without it; and the removed factory Strategy::new_assigner_with_threads has no direct equivalent. To share threads, build one AssignerPool::new(n) per run and pass it to the factory Strategy::new_assigner_with_pool, or attach it with .with_pool(pool) to a SimpleErrorUmiAssigner or AdjacencyUmiAssigner. The pool parallelises only large neighbour-hash edge discovery at two or more mismatches; the threaded adjacency scan and the paired assigner's private pool have no replacement, and that work now runs on the calling thread. Output is identical at every thread count, so in fgumi group and dedup, flagged --strategy edit, adjacency and identity runs at --threads > 1 now get the sequential MI numbering, which can differ from earlier releases.  * perf(umi): choose neighbour-hash for adjacency at k>=2 by the scan's pair count  Adjacency at two or more mismatches now compares the pairs its count-gated scan would visit (scan_pairs, computed from the position's counts) with neighbour-hash's U * N probes: neighbour-hash is chosen when 5 * N * U < P and the existing k>=2 density guard holds, shared with Edit through MultiMismatchCost. k=1 never computes the pair count.  Fit on the adjacency k=2 rows of EC2 c6a.8xlarge runs 1 to 3, with P from the bench's new FGUMI_BENCH_PAIRS mode: L12 rows where neighbour-hash lost by more than 8% have P / (N * U) <= 4.33, and the wins to take (L12 7,268 distinct, singleton-heavy 5,540, the run 2 deep pool at 8,361 to 11,185) have >= 5.79, so ADJ_NH_PAIR_COST = 5 (no power of two fits). With the density guard no losing row is admitted and 13 of 14 winning rows are; the guard keeps every L8 k=2 row above 3,237 distinct (1.14 to 3.04x slower) off neighbour-hash, forgoing one L8 win (38,134 distinct, 0.83x). The run 2 deep row at 4,101 distinct is admitted at 1.07x, within noise. k=3 adjacency is unmeasured.  * perf(umi): run large k>=2 neighbour-hash discovery on a shared pool  * perf(group): build one assigner pool per run and route only paired through the parallel flags  `group` and `dedup` now build one `--threads`-sized `AssignerPool` per stage and hand it to every batch's assigner via `new_assigner_with_pool`, so large k>=2 neighbour-hash discovery shares a single lazily built pool.  `--allow-unmapped` and `--parallel-group-min-templates` now select the parallel assigner for `--strategy paired` only; `should_use_parallel` returns false for every other strategy and `create_umi_assigner`'s parallel arm is `ParallelPairedAssigner` alone. Paired behaviour is unchanged.  Flagged `-s edit` and `-s adjacency` runs at `--threads > 1` now get the sequential MI numbering; the partitions are unchanged. For edit, adjacency and identity, `--parallel-group-min-templates` no longer changes the assigner, and setting it logs a warning; `--allow-unmapped` still controls unmapped filtering. A new test confirms that `ParallelIdentityAssigner` already hands out the same molecule ids as the sequential identity assigner (plain, dashed, mixed-case and invalid UMIs), so flagged identity runs keep their MI numbering.  * test(umi): bench the shared-pool discovery arms  * perf(umi): number edit components by index rather than by string  When the edit assigner rebuilds a large group by neighbour-hash or the N-gram index, the post-discovery work ran serially on strings: it cloned every distinct UMI into a per-component BTreeSet, sorted the sets by their smallest string, and looked each input up in a String-keyed map. On large groups at --edits 2 this serial tail left the discovery pool idle.  The rebuild now yields a union-find root per distinct index, ranks the distinct UMIs once by string (sorting on an inline 8-byte prefix, falling back to the whole string on ties), numbers each component from next_id() at its smallest member, and maps each input position to its id through the distinct index recorded when the UMI was first seen. The ids and their order are unchanged; the incremental set-merge path is untouched. A new test pins the rebuilt ids to the merge path's, with invalid and mixed-case UMIs.  Bound retained adjacency neighbour lists across concurrent positions sharing one AssignerPool. A non-blocking lease admits one retained-list position and stays with its lists through the graph walk; contenders use complete on-demand lookups. Cap-trip and failed-build fallbacks return admission. Document the aggregate 2^24-entry cap, conservative 512 MiB capacity bound on 64-bit targets, per-position headers, and separate working allocations. Concurrent live-list and exact-ID parity tests cover admission and refunds.  Make shared-pool concurrency tests unwind-safe on worker startup and discovery failures while preserving concurrent execution and live-list admission checks.
- [**breaking**] Thread every UMI strategy on the shared pool and delete the parallel assigners ([#1168](https://github.com/fulcrumgenomics/fgumi/pull/1168))
  - the group option parallel-group-min-templates is still accepted but is ignored, with a warning logged once per run. The allow-unmapped option no longer selects a UMI assigner; it controls unmapped-read filtering and allows query-grouped input that is rejected without it. Runs with --strategy paired at --threads above 1 that used either option now get the MI numbering of a --threads 1 run, which can differ from earlier releases.  * test(umi): port the parallel-assigner tests to the unified assigners  Port the parallel assigners' tests to the sequential assigners with a shared pool. Each former parallel-vs-sequential scenario now requires neighbour-hash forced onto a 2-thread pool (and the production pooled builder) to give exactly the NeighbourHash::Never molecule ids, plus the fgbio paired oracle table and the dash-layout naive fgbio oracle where they apply. The dash_parity module moves to fgumi-umi, the paired parity proptests now re-run each pooled assigner, and the umi::assign_umis tests use Pooled assigners in place of the parallel ones. Tests of the parallel union-find and edge-discovery wrappers are not ported; those internals go with the parallel module.  * refactor(umi)!: delete the parallel UMI assigners  Every strategy now builds its sequential assigner on the run's shared pool through Strategy::new_assigner_with_pool, and the parallel assigners' tests were ported to fgumi-umi, so src/lib/umi/parallel_assigner.rs had no callers.  Also remove neighbour_hash::discover_edges_par, which only its own tests called; drop the unused no_umi argument from the --parallel-group-min-templates deprecation warning; and rewrite the umi_assigner_threshold bench around the sequential and pooled arms, adding pooled arms for the 9+9 prefixed paired sweep shape.
- Fit the shared-pool routing thresholds on EC2 ([#1169](https://github.com/fulcrumgenomics/fgumi/pull/1169))
- Send k>=2 discovery to pooled neighbour-hash when it is cheaper there ([#1173](https://github.com/fulcrumgenomics/fgumi/pull/1173))

<!-- generated by git-cliff -->

## [0.9.0] - 2026-10-27

<!-- generated by git-cliff -->

## [0.8.0] - 2026-10-18

### Bug Fixes

- [**breaking**] Reverse the methylation counts with the Consensus tag set ([#1011](https://github.com/fulcrumgenomics/fgumi/pull/1011))
  - zipper --tags-to-reverse Consensus now also reverses cu, ct, au, at, bu and bt, and fgumi_umi::TagSets::CONSENSUS_REVERSE lists those six tags after fgbio's eight; a pipeline that reverses with both zipper Consensus and filter --reverse-per-base-tags now reverses those counts twice as well, so reverse in only one of the two.
- Report mixed UMI lengths as an error instead of panicking ([#1030](https://github.com/fulcrumgenomics/fgumi/pull/1030))

### Features

- Typed-step pipeline foundation ([#870](https://github.com/fulcrumgenomics/fgumi/pull/870))
- Declarative chain-builder layer + group --threads pilot ([#872](https://github.com/fulcrumgenomics/fgumi/pull/872))

### Performance

- Use fixed-seed ahash on hot per-item maps to remove RandomState global-counter contention ([#865](https://github.com/fulcrumgenomics/fgumi/pull/865))

<!-- generated by git-cliff -->

## [0.7.0] - 2026-08-24

### Documentation

- Clarify the paired strategy never actually uses the index ([#856](https://github.com/fulcrumgenomics/fgumi/pull/856))

<!-- generated by git-cliff -->

## [0.6.0] - 2026-08-14

<!-- generated by git-cliff -->

## [0.5.0] - 2026-07-28

### Bug Fixes

- Make sequential and parallel assigners agree on UMI case ([#455](https://github.com/fulcrumgenomics/fgumi/pull/455))
- Correct consensus reverse/revcomp tag sets to match fgbio ConsensusTags ([#488](https://github.com/fulcrumgenomics/fgumi/pull/488))
- Match fgbio ReviewConsensusVariants output and MI handling (REV-01/02/03/04/05) ([#500](https://github.com/fulcrumgenomics/fgumi/pull/500))
- Reject UMIs of differing length in all assigners (GRP-01) ([#510](https://github.com/fulcrumgenomics/fgumi/pull/510))

### Documentation

- Fix stale doctest crate paths in consensus/umi and gate doctests in CI ([#573](https://github.com/fulcrumgenomics/fgumi/pull/573))

### Features

- Accept --index-threshold always|never, reject unsatisfiable requests ([#632](https://github.com/fulcrumgenomics/fgumi/pull/632))

### Performance

- Encode each UMI once in the sequential assigners ([#623](https://github.com/fulcrumgenomics/fgumi/pull/623))
- Cut the paired assigner's per-UMI encoding, allocation, and iteration ([#625](https://github.com/fulcrumgenomics/fgumi/pull/625))
- Index the edit assigner's neighbour search ([#645](https://github.com/fulcrumgenomics/fgumi/pull/645))

### Testing

- Pin id assignment in assign_with_invalid_fallback ([#638](https://github.com/fulcrumgenomics/fgumi/pull/638))

<!-- generated by git-cliff -->

## [0.4.0] - 2026-06-20

<!-- generated by git-cliff -->

## [0.3.1] - 2026-06-17

<!-- generated by git-cliff -->

## [0.3.0] - 2026-06-10

### Bug Fixes

- Deterministic MoleculeId numbering via opt-in MI Assign stage ([#319](https://github.com/fulcrumgenomics/fgumi/pull/319))

<!-- generated by git-cliff -->

## [0.2.0] - 2026-04-22

<!-- generated by git-cliff -->

## [0.1.3] - 2026-04-11

### Refactor

- Replace all unwrap() calls in crates/ with expect() ([#225](https://github.com/fulcrumgenomics/fgumi/pull/225))

<!-- generated by git-cliff -->

## [0.1.2] - 2026-03-06

### Bug Fixes

- Expand ci-fmt and ci-lint to all workspace crates ([#162](https://github.com/fulcrumgenomics/fgumi/pull/162))

### Miscellaneous Tasks

- Lockstep workspace versions and fix publish workflow ([#132](https://github.com/fulcrumgenomics/fgumi/pull/132))

### Refactor

- Improve code quality and efficiency in fgumi-umi ([#137](https://github.com/fulcrumgenomics/fgumi/pull/137))
- Use binary search for count_index and deduplicate MoleculeId formatting ([#146](https://github.com/fulcrumgenomics/fgumi/pull/146))

<!-- generated by git-cliff -->

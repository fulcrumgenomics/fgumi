//! Microbenchmark: parallel vs sequential UMI assigner at varying group sizes.
//!
//! Produces the per-strategy crossover points backing the `auto` mode of the
//! `--parallel-group-min-templates` flag in `src/lib/commands/group.rs` (see
//! `parallel_threshold`). For each strategy the gate decides, per position
//! group, whether enough templates are present to justify the parallel
//! assigner; the threshold differs per strategy because the per-template work
//! differs. The hypothesis under test: building a per-group rayon `ThreadPool`
//! (`ParallelXAssigner::new(threads)`) is expensive enough (~120 us) that for
//! small groups the sequential assigner wins.
//!
//! Each bench iteration measures **construct + assign** as a single unit,
//! because the threshold gate's job is to avoid pool construction. Measuring
//! `assign()` alone would hide the cost we're trying to eliminate.
//!
//! Run with: `cargo bench --bench umi_assigner_threshold`
//! Report:   `target/criterion/report/index.html`
//!
//! # Opt-in sweep
//!
//! The groups above answer "when does a per-group pool pay for itself". Whether
//! intra-group threading pays at all needs more arms, which are off by default so a
//! plain `cargo bench` keeps its runtime. Environment variables:
//!
//! - `FGUMI_BENCH_THREADS=1,2,4,8,16`: thread counts for the `parallel/t<N>` and
//!   `parallel_reused/t<N>` sweep arms and the `umi_assigner/pool_overhead` group.
//!   Unset, one count is used: the one every other group uses (available
//!   parallelism clamped to 2..=8).
//! - `FGUMI_BENCH_SWEEP=1`: run the `umi_assigner_sweep/<shape>` groups. Each UMI shape
//!   (8-mer and 12-mer with one, two or three edits; one edit at 6, 9, 10 and 16 bases;
//!   the dense 8-mer k=2 and k=3 and 10-mer k=3 shapes the neighbour-hash density guard
//!   targets; two deep-pool 12-mer k=2 adjacency shapes, singleton-heavy and low-singleton
//!   (`make_deep_umis`); 9+9 paired with
//!   the orientation-prefixed keys `group` builds; identity) is measured at each size with
//!   these arms:
//!   - `sequential`: the assigner `group` uses by default.
//!   - `sequential_nh_always` / `sequential_nh_never` (edit and adjacency shapes only):
//!     the `sequential` assigner with neighbour-hash discovery forced on or off, to fit
//!     the crossover between the two. Capped by `FGUMI_BENCH_SEQ_MAX` like `sequential`.
//!   - `parallel/t<N>`: construct + assign, as `--parallel-group-min-templates` does
//!     per position group today.
//!   - `parallel_reused/t<N>`: built once outside the timed loop, then `reset` +
//!     assign per iteration: the shape a run-wide shared pool would give.
//!     `parallel_reused/t1` always runs: it is the 1-thread neighbour-hash arm.
//!   - `pooled_nh_always/t<N>` / `pooled_auto/t<N>` (edit and adjacency shapes with k>=2):
//!     configured once with a shared `AssignerPool::new(N)` and warmed with one `assign`, then
//!     `reset` + assign per iteration. `pooled_nh_always` forces neighbour-hash and bypasses
//!     parallel discovery's mismatch/probe thresholds (the speedup S over `parallel_reused/t1`),
//!     but pool availability and adjacency's retention guards still apply; `pooled_auto` uses
//!     the defaults, which is what production does.
//! - `FGUMI_BENCH_SIZES=1024,4096`: template counts for every sweep shape, replacing
//!   each shape's own list (for example to reach a census maximum).
//! - `FGUMI_BENCH_SEQ_MAX=N`: run a sweep shape's `sequential` arm only up to `N`
//!   templates, replacing each shape's own cap (paired is quadratic).
//!
//! - `FGUMI_BENCH_PAIRS=1`: instead of timing the sweep, print one
//!   `pairs <shape> <n> U=<distinct> N=<neighbours> P=<pairs>` line per adjacency sweep shape
//!   and size (sizes from `FGUMI_BENCH_SIZES` when set), where `P` is the number of
//!   `(parent, candidate)` pairs the count-gated adjacency scan visits and `N` the
//!   neighbours per UMI at the shape's edit distance: the inputs the adjacency k>=2
//!   neighbour-hash gate was fitted on. Nothing is timed; run it with the
//!   `umi_assigner_sweep` filter so the other groups are skipped too.
//!
//! Every input prints one `<label>: <n> templates -> <d> distinct UMIs` line, because
//! assignment cost follows distinct UMIs, not templates. The deep-pool shapes add the share
//! of distinct UMIs seen once (`, <s>% singletons`).

#![allow(clippy::cast_possible_truncation)]

use std::hint::black_box;

use criterion::{
    BenchmarkId, Criterion, SamplingMode, Throughput, criterion_group, criterion_main,
};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rayon::prelude::*;

use fgumi_lib::umi::assigner::{
    AdjacencyUmiAssigner, EDIT_INDEX_THRESHOLD, NeighbourHash, PairedUmiAssigner,
    SimpleErrorUmiAssigner, Strategy, Umi, UmiAssigner,
};
use fgumi_lib::umi::parallel_assigner::{
    ParallelAdjacencyAssigner, ParallelEditAssigner, ParallelIdentityAssigner,
    ParallelPairedAssigner,
};
use fgumi_umi::assigner::ParallelDiscovery;
use fgumi_umi::{AssignerPool, IndexThreshold};

/// Group sizes with extra resolution around expected cross-over regions:
///   - Paired: ~128-256 (per earlier coarse bench)
///   - Edit / Adjacency: ~1024-4096
const GROUP_SIZES: &[usize] = &[
    64, 96, 128, 160, 192, 224, 256, 384, 512, 768, 1024, 1536, 2048, 2560, 3072, 4096, 8192, 16384,
];

/// UMI length per single read. Paired UMIs are `LEN-LEN` so the joined string
/// is `2*LEN + 1` chars.
const UMI_LEN: usize = 8;

/// Number of duplicate copies per unique UMI sequence. Real UMI families have
/// 1-20 reads; 8 puts us in the realistic middle for WGS/WES workloads.
const COPIES_PER_UMI: usize = 8;

/// Deterministic seed so all bench inputs are reproducible.
const SEED: u64 = 0xFEED_BEEF;

/// Number of threads the parallel assigner pool spawns. Mirrors what
/// `Command::execute` passes (`num_threads`) on a typical workstation.
fn bench_threads() -> usize {
    std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get).clamp(2, 8)
}

/// Generate `n_templates` UMIs of length `UMI_LEN` with ~`COPIES_PER_UMI`
/// reads per unique sequence and a small dose of single-base errors. This
/// mimics the input the assigner sees inside one position group.
fn make_umis(n_templates: usize) -> Vec<Umi> {
    make_umis_of_len(n_templates, UMI_LEN)
}

/// [`make_umis`] for UMIs of `umi_len` bases. At `UMI_LEN` the output is identical to
/// `make_umis`, so the sweep's 8-mer inputs are the inputs of the groups above.
fn make_umis_of_len(n_templates: usize, umi_len: usize) -> Vec<Umi> {
    let mut rng = StdRng::seed_from_u64(SEED);
    let bases = [b'A', b'C', b'G', b'T'];
    let n_unique = n_templates.div_ceil(COPIES_PER_UMI).max(1);

    let unique: Vec<String> = (0..n_unique)
        .map(|_| (0..umi_len).map(|_| bases[rng.random_range(0..4)] as char).collect::<String>())
        .collect();

    let mut umis = Vec::with_capacity(n_templates);
    while umis.len() < n_templates {
        let pick = &unique[rng.random_range(0..unique.len())];
        // 10% of the time inject a single-base substitution so the
        // edit-distance / adjacency strategies have real clustering work.
        if rng.random_range(0..10) == 0 {
            let mut bytes = pick.clone().into_bytes();
            let pos = rng.random_range(0..bytes.len());
            let cur = bytes[pos];
            let new = *[b'A', b'C', b'G', b'T'].iter().find(|&&b| b != cur).unwrap();
            bytes[pos] = new;
            umis.push(String::from_utf8(bytes).unwrap());
        } else {
            umis.push(pick.clone());
        }
    }
    umis
}

/// Templates per true UMI in [`make_deep_umis`].
const DEEP_COPIES_PER_UMI: usize = 50;

/// Per-base substitution rate of the singleton-heavy deep pool, in parts per million (1.5%).
///
/// At 12 bases about 17% of templates carry an error (`1 - 0.985^12`); after repeated
/// one-base errors collide, about 80% of the distinct UMIs are singletons (measured 79.8 to
/// 80.4% at 16,384 to 262,144 templates; 42% in the standard pool). In the count-gated
/// adjacency scan every count-1 root walks the whole count-1 tail, so this pool *widens* the
/// scan, to a span near `0.8 * U^2` pairs.
const SINGLETON_HEAVY_ERROR_PER_MILLION: u32 = 15_000;

/// Per-base substitution rate of the low-singleton deep pool, in parts per million (about
/// 0.017%, i.e. about 0.2% of 12-base templates carry an error).
///
/// With ~50 copies per true UMI that is about 0.1 erroneous templates per true UMI, so about
/// 9% of the distinct UMIs are singletons (measured 8.5 to 9.5% at 16,384 to 262,144
/// templates). Only ~0.022 distinct UMIs per template, so its sizes reach 1,048,576 templates
/// (~23,000 distinct), past 12,600 distinct, where a `20 * N < U` adjacency k=2 gate would
/// have chosen neighbour-hash. Few low-count UMIs, so the count-gated scan spans far fewer
/// pairs than on the standard pool: the case that showed no rule in `U` alone fits every
/// pool, so `Auto` keeps the scan for adjacency at k>=2 and this shape measures the two
/// discovery paths forced on and off. (A 0.2% *per-base*
/// rate would not do it: at 12 bases 2.4% of templates carry an error, ~1.2 per true UMI,
/// which leaves about 54% of the distinct UMIs as singletons.)
const LOW_SINGLETON_ERROR_PER_MILLION: u32 = 167;

/// A deep pool: `n_templates` UMIs of `umi_len` bases drawn from
/// `n_templates / DEEP_COPIES_PER_UMI` true UMIs (uniform random sequences), each template a
/// uniformly chosen true UMI whose every base is independently replaced, with probability
/// `error_per_million / 1_000_000`, by one of the other three bases. Seeded, so reproducible.
/// True UMIs have ~50 copies, so the error rate alone sets how many count-1 UMIs there are.
fn make_deep_umis(n_templates: usize, umi_len: usize, error_per_million: u32) -> Vec<Umi> {
    let mut rng = StdRng::seed_from_u64(SEED ^ 0xDEE9_D00D);
    let bases = [b'A', b'C', b'G', b'T'];
    let n_unique = n_templates.div_ceil(DEEP_COPIES_PER_UMI).max(1);
    let unique: Vec<Vec<u8>> = (0..n_unique)
        .map(|_| (0..umi_len).map(|_| bases[rng.random_range(0..4)]).collect())
        .collect();
    (0..n_templates)
        .map(|_| {
            let mut bytes = unique[rng.random_range(0..n_unique)].clone();
            for base in &mut bytes {
                if rng.random_range(0..1_000_000) < error_per_million {
                    let others: Vec<u8> = bases.iter().copied().filter(|&b| b != *base).collect();
                    *base = others[rng.random_range(0..others.len())];
                }
            }
            String::from_utf8(bytes).expect("ASCII bases")
        })
        .collect()
}

/// Generate paired UMIs in the `AAAAAAAA-CCCCCCCC` format that the Paired
/// strategy expects.
fn make_paired_umis(n_templates: usize) -> Vec<Umi> {
    let left = make_umis(n_templates);
    // Use a different seed offset so the right halves are independent.
    let mut rng = StdRng::seed_from_u64(SEED ^ 0xA5A5_A5A5);
    let bases = [b'A', b'C', b'G', b'T'];
    left.into_iter()
        .map(|l| {
            let r: String = (0..UMI_LEN).map(|_| bases[rng.random_range(0..4)] as char).collect();
            format!("{l}-{r}")
        })
        .collect()
}

/// Index threshold passed to the sequential adjacency/paired assigners. The
/// `group.rs` call sites pass `self.index_threshold` (default 100) so we
/// match that here.
const INDEX_THRESHOLD: usize = 100;

fn bench_identity(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/identity");
    let threads = bench_threads();
    for &n in GROUP_SIZES {
        let umis = make_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Identity.new_assigner_full(0, INDEX_THRESHOLD);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });

        group.bench_with_input(BenchmarkId::new("parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelIdentityAssigner::new(threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// Edit-strategy sizes extend past `GROUP_SIZES` because the sequential edit
/// assigner is the one whose cost is quadratic in *distinct* UMIs.
///
/// Measured distinct counts, which are what the cost depends on and are well
/// above `n / COPIES_PER_UMI` (see `EDIT_INDEX_THRESHOLDS`): 64 templates -> 14
/// distinct, 256 -> 61, 512 -> 118, 1024 -> 213, 2048 -> 446, 4096 -> 898,
/// 8192 -> 1778, 16384 -> 3493, 32768 -> 6759, 65536 -> 12967. So the sweep
/// spans both sides of edit's crossover and reaches the regime the N-gram index
/// is meant to flatten. Each run prints its own counts, so a change to
/// `make_umis` shows up rather than silently invalidating this list.
const EDIT_GROUP_SIZES: &[usize] = &[64, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536];

/// Index thresholds swept for the edit strategy. The gate is
/// `distinct_umis >= threshold`, so `usize::MAX` never indexes (pure scan) and a
/// low value always does. Sweeping locates the crossover in *distinct* UMIs,
/// which is what the cost actually depends on -- `make_umis` injects a
/// single-base substitution 10% of the time and each one mints a new sequence,
/// so distinct runs well above `n / COPIES_PER_UMI`.
const EDIT_INDEX_THRESHOLDS: &[usize] = &[100, EDIT_INDEX_THRESHOLD, 512, 1024, usize::MAX];

fn bench_edit(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/edit_1");
    // The largest sizes run tens of millions of comparisons per iteration on
    // the unindexed path; the default 100 samples would take minutes each.
    group.sample_size(10);
    let threads = bench_threads();
    for &n in EDIT_GROUP_SIZES {
        let umis = make_umis(n);
        let distinct: std::collections::HashSet<&str> =
            umis.iter().map(std::string::String::as_str).collect();
        println!("edit_1: {n} templates -> {} distinct UMIs", distinct.len());
        group.throughput(Throughput::Elements(n as u64));

        for &threshold in EDIT_INDEX_THRESHOLDS {
            // Derive the label from the threshold so it cannot drift from
            // `EDIT_INDEX_THRESHOLD` if that constant changes.
            let label = if threshold == usize::MAX {
                "scan".to_string()
            } else {
                format!("thr{threshold}")
            };
            group.bench_with_input(BenchmarkId::new(label, n), &umis, |b, umis| {
                b.iter(|| {
                    // Constructed directly rather than via
                    // `Strategy::new_assigner_full`, which floors the threshold
                    // at `EDIT_INDEX_THRESHOLD` -- routing through it would make
                    // every sub-200 arm identical to the default and the sweep
                    // unable to locate the crossover it exists to find.
                    let assigner = SimpleErrorUmiAssigner::new_with_index_threshold(1, threshold);
                    black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
                });
            });
        }

        group.bench_with_input(BenchmarkId::new("parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelEditAssigner::new(1, threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

fn bench_adjacency(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/adjacency_1");
    let threads = bench_threads();
    for &n in GROUP_SIZES {
        let umis = make_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Adjacency.new_assigner_full(1, INDEX_THRESHOLD);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });

        group.bench_with_input(BenchmarkId::new("parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelAdjacencyAssigner::new(1, threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// Edit and adjacency on dashed UMIs. `dash_at(i)` is where template `i`'s dash goes.
fn bench_dashed(c: &mut Criterion, name: &str, dash_at: fn(usize) -> usize) {
    let mut group = c.benchmark_group(name);
    let threads = bench_threads();
    for &n in &[256, 1024, 4096, 16384] {
        let umis: Vec<Umi> = make_umis(n)
            .into_iter()
            .enumerate()
            .map(|(i, mut umi)| {
                umi.insert(dash_at(i), '-');
                umi
            })
            .collect();
        group.throughput(Throughput::Elements(n as u64));
        for (label, strategy) in [("edit", Strategy::Edit), ("adjacency", Strategy::Adjacency)] {
            group.bench_with_input(
                BenchmarkId::new(format!("{label}/sequential"), n),
                &umis,
                |b, umis| {
                    b.iter(|| {
                        let assigner = strategy.new_assigner_full(1, INDEX_THRESHOLD);
                        black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
                    });
                },
            );
        }
        group.bench_with_input(BenchmarkId::new("edit/parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelEditAssigner::new(1, threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
        group.bench_with_input(BenchmarkId::new("adjacency/parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelAdjacencyAssigner::new(1, threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// One dash layout (`ACGT-ACGT`): guards the `BitEnc` fast path of a real dashed kit.
fn bench_dashed_single_layout(c: &mut Criterion) {
    bench_dashed(c, "umi_assigner/dashed_1", |_| UMI_LEN / 2);
}

/// Two dash layouts, alternating by template: the pool is partitioned by layout and each
/// part grouped on its own. Not a realistic pool; it bounds the cost of partitioning.
fn bench_dashed_mixed_layouts(c: &mut Criterion) {
    bench_dashed(c, "umi_assigner/dashed_mixed_2", |i| UMI_LEN / 2 + i % 2);
}

fn bench_paired(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/paired_1");
    let threads = bench_threads();
    for &n in GROUP_SIZES {
        let umis = make_paired_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Paired.new_assigner_full(1, INDEX_THRESHOLD);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });

        group.bench_with_input(BenchmarkId::new("parallel", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = ParallelPairedAssigner::new(1, threads);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// Isolate the cost of `ParallelXAssigner::new(threads)` — i.e. the rayon
/// `ThreadPoolBuilder::build()` call — versus the trivial sequential
/// constructor. This is the cost the threshold gate is designed to avoid.
fn bench_constructor_only(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/constructor_only");
    let threads = bench_threads();

    group.bench_function("sequential_identity", |b| {
        b.iter(|| {
            black_box(Strategy::Identity.new_assigner_full(0, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_identity", |b| {
        b.iter(|| {
            black_box(ParallelIdentityAssigner::new(threads));
        });
    });
    group.bench_function("sequential_edit", |b| {
        b.iter(|| {
            black_box(Strategy::Edit.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_edit", |b| {
        b.iter(|| {
            black_box(ParallelEditAssigner::new(1, threads));
        });
    });
    group.bench_function("sequential_adjacency", |b| {
        b.iter(|| {
            black_box(Strategy::Adjacency.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_adjacency", |b| {
        b.iter(|| {
            black_box(ParallelAdjacencyAssigner::new(1, threads));
        });
    });
    group.bench_function("sequential_paired", |b| {
        b.iter(|| {
            black_box(Strategy::Paired.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_paired", |b| {
        b.iter(|| {
            black_box(ParallelPairedAssigner::new(1, threads));
        });
    });
    group.finish();
}

// ============================================================================
// Opt-in sweep: thread counts, reused assigners, more UMI shapes
// ============================================================================

/// Thread counts for the sweep and pool-overhead arms (see the module docs).
const THREADS_ENV: &str = "FGUMI_BENCH_THREADS";
/// Set to anything but empty or `0` to run the `umi_assigner_sweep/*` groups.
const SWEEP_ENV: &str = "FGUMI_BENCH_SWEEP";
/// Template counts that replace every sweep shape's own list.
const SIZES_ENV: &str = "FGUMI_BENCH_SIZES";
/// Template count above which a sweep shape's `sequential` arm is skipped.
const SEQ_MAX_ENV: &str = "FGUMI_BENCH_SEQ_MAX";
/// Set to anything but empty or `0` to print the adjacency scan's pair counts instead of
/// timing the sweep.
const PAIRS_ENV: &str = "FGUMI_BENCH_PAIRS";

/// Parses a comma-separated list of positive integers from `name`, or `None` if unset.
///
/// # Panics
///
/// Panics, naming the variable, on an empty list or a value that is not a positive
/// integer: a typo must not silently fall back to the default matrix.
fn env_usize_list(name: &str) -> Option<Vec<usize>> {
    let raw = std::env::var(name).ok()?;
    let values: Vec<usize> = raw
        .split(',')
        .map(|v| match v.trim().parse::<usize>() {
            Ok(n) if n > 0 => n,
            _ => panic!("{name}={raw}: expected a comma-separated list of positive integers"),
        })
        .collect();
    Some(values)
}

/// Thread counts from `FGUMI_BENCH_THREADS`, sorted and deduplicated, or
/// `[bench_threads()]` when unset.
fn sweep_threads() -> Vec<usize> {
    let mut threads = env_usize_list(THREADS_ENV).unwrap_or_else(|| vec![bench_threads()]);
    threads.sort_unstable();
    threads.dedup();
    threads
}

fn sweep_enabled() -> bool {
    std::env::var(SWEEP_ENV).is_ok_and(|v| !v.is_empty() && v != "0")
}

fn pairs_enabled() -> bool {
    std::env::var(PAIRS_ENV).is_ok_and(|v| !v.is_empty() && v != "0")
}

/// Sequences at Hamming distance `1..=edits` from one of `len` bases:
/// `sum_{d=1..=edits} C(len, d) * 3^d`, the probes neighbour-hash makes per UMI.
fn neighbours_per_umi(len: usize, edits: u32) -> u128 {
    let mut total = 0_u128;
    let mut binom = 1_u128;
    for d in 1..=(edits as usize).min(len) {
        binom = binom * (len - d + 1) as u128 / d as u128;
        total += binom * 3_u128.pow(d as u32);
    }
    total
}

/// The `(parent, candidate)` pairs the count-gated adjacency scan visits on `umis`: every
/// distinct UMI is dequeued once, and from a parent of count `c` the scan walks every UMI
/// whose count is at most `c / 2 + 1`. Computed here from the sorted counts, independently
/// of the assigner's own `scan_pairs`.
fn adjacency_scan_pairs(umis: &[Umi]) -> u128 {
    let mut counts: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for umi in umis {
        *counts.entry(umi.as_str()).or_default() += 1;
    }
    let mut ascending: Vec<usize> = counts.into_values().collect();
    ascending.sort_unstable();
    ascending
        .iter()
        .map(|&count| {
            let bound = count / 2 + 1;
            ascending.partition_point(|&other| other <= bound) as u128
        })
        .sum()
}

/// The `FGUMI_BENCH_PAIRS` mode: one `pairs` line per adjacency sweep shape and size.
fn print_adjacency_pairs(sizes_override: Option<&[usize]>) {
    for shape in SWEEP_SHAPES {
        if !matches!(shape.strategy, SweepStrategy::Adjacency) {
            continue;
        }
        for &n in sizes_override.unwrap_or(shape.sizes) {
            let umis = shape.make_umis(n);
            println!(
                "pairs {} {n} U={} N={} P={}",
                shape.name,
                distinct_umis(&umis),
                neighbours_per_umi(shape.umi_len, shape.edits),
                adjacency_scan_pairs(&umis)
            );
        }
    }
}

/// The strategy a sweep shape exercises.
#[derive(Clone, Copy, Debug)]
enum SweepStrategy {
    Identity,
    Edit,
    Adjacency,
    /// Paired, fed the orientation-prefixed keys `group` builds (`aa:X-bb:Y`).
    Paired,
}

/// One UMI shape of the sweep: a strategy, a UMI length, an edit distance and the
/// template counts to measure it at.
struct SweepShape {
    /// Group name suffix: `umi_assigner_sweep/<name>`.
    name: &'static str,
    strategy: SweepStrategy,
    /// Bases per UMI; for paired, bases per half.
    umi_len: usize,
    edits: u32,
    sizes: &'static [usize],
    /// Largest template count the `sequential` arm runs at.
    sequential_max: usize,
    /// How the shape's UMIs are drawn (paired shapes ignore it).
    pool: SweepPool,
}

/// How a sweep shape draws its UMIs.
#[derive(Clone, Copy, Debug)]
enum SweepPool {
    /// [`make_umis_of_len`]: ~`COPIES_PER_UMI` templates per true UMI, 10% of templates
    /// with one substituted base.
    Standard,
    /// [`make_deep_umis`]: ~`DEEP_COPIES_PER_UMI` templates per true UMI, with per-base
    /// errors at this rate in parts per million.
    Deep { error_per_million: u32 },
}

/// Sizes reach 262,144 templates where enumeration is cheap. Neighbours per UMI are
/// `sum_i C(L,i) 3^i` for `i <= k`: 24 (8-mer, k=1), 36 (12-mer, k=1), 630 (12-mer,
/// k=2), 6,570 (12-mer, k=3) and 54 (9+9 paired, k=1), so the k=2 and k=3 shapes stop
/// earlier, and the k=3 shape places the enumeration-versus-index crossover. The extra k=1
/// lengths enumerate 18 (6-mer), 27 (9-mer), 30 (10-mer) and 48 (16-mer); the dense shapes
/// 276 (8-mer, k=2), 1,788 (8-mer, k=3) and 3,675 (10-mer, k=3), whose `N^2 / 4^L` is 1.2,
/// 49 and 13. Sequential paired is quadratic in distinct UMIs, hence its lower cap.
const SWEEP_SHAPES: &[SweepShape] = &[
    SweepShape {
        name: "edit_len8_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 8,
        edits: 1,
        sizes: &[64, 256, 1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len8_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 8,
        edits: 1,
        sizes: &[64, 256, 1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len12_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 12,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len12_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 12,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len12_k2",
        strategy: SweepStrategy::Edit,
        umi_len: 12,
        edits: 2,
        sizes: &[1024, 4096, 16384, 65536],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len12_k2",
        strategy: SweepStrategy::Adjacency,
        umi_len: 12,
        edits: 2,
        sizes: &[1024, 4096, 16384, 65536],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len12_k3",
        strategy: SweepStrategy::Edit,
        umi_len: 12,
        edits: 3,
        sizes: &[1024, 4096, 16384],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    // One edit at more lengths, to test the `4^(L/2)` term of the k=1 gate (L6 holds only
    // 4,096 distinct UMIs, so it stops earlier).
    SweepShape {
        name: "edit_len6_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 6,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len6_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 6,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len9_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 9,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len9_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 9,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len10_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 10,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len10_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 10,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len16_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 16,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len16_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 16,
        edits: 1,
        sizes: &[1024, 4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    // Dense pools (`N^2` near or past `3 * 4^L`), which the k>=2 density guard targets.
    SweepShape {
        name: "edit_len8_k2",
        strategy: SweepStrategy::Edit,
        umi_len: 8,
        edits: 2,
        sizes: &[4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len8_k3",
        strategy: SweepStrategy::Edit,
        umi_len: 8,
        edits: 3,
        sizes: &[4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len8_k2",
        strategy: SweepStrategy::Adjacency,
        umi_len: 8,
        edits: 2,
        sizes: &[4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len10_k3",
        strategy: SweepStrategy::Edit,
        umi_len: 10,
        edits: 3,
        sizes: &[4096, 16384, 65536, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    // Deep pools (few true UMIs, ~50 copies each) measuring adjacency k>=2 neighbour-hash
    // forced on vs off, for the deferred pair-count gate. The
    // singleton-heavy one (1.5% per-base errors, ~80% of distinct UMIs count-1) widens the
    // count-gated scan; the low-singleton one (~9% count-1) narrows it, where a `U`-only
    // gate is early.
    SweepShape {
        name: "adjacency_len12_k2_singleton_heavy",
        strategy: SweepStrategy::Adjacency,
        umi_len: 12,
        edits: 2,
        sizes: &[16384, 65536, 131_072, 262_144],
        sequential_max: usize::MAX,
        pool: SweepPool::Deep { error_per_million: SINGLETON_HEAVY_ERROR_PER_MILLION },
    },
    SweepShape {
        name: "adjacency_len12_k2_low_singleton",
        strategy: SweepStrategy::Adjacency,
        umi_len: 12,
        edits: 2,
        sizes: &[65536, 262_144, 524_288, 1_048_576],
        sequential_max: usize::MAX,
        pool: SweepPool::Deep { error_per_million: LOW_SINGLETON_ERROR_PER_MILLION },
    },
    SweepShape {
        name: "paired_len9x2_k1",
        strategy: SweepStrategy::Paired,
        umi_len: 9,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384, 65536],
        sequential_max: 16384,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "identity_len8",
        strategy: SweepStrategy::Identity,
        umi_len: 8,
        edits: 0,
        sizes: &[1024, 16384, 65536],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
];

impl SweepShape {
    /// `n_templates` UMIs of this shape, as `group` would hand them to `assign`.
    fn make_umis(&self, n_templates: usize) -> Vec<Umi> {
        match self.strategy {
            SweepStrategy::Paired => {
                make_prefixed_paired_umis(n_templates, self.umi_len, self.edits)
            }
            _ => match self.pool {
                SweepPool::Standard => make_umis_of_len(n_templates, self.umi_len),
                SweepPool::Deep { error_per_million } => {
                    make_deep_umis(n_templates, self.umi_len, error_per_million)
                }
            },
        }
    }

    /// The assigner `group` builds for this shape by default.
    fn sequential(&self) -> Box<dyn UmiAssigner> {
        let strategy = match self.strategy {
            SweepStrategy::Identity => Strategy::Identity,
            SweepStrategy::Edit => Strategy::Edit,
            SweepStrategy::Adjacency => Strategy::Adjacency,
            SweepStrategy::Paired => Strategy::Paired,
        };
        strategy.new_assigner_full(self.edits, INDEX_THRESHOLD)
    }

    /// Whether this shape has a neighbour-hash arm (edit and adjacency only).
    fn supports_nh(&self) -> bool {
        matches!(self.strategy, SweepStrategy::Edit | SweepStrategy::Adjacency)
    }

    /// The sequential assigner `group` builds for this shape, with neighbour-hash
    /// discovery forced to `policy`. `None` for shapes without that knob (paired,
    /// identity). Built exactly as `Strategy::new_assigner_full` builds `sequential`.
    fn sequential_nh(&self, policy: NeighbourHash) -> Option<Box<dyn UmiAssigner>> {
        let index_threshold = IndexThreshold::from(INDEX_THRESHOLD);
        match self.strategy {
            SweepStrategy::Edit => Some(Box::new(
                SimpleErrorUmiAssigner::new_with_index_threshold(
                    self.edits,
                    index_threshold.floored_at(EDIT_INDEX_THRESHOLD),
                )
                .with_neighbour_hash(policy),
            )),
            SweepStrategy::Adjacency => Some(Box::new(
                AdjacencyUmiAssigner::new(self.edits, index_threshold).with_neighbour_hash(policy),
            )),
            SweepStrategy::Identity | SweepStrategy::Paired => None,
        }
    }

    /// The sequential assigner built as in [`Self::sequential_nh`], routed onto the shared
    /// `pool` under `policy`, with neighbour-hash discovery forced to `nh` when given and
    /// otherwise left at its default. `None` for shapes that never use the pool: paired,
    /// identity, and anything below two edits.
    fn pooled(
        &self,
        pool: &AssignerPool,
        policy: ParallelDiscovery,
        nh: Option<NeighbourHash>,
    ) -> Option<Box<dyn UmiAssigner>> {
        if self.edits < 2 {
            return None;
        }
        let index_threshold = IndexThreshold::from(INDEX_THRESHOLD);
        match self.strategy {
            SweepStrategy::Edit => {
                let mut assigner = SimpleErrorUmiAssigner::new_with_index_threshold(
                    self.edits,
                    index_threshold.floored_at(EDIT_INDEX_THRESHOLD),
                )
                .with_pool(pool.clone())
                .with_parallel_discovery(policy);
                if let Some(nh) = nh {
                    assigner = assigner.with_neighbour_hash(nh);
                }
                Some(Box::new(assigner))
            }
            SweepStrategy::Adjacency => {
                let mut assigner = AdjacencyUmiAssigner::new(self.edits, index_threshold)
                    .with_pool(pool.clone())
                    .with_parallel_discovery(policy);
                if let Some(nh) = nh {
                    assigner = assigner.with_neighbour_hash(nh);
                }
                Some(Box::new(assigner))
            }
            SweepStrategy::Identity | SweepStrategy::Paired => None,
        }
    }

    /// The parallel assigner for this shape, with its own `threads`-thread pool.
    fn parallel(&self, threads: usize) -> Box<dyn UmiAssigner> {
        match self.strategy {
            SweepStrategy::Identity => Box::new(ParallelIdentityAssigner::new(threads)),
            SweepStrategy::Edit => Box::new(ParallelEditAssigner::new(self.edits, threads)),
            SweepStrategy::Adjacency => {
                Box::new(ParallelAdjacencyAssigner::new(self.edits, threads))
            }
            SweepStrategy::Paired => Box::new(ParallelPairedAssigner::new(self.edits, threads)),
        }
    }
}

/// Paired UMIs keyed the way `group` keys them for both paired assigners: each half
/// carries the lower- or higher-read prefix (`aa:`/`bb:` at one edit), and half of the
/// templates come from the opposite strand, so their halves arrive swapped
/// (`bb:Y-aa:X`). Errors fall in either half. The unprefixed `make_paired_umis` input
/// takes a different discovery branch in the parallel assigner, and its right halves are
/// drawn per template, so it has no families.
fn make_prefixed_paired_umis(n_templates: usize, half_len: usize, edits: u32) -> Vec<Umi> {
    let prefixes = PairedUmiAssigner::new(edits);
    let (lower, higher) = (prefixes.lower_read_umi_prefix(), prefixes.higher_read_umi_prefix());
    let mut rng = StdRng::seed_from_u64(SEED ^ 0x5EED_D0E5);
    make_umis_of_len(n_templates, 2 * half_len)
        .into_iter()
        .map(|joined| {
            let (first, second) = joined.split_at(half_len);
            if rng.random_range(0..2) == 0 {
                format!("{lower}:{first}-{higher}:{second}")
            } else {
                format!("{higher}:{second}-{lower}:{first}")
            }
        })
        .collect()
}

/// Number of distinct strings in `umis` seen exactly once (count-1 UMIs).
fn singleton_umis(umis: &[Umi]) -> usize {
    let mut counts: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for umi in umis {
        *counts.entry(umi.as_str()).or_default() += 1;
    }
    counts.values().filter(|&&count| count == 1).count()
}

/// Number of distinct strings in `umis`, which is what assignment cost follows.
fn distinct_umis(umis: &[Umi]) -> usize {
    umis.iter().map(String::as_str).collect::<std::collections::HashSet<&str>>().len()
}

/// The `pooled_nh_always/t<N>` and `pooled_auto/t<N>` arms for one shape and size, each on
/// a shared pool handle with a warm-up assignment outside the timed loop. The pool builds only
/// if discovery passes routing and retention guards; a one-thread handle never builds it.
fn bench_pooled_arms(
    group: &mut criterion::BenchmarkGroup<'_, criterion::measurement::WallTime>,
    shape: &SweepShape,
    threads: &[usize],
    n: usize,
    umis: &[Umi],
) {
    for &t in threads {
        let pool = AssignerPool::new(t);
        for (arm, policy, nh) in [
            ("pooled_nh_always", ParallelDiscovery::Always, Some(NeighbourHash::Always)),
            ("pooled_auto", ParallelDiscovery::Auto, None),
        ] {
            let Some(assigner) = shape.pooled(&pool, policy, nh) else {
                continue;
            };
            // Warm: the first routed call builds the pool's threads.
            assigner.assign(umis).expect("assign should succeed");
            // A forced arm that silently ran sequentially would corrupt the speedup S(t).
            assert!(
                t <= 1 || arm != "pooled_nh_always" || pool.is_built(),
                "{arm}/t{t} at {n} never reached the pool"
            );
            group.bench_with_input(BenchmarkId::new(format!("{arm}/t{t}"), n), umis, |b, umis| {
                b.iter(|| {
                    assigner.reset();
                    black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
                });
            });
        }
    }
}

fn bench_sweep(c: &mut Criterion) {
    if pairs_enabled() {
        print_adjacency_pairs(env_usize_list(SIZES_ENV).as_deref());
        return;
    }
    if !sweep_enabled() {
        return;
    }
    let threads = sweep_threads();
    let mut reused_threads = threads.clone();
    reused_threads.push(1);
    reused_threads.sort_unstable();
    reused_threads.dedup();
    let sizes_override = env_usize_list(SIZES_ENV);
    let sequential_max_override = env_usize_list(SEQ_MAX_ENV).map(|v| {
        assert_eq!(v.len(), 1, "{SEQ_MAX_ENV} takes one template count");
        v[0]
    });

    for shape in SWEEP_SHAPES {
        let mut group = c.benchmark_group(format!("umi_assigner_sweep/{}", shape.name));
        // Large inputs take up to seconds per iteration: flat sampling runs each of the
        // 10 samples for the same iteration count instead of a 1..=10 ramp (55x).
        group.sample_size(10);
        group.sampling_mode(SamplingMode::Flat);
        let sizes = sizes_override.as_deref().unwrap_or(shape.sizes);
        let sequential_max = sequential_max_override.unwrap_or(shape.sequential_max);
        for &n in sizes {
            let umis = shape.make_umis(n);
            let distinct = distinct_umis(&umis);
            if matches!(shape.pool, SweepPool::Deep { .. }) {
                // Tenths of a percent, in integers.
                let tenths = singleton_umis(&umis) * 1000 / distinct.max(1);
                println!(
                    "{}: {n} templates -> {distinct} distinct UMIs, {}.{}% singletons",
                    shape.name,
                    tenths / 10,
                    tenths % 10
                );
            } else {
                println!("{}: {n} templates -> {distinct} distinct UMIs", shape.name);
            }
            group.throughput(Throughput::Elements(n as u64));

            if n <= sequential_max {
                group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
                    b.iter(|| {
                        let assigner = shape.sequential();
                        black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
                    });
                });
                for (arm, policy) in [
                    ("sequential_nh_always", NeighbourHash::Always),
                    ("sequential_nh_never", NeighbourHash::Never),
                ] {
                    if !shape.supports_nh() {
                        continue;
                    }
                    group.bench_with_input(BenchmarkId::new(arm, n), &umis, |b, umis| {
                        b.iter(|| {
                            let assigner =
                                shape.sequential_nh(policy).expect("shape supports the policy");
                            black_box(
                                assigner.assign(black_box(umis)).expect("assign should succeed"),
                            )
                        });
                    });
                }
            }
            for &t in &threads {
                group.bench_with_input(
                    BenchmarkId::new(format!("parallel/t{t}"), n),
                    &umis,
                    |b, umis| {
                        b.iter(|| {
                            let assigner = shape.parallel(t);
                            black_box(
                                assigner.assign(black_box(umis)).expect("assign should succeed"),
                            )
                        });
                    },
                );
            }
            for &t in &reused_threads {
                let assigner = shape.parallel(t);
                group.bench_with_input(
                    BenchmarkId::new(format!("parallel_reused/t{t}"), n),
                    &umis,
                    |b, umis| {
                        b.iter(|| {
                            // `group` resets a reused assigner before every position group.
                            assigner.reset();
                            black_box(
                                assigner.assign(black_box(umis)).expect("assign should succeed"),
                            )
                        });
                    },
                );
            }
            bench_pooled_arms(&mut group, shape, &threads, n, &umis);
        }
        group.finish();
    }
}

/// The fixed cost of a pool, split into its parts: building and tearing one down
/// (`build_drop`), dispatching one job into a live pool from outside it and waiting for
/// it (`install_noop`), and the same plus a `par_iter` over 14 items, the distinct UMIs
/// of a 64-template group, that collects one `Vec` per item as edge discovery does
/// (`install_par_iter_14`). The two `install` arms keep the pool alive between
/// iterations, as a run-wide shared pool would.
fn bench_pool_overhead(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/pool_overhead");
    let items: Vec<usize> = (0..14).collect();
    for t in sweep_threads() {
        let build = || {
            rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build()
                .expect("Failed to build rayon thread pool")
        };
        group.bench_function(format!("build_drop/t{t}"), |b| {
            b.iter(|| black_box(build()));
        });
        let pool = build();
        group.bench_function(format!("install_noop/t{t}"), |b| {
            b.iter(|| pool.install(|| black_box(0_usize)));
        });
        group.bench_function(format!("install_par_iter_14/t{t}"), |b| {
            b.iter(|| {
                pool.install(|| {
                    black_box(&items)
                        .par_iter()
                        .flat_map(|&i| vec![(i, i + 1)])
                        .collect::<Vec<(usize, usize)>>()
                })
            });
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_constructor_only,
    bench_identity,
    bench_edit,
    bench_adjacency,
    bench_dashed_single_layout,
    bench_dashed_mixed_layouts,
    bench_paired,
    bench_pool_overhead,
    bench_sweep,
);
criterion_main!(benches);

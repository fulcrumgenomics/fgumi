//! Microbenchmark: UMI assigner cost by strategy, group size, UMI shape and thread count.
//!
//! The default groups time the assigners `group` builds with `Strategy::new_assigner_full`,
//! measuring **construct + assign** per iteration:
//!
//! - `umi_assigner/{identity,adjacency_1,paired_1}`: the `sequential` arm across
//!   `GROUP_SIZES`.
//! - `umi_assigner/edit_1`: edit at one edit across `EDIT_GROUP_SIZES`, one arm per N-gram
//!   index threshold (`thr<N>`, and `scan` for none), to locate the index crossover.
//! - `umi_assigner/dashed_1` and `umi_assigner/dashed_mixed_2`: edit and adjacency on
//!   dashed UMIs with one and two dash layouts.
//! - `umi_assigner/constructor_only`: building each strategy's assigner alone.
//! - `umi_assigner/pool_overhead`: a rayon pool's fixed costs (build and drop, one
//!   `install`, and one small `par_iter`).
//!
//! Run with: `cargo bench --bench umi_assigner_threshold`
//! Report:   `target/criterion/report/index.html`
//!
//! # Opt-in sweep
//!
//! The sweep measures whether the shared assigner pool pays at each UMI shape and size. Its
//! arms are off by default so a plain `cargo bench` keeps its runtime. Environment
//! variables:
//!
//! - `FGUMI_BENCH_THREADS=1,2,4,8,16`: thread counts for the sweep's `pooled_*/t<N>` arms
//!   and the `umi_assigner/pool_overhead` group. Unset, one count is used: available
//!   parallelism clamped to 2..=8.
//! - `FGUMI_BENCH_SWEEP=1`: run the `umi_assigner_sweep/<shape>` groups. Each UMI shape
//!   (8-mer and 12-mer with one, two or three edits; one edit at 6, 9, 10, 16, 20 and 24 bases;
//!   the dense 8-mer k=2 and k=3 and 10-mer k=3 shapes the neighbour-hash density guard
//!   targets; two deep-pool 12-mer k=2 adjacency shapes, singleton-heavy and low-singleton
//!   (`make_deep_umis`); paired with the orientation-prefixed keys `group` builds at 9+9
//!   bases with one and two edits and at 12+12 with one, 9+9 unprefixed `X-Y` keys with
//!   half the templates swapped, and 10+7 asymmetric halves; identity) is measured at each
//!   size with these arms:
//!   - `sequential`: the assigner `group` builds with no pool, constructed per iteration.
//!   - `sequential_nh_always` / `sequential_nh_never` (edit, adjacency and paired shapes):
//!     the `sequential` assigner with neighbour-hash discovery forced on or off, to fit
//!     the crossover between the two. Capped by `FGUMI_BENCH_SEQ_MAX` like `sequential`.
//!   - `pooled_nh_always/t<N>` / `pooled_auto/t<N>` (edit, adjacency and paired shapes):
//!     configured once with a shared `AssignerPool::new(N)` and warmed
//!     with one `assign`, then `reset` + assign per iteration, as `group` reuses its assigner
//!     across position groups. `pooled_nh_always` forces neighbour-hash and bypasses parallel
//!     discovery's mismatch/probe thresholds, but pool availability and adjacency/paired
//!     retention guards still apply. Its `t1` arm is the 1-thread neighbour-hash baseline;
//!     `pooled_auto` uses the defaults, which is what production does.
//!   - `pooled_nh_never/t<N>` (paired shapes only): neighbour-hash off and scan dispatch
//!     thresholds bypassed, subject to pool availability and nonempty eligible rows.
//!
//!   The asymmetric paired shape has no `sequential_nh_always` or `pooled_nh_always`
//!   arms: neighbour-hash declines asymmetric halves, so they would time the scan again.
//! - `FGUMI_BENCH_SIZES=1024,4096`: template counts for every sweep shape, replacing
//!   each shape's own list (for example to reach a census maximum).
//! - `FGUMI_BENCH_SEQ_MAX=N`: run a sweep shape's `sequential` arm only up to `N`
//!   templates, replacing each shape's own cap (paired is quadratic).
//!
//! - `FGUMI_BENCH_PAIRS=1`: instead of timing the sweep, print one
//!   `pairs <shape> <n> U=<distinct> N=<neighbours> P=<pairs>` line per adjacency and paired
//!   sweep shape and size (sizes from `FGUMI_BENCH_SIZES` when set), where `P` is the number
//!   of `(parent, candidate)` pairs the count-gated scan visits and `N` the neighbour-hash
//!   probes per UMI at the shape's edit distance: the inputs the adjacency k>=2 and paired
//!   neighbour-hash gates are fitted on. For paired, `U` and `P` are over the canonical
//!   forms and `N` is at both halves' bases, doubled for the unprefixed shape, whose
//!   neighbour-hash also probes the reverse encodings. Nothing is timed; run it with the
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

/// Default thread count for the sweep's pooled arms and the pool-overhead group: available
/// parallelism clamped to 2..=8, a typical workstation's `--threads`.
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
    for &n in GROUP_SIZES {
        let umis = make_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Identity.new_assigner_full(0, INDEX_THRESHOLD);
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
    }
    group.finish();
}

fn bench_adjacency(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/adjacency_1");
    for &n in GROUP_SIZES {
        let umis = make_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Adjacency.new_assigner_full(1, INDEX_THRESHOLD);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// Edit and adjacency on dashed UMIs. `dash_at(i)` is where template `i`'s dash goes.
fn bench_dashed(c: &mut Criterion, name: &str, dash_at: fn(usize) -> usize) {
    let mut group = c.benchmark_group(name);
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
    for &n in GROUP_SIZES {
        let umis = make_paired_umis(n);
        group.throughput(Throughput::Elements(n as u64));

        group.bench_with_input(BenchmarkId::new("sequential", n), &umis, |b, umis| {
            b.iter(|| {
                let assigner = Strategy::Paired.new_assigner_full(1, INDEX_THRESHOLD);
                black_box(assigner.assign(black_box(umis)).expect("assign should succeed"))
            });
        });
    }
    group.finish();
}

/// The cost of building each strategy's assigner with `Strategy::new_assigner_full`, which
/// the plain groups above pay once per iteration.
fn bench_constructor_only(c: &mut Criterion) {
    let mut group = c.benchmark_group("umi_assigner/constructor_only");

    group.bench_function("sequential_identity", |b| {
        b.iter(|| {
            black_box(Strategy::Identity.new_assigner_full(0, INDEX_THRESHOLD));
        });
    });
    group.bench_function("sequential_edit", |b| {
        b.iter(|| {
            black_box(Strategy::Edit.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("sequential_adjacency", |b| {
        b.iter(|| {
            black_box(Strategy::Adjacency.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("sequential_paired", |b| {
        b.iter(|| {
            black_box(Strategy::Paired.new_assigner_full(1, INDEX_THRESHOLD));
        });
    });
    group.finish();
}

// ============================================================================
// Opt-in sweep: thread counts, pooled assigners, more UMI shapes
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

/// A paired key's canonical form, as `PairedUmiAssigner` counts it: the lexically lower
/// of `A-B` and `B-A` (prefixes included).
fn canonical_paired(umi: &str) -> String {
    let (first, second) = umi.split_once('-').expect("paired keys have one dash");
    if first <= second { umi.to_string() } else { format!("{second}-{first}") }
}

/// The `FGUMI_BENCH_PAIRS` mode: one `pairs` line per adjacency and paired sweep shape and
/// size. For paired, `U` counts canonical forms (`A-B` and `B-A` as one), `P` is the
/// reverse-aware scan's pairs over them, and `N` is [`SweepShape::probes_per_umi`].
fn print_scan_pairs(sizes_override: Option<&[usize]>) {
    for shape in SWEEP_SHAPES {
        let paired = match shape.strategy {
            SweepStrategy::Adjacency => false,
            SweepStrategy::Paired => true,
            SweepStrategy::Identity | SweepStrategy::Edit => continue,
        };
        for &n in sizes_override.unwrap_or(shape.sizes) {
            let umis = shape.make_umis(n);
            // The paired scan runs the same count-gated walk over the canonical forms' counts
            // (`scan_pairs_from_index` in `crates/fgumi-umi/src/assigner.rs`).
            let keys =
                if paired { umis.iter().map(|umi| canonical_paired(umi)).collect() } else { umis };
            let (distinct, pairs) = (distinct_umis(&keys), adjacency_scan_pairs(&keys));
            println!(
                "pairs {} {n} U={distinct} N={} P={pairs}",
                shape.name,
                shape.probes_per_umi(),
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
    /// How the shape's UMIs are drawn.
    pool: SweepPool,
}

/// How a sweep shape draws its UMIs.
#[derive(Clone, Copy, Debug)]
enum SweepPool {
    /// [`make_umis_of_len`]: ~`COPIES_PER_UMI` templates per true UMI, 10% of templates
    /// with one substituted base. For paired shapes, the orientation-prefixed keys `group`
    /// builds, with `umi_len` bases per half ([`make_paired_keys`]).
    Standard,
    /// [`make_deep_umis`]: ~`DEEP_COPIES_PER_UMI` templates per true UMI, with per-base
    /// errors at this rate in parts per million. Not for paired shapes.
    Deep { error_per_million: u32 },
    /// Paired only: plain `X-Y` keys with no orientation prefix, half of the templates
    /// swapped (`Y-X`), `umi_len` bases per half. Neighbour-hash probes the reverse
    /// encodings too.
    PairedUnprefixed,
    /// Paired only: prefixed keys whose first half has `first` bases and second half
    /// `umi_len`. Neighbour-hash declines asymmetric halves, so these keep the scan.
    PairedAsymmetric { first: usize },
}

/// Sizes reach 262,144 templates where enumeration is cheap. Neighbours per UMI are
/// `sum_i C(L,i) 3^i` for `i <= k`: 24 (8-mer, k=1), 36 (12-mer, k=1), 630 (12-mer,
/// k=2), 6,570 (12-mer, k=3) and 54 (9+9 paired, k=1), so the k=2 and k=3 shapes stop
/// earlier, and the k=3 shape places the enumeration-versus-index crossover. The extra k=1
/// lengths enumerate 18 (6-mer), 27 (9-mer), 30 (10-mer), 48 (16-mer), 60 (20-mer) and 72
/// (24-mer, a `12-12` paired kit read as one UMI by edit and adjacency); the dense shapes
/// 276 (8-mer, k=2), 1,788 (8-mer, k=3) and 3,675 (10-mer, k=3), whose `N^2 / 4^L` is 1.2,
/// 49 and 13. Paired enumerates at both halves' bases: 54 (9+9, k=1), 1,431 (9+9, k=2),
/// 72 (12+12, k=1) and 51 (10+7, k=1, though neighbour-hash declines asymmetric halves).
/// Sequential paired is quadratic in distinct UMIs, hence its lower cap.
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
    SweepShape {
        name: "edit_len20_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 20,
        edits: 1,
        sizes: &[16384, 65536, 262_144, 1_048_576, 4_194_304],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "edit_len24_k1",
        strategy: SweepStrategy::Edit,
        umi_len: 24,
        edits: 1,
        sizes: &[16384, 65536, 262_144, 1_048_576, 4_194_304],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len20_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 20,
        edits: 1,
        sizes: &[16384, 65536, 262_144, 1_048_576, 4_194_304],
        sequential_max: usize::MAX,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "adjacency_len24_k1",
        strategy: SweepStrategy::Adjacency,
        umi_len: 24,
        edits: 1,
        sizes: &[16384, 65536, 262_144, 1_048_576, 4_194_304],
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
    // Paired variants for the paired routing gates: two edits, 12+12 bases, plain keys
    // (neighbour-hash probes the reverse encodings too), and asymmetric halves (no
    // neighbour-hash, so only the scan, sequential and pooled).
    SweepShape {
        name: "paired_len9x2_k2",
        strategy: SweepStrategy::Paired,
        umi_len: 9,
        edits: 2,
        sizes: &[256, 1024, 4096, 16384, 65536],
        sequential_max: 16384,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "paired_len12x2_k1",
        strategy: SweepStrategy::Paired,
        umi_len: 12,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384, 65536],
        sequential_max: 16384,
        pool: SweepPool::Standard,
    },
    SweepShape {
        name: "paired_len9x2_k1_unprefixed",
        strategy: SweepStrategy::Paired,
        umi_len: 9,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384, 65536],
        sequential_max: 16384,
        pool: SweepPool::PairedUnprefixed,
    },
    SweepShape {
        name: "paired_len10x7_k1_asym",
        strategy: SweepStrategy::Paired,
        umi_len: 7,
        edits: 1,
        sizes: &[256, 1024, 4096, 16384, 65536],
        sequential_max: 16384,
        pool: SweepPool::PairedAsymmetric { first: 10 },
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
        let (len, k) = (self.umi_len, self.edits);
        match (self.strategy, self.pool) {
            (SweepStrategy::Paired, SweepPool::Standard) => {
                make_paired_keys(n_templates, len, len, k, true)
            }
            (SweepStrategy::Paired, SweepPool::PairedUnprefixed) => {
                make_paired_keys(n_templates, len, len, k, false)
            }
            (SweepStrategy::Paired, SweepPool::PairedAsymmetric { first }) => {
                make_paired_keys(n_templates, first, len, k, true)
            }
            (SweepStrategy::Paired, SweepPool::Deep { .. }) => {
                panic!("{}: deep pools are not drawn for paired shapes", self.name)
            }
            (_, SweepPool::Standard) => make_umis_of_len(n_templates, len),
            (_, SweepPool::Deep { error_per_million }) => {
                make_deep_umis(n_templates, len, error_per_million)
            }
            (_, SweepPool::PairedUnprefixed | SweepPool::PairedAsymmetric { .. }) => {
                panic!("{}: paired pools are for paired shapes only", self.name)
            }
        }
    }

    /// Bases per paired key (both halves, prefixes stripped): the `BitEnc` length
    /// neighbour-hash enumerates at. `umi_len` for the other strategies.
    fn key_bases(&self) -> usize {
        match (self.strategy, self.pool) {
            (SweepStrategy::Paired, SweepPool::PairedAsymmetric { first }) => first + self.umi_len,
            (SweepStrategy::Paired, _) => 2 * self.umi_len,
            _ => self.umi_len,
        }
    }

    /// Neighbour-hash probes per UMI: the neighbours at [`Self::key_bases`] and the shape's
    /// edit distance, doubled for unprefixed paired keys, whose reverse encodings are probed
    /// as well (`PairedUmiAssigner::uses_neighbour_hash`'s `reverse`).
    fn probes_per_umi(&self) -> u128 {
        let passes = match (self.strategy, self.pool) {
            (SweepStrategy::Paired, SweepPool::PairedUnprefixed) => 2,
            _ => 1,
        };
        passes * neighbours_per_umi(self.key_bases(), self.edits)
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

    /// Whether this shape has arms with neighbour-hash forced to `policy`: edit, adjacency
    /// and paired, except `Always` on asymmetric paired keys (see the module docs).
    fn supports_nh(&self, policy: NeighbourHash) -> bool {
        match self.strategy {
            SweepStrategy::Edit | SweepStrategy::Adjacency => true,
            SweepStrategy::Paired => {
                !(policy == NeighbourHash::Always
                    && matches!(self.pool, SweepPool::PairedAsymmetric { .. }))
            }
            SweepStrategy::Identity => false,
        }
    }

    /// The sequential assigner `group` builds for this shape, with neighbour-hash
    /// discovery forced to `policy`. `None` for identity, which has no such knob. Built
    /// exactly as `Strategy::new_assigner_full` builds `sequential`.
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
            SweepStrategy::Paired => Some(Box::new(
                PairedUmiAssigner::new_with_index_threshold(self.edits, index_threshold)
                    .with_neighbour_hash(policy),
            )),
            SweepStrategy::Identity => None,
        }
    }

    /// The sequential assigner built as in [`Self::sequential_nh`], routed onto the shared
    /// `pool` under `policy`, with neighbour-hash discovery forced to `nh` when given and
    /// otherwise left at its default. `None` for identity.
    fn pooled(
        &self,
        pool: &AssignerPool,
        policy: ParallelDiscovery,
        nh: Option<NeighbourHash>,
    ) -> Option<Box<dyn UmiAssigner>> {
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
            SweepStrategy::Paired => {
                let mut assigner =
                    PairedUmiAssigner::new_with_index_threshold(self.edits, index_threshold)
                        .with_pool(pool.clone())
                        .with_parallel_discovery(policy);
                if let Some(nh) = nh {
                    assigner = assigner.with_neighbour_hash(nh);
                }
                Some(Box::new(assigner))
            }
            SweepStrategy::Identity => None,
        }
    }
}

/// Paired UMIs keyed the way `group` keys them for `PairedUmiAssigner`: each half carries
/// the lower- or higher-read prefix (`aa:`/`bb:` at one edit), and half of the templates
/// come from the opposite strand, so their halves arrive swapped (`bb:Y-aa:X`). Errors
/// fall in either half. The unprefixed `make_paired_umis` input draws its right halves per
/// template, so it has no families.
///
/// The first half has `first_len` bases and the second `second_len`; `prefixed: false`
/// drops the prefixes (`X-Y`, or `Y-X` for a swapped template). Each template is a
/// [`make_umis_of_len`] UMI of `first_len + second_len` bases split in two, so every
/// variant shares the standard pool's families, and the swap draws use one seed.
fn make_paired_keys(
    n_templates: usize,
    first_len: usize,
    second_len: usize,
    edits: u32,
    prefixed: bool,
) -> Vec<Umi> {
    let keyer = PairedUmiAssigner::new(edits);
    let (lower, higher) = (keyer.lower_read_umi_prefix(), keyer.higher_read_umi_prefix());
    let mut rng = StdRng::seed_from_u64(SEED ^ 0x5EED_D0E5);
    make_umis_of_len(n_templates, first_len + second_len)
        .into_iter()
        .map(|joined| {
            let (first, second) = joined.split_at(first_len);
            let swapped = rng.random_range(0..2) != 0;
            match (prefixed, swapped) {
                (true, false) => format!("{lower}:{first}-{higher}:{second}"),
                (true, true) => format!("{higher}:{second}-{lower}:{first}"),
                (false, false) => format!("{first}-{second}"),
                (false, true) => format!("{second}-{first}"),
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

/// The `pooled_nh_always/t<N>`, `pooled_nh_never/t<N>` (paired only) and `pooled_auto/t<N>`
/// arms for one shape and size, each on a shared pool handle with a warm-up assignment outside
/// the timed loop. Work must pass routing guards before the pool builds; a one-thread handle
/// never builds it.
fn bench_pooled_arms(
    group: &mut criterion::BenchmarkGroup<'_, criterion::measurement::WallTime>,
    shape: &SweepShape,
    threads: &[usize],
    n: usize,
    umis: &[Umi],
) {
    for &t in threads {
        let pool = AssignerPool::new(t);
        // `pooled_nh_never` is paired only: the reverse-aware scan on the pool. Edit and
        // adjacency route only neighbour-hash discovery to the pool, so their scan arm
        // would time the sequential scan.
        let paired = matches!(shape.strategy, SweepStrategy::Paired);
        for (arm, policy, nh, paired_only) in [
            ("pooled_nh_always", ParallelDiscovery::Always, Some(NeighbourHash::Always), false),
            ("pooled_nh_never", ParallelDiscovery::Always, Some(NeighbourHash::Never), true),
            ("pooled_auto", ParallelDiscovery::Auto, None, false),
        ] {
            if paired_only && !paired {
                continue;
            }
            if let Some(nh) = nh
                && !shape.supports_nh(nh)
            {
                continue;
            }
            let Some(assigner) = shape.pooled(&pool, policy, nh) else {
                continue;
            };
            // Warm: the first routed call builds the pool's threads.
            assigner.assign(umis).expect("assign should succeed");
            // A forced arm that ran sequentially measures no speedup S(t). Every strategy has
            // inputs too small to discover by neighbour-hash at all (edit below its merge
            // deferral, adjacency with no admissible child, paired at one form), so this is a
            // size effect: report it rather than abort the sweep.
            if t > 1 && nh == Some(NeighbourHash::Always) && !pool.is_built() {
                eprintln!(
                    "{}: {arm}/t{t} at {n}: pool not used: input below the strategy's \
                     neighbour-hash floor",
                    shape.name
                );
            }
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
        print_scan_pairs(env_usize_list(SIZES_ENV).as_deref());
        return;
    }
    if !sweep_enabled() {
        return;
    }
    let threads = sweep_threads();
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
                    if !shape.supports_nh(policy) {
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

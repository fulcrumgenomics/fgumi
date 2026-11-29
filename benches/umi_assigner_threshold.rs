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

#![allow(clippy::cast_possible_truncation)]

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};

use fgumi_lib::umi::assigner::{
    EDIT_INDEX_THRESHOLD, SimpleErrorUmiAssigner, Strategy, Umi, UmiAssigner,
};
use fgumi_lib::umi::parallel_assigner::{
    ParallelAdjacencyAssigner, ParallelEditAssigner, ParallelIdentityAssigner,
    ParallelPairedAssigner,
};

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
    let mut rng = StdRng::seed_from_u64(SEED);
    let bases = [b'A', b'C', b'G', b'T'];
    let n_unique = n_templates.div_ceil(COPIES_PER_UMI).max(1);

    let unique: Vec<String> = (0..n_unique)
        .map(|_| (0..UMI_LEN).map(|_| bases[rng.random_range(0..4)] as char).collect::<String>())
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
                let assigner = Strategy::Identity.new_assigner_full(0, 1, INDEX_THRESHOLD);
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
                let assigner = Strategy::Adjacency.new_assigner_full(1, 1, INDEX_THRESHOLD);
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
                        let assigner = strategy.new_assigner_full(1, 1, INDEX_THRESHOLD);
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
                let assigner = Strategy::Paired.new_assigner_full(1, 1, INDEX_THRESHOLD);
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
            black_box(Strategy::Identity.new_assigner_full(0, 1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_identity", |b| {
        b.iter(|| {
            black_box(ParallelIdentityAssigner::new(threads));
        });
    });
    group.bench_function("sequential_edit", |b| {
        b.iter(|| {
            black_box(Strategy::Edit.new_assigner_full(1, 1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_edit", |b| {
        b.iter(|| {
            black_box(ParallelEditAssigner::new(1, threads));
        });
    });
    group.bench_function("sequential_adjacency", |b| {
        b.iter(|| {
            black_box(Strategy::Adjacency.new_assigner_full(1, 1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_adjacency", |b| {
        b.iter(|| {
            black_box(ParallelAdjacencyAssigner::new(1, threads));
        });
    });
    group.bench_function("sequential_paired", |b| {
        b.iter(|| {
            black_box(Strategy::Paired.new_assigner_full(1, 1, INDEX_THRESHOLD));
        });
    });
    group.bench_function("parallel_paired", |b| {
        b.iter(|| {
            black_box(ParallelPairedAssigner::new(1, threads));
        });
    });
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
);
criterion_main!(benches);

//! Parallel UMI assignment strategies optimized for unmapped reads.
//!
//! When all reads are unmapped, they form a single position group which can
//! contain millions of unique UMIs. The standard sequential algorithms become
//! bottlenecks. This module provides parallel implementations that:
//!
//! - **Identity Strategy**: Uses partition-merge for parallel exact-match grouping
//! - **Edit Strategy**: Uses parallel edge discovery + union-find for O(U×L/P) complexity
//! - **Adjacency Strategy**: Uses parallel edge discovery + fast BFS for O(U×L/P + U+E) complexity
//! - **Paired Strategy**: Extends adjacency for duplex sequencing with strand assignment
//!
//! These produce identical results to the sequential implementations in `assigner.rs`.

use std::collections::VecDeque;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

use ahash::{AHashMap, AHashSet};
use anyhow::{Result, bail};
use rayon::prelude::*;

use crate::bitenc::BitEnc;
use crate::template::MoleculeId;

use fgumi_umi::assigner::{assign_per_layout, check_uniform_umi_length};
use fgumi_umi::dash_layout::{UniformLayout, encode_single_umi, has_uniform_dash_layout};

use super::{Umi, UmiAssigner};

/// Counter handing out globally unique molecule-id blocks across `assign()` calls.
///
/// Every parallel assigner numbers the molecules of one `assign()` call locally as
/// `0..k`, which is what its (partitioned, order-sensitive) algorithms naturally
/// produce. `group` reuses one assigner across the pair-orientation subgroups of a
/// position group and then derives that group's MI offset from `max(id) + 1`, so
/// two calls that both start at 0 collide on the same MI tag. Reserving a block of
/// `k` ids per call and rebasing onto it makes successive calls disjoint, matching
/// the sequential assigners' `AtomicU64` counter.
#[derive(Debug, Default)]
struct MoleculeIdCounter {
    next: AtomicU64,
}

impl MoleculeIdCounter {
    /// Reserve `count` consecutive ids and return the first one.
    fn reserve(&self, count: u64) -> u64 {
        self.next.fetch_add(count, Ordering::SeqCst)
    }

    /// Zero the block cursor so the next `rebase` restarts at id 0.
    ///
    /// Used by the parallel assigners' `UmiAssigner::reset` overrides: the
    /// chain group/dedup loops reuse one assigner across position groups and
    /// call `reset()` per group so each group emits local ids `0..k` (which the
    /// downstream `distinct_mi_count` / `assign_mi_offsets` global rebase
    /// depends on). Without this the cursor keeps advancing and successive
    /// groups' ids are non-local, corrupting the MI numbering.
    fn reset(&self) {
        self.next.store(0, Ordering::SeqCst);
    }

    /// Rebase locally-numbered (`0..k`) assignments onto a freshly reserved block.
    ///
    /// The block size is `max(local id) + 1` rather than `assignments.len()`,
    /// because assigners hand out ids contiguously and several reads can share one
    /// molecule (and a paired molecule's `/A` and `/B` share a base id).
    fn rebase(&self, assignments: &mut [MoleculeId]) {
        let Some(max_local_id) = assignments.iter().filter_map(MoleculeId::id).max() else {
            return;
        };
        let base = self.reserve(max_local_id + 1);
        if base == 0 {
            return;
        }
        for assignment in assignments.iter_mut() {
            *assignment = assignment.with_offset(base);
        }
    }
}

/// Assign each distinct invalid (non-encodable) UMI its own molecule, with identical uppercased
/// strings sharing -- mirroring fgbio's `Map[Umi, MoleculeId]` (every UMI it sees is assigned a
/// molecule) and the sequential assigners. Used for the "all UMIs invalid" edge case shared by
/// every parallel assigner.
fn all_invalid_molecule_ids(raw_umis: &[Umi]) -> Vec<MoleculeId> {
    let mut invalid_to_id: AHashMap<String, MoleculeId> =
        AHashMap::with_hasher(crate::hashing::deterministic_state());
    let mut next_mol_id: u64 = 0;
    raw_umis
        .iter()
        .map(|umi| {
            *invalid_to_id.entry(umi.to_uppercase()).or_insert_with(|| {
                let id = MoleculeId::Single(next_mol_id);
                next_mol_id += 1;
                id
            })
        })
        .collect()
}

/// [`assign_per_layout`] for an `assign_local` that numbers each call's molecules from 0:
/// a call-local [`MoleculeIdCounter`] rebases each bucket's ids past the ids of the buckets
/// before it, so the result is numbered `0..k` like any other `assign_local` result.
fn assign_local_per_layout<F>(raw_umis: &[Umi], assign_local: F) -> Result<Vec<MoleculeId>>
where
    F: Fn(&[Umi]) -> Result<Vec<MoleculeId>>,
{
    let counter = MoleculeIdCounter::default();
    assign_per_layout(raw_umis, |bucket| {
        let mut ids = assign_local(bucket)?;
        counter.rebase(&mut ids);
        Ok(ids)
    })
}

/// Thread-safe union-find data structure for parallel connected component discovery.
///
/// Uses path compression and union-by-rank for near-O(1) amortized operations.
/// All operations are lock-free and safe for concurrent use.
pub struct UnionFind {
    parent: Vec<AtomicUsize>,
    rank: Vec<AtomicUsize>,
}

impl UnionFind {
    /// Create a new union-find structure with n elements.
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).map(AtomicUsize::new).collect(),
            rank: (0..n).map(|_| AtomicUsize::new(0)).collect(),
        }
    }

    /// Find the root of the set containing x, with path compression.
    #[must_use]
    pub fn find(&self, x: usize) -> usize {
        let mut current = x;
        loop {
            let parent = self.parent[current].load(Ordering::Acquire);
            if parent == current {
                return current;
            }
            // Path compression: try to link directly to grandparent
            let grandparent = self.parent[parent].load(Ordering::Acquire);
            let _ = self.parent[current].compare_exchange(
                parent,
                grandparent,
                Ordering::Release,
                Ordering::Relaxed,
            );
            current = parent;
        }
    }

    /// Union the sets containing x and y. Returns true if they were different sets.
    #[must_use]
    pub fn union(&self, x: usize, y: usize) -> bool {
        loop {
            let root_x = self.find(x);
            let root_y = self.find(y);

            if root_x == root_y {
                return false;
            }

            let rank_x = self.rank[root_x].load(Ordering::Acquire);
            let rank_y = self.rank[root_y].load(Ordering::Acquire);

            // Union by rank: attach smaller tree under larger
            let (smaller, larger) =
                if rank_x < rank_y { (root_x, root_y) } else { (root_y, root_x) };

            // Try to make larger the parent of smaller
            if self.parent[smaller]
                .compare_exchange(smaller, larger, Ordering::Release, Ordering::Relaxed)
                .is_ok()
            {
                // If ranks were equal, increment the rank of the new root
                if rank_x == rank_y {
                    let _ = self.rank[larger].compare_exchange(
                        rank_x,
                        rank_x + 1,
                        Ordering::Release,
                        Ordering::Relaxed,
                    );
                }
                return true;
            }
            // CAS failed, retry
        }
    }

    /// Perform unions in parallel using the provided edges.
    /// This is safe because `UnionFind` operations are lock-free.
    pub fn union_parallel(&self, edges: &[(usize, usize)]) {
        edges.par_iter().for_each(|&(i, j)| {
            let _ = self.union(i, j);
        });
    }
}

/// Generate all UMI neighbors within Hamming distance 1.
///
/// For a UMI of length L, generates 3×L neighbors (3 possible substitutions per position).
#[inline]
fn generate_neighbors(umi: &BitEnc) -> impl Iterator<Item = BitEnc> + '_ {
    (0..umi.len()).flat_map(move |pos| {
        let current_base = umi.base_at(pos);
        (0..4u8)
            .filter(move |&base| base != current_base)
            .map(move |base| umi.with_base_at(pos, base))
    })
}

/// Generate all UMI neighbors within Hamming distance k (for k > 1).
///
/// Uses recursive neighbor generation with memoization.
fn generate_neighbors_k(umi: &BitEnc, k: u32) -> Vec<BitEnc> {
    if k == 0 {
        return vec![*umi];
    }
    if k == 1 {
        return generate_neighbors(umi).collect();
    }

    // For k > 1, we generate all sequences within hamming distance k
    // This is done by generating all combinations of positions to mutate
    let mut result = AHashSet::new();
    generate_neighbors_k_recursive(umi, k, 0, &mut result);
    result.into_iter().collect()
}

/// Recursive helper for generating neighbors within distance k.
fn generate_neighbors_k_recursive(
    umi: &BitEnc,
    remaining_edits: u32,
    start_pos: usize,
    result: &mut AHashSet<BitEnc>,
) {
    if remaining_edits == 0 {
        result.insert(*umi);
        return;
    }

    // Include the current UMI (using fewer than max edits)
    result.insert(*umi);

    // Try mutating each position from start_pos onwards
    for pos in start_pos..umi.len() {
        let current_base = umi.base_at(pos);
        for new_base in 0..4u8 {
            if new_base != current_base {
                let mutated = umi.with_base_at(pos, new_base);
                generate_neighbors_k_recursive(&mutated, remaining_edits - 1, pos + 1, result);
            }
        }
    }
}

/// Parallel edge discovery for UMIs within edit distance 1.
///
/// Returns a list of (i, j) pairs where UMI i and UMI j are within edit distance 1.
/// Each edge is reported once (i < j).
///
/// Uses rayon parallel iteration; callers should invoke within a configured thread pool
/// via `pool.install(|| ...)` to control the number of threads.
///
/// # Complexity
/// O(U × L / P) where U = unique UMIs, L = UMI length, P = threads
#[must_use]
pub fn discover_edges_parallel_k1(
    umis: &[(BitEnc, usize)], // (encoded UMI, count)
) -> Vec<(usize, usize)> {
    // Build lookup map: BitEnc -> index
    let mut umi_to_idx: AHashMap<BitEnc, usize> =
        AHashMap::with_hasher(crate::hashing::deterministic_state());
    umi_to_idx.extend(umis.iter().enumerate().map(|(i, (enc, _))| (*enc, i)));

    umis.par_iter()
        .enumerate()
        .flat_map(|(i, (enc, _))| {
            let mut edges = Vec::new();
            for neighbor in generate_neighbors(enc) {
                if let Some(&j) = umi_to_idx.get(&neighbor)
                    && i < j
                {
                    edges.push((i, j));
                }
            }
            edges
        })
        .collect()
}

/// Parallel edge discovery for UMIs within edit distance k (k > 1).
///
/// Uses neighbor generation with hash lookup instead of O(n²) pairwise comparison.
///
/// # Complexity
/// O(U × L^k × 3^k / P) where U = unique UMIs, L = UMI length, k = max edits, P = threads
#[must_use]
pub fn discover_edges_parallel_k(
    umis: &[(BitEnc, usize)],
    max_mismatches: u32,
) -> Vec<(usize, usize)> {
    if max_mismatches == 1 {
        return discover_edges_parallel_k1(umis);
    }

    // Build lookup map: BitEnc -> index
    let mut umi_to_idx: AHashMap<BitEnc, usize> =
        AHashMap::with_hasher(crate::hashing::deterministic_state());
    umi_to_idx.extend(umis.iter().enumerate().map(|(i, (enc, _))| (*enc, i)));

    // For k > 1, generate all neighbors within distance k and check hash map
    // This is still faster than O(n²) for reasonable k (1-3) and large n
    umis.par_iter()
        .enumerate()
        .flat_map(|(i, (enc, _))| {
            let mut edges = Vec::new();
            let neighbors = generate_neighbors_k(enc, max_mismatches);
            for neighbor in neighbors {
                if let Some(&j) = umi_to_idx.get(&neighbor)
                    && i < j
                {
                    // Verify actual distance (neighbors may include closer matches)
                    if enc.hamming_distance(&neighbor) <= max_mismatches {
                        edges.push((i, j));
                    }
                }
            }
            edges
        })
        .collect()
}

/// Parallel reverse-orientation edge discovery for the paired assigner.
///
/// Returns undirected edges `(i, j)` (with `i < j`) where the REVERSE of canonical
/// form `i` is within `max_mismatches` of canonical form `j`. This is the half of
/// fgbio's `matches = within(l, r) OR within(reverse(l), r)` that canonicalization
/// alone misses: a single mismatch can flip which half is lexically smaller, so two
/// reads of one molecule canonicalize to forms that are far apart forward yet within
/// threshold when one is reversed (GRP3-01). `reverse_encs[i]` must be the encoding
/// of the halves-swapped `i`th canonical form.
#[must_use]
fn discover_paired_reverse_edges(
    forward: &[(BitEnc, usize)],
    reverse_encs: &[BitEnc],
    max_mismatches: u32,
) -> Vec<(usize, usize)> {
    let mut umi_to_idx: AHashMap<BitEnc, usize> =
        AHashMap::with_hasher(crate::hashing::deterministic_state());
    umi_to_idx.extend(forward.iter().enumerate().map(|(i, (enc, _))| (*enc, i)));

    reverse_encs
        .par_iter()
        .enumerate()
        .flat_map(|(i, rev_enc)| {
            let mut edges = Vec::new();
            let neighbors: Vec<BitEnc> = if max_mismatches == 1 {
                generate_neighbors(rev_enc).collect()
            } else {
                generate_neighbors_k(rev_enc, max_mismatches)
            };
            for neighbor in neighbors {
                if let Some(&j) = umi_to_idx.get(&neighbor) {
                    // Distinct canonical forms are never exact reverses of each other,
                    // so `i == j` can only arise for a palindromic form; skip it.
                    if i != j && rev_enc.hamming_distance(&neighbor) <= max_mismatches {
                        edges.push((i.min(j), i.max(j)));
                    }
                }
            }
            edges
        })
        .collect()
}

/// Strand (`true` = A) for reads spelled exactly as each canonical form, relative to
/// that molecule's root, mirroring the sequential `PairedUmiAssigner`.
///
/// The root's canonical is strand A; another member's canonical is strand A iff it is
/// strictly closer (fewer mismatches) to the root's canonical than its reverse is.
/// Reads in the reverse spelling take the opposite strand. Without this, reads reached
/// via a reverse-orientation edge (which represent the OPPOSITE strand) would all be
/// mislabeled strand A.
///
/// Palindromic canonical forms (identical halves) are their own reverse, so their
/// forward and reverse spellings are the same string; the sequential assigner inserts
/// the reverse spelling LAST for them. For a palindromic ROOT that reverse spelling is
/// `B` (overwriting the `A` it would otherwise get); for a palindromic non-root child
/// it is `A`.
fn paired_canonical_strands(
    unique_umis: &[(BitEnc, usize)],
    reverse_encs: &[BitEnc],
    mol_ids: &[u64],
    cluster_root: &[usize],
) -> Vec<bool> {
    (0..unique_umis.len())
        .map(|i| {
            let mol_id = usize::try_from(mol_ids[i]).expect("molecule id fits in usize");
            let root_i = cluster_root[mol_id];
            let is_palindrome = unique_umis[i].0 == reverse_encs[i];
            if i == root_i {
                return !is_palindrome; // root: A, unless palindrome -> B
            }
            if is_palindrome {
                return true; // non-root palindrome child -> A
            }
            let root_enc = &unique_umis[root_i].0;
            let forward = root_enc.hamming_distance(&unique_umis[i].0);
            let reversed = root_enc.hamming_distance(&reverse_encs[i]);
            forward < reversed
        })
        .collect()
}

/// Positional Hamming distance between two dash-delimited paired-UMI spellings.
///
/// Every canonical form in a pool shares one total length (the uniform base-length guard
/// runs before this is used, and the dash adds one byte at some position), so the lengths
/// always match and the positional comparison is well defined. A length mismatch would be
/// a caller bug; it is reported as `usize::MAX` so such a pair can never read as "closer"
/// in the strand comparison and never falls within any finite threshold.
fn positional_hamming(a: &str, b: &str) -> usize {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() != b.len() {
        return usize::MAX;
    }
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// Dash-aware paired edge discovery (forward + reverse orientation) for asymmetric-halves
/// pools, reproducing the sequential `PairedUmiAssigner`'s `matches_paired` relation exactly.
///
/// The `BitEnc` fast path drops the `-`, so it cannot faithfully represent asymmetric-halves
/// canonical forms (`AC-GTA` and `ACG-TA` collide, and a halves-swapped reverse encoding can
/// forge a within-threshold edge the dash-sensitive reference never draws). This path instead
/// compares the full dash-delimited canonical strings position-for-position -- the same
/// comparison the sequential assigner performs -- reproducing its `matches_paired(parent,
/// child)` relation exactly: `within(canon[parent], canon[child])` OR
/// `within(reverse(canon[parent]), canon[child])`. Because every canonical form in a pool
/// shares one total length, [`positional_hamming`] `<= max_mismatches` is exactly
/// `matches_within_threshold`.
///
/// The returned edges are **directed** (`i -> j` means "`i`, as parent, matches child `j`").
/// This matters for asymmetric halves in a way it does not for the symmetric fast path: with
/// asymmetric halves `reverse()` moves the dash to a different position, so `matches_paired`
/// is not symmetric (`within(reverse(a), b)` need not equal `within(reverse(b), a)`), and the
/// sequential adjacency graph is a directed BFS -- it absorbs each child exactly once, from
/// whichever parent reaches it first, and never re-parents an assigned node. A node pulled
/// into a cluster can then absorb a *lower*-indexed node, so the parent is NOT always the
/// lower index; the relation must be evaluated for every ordered pair. The downstream BFS
/// (roots in index order, dynamic count-gated absorption) consumes this directed adjacency
/// and reproduces the sequential traversal exactly.
///
/// # Complexity
///
/// Runs O(n^2) ordered-pairwise in parallel over the `n` unique canonical forms (worst case
/// n^2 `positional_hamming` calls, spread across the thread pool). This is NOT a regression over
/// the sequential `PairedUmiAssigner` this replaced for asymmetric pools: that path is *also*
/// O(n^2) because its N-gram / BK-tree index declines any UMI with a non-`ACGT` byte
/// (`NgramIndex::new` / `BkTree::from_umis` return `None`), and every paired canonical form
/// carries a `-`, so the sequential paired assigner never indexes and always falls to its
/// reverse-aware linear scan. Only pools with at least one asymmetric-halves UMI take this path,
/// plus pools with a UMI over 32 bases in total (no `BitEnc` encoding) and orientation-prefixed
/// pools whose prefixes do not rule out reverse matches (never the case for the keys `group`
/// builds); the asymmetric gate is an `any()`, so a single asymmetric
/// form routes the whole pool here (asymmetric dual UMIs are uncommon — most kits use
/// symmetric halves, which keep the sub-quadratic `BitEnc` neighbour-generation path).
#[must_use]
fn discover_paired_edges_dash_aware(
    canon: &[&str],
    reverse: &[&str],
    max_mismatches: u32,
) -> Vec<(usize, usize)> {
    let k = max_mismatches as usize;
    canon
        .par_iter()
        .enumerate()
        .flat_map(|(i, &ci)| {
            let reverse_i = reverse[i];
            let mut edges = Vec::new();
            // `i` is the parent; test every other node `j` as a candidate child, exactly as
            // the sequential adjacency graph does (both orientations, parent's reverse).
            for (j, &cj) in canon.iter().enumerate() {
                if i == j {
                    continue;
                }
                let forward = positional_hamming(ci, cj) <= k;
                // Reverse-orientation half of `matches_paired`: the reverse spelling of the
                // PARENT (`reverse[i]`) vs the child (`canon[j]`). This is the edge
                // canonicalization alone misses (GRP3-01).
                let reversed = positional_hamming(reverse_i, cj) <= k;
                if forward || reversed {
                    edges.push((i, j));
                }
            }
            edges
        })
        .collect()
}

/// Dash-aware analog of [`paired_canonical_strands`] for asymmetric-halves pools.
///
/// Identical logic, but distances are the full-string positional Hamming distance over the
/// dash-delimited canonical spellings (matching the sequential assigner) rather than the
/// dash-blind `BitEnc` Hamming, and palindromicity is full-string equality
/// (`canon[i] == reverse[i]`, which for asymmetric halves can only hold for a symmetric-half
/// form that happens to share the pool's total length).
fn paired_canonical_strands_dash_aware(
    canon: &[&str],
    reverse: &[&str],
    mol_ids: &[u64],
    cluster_root: &[usize],
) -> Vec<bool> {
    (0..canon.len())
        .map(|i| {
            let mol_id = usize::try_from(mol_ids[i]).expect("molecule id fits in usize");
            let root_i = cluster_root[mol_id];
            let is_palindrome = canon[i] == reverse[i];
            if i == root_i {
                return !is_palindrome; // root: A, unless palindrome -> B
            }
            if is_palindrome {
                return true; // non-root palindrome child -> A
            }
            let root = canon[root_i];
            let forward = positional_hamming(root, canon[i]);
            let reversed = positional_hamming(root, reverse[i]);
            forward < reversed
        })
        .collect()
}

/// Parallel UMI assigner for Identity strategy.
///
/// Uses a partition-merge approach: splits UMIs into chunks, builds per-chunk
/// hash maps in parallel, merges into a global map, then maps results in parallel.
/// Produces identical results to `IdentityUmiAssigner` in `assigner.rs`.
pub struct ParallelIdentityAssigner {
    pool: rayon::ThreadPool,
    counter: MoleculeIdCounter,
}

impl ParallelIdentityAssigner {
    /// Create a new parallel identity assigner.
    ///
    /// # Arguments
    /// * `threads` - Number of threads for the rayon thread pool
    ///
    /// # Panics
    /// Panics if the rayon thread pool cannot be created.
    #[must_use]
    pub fn new(threads: usize) -> Self {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build rayon thread pool");
        Self { pool, counter: MoleculeIdCounter::default() }
    }

    /// Assign molecules numbered locally as `0..k` for this call alone.
    ///
    /// [`UmiAssigner::assign`] rebases the result onto a globally unique block.
    fn assign_local(&self, raw_umis: &[Umi]) -> Vec<MoleculeId> {
        if raw_umis.is_empty() {
            return Vec::new();
        }

        // Phase 1: Parallel uppercase conversion
        let canonicals: Vec<String> =
            self.pool.install(|| raw_umis.par_iter().map(|umi| umi.to_uppercase()).collect());

        // Phase 2: Parallel unique UMI discovery via partition-merge
        // Split into chunks, build per-chunk sets in parallel, then merge
        let chunk_size = (canonicals.len() / self.pool.current_num_threads().max(1)).max(1);
        let per_chunk_sets: Vec<AHashSet<&str>> = self.pool.install(|| {
            canonicals
                .par_chunks(chunk_size)
                .map(|chunk| chunk.iter().map(String::as_str).collect::<AHashSet<&str>>())
                .collect()
        });

        // Merge chunk sets into global unique set (sequential over N small sets)
        let mut unique_canonicals: Vec<&str> = Vec::new();
        let mut seen = AHashSet::new();
        for chunk_set in &per_chunk_sets {
            for &umi in chunk_set {
                if seen.insert(umi) {
                    unique_canonicals.push(umi);
                }
            }
        }

        // Sort for deterministic ID assignment (matches sequential behavior)
        unique_canonicals.sort_unstable();

        // Assign IDs in sorted order
        let mut canonical_to_id: AHashMap<&str, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        canonical_to_id.extend(
            unique_canonicals
                .into_iter()
                .enumerate()
                .map(|(i, umi)| (umi, MoleculeId::Single(i as u64))),
        );

        // Phase 3: Parallel final mapping
        self.pool.install(|| {
            canonicals.par_iter().map(|canonical| canonical_to_id[canonical.as_str()]).collect()
        })
    }
}

impl UmiAssigner for ParallelIdentityAssigner {
    fn reset(&self) {
        self.counter.reset();
    }

    fn groups_identical_umis_only(&self) -> bool {
        true
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        let mut assignments = self.assign_local(raw_umis);
        self.counter.rebase(&mut assignments);
        Ok(assignments)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Parallel UMI assigner for Edit strategy.
///
/// Uses parallel edge discovery and union-find for fully parallel execution.
/// Produces identical results to `SimpleErrorUmiAssigner` in `assigner.rs`.
pub struct ParallelEditAssigner {
    max_mismatches: u32,
    pool: rayon::ThreadPool,
    counter: MoleculeIdCounter,
}

impl ParallelEditAssigner {
    /// Create a new parallel edit assigner.
    ///
    /// # Arguments
    /// * `max_mismatches` - Maximum Hamming distance for UMIs to be grouped
    /// * `threads` - Number of threads for the rayon thread pool
    ///
    /// # Panics
    /// Panics if the rayon thread pool cannot be created.
    #[must_use]
    pub fn new(max_mismatches: u32, threads: usize) -> Self {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build rayon thread pool");
        Self { max_mismatches, pool, counter: MoleculeIdCounter::default() }
    }

    /// Assign molecules numbered locally as `0..k` for this call alone.
    ///
    /// [`UmiAssigner::assign`] rebases the result onto a globally unique block.
    fn assign_local(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Encode and count on `BitEnc`. It drops dashes, so it identifies a UMI only while every
        // UMI has its dashes in the same places, which is every real UMI kit; a pool that mixes
        // dash layouts is assigned one layout at a time. `encode_single_umi` decides
        // encodability for every edit/adjacency assigner. The layout is checked in this counting
        // pass, at a cost only to UMIs with a dash (base count below length): a dash-free UMI is
        // just compared by length with the first dash-free UMI, so a pool of plain UMIs (most
        // kits) pays nothing more. A dash-free and a dashed UMI never share a layout.
        let mut umi_counts: AHashMap<BitEnc, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        let mut umi_to_original: Vec<Option<BitEnc>> = Vec::with_capacity(raw_umis.len());
        let mut plain_len: Option<usize> = None;
        let mut plain_one_length = true;
        let mut dashed = UniformLayout::default();
        let (mut saw_plain, mut saw_dashed) = (false, false);
        for umi in raw_umis {
            let umi_upper = umi.to_uppercase();
            let encoding = encode_single_umi(&umi_upper);
            if let Some(enc) = encoding {
                *umi_counts.entry(enc).or_insert(0) += 1;
                let len = umi_upper.len();
                if enc.len() == len {
                    saw_plain = true;
                    plain_one_length &= *plain_len.get_or_insert(len) == len;
                } else {
                    saw_dashed = true;
                    dashed.observe(umi_upper.as_bytes(), enc.len());
                }
            }
            umi_to_original.push(encoding);
        }
        let one_layout = match (saw_plain, saw_dashed) {
            (_, false) => plain_one_length,
            (false, true) => dashed.is_uniform(),
            (true, true) => false,
        };

        // Handle edge case: no valid UMIs. Give each distinct invalid string its own molecule
        // (identical strings share), mirroring fgbio's per-string assignment and the sequential
        // edit assigner.
        if umi_counts.is_empty() {
            return Ok(all_invalid_molecule_ids(raw_umis));
        }
        // UMIs are only compared within one dash layout. A pool that mixes layouts is assigned
        // one layout at a time (which also raises the length error).
        if !one_layout {
            return assign_local_per_layout(raw_umis, |bucket| self.assign_local(bucket));
        }

        // Convert to indexed list (order doesn't matter for Edit strategy)
        let unique_umis: Vec<(BitEnc, usize)> = umi_counts.into_iter().collect();

        let mut enc_to_idx: AHashMap<BitEnc, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        enc_to_idx.extend(unique_umis.iter().enumerate().map(|(i, (enc, _))| (*enc, i)));

        // Discover edges and build components using the configured thread pool
        let max_mismatches = self.max_mismatches;
        let (edges, uf) = self.pool.install(|| {
            let edges = discover_edges_parallel_k(&unique_umis, max_mismatches);
            let uf = UnionFind::new(unique_umis.len());
            uf.union_parallel(&edges);
            (edges, uf)
        });
        drop(edges);

        // Assign molecule IDs based on connected components
        let mut root_to_mol: AHashMap<usize, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        let mut invalid_to_id: AHashMap<String, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        let mut next_mol_id: u64 = 0;

        let mut result = Vec::with_capacity(raw_umis.len());
        for (raw, enc_opt) in raw_umis.iter().zip(&umi_to_original) {
            let mol_id = if let Some(enc) = enc_opt {
                let idx = enc_to_idx[enc];
                let root = uf.find(idx);
                *root_to_mol.entry(root).or_insert_with(|| {
                    let id = MoleculeId::Single(next_mol_id);
                    next_mol_id += 1;
                    id
                })
            } else {
                // Each distinct invalid (non-encodable) UMI gets its own molecule (identical
                // strings share), mirroring fgbio's per-string assignment and the sequential
                // edit assigner. Invalid UMIs never join a valid molecule. See the
                // cross-assigner parity note in the tests module.
                *invalid_to_id.entry(raw.to_uppercase()).or_insert_with(|| {
                    let id = MoleculeId::Single(next_mol_id);
                    next_mol_id += 1;
                    id
                })
            };
            result.push(mol_id);
        }

        Ok(result)
    }
}

impl UmiAssigner for ParallelEditAssigner {
    fn reset(&self) {
        self.counter.reset();
    }

    fn groups_identical_umis_only(&self) -> bool {
        self.max_mismatches == 0
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        let mut assignments = self.assign_local(raw_umis)?;
        self.counter.rebase(&mut assignments);
        Ok(assignments)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Parallel UMI assigner for Adjacency strategy.
///
/// Uses parallel edge discovery followed by sequential BFS with count constraints.
/// Produces identical results to `AdjacencyUmiAssigner` in `assigner.rs`.
pub struct ParallelAdjacencyAssigner {
    max_mismatches: u32,
    pool: rayon::ThreadPool,
    counter: MoleculeIdCounter,
}

impl ParallelAdjacencyAssigner {
    /// Create a new parallel adjacency assigner.
    ///
    /// # Arguments
    /// * `max_mismatches` - Maximum Hamming distance for UMIs to be adjacent
    /// * `threads` - Number of threads for the rayon thread pool
    ///
    /// # Panics
    /// Panics if the rayon thread pool cannot be created.
    #[must_use]
    pub fn new(max_mismatches: u32, threads: usize) -> Self {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build rayon thread pool");
        Self { max_mismatches, pool, counter: MoleculeIdCounter::default() }
    }

    /// Assign molecules numbered locally as `0..k` for this call alone.
    ///
    /// [`UmiAssigner::assign`] rebases the result onto a globally unique block.
    fn assign_local(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Count unique UMIs
        let mut umi_counts: AHashMap<String, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for umi in raw_umis {
            *umi_counts.entry(umi.to_uppercase()).or_insert(0) += 1;
        }

        // Build sorted list with BitEnc encoding, dropping the UMIs `encode_single_umi` rejects
        // (a character other than a base or `-`, more than 32 bases, or more than 64 characters)
        let mut sorted_umis: Vec<(String, usize, BitEnc)> = umi_counts
            .iter()
            .filter_map(|(umi, &count)| encode_single_umi(umi).map(|enc| (umi.clone(), count, enc)))
            .collect();

        // Handle edge case: no valid UMIs. Give each distinct invalid string its own molecule
        // (identical strings share), mirroring fgbio's per-string assignment and the sequential
        // adjacency assigner.
        if sorted_umis.is_empty() {
            return Ok(all_invalid_molecule_ids(raw_umis));
        }

        // UMIs are only compared within one dash layout. The edge search below looks
        // neighbours up by `BitEnc`, which drops dashes, so two spellings of the same bases
        // would collide in it; a pool that mixes layouts is assigned one layout at a time
        // (which also raises the length error).
        if !has_uniform_dash_layout(
            sorted_umis.iter().map(|(umi, _, enc)| (umi.as_bytes(), enc.len())),
        ) {
            return assign_local_per_layout(raw_umis, |bucket| self.assign_local(bucket));
        }

        // Sort by count descending, then by the case-folded UMI string for determinism.
        // `a.0` is the uppercased UMI (the count-map key), so this tie-break is
        // case-insensitive and matches the sequential assigner, which folds case in its
        // own tie-break. Keeping both case-folded is what makes the two implementations
        // group mixed-case inputs identically.
        sorted_umis.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        // Build indexed structures (avoid cloning strings by using indices)
        let unique_umis: Vec<(BitEnc, usize)> =
            sorted_umis.iter().map(|(_, count, enc)| (*enc, *count)).collect();

        // Phase 1: Parallel edge discovery (using configured thread pool)
        let max_mismatches = self.max_mismatches;
        let edges = self.pool.install(|| discover_edges_parallel_k(&unique_umis, max_mismatches));

        // Build adjacency list
        let mut adj_list: Vec<Vec<usize>> = vec![Vec::new(); unique_umis.len()];
        for (i, j) in edges {
            adj_list[i].push(j);
            adj_list[j].push(i);
        }

        // Phase 2: Sequential BFS with adjacency constraints
        // (Must be sequential to maintain count-order processing)
        let mut assigned = vec![false; unique_umis.len()];
        let mut mol_ids: Vec<MoleculeId> = vec![MoleculeId::None; unique_umis.len()];
        let mut next_mol_id: u64 = 0;

        // Process in count order (sorted_umis is already sorted by count desc, then string)
        for root_idx in 0..unique_umis.len() {
            if assigned[root_idx] {
                continue;
            }

            // Start new molecule group
            let mol_id = MoleculeId::Single(next_mol_id);
            next_mol_id += 1;

            // BFS from root
            let mut queue = VecDeque::new();
            queue.push_back(root_idx);
            assigned[root_idx] = true;
            mol_ids[root_idx] = mol_id;

            while let Some(idx) = queue.pop_front() {
                let parent_count = unique_umis[idx].1;
                let max_child_count = parent_count / 2 + 1;

                // Check neighbors
                for &neighbor_idx in &adj_list[idx] {
                    if !assigned[neighbor_idx] {
                        let neighbor_count = unique_umis[neighbor_idx].1;
                        // Use <= to match sequential assigner behavior
                        if neighbor_count <= max_child_count {
                            assigned[neighbor_idx] = true;
                            mol_ids[neighbor_idx] = mol_id;
                            queue.push_back(neighbor_idx);
                        }
                    }
                }
            }
        }

        // Build map from uppercase UMI string to molecule ID
        // Use references to avoid cloning
        let mut str_to_mol: AHashMap<&str, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        str_to_mol.extend(
            sorted_umis.iter().enumerate().map(|(i, (umi, _, _))| (umi.as_str(), mol_ids[i])),
        );

        // Map back to original UMI order. Each distinct invalid (non-encodable) UMI gets its own
        // molecule (identical strings share, continuing the `next_mol_id` sequence), mirroring
        // fgbio's per-string assignment and the sequential adjacency assigner. Invalid UMIs never
        // join a valid molecule. See the cross-assigner parity note in the tests module.
        let mut invalid_to_id: AHashMap<String, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        Ok(raw_umis
            .iter()
            .map(|umi| {
                let upper = umi.to_uppercase();
                str_to_mol.get(upper.as_str()).copied().unwrap_or_else(|| {
                    *invalid_to_id.entry(upper).or_insert_with(|| {
                        let id = MoleculeId::Single(next_mol_id);
                        next_mol_id += 1;
                        id
                    })
                })
            })
            .collect())
    }
}

impl UmiAssigner for ParallelAdjacencyAssigner {
    fn reset(&self) {
        self.counter.reset();
    }

    fn groups_identical_umis_only(&self) -> bool {
        self.max_mismatches == 0
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        let mut assignments = self.assign_local(raw_umis)?;
        self.counter.rebase(&mut assignments);
        Ok(assignments)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// The reverse-spelling representation the paired strand pass consumes, tagging which
/// strand routine runs for a pool: `BitEnc` reverses for unprefixed symmetric-halves pools of
/// at most 32 bases, full-string reverses (compared position-for-position, prefixes and dash
/// included) for asymmetric-halves pools (#586), pools with a UMI over 32 bases, and
/// orientation-prefixed pools. Both index parallel to the pool's sorted canonical forms.
enum ReverseForms {
    Encoded(Vec<BitEnc>),
    Spelled(Vec<String>),
}

/// Parallel UMI assigner for Paired (duplex) strategy.
///
/// Extends the adjacency algorithm for paired UMIs in duplex sequencing.
/// Paired UMIs have the form "AAAA-CCCC" where both parts come from opposite
/// ends of the original molecule. Reads from opposite strands have reversed
/// UMI pairs: "AAAA-CCCC" and "CCCC-AAAA" represent the same molecule.
///
/// `group` passes orientation-prefixed keys (`aa:AAAA-bb:CCCC`, see
/// [`lower_read_umi_prefix`](Self::lower_read_umi_prefix)), exactly as it does for the
/// sequential assigner, so the `/A` strand is the one whose R1 is the genomically earlier
/// read. Unprefixed keys are also accepted and grouped as before.
///
/// Produces identical results to `PairedUmiAssigner` in `assigner.rs`.
pub struct ParallelPairedAssigner {
    max_mismatches: u32,
    pool: rayon::ThreadPool,
    counter: MoleculeIdCounter,
    lower_prefix: String,
    higher_prefix: String,
}

impl ParallelPairedAssigner {
    /// Create a new parallel paired assigner.
    ///
    /// # Arguments
    /// * `max_mismatches` - Maximum Hamming distance for UMIs to be adjacent
    /// * `threads` - Number of threads for the rayon thread pool
    ///
    /// # Panics
    /// Panics if the rayon thread pool cannot be created.
    #[must_use]
    pub fn new(max_mismatches: u32, threads: usize) -> Self {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("Failed to build rayon thread pool");
        // Same prefixes as the sequential `PairedUmiAssigner`: one longer than the edit
        // threshold, so an `a`-prefixed half can never match a `b`-prefixed one.
        let prefix_len = max_mismatches as usize + 1;
        Self {
            max_mismatches,
            pool,
            counter: MoleculeIdCounter::default(),
            lower_prefix: "a".repeat(prefix_len),
            higher_prefix: "b".repeat(prefix_len),
        }
    }

    /// Prefix `group` adds to the UMI half read from the genomically earlier read of a pair.
    #[must_use]
    pub fn lower_read_umi_prefix(&self) -> &str {
        &self.lower_prefix
    }

    /// Prefix `group` adds to the UMI half read from the genomically later read of a pair.
    #[must_use]
    pub fn higher_read_umi_prefix(&self) -> &str {
        &self.higher_prefix
    }

    /// Reverse a paired UMI: "AAAA-CCCC" -> "CCCC-AAAA"
    /// Input is expected to be uppercase.
    fn reverse_paired(umi: &str) -> Option<String> {
        let parts: Vec<&str> = umi.split('-').collect();
        if parts.len() == 2 { Some(format!("{}-{}", parts[1], parts[0])) } else { None }
    }

    /// Canonicalize a paired UMI by taking the lexicographically smaller of A-B and B-A.
    /// Always returns uppercase.
    fn canonicalize(umi: &str) -> String {
        let upper = umi.to_uppercase();
        if let Some(reversed) = Self::reverse_paired(&upper) {
            if reversed < upper { reversed } else { upper }
        } else {
            upper
        }
    }

    /// Check if a UMI matches the canonical form (vs its reverse).
    fn matches_canonical(umi: &str, canonical: &str) -> bool {
        umi.to_uppercase() == canonical
    }

    /// Split one half of a paired key into its orientation prefix (the text before the last
    /// `:`, empty when unprefixed) and its UMI sequence. DNA never contains `:`.
    fn split_orientation_prefix(half: &str) -> (&str, &str) {
        half.rsplit_once(':').unwrap_or(("", half))
    }

    /// The UMI bases of a paired key with any orientation prefixes removed:
    /// `"AA:ACGT-BB:TTTT"` -> `"ACGT-TTTT"`. Unprefixed keys are returned unchanged.
    fn strip_orientation_prefixes(umi: &str) -> String {
        let (first, second) = umi.split_once('-').expect("validated paired UMI");
        let (_, first) = Self::split_orientation_prefix(first);
        let (_, second) = Self::split_orientation_prefix(second);
        format!("{first}-{second}")
    }

    /// Base length of a paired key with its dash and any orientation prefixes excluded, or `None`
    /// if a half has a base other than `A`/`C`/`G`/`T` (either case) or more than 32 bases.
    ///
    /// This is the sequential `PairedUmiAssigner`'s rule (`underlying_umi_len`), which caps each
    /// half rather than the pair, so both assigners group and length-check the same UMIs. A pair
    /// over 32 bases in total passes it but has no single `BitEnc` encoding.
    fn underlying_len(umi: &str) -> Option<usize> {
        let (first, second) = umi.split_once('-').expect("validated paired UMI");
        [first, second]
            .into_iter()
            .map(|half| {
                let (_, seq) = Self::split_orientation_prefix(half);
                let valid = seq.len() <= 32
                    && seq
                        .bytes()
                        .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'));
                valid.then_some(seq.len())
            })
            .sum()
    }

    /// Whether every canonical key carries the same pair of equal-length orientation prefixes
    /// that differ in more than `max_mismatches` positions (as `group` builds them).
    ///
    /// Then a key's reverse (halves, and so prefixes, swapped) differs from EVERY canonical
    /// key in more than `max_mismatches` prefix positions, so the reverse half of
    /// `matches_paired` can never fire, and two canonical keys are within threshold exactly
    /// when their prefix-stripped bases are. That is what lets the `BitEnc` fast path group a
    /// prefixed pool with forward edges only.
    fn prefixes_block_reverse_matches(canonicals: &[&str], max_mismatches: u32) -> bool {
        let Some(&first) = canonicals.first() else { return true };
        let (lower, higher) = Self::orientation_prefixes(first);
        lower.len() == higher.len()
            && positional_hamming(lower, higher) > max_mismatches as usize
            && canonicals.iter().all(|umi| Self::orientation_prefixes(umi) == (lower, higher))
    }

    /// The orientation prefixes of a paired key's two halves (empty when unprefixed).
    fn orientation_prefixes(umi: &str) -> (&str, &str) {
        let (first, second) = umi.split_once('-').expect("validated paired UMI");
        (Self::split_orientation_prefix(first).0, Self::split_orientation_prefix(second).0)
    }
}

impl ParallelPairedAssigner {
    /// Assign molecules numbered locally as `0..k` for this call alone.
    ///
    /// [`UmiAssigner::assign`] rebases the result onto a globally unique block.
    ///
    /// One cohesive algorithm (encode → build reverse-aware adjacency → BFS clusters →
    /// canonical strands → final per-UMI molecule/strand map); splitting it would hurt
    /// readability more than the length costs. Matches other assigner/pipeline sites.
    #[allow(clippy::too_many_lines)]
    fn assign_local(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Validate all are paired UMIs (consistent with sequential PairedUmiAssigner)
        for umi in raw_umis {
            if umi.split('-').count() != 2 {
                bail!("UMI {umi} is not a paired UMI");
            }
        }

        // Count unique UMIs using canonical form
        let mut canonical_counts: AHashMap<String, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for umi in raw_umis {
            let canonical = Self::canonicalize(umi);
            *canonical_counts.entry(canonical).or_insert(0) += 1;
        }

        // `group` sends orientation-prefixed keys (`aa:ACGT-bb:TTTT`, see
        // `lower_read_umi_prefix`): the prefix records which read each half came from, so the
        // canonical spelling is always the one whose R1 is the earlier read, and the strand
        // follows read orientation rather than the order the UMI bases sort in. The prefixes
        // take part in every comparison (as in the sequential assigner, which compares the
        // full keys); only the 2-bit encoding, which cannot hold them, uses the bare bases.
        // One prefixed key marks the whole pool: a pool mixing prefixed and plain keys (never
        // built by `group`) has no common prefix pair, so it takes the exact full-string route
        // below.
        let oriented = raw_umis.iter().any(|umi| umi.contains(':'));

        // Keep the canonical forms the sequential assigner keeps (every base `ACGT`, each half at
        // most 32 bases; see `underlying_len`), with their base length.
        let mut sorted_umis: Vec<(String, usize, usize)> = canonical_counts
            .iter()
            .filter_map(|(umi, &count)| {
                Self::underlying_len(umi).map(|len| (umi.clone(), count, len))
            })
            .collect();

        // Handle edge case: no valid UMIs. Give each distinct invalid string its own molecule
        // (identical strings share), mirroring fgbio's per-string assignment, the main path
        // below, and the sequential paired assigner.
        if sorted_umis.is_empty() {
            return Ok(all_invalid_molecule_ids(raw_umis));
        }

        // Sort by count descending, then by UMI string for determinism
        sorted_umis.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        // Reject differing-length paired UMIs the way fgbio does, over the same UMIs and base
        // lengths (dashes and prefixes excluded) as the sequential assigner.
        check_uniform_umi_length(sorted_umis.iter().map(|(_, _, len)| *len))?;

        // The 2-bit encoding of each canonical form's bases (dash and prefixes dropped) and its
        // count, for the `BitEnc` fast paths. `None` when some form has more than 32 bases in
        // total: that pool takes the full-string path below, which needs no encoding.
        let unique_umis: Option<Vec<(BitEnc, usize)>> = sorted_umis
            .iter()
            .map(|(umi, count, _)| {
                let encoded = if oriented {
                    BitEnc::from_umi_str(&Self::strip_orientation_prefixes(umi))
                } else {
                    BitEnc::from_umi_str(umi)
                };
                encoded.map(|enc| (enc, *count))
            })
            .collect();

        // The `BitEnc` fast path drops the `-`, so it can only represent SYMMETRIC-halves
        // canonical forms faithfully. With symmetric halves the dash sits at a fixed
        // position: dropping it loses no information, and swapping halves is a clean reverse,
        // so the dash-blind forward/reverse edit distances match fgbio
        // (`GroupReadsByUmi.PairedUmiAssigner`) and the sequential `PairedUmiAssigner`
        // exactly. With ASYMMETRIC halves the dash position varies and the dash-blind path
        // diverges two ways: distinct forms with the same concatenated bases but different
        // splits collide to one encoding (`AC-GTA` / `ACG-TA`), and a halves-swapped reverse
        // encoding can forge a within-threshold reverse edge the dash-sensitive reference
        // never draws (`A-AC` reverse `ACA` is Hamming-1 from `A-CT`'s `ACT`).
        //
        // So the common symmetric pool takes the sub-quadratic `BitEnc` neighbour-generation
        // path unchanged, and any pool with an asymmetric-halves UMI takes a dash-aware path
        // that compares the full dash-delimited canonical strings position-for-position --
        // exactly the sequential assigner's `matches_paired` relation -- so it never has to
        // fall back to the single-threaded sequential assigner (issue #586). Checked over
        // `sorted_umis`: the valid canonical forms that actually feed edge discovery.
        let has_asymmetric_halves = sorted_umis.iter().any(|(umi, _, _)| {
            let (left, right) = umi.split_once('-').expect("validated paired UMI");
            Self::split_orientation_prefix(left).1.len()
                != Self::split_orientation_prefix(right).1.len()
        });

        // A prefixed pool takes the `BitEnc` fast path only when its prefixes rule out every
        // reverse-orientation match (always the case for `group`'s prefixes); otherwise it is
        // grouped on the full prefixed strings like an asymmetric pool, which reproduces the
        // sequential relation exactly for any prefixes.
        //
        // A pool with a form over 32 bases in total (each half at most 32) has no `BitEnc`
        // encoding, so it is also grouped on the full strings, as the sequential assigner does.
        let compare_full_strings = unique_umis.is_none()
            || has_asymmetric_halves
            || (oriented && {
                let canon: Vec<&str> = sorted_umis.iter().map(|(umi, _, _)| umi.as_str()).collect();
                !Self::prefixes_block_reverse_matches(&canon, self.max_mismatches)
            });

        // Phase 1: Parallel edge discovery (using configured thread pool).
        //
        // Two reads map to the same molecule when they are within `max_mismatches`
        // in EITHER orientation, exactly as the sequential `PairedUmiAssigner`'s
        // `matches_paired` tests `within(l, r) OR within(reverse(l), r)`.
        // Canonicalization alone does NOT capture the reverse case: a single mismatch
        // can flip which half is lexically smaller, so two reads of one molecule
        // canonicalize to forms that are far apart forward yet within threshold when
        // one is reversed (GRP3-01). So we union the forward edges with a
        // reverse-orientation edge pass.
        //
        // Three branches. The full-string branch (asymmetric halves, a form over 32 bases, or
        // prefixes that do not rule out reverse matches) compares the dash-delimited keys position-for-position and
        // emits directed `(parent, child)` edges. The prefixed fast path emits forward edges on
        // the prefix-stripped bases only, since its prefixes rule out every reverse match. The
        // unprefixed fast path unions forward and reverse `BitEnc` edges. Both fast paths
        // emit undirected `(i, j)` (`i < j`) pairs; the adjacency construction below
        // reciprocates only those (see `directed`).
        //
        // The strand pass and the palindrome test below need the reverse spelling of each
        // canonical form: a `BitEnc` (`reverse_encs`) on the unprefixed fast path, the full
        // `String` (`reverse_strs`) otherwise. Exactly one is populated, selecting which
        // strand routine runs after the BFS.
        let max_mismatches = self.max_mismatches;
        let fast_path_umis = if compare_full_strings { None } else { unique_umis.as_deref() };
        let (edges, reverse_forms): (Vec<(usize, usize)>, ReverseForms) = match fast_path_umis {
            None => {
                let canon: Vec<&str> = sorted_umis.iter().map(|(umi, _, _)| umi.as_str()).collect();
                let reverse_strs: Vec<String> = sorted_umis
                    .iter()
                    .map(|(umi, _, _)| Self::reverse_paired(umi).unwrap_or_else(|| umi.clone()))
                    .collect();
                let edges = self.pool.install(|| {
                    let reverse_refs: Vec<&str> = reverse_strs.iter().map(String::as_str).collect();
                    discover_paired_edges_dash_aware(&canon, &reverse_refs, max_mismatches)
                });
                (edges, ReverseForms::Spelled(reverse_strs))
            }
            Some(unique_umis) if oriented => {
                // Prefixed keys whose prefixes block every reverse match: forward edges on the
                // prefix-stripped bases are the whole relation. Strands are still decided on the
                // full prefixed strings, as the sequential assigner does.
                let reverse_strs: Vec<String> = sorted_umis
                    .iter()
                    .map(|(umi, _, _)| Self::reverse_paired(umi).unwrap_or_else(|| umi.clone()))
                    .collect();
                let edges =
                    self.pool.install(|| discover_edges_parallel_k(unique_umis, max_mismatches));
                (edges, ReverseForms::Spelled(reverse_strs))
            }
            Some(unique_umis) => {
                // Encode the REVERSE of each canonical form (halves swapped) alongside it, so
                // the reverse-orientation edge pass and the strand assignment can both use it.
                let reverse_encs: Vec<BitEnc> = sorted_umis
                    .iter()
                    .map(|(umi, _, _)| {
                        let reversed = Self::reverse_paired(umi).unwrap_or_else(|| umi.clone());
                        BitEnc::from_umi_str(&reversed)
                            .expect("canonical paired UMI reverses to a valid UMI")
                    })
                    .collect();
                let edges = self.pool.install(|| {
                    let forward = discover_edges_parallel_k(unique_umis, max_mismatches);
                    let reverse =
                        discover_paired_reverse_edges(unique_umis, &reverse_encs, max_mismatches);
                    // Dedup the forward/reverse union (they can overlap) before handing the
                    // undirected edge list to the reciprocating adjacency build below.
                    let mut set: AHashSet<(usize, usize)> = forward.into_iter().collect();
                    set.extend(reverse);
                    set.into_iter().collect::<Vec<_>>()
                });
                (edges, ReverseForms::Encoded(reverse_encs))
            }
        };

        // Build adjacency list. `edges` is an `AHashSet` whose iteration order is seeded
        // per process at runtime (unlike the unpaired path, which feeds a deterministically
        // ordered rayon `Vec` straight in), so the order neighbors land in each bucket is
        // nondeterministic. The BFS below visits neighbors in bucket order and count-gates
        // them (`neighbor_count <= max_child_count`), so a threshold-boundary neighbor
        // reachable from more than one node can be claimed differently depending on that
        // order -- a run-to-run nondeterministic partition. Sort each bucket after
        // construction to pin a deterministic neighbor order (ascending index == count
        // descending, then UMI string, matching the sorted order the BFS processes roots in).
        //
        // Directedness differs by branch. Both `BitEnc` fast paths use a symmetric relation, so
        // the graph is undirected (both `i->j` and `j->i`); the BFS reaches every member of a
        // component regardless. The full-string relation is DIRECTED as
        // `matches_paired(parent, child)`, which is NOT symmetric across differing split points
        // (a halves-swapped reverse of the parent is tested, not of the child), and
        // `discover_paired_edges_dash_aware` emits every matching ordered pair `(i, j)` with `i`
        // the parent -- so `i` may be greater or less than `j`. Each such edge is recorded ONLY
        // as `i -> j` (no reciprocal), which matters exactly for reverse-*only* matches: the
        // forward half of `matches_paired` is symmetric, so a forward match is already emitted as
        // both `(i, j)` and `(j, i)` and stays bidirectional here; only a reverse-only match is
        // one-directional, and reciprocating it as `j -> i` would let a later, lower-count node
        // absorb an already-separate parent through a back-edge the sequential assigner never
        // traverses (over-merging). Correctness rests on the `neighbor_count <= max_child_count`
        // count-gate below and on processing roots in index (count-descending) order: together
        // they reproduce the sequential assigner's directed BFS, which absorbs each child exactly
        // once from the first parent that reaches it and never re-parents an assigned node.
        let directed = compare_full_strings;
        let mut adj_list: Vec<Vec<usize>> = vec![Vec::new(); sorted_umis.len()];
        for (i, j) in edges {
            adj_list[i].push(j);
            if !directed {
                adj_list[j].push(i);
            }
        }
        for neighbors in &mut adj_list {
            neighbors.sort_unstable();
        }

        // Phase 2: Sequential BFS with adjacency constraints. Track each molecule's
        // root canonical (the highest-count member, first in sorted order) so strand
        // can be assigned relative to it, matching the sequential assigner.
        let mut assigned = vec![false; sorted_umis.len()];
        let mut mol_ids: Vec<u64> = vec![0; sorted_umis.len()];
        let mut cluster_root: Vec<usize> = Vec::new();
        let mut next_mol_id: u64 = 0;

        for root_idx in 0..sorted_umis.len() {
            if assigned[root_idx] {
                continue;
            }

            let mol_id = next_mol_id;
            next_mol_id += 1;
            cluster_root.push(root_idx);

            let mut queue = VecDeque::new();
            queue.push_back(root_idx);
            assigned[root_idx] = true;
            mol_ids[root_idx] = mol_id;

            while let Some(idx) = queue.pop_front() {
                let parent_count = sorted_umis[idx].1;
                let max_child_count = parent_count / 2 + 1;

                for &neighbor_idx in &adj_list[idx] {
                    if !assigned[neighbor_idx] {
                        let neighbor_count = sorted_umis[neighbor_idx].1;
                        if neighbor_count <= max_child_count {
                            assigned[neighbor_idx] = true;
                            mol_ids[neighbor_idx] = mol_id;
                            queue.push_back(neighbor_idx);
                        }
                    }
                }
            }
        }

        // Strand relative to each cluster's root: on the full keys (prefixes and dash included)
        // for the full-string branch and the prefixed fast path, `BitEnc`-based for the
        // unprefixed fast path. `reverse_forms` records which one applies.
        let canonical_strand = match &reverse_forms {
            ReverseForms::Encoded(reverse_encs) => paired_canonical_strands(
                unique_umis.as_deref().expect("the encoded fast path has every encoding"),
                reverse_encs,
                &mol_ids,
                &cluster_root,
            ),
            ReverseForms::Spelled(reverse_strs) => {
                let canon: Vec<&str> = sorted_umis.iter().map(|(umi, _, _)| umi.as_str()).collect();
                let reverse_refs: Vec<&str> = reverse_strs.iter().map(String::as_str).collect();
                paired_canonical_strands_dash_aware(&canon, &reverse_refs, &mol_ids, &cluster_root)
            }
        };

        // Final pass: map each raw UMI back to its molecule + strand via `canonical_to_idx`;
        // each distinct invalid UMI (see `underlying_len`) instead gets its own `Single` molecule
        // keyed by its raw uppercase string (no valid strand so never `PairedA`/`PairedB`; see
        // the tests-module parity note). Keying by the raw uppercase string -- not the canonical
        // form -- matches the sequential paired assigner (`assign_with_invalid_fallback`) and the
        // `all_invalid_molecule_ids` branch, which both key by `to_uppercase()`. Two invalid UMIs
        // that are reverses of each other (`ACGN-TTTT` / `TTTT-ACGN`) canonicalize to the same
        // form; keying by canonical would merge them into one molecule here while the sequential
        // and all-invalid paths keep them distinct -- a `--threads`-dependent divergence. fgumi's
        // chosen model is one molecule per distinct raw UMI string (an intentional fgbio
        // divergence, since `BitEnc` cannot represent the invalid base).
        let mut canonical_to_idx: AHashMap<&str, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        canonical_to_idx
            .extend(sorted_umis.iter().enumerate().map(|(i, (umi, _, _))| (umi.as_str(), i)));
        let mut invalid_to_id: AHashMap<String, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        Ok(raw_umis
            .iter()
            .map(|umi| {
                let canonical = Self::canonicalize(umi);
                if let Some(&i) = canonical_to_idx.get(canonical.as_str()) {
                    let base_id = mol_ids[i];
                    // Reads spelled as the canonical form take `canonical_strand[i]`;
                    // reads in the reverse spelling take the opposite strand.
                    let is_canonical_spelling = Self::matches_canonical(umi, &canonical);
                    if canonical_strand[i] == is_canonical_spelling {
                        MoleculeId::PairedA(base_id)
                    } else {
                        MoleculeId::PairedB(base_id)
                    }
                } else {
                    *invalid_to_id.entry(umi.to_uppercase()).or_insert_with(|| {
                        let id = MoleculeId::Single(next_mol_id);
                        next_mol_id += 1;
                        id
                    })
                }
            })
            .collect())
    }
}

impl UmiAssigner for ParallelPairedAssigner {
    fn reset(&self) {
        self.counter.reset();
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        let mut assignments = self.assign_local(raw_umis)?;
        self.counter.rebase(&mut assignments);
        Ok(assignments)
    }

    fn split_templates_by_pair_orientation(&self) -> bool {
        false
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::umi::{
        AdjacencyUmiAssigner, IdentityUmiAssigner, PairedUmiAssigner, SimpleErrorUmiAssigner,
    };
    use rstest::rstest;

    // ==================== UnionFind Tests ====================

    #[test]
    fn test_union_find_basic() {
        let uf = UnionFind::new(5);

        // Initially all separate
        for i in 0..5 {
            assert_eq!(uf.find(i), i);
        }

        // Union 0 and 1
        assert!(uf.union(0, 1));
        assert_eq!(uf.find(0), uf.find(1));

        // Union again should return false
        assert!(!uf.union(0, 1));

        // Union 2 and 3
        assert!(uf.union(2, 3));
        assert_eq!(uf.find(2), uf.find(3));
        assert_ne!(uf.find(0), uf.find(2));

        // Connect the two groups
        assert!(uf.union(1, 3));
        assert_eq!(uf.find(0), uf.find(3));
    }

    #[test]
    fn test_union_find_large() {
        let uf = UnionFind::new(1000);

        // Chain union: 0-1-2-3-...-999
        for i in 0..999 {
            let _ = uf.union(i, i + 1);
        }

        // All should be in same component
        let root = uf.find(0);
        for i in 1..1000 {
            assert_eq!(uf.find(i), root);
        }
    }

    #[test]
    fn test_union_find_parallel() {
        let uf = UnionFind::new(100);

        // Create edges for a chain
        let edges: Vec<(usize, usize)> = (0..99).map(|i| (i, i + 1)).collect();

        // Parallel union
        uf.union_parallel(&edges);

        // All should be in same component
        let root = uf.find(0);
        for i in 1..100 {
            assert_eq!(uf.find(i), root);
        }
    }

    // ==================== Neighbor Generation Tests ====================

    #[test]
    fn test_generate_neighbors() {
        let umi = BitEnc::from_bytes(b"AA").expect("valid DNA sequence");
        let neighbors: Vec<_> = generate_neighbors(&umi).collect();

        // 2 positions × 3 alternatives = 6 neighbors
        assert_eq!(neighbors.len(), 6);

        // Check specific neighbors
        assert!(neighbors.contains(&BitEnc::from_bytes(b"CA").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"GA").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"TA").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"AC").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"AG").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"AT").expect("valid DNA sequence")));
    }

    #[test]
    fn test_generate_neighbors_k2() {
        let umi = BitEnc::from_bytes(b"AA").expect("valid DNA sequence");
        let neighbors = generate_neighbors_k(&umi, 2);

        // Should include: original, all 1-edit, all 2-edit neighbors
        // 1 + 6 + 9 = 16 (including original)
        // Actually: for 2-base UMI with k=2, we can change both bases
        // Total combinations: 4^2 = 16 (all possible 2-base sequences)
        assert_eq!(neighbors.len(), 16);

        // Should include original
        assert!(neighbors.contains(&umi));

        // Should include 1-edit neighbors
        assert!(neighbors.contains(&BitEnc::from_bytes(b"CA").expect("valid DNA sequence")));

        // Should include 2-edit neighbors
        assert!(neighbors.contains(&BitEnc::from_bytes(b"CC").expect("valid DNA sequence")));
        assert!(neighbors.contains(&BitEnc::from_bytes(b"TT").expect("valid DNA sequence")));
    }

    // ==================== Edge Discovery Tests ====================

    #[test]
    fn test_discover_edges_parallel_k1() {
        let umis = vec![
            (BitEnc::from_bytes(b"AAAA").expect("valid DNA sequence"), 10),
            (BitEnc::from_bytes(b"AAAT").expect("valid DNA sequence"), 5), // 1 edit from AAAA
            (BitEnc::from_bytes(b"TTTT").expect("valid DNA sequence"), 3), // 4 edits from AAAA
        ];

        let edges = discover_edges_parallel_k1(&umis);

        // Only AAAA-AAAT should be connected
        assert_eq!(edges.len(), 1);
        assert!(edges.contains(&(0, 1)));
    }

    #[test]
    fn test_discover_edges_parallel_k2() {
        let umis = vec![
            (BitEnc::from_bytes(b"AAAA").expect("valid DNA sequence"), 10),
            (BitEnc::from_bytes(b"AATT").expect("valid DNA sequence"), 5), // 2 edits from AAAA
            (BitEnc::from_bytes(b"TTTT").expect("valid DNA sequence"), 3), // 4 edits from AAAA, 2 from AATT
        ];

        let edges = discover_edges_parallel_k(&umis, 2);

        // AAAA-AATT (2 edits) and AATT-TTTT (2 edits) should be connected
        assert_eq!(edges.len(), 2);
        assert!(edges.contains(&(0, 1)));
        assert!(edges.contains(&(1, 2)));
    }

    #[test]
    fn test_discover_edges_parallel_chain() {
        // Test A-B-C chain where A~B and B~C
        let umis = vec![
            (BitEnc::from_bytes(b"AAAA").expect("valid DNA sequence"), 10),
            (BitEnc::from_bytes(b"AAAT").expect("valid DNA sequence"), 5), // 1 edit from AAAA
            (BitEnc::from_bytes(b"AATT").expect("valid DNA sequence"), 3), // 1 edit from AAAT, 2 from AAAA
        ];

        let edges = discover_edges_parallel_k1(&umis);

        // Should have edges 0-1 and 1-2
        assert_eq!(edges.len(), 2);
        assert!(edges.contains(&(0, 1)));
        assert!(edges.contains(&(1, 2)));
    }

    // ==================== Identity Assigner Tests ====================

    #[test]
    fn test_parallel_identity_basic() {
        let assigner = ParallelIdentityAssigner::new(2);
        let umis: Vec<String> =
            vec!["AAAA", "AAAA", "TTTT"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Identical UMIs should be same molecule
        assert_eq!(assignments[0], assignments[1]);
        // Different UMIs should be different molecules
        assert_ne!(assignments[0], assignments[2]);
    }

    #[test]
    fn test_parallel_identity_case_insensitive() {
        let assigner = ParallelIdentityAssigner::new(2);
        let umis: Vec<String> =
            vec!["ACGT", "acgt", "AcGt"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All should be same molecule (case insensitive)
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[1], assignments[2]);
    }

    #[test]
    fn test_parallel_identity_empty() {
        let assigner = ParallelIdentityAssigner::new(2);
        let umis: Vec<String> = vec![];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert!(assignments.is_empty());
    }

    #[test]
    fn test_parallel_identity_single() {
        let assigner = ParallelIdentityAssigner::new(2);
        let umis: Vec<String> = vec!["ACGT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(assignments.len(), 1);
    }

    #[test]
    fn test_parallel_identity_deterministic() {
        let umis: Vec<String> = vec!["CCCC", "AAAA", "TTTT", "GGGG", "AAAA", "CCCC"]
            .into_iter()
            .map(String::from)
            .collect();

        let assigner1 = ParallelIdentityAssigner::new(2);
        let assigner2 = ParallelIdentityAssigner::new(4);

        let result1 = assigner1.assign(&umis).expect("assign should succeed");
        let result2 = assigner2.assign(&umis).expect("assign should succeed");

        assert_same_groupings(&result1, &result2);
    }

    #[test]
    fn test_parallel_identity_many_duplicates() {
        let assigner = ParallelIdentityAssigner::new(4);
        let mut umis: Vec<String> = Vec::new();
        umis.extend(std::iter::repeat_n("AAAAAA".to_string(), 100));
        umis.extend(std::iter::repeat_n("TTTTTT".to_string(), 100));
        umis.extend(std::iter::repeat_n("CCCCCC".to_string(), 100));

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All AAAAAA should be same
        for i in 1..100 {
            assert_eq!(assignments[0], assignments[i]);
        }
        // All TTTTTT should be same
        for i in 101..200 {
            assert_eq!(assignments[100], assignments[i]);
        }
        // Groups should differ
        assert_ne!(assignments[0], assignments[100]);
        assert_ne!(assignments[0], assignments[200]);
        assert_ne!(assignments[100], assignments[200]);
    }

    // ==================== Edit Assigner Tests ====================

    #[test]
    fn test_parallel_edit_basic() {
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> =
            vec!["AAAA", "AAAT", "TTTT"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // AAAA and AAAT should be same molecule (1 edit apart)
        assert_eq!(assignments[0], assignments[1]);
        // TTTT should be different (4 edits from both)
        assert_ne!(assignments[0], assignments[2]);
    }

    #[test]
    fn test_parallel_edit_k2() {
        let assigner = ParallelEditAssigner::new(2, 2);
        let umis: Vec<String> =
            vec!["AAAA", "AATT", "TTTT"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // AAAA and AATT should be same molecule (2 edits apart)
        assert_eq!(assignments[0], assignments[1]);
        // TTTT should be different (4 edits from AAAA, 2 from AATT)
        // With k=2, AATT-TTTT are connected, so all three should be same
        assert_eq!(assignments[1], assignments[2]);
    }

    #[test]
    fn test_parallel_edit_transitive() {
        let assigner = ParallelEditAssigner::new(1, 2);
        // A-B-C chain where A~B and B~C but A and C are 2 apart
        let umis: Vec<String> =
            vec!["AAAA", "AAAT", "AATT"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All should be same molecule due to transitivity
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[1], assignments[2]);
    }

    #[test]
    fn test_parallel_edit_empty() {
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> = vec![];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert!(assignments.is_empty());
    }

    #[test]
    fn test_parallel_edit_single() {
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> = vec!["ACGT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(assignments.len(), 1);
    }

    // `reset()` must return a reused parallel assigner to its initial
    // molecule-id numbering. The chain group/dedup loops reuse ONE assigner
    // across position groups (the `--allow-unmapped` path builds a parallel
    // `batch_assigner`) and call `reset()` per group, relying on each group
    // emitting local ids `0..k` for `distinct_mi_count` / `assign_mi_offsets`.
    // The trait's default `reset()` is a no-op, so a parallel assigner that
    // holds a `MoleculeIdCounter` but forgets to override it would silently
    // leave the counter accumulating and corrupt the per-group MI numbering.
    // This pins that every parallel strategy resets its counter.
    #[rstest]
    #[case::identity(|| Box::new(ParallelIdentityAssigner::new(2)) as Box<dyn UmiAssigner>, &["AAAA", "AAAA", "CCCC"])]
    #[case::edit(|| Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>, &["AAAA", "AAAT", "CCCC"])]
    #[case::adjacency(
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAAT", "CCCC"]
    )]
    #[case::paired(
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACT-ACT", "ACT-ACT", "TGA-TGA"]
    )]
    fn reset_restores_initial_molecule_numbering(
        #[case] make: fn() -> Box<dyn UmiAssigner>,
        #[case] umis: &[&str],
    ) {
        let assigner = make();
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        let first = assigner.assign(&umis).expect("assign should succeed");
        // Advance the block cursor with an extra batch (no reset here).
        let _ = assigner.assign(&umis).expect("assign should succeed");
        // Without reset, the reused assigner's ids drift past the first block —
        // guards against a no-op `reset()` making the equality below pass
        // trivially.
        let reused = assigner.assign(&umis).expect("assign should succeed");
        assert_ne!(reused, first, "reused parallel assign without reset must advance ids");
        // reset() must restore the initial local numbering.
        assigner.reset();
        let after_reset = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(
            after_reset, first,
            "reset() must restore local `0..k` molecule numbering for the parallel assigner"
        );
    }

    // fgbio's GroupReadsByUmi throws on UMIs of differing length; every parallel
    // mismatch-based assigner must reject them the same way rather than silently
    // under-group (tracker GRP-01), matching the sequential assigners.
    #[rstest]
    #[case::edit(
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAA"],
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    #[case::adjacency(
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAA"],
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    #[case::paired(
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACT-ACT", "ACT-AC"],
        "Multiple UMI lengths: 5, 6"
    )]
    fn test_parallel_assigner_rejects_differing_umi_lengths(
        #[case] make: fn() -> Box<dyn UmiAssigner>,
        #[case] umis: &[&str],
        #[case] expected: &str,
    ) {
        let assigner = make();
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        let err = assigner.assign(&umis).expect_err("differing UMI lengths must be an error");
        assert_eq!(err.to_string(), expected);
    }

    /// A paired key with halves of `left` and `right` bases (distinct, deterministic bases), with
    /// `group`'s orientation prefixes (`aa:`/`bb:`, as built for `--edits 1`) when `prefixed`.
    /// `mutate` changes the first base of the left half, for a one-mismatch neighbour.
    fn long_paired_umi(left: usize, right: usize, prefixed: bool, mutate: bool) -> Umi {
        let mut l: String = "ACGT".chars().cycle().take(left).collect();
        let r: String = "TTGCA".chars().cycle().take(right).collect();
        if mutate {
            l.replace_range(0..1, "G");
        }
        if prefixed { format!("aa:{l}-bb:{r}") } else { format!("{l}-{r}") }
    }

    /// `underlying_len` must accept and measure exactly what the sequential
    /// `PairedUmiAssigner::underlying_umi_len` does (the cases of its
    /// `test_underlying_umi_len_matches_bitenc`), plus pairs over 32 bases in total.
    #[rstest]
    #[case::clean("ACGT-TGCA", Some(8))]
    #[case::prefixed("aa:ACGT-bb:TTTT", Some(8))]
    #[case::prefixed_upper("AA:ACGT-BB:TTTT", Some(8))]
    #[case::lowercase_bases("acgt-tgca", Some(8))]
    #[case::uneven_halves("ACG-TTTTT", Some(8))]
    #[case::invalid_n("ACGN-TTTT", None)]
    #[case::invalid_iupac("ACGT-TTTR", None)]
    #[case::empty_half("ACGT-", Some(4))]
    #[case::exactly_32("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA-CCCC", Some(36))]
    #[case::over_32_rejected("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA-CCCC", None)]
    #[case::both_halves_32(
        "aa:AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA-bb:CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
        Some(64)
    )]
    fn test_parallel_paired_underlying_len(#[case] key: &str, #[case] expected: Option<usize>) {
        assert_eq!(ParallelPairedAssigner::underlying_len(key), expected);
    }

    /// Paired UMIs whose halves each fit in 32 bases but whose total does not fit in one
    /// `BitEnc`: the parallel paired assigner must length-check them exactly like the sequential
    /// one (which caps each half, not the pair), so the mixed-length error does not depend on
    /// `--threads`.
    #[rstest]
    #[case::halves_17_17_vs_17_16(&[(17, 17), (17, 16)], "Multiple UMI lengths: 33, 34")]
    #[case::halves_16_16_vs_17_16(&[(16, 16), (17, 16)], "Multiple UMI lengths: 32, 33")]
    #[case::halves_18_18_vs_16_16(&[(18, 18), (16, 16)], "Multiple UMI lengths: 32, 36")]
    #[case::halves_32_32_vs_32_31(&[(32, 32), (32, 31)], "Multiple UMI lengths: 63, 64")]
    fn test_parallel_paired_long_umis_mixed_lengths_match_sequential(
        #[case] halves: &[(usize, usize)],
        #[case] expected: &str,
        #[values(false, true)] prefixed: bool,
    ) {
        let umis: Vec<Umi> =
            halves.iter().map(|&(l, r)| long_paired_umi(l, r, prefixed, false)).collect();
        let sequential = PairedUmiAssigner::new(1).assign(&umis).expect_err("mixed lengths");
        assert_eq!(sequential.to_string(), expected);
        for threads in [1, 4] {
            let parallel =
                ParallelPairedAssigner::new(1, threads).assign(&umis).expect_err("mixed lengths");
            assert_eq!(parallel.to_string(), expected, "threads={threads}");
        }
    }

    /// Same-length paired UMIs over 32 bases in total (each half at most 32) are grouped, with
    /// strands, exactly as the sequential assigner groups them: a one-mismatch neighbour joins
    /// the molecule and the swapped spelling is its other strand. A half over 32 bases cannot be
    /// encoded, so both assigners give each such distinct UMI its own molecule.
    #[rstest]
    #[case::halves_17_17(17, 17)]
    #[case::halves_18_18(18, 18)]
    #[case::halves_32_32(32, 32)]
    #[case::asymmetric_20_13(20, 13)]
    #[case::half_over_32(33, 8)]
    fn test_parallel_paired_long_umis_group_like_sequential(
        #[case] left: usize,
        #[case] right: usize,
        #[values(false, true)] prefixed: bool,
    ) {
        let swap = |umi: Umi| -> Umi {
            let (a, b) = umi.split_once('-').expect("paired UMI");
            format!("{b}-{a}")
        };
        let umis: Vec<Umi> = vec![
            long_paired_umi(left, right, prefixed, false),
            long_paired_umi(left, right, prefixed, false),
            long_paired_umi(left, right, prefixed, false),
            long_paired_umi(left, right, prefixed, true),
            swap(long_paired_umi(left, right, prefixed, false)),
        ];
        let sequential = PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        if left <= 32 && right <= 32 {
            // Every UMI is in one molecule, with the swapped spelling on the other strand.
            assert!(
                sequential.iter().all(|id| !matches!(id, MoleculeId::Single(_))),
                "sequential should pair every UMI: {sequential:?}"
            );
            assert_eq!(
                sequential.iter().filter_map(MoleculeId::id).collect::<AHashSet<_>>().len(),
                1
            );
        }
        for threads in [1, 4, 16] {
            let parallel = ParallelPairedAssigner::new(1, threads)
                .assign(&umis)
                .expect("assign should succeed");
            assert!(
                assignments_equivalent(&sequential, &parallel),
                "threads={threads}\n  umis={umis:?}\n  seq={sequential:?}\n  par={parallel:?}"
            );
        }
    }

    /// Parallel counterpart of the sequential `test_paired_fails_if_supplied_non_paired_umis`
    /// (fgbio `GroupReadsByUmiTest.scala:189`, "fail if supplied non-paired UMIs"): a UMI
    /// without exactly one `-` is an error, not a panic.
    #[test]
    fn test_parallel_paired_fails_if_supplied_non_paired_umis() {
        let umis = vec!["AAAAAAAA".to_string(), "GGGGGGGG".to_string()];
        let assigner = ParallelPairedAssigner::new(1, 2);
        let err = assigner.assign(&umis).expect_err("non-paired UMIs must be an error");
        assert_eq!(err.to_string(), "UMI AAAAAAAA is not a paired UMI");
    }

    // Complement to `test_parallel_assigner_rejects_differing_umi_lengths`: a non-encodable
    // (invalid-base) UMI whose length differs from the valid UMIs must NOT trip the
    // differing-length guard. The parallel assigners never feed non-encodable UMIs into the
    // length check (they are dropped during graph construction), so the mixed valid/invalid
    // GRP-01 parity scenario groups the valid UMIs together and gives the invalid one its own
    // molecule instead of failing. This mirrors the sequential
    // `test_sequential_assigner_excludes_invalid_umis_from_length_guard` and guards against a
    // future refactor moving the guard ahead of the encoding filter and silently reintroducing
    // the parity break. Cross-assigner grouping parity for invalid UMIs is enforced separately
    // by `test_sequential_and_parallel_assigners_induce_same_partition`.
    //
    // fgbio divergence here is *intentional*, so these assertions encode fgumi's chosen behavior
    // rather than fgbio parity: fgbio never drops non-encodable UMIs, so on this exact mixed input
    // its assigners reject the whole family instead of grouping the valid subset. The Edit strategy
    // (SimpleErrorUmiAssigner) throws via Sequences.countMismatches's require(s1.length == s2.length)
    // (fgbio Sequences.scala:99), and Paired (PairedUmiAssigner extends AdjacencyUmiAssigner) throws
    // via the umiLength require (fgbio GroupReadsByUmi.scala:283) -- both see the length-3 NNN /
    // length-5 NN-NN beside the length-4 AAAA / length-7 ACT-ACT. fgumi deliberately tolerates
    // invalid-base UMIs of a differing length by excluding them from the guard (GRP-01) and grouping
    // only the encodable UMIs. Differing-length *valid* UMIs still match fgbio by rejecting (see
    // test_parallel_assigner_rejects_differing_umi_lengths).
    #[rstest]
    #[case::edit(
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAAA", "NNN"]
    )]
    #[case::paired(
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACT-ACT", "ACT-ACT", "NN-NN"]
    )]
    fn test_parallel_assigner_excludes_invalid_umis_from_length_guard(
        #[case] make: fn() -> Box<dyn UmiAssigner>,
        #[case] umis: &[&str],
    ) {
        let assigner = make();
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        // Must not fail despite the invalid UMI having a different length.
        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(ids.len(), umis.len());
        assert_eq!(ids[0], ids[1], "identical valid UMIs must share a molecule");
        assert_ne!(ids[0], ids[2], "invalid-base UMI must not join the valid molecule");
        assert_ne!(
            ids[2],
            MoleculeId::None,
            "invalid-base UMI gets its own molecule (fgbio assigns every UMI a molecule)"
        );
    }

    #[test]
    fn test_parallel_edit_identical_umis() {
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> =
            vec!["ACGT", "ACGT", "ACGT"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All identical UMIs should have same molecule ID
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[1], assignments[2]);
    }

    #[test]
    fn test_parallel_edit_paired_umis_with_dash() {
        // Test that paired UMIs with dashes (e.g., "ACGT-TGCA") are handled correctly
        // This is a regression test for the bug where dashes caused all UMIs to be invalid
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> = vec![
            "ACGTACGT-TGCATGCA".to_string(), // Same UMI, should be grouped
            "ACGTACGT-TGCATGCA".to_string(),
            "ACGTACGT-TGCATGCT".to_string(), // 1 edit from above, should be grouped
            "GGGGGGGG-CCCCCCCC".to_string(), // Different, should be separate
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // First three should be same molecule (identical or 1 edit)
        assert_eq!(assignments[0], assignments[1], "Identical paired UMIs should have same ID");
        assert_eq!(assignments[0], assignments[2], "Paired UMIs within 1 edit should have same ID");
        // Fourth should be different
        assert_ne!(
            assignments[0], assignments[3],
            "Different paired UMIs should have different IDs"
        );
    }

    #[test]
    fn test_parallel_adjacency_paired_umis_with_dash() {
        // Test that adjacency also handles paired UMIs with dashes
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        let umis: Vec<String> = vec![
            "ACGTACGT-TGCATGCA".to_string(),
            "ACGTACGT-TGCATGCA".to_string(),
            "ACGTACGT-TGCATGCT".to_string(), // 1 edit
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // With adjacency (count-based), the result depends on counts
        // But at minimum, identical UMIs should be grouped
        assert_eq!(assignments[0], assignments[1], "Identical paired UMIs should have same ID");
    }

    #[test]
    fn test_parallel_edit_case_insensitive() {
        let assigner = ParallelEditAssigner::new(1, 2);
        let umis: Vec<String> =
            vec!["ACGT", "acgt", "AcGt"].into_iter().map(String::from).collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All should be same molecule (case insensitive)
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[1], assignments[2]);
    }

    // Run on BOTH the sequential and parallel edit assigners: an invalid (non-encodable) UMI must
    // get its own molecule -- distinct from any valid molecule -- by each, while the surrounding
    // valid UMIs still group. This mirrors fgbio's per-string molecule assignment (every UMI it
    // sees gets a molecule). `ACGN` is a same-length 1-mismatch neighbour of `ACGT`; the
    // sequential assigner used to string-match and *group* it (fgbio does group N-neighbours,
    // but the parallel BitEnc path structurally cannot), so this pins the corrected,
    // implementation-independent behavior: `ACGN` is isolated, not merged into `ACGT`.
    #[rstest]
    #[case::sequential(|| Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>)]
    #[case::parallel(|| Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>)]
    fn test_edit_invalid_umis_get_own_molecule(#[case] make: fn() -> Box<dyn UmiAssigner>) {
        let assigner = make();
        let umis: Vec<String> = vec!["ACGT", "ACGN", "ACGT"] // ACGN is invalid (non-encodable)
            .into_iter()
            .map(String::from)
            .collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Valid UMIs group together.
        assert_eq!(assignments[0], assignments[2], "identical valid UMIs must share a molecule");
        // The invalid UMI gets its own molecule, distinct from the valid one (never merged into
        // it), and it is a real assignment rather than left unassigned.
        assert_ne!(assignments[1], assignments[0], "invalid UMI must not join the valid molecule");
        assert_ne!(
            assignments[1],
            MoleculeId::None,
            "invalid UMI gets its own molecule (fgbio assigns every UMI a molecule)"
        );
    }

    // ==================== Adjacency Assigner Tests ====================

    #[test]
    fn test_parallel_adjacency_basic() {
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        let umis: Vec<String> =
            vec!["AAAA", "AAAA", "AAAT"].into_iter().map(String::from).collect(); // AAAA count=2, AAAT count=1

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // AAAT (count=1) should be captured by AAAA (count=2) since 1 <= 2/2+1 = 2
        assert_eq!(assignments[0], assignments[1]); // Same UMI
        assert_eq!(assignments[0], assignments[2]); // AAAT captured by AAAA
    }

    #[test]
    fn test_parallel_adjacency_count_constraint() {
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        // AAAA appears 4x, AAAT appears 1x
        // max_child_count = 4/2 + 1 = 3
        // AAAT count (1) <= 3, so it will be captured by AAAA
        // But TTTT (count=4) cannot be captured since 4 > 3
        let umis: Vec<String> = vec![
            "AAAA", "AAAA", "AAAA", "AAAA", // count=4
            "AAAT", // count=1, within 1 edit of AAAA
            "TTTT", "TTTT", "TTTT", "TTTT", // count=4, too far from AAAA
        ]
        .into_iter()
        .map(String::from)
        .collect();

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Same UMIs should be same molecule
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[0], assignments[2]);
        assert_eq!(assignments[0], assignments[3]);
        // AAAT should be captured by AAAA
        assert_eq!(assignments[0], assignments[4]);
        // TTTT should be different (too far from AAAA)
        assert_eq!(assignments[5], assignments[6]);
        assert_ne!(assignments[0], assignments[5]);
    }

    #[test]
    fn test_parallel_adjacency_cascade() {
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        // Test cascade: A(10) -> B(4) -> C(1)
        // B can be captured by A: 4 <= 10/2+1 = 6
        // C can be captured by B: 1 <= 4/2+1 = 3
        let mut umis: Vec<String> = Vec::new();
        umis.extend(std::iter::repeat_n("AAAA".to_string(), 10));
        umis.extend(std::iter::repeat_n("AAAT".to_string(), 4));
        umis.extend(std::iter::repeat_n("AATT".to_string(), 1));

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All should be captured by AAAA
        let first_mol = assignments[0];
        for assignment in &assignments {
            assert_eq!(*assignment, first_mol);
        }
    }

    #[test]
    fn test_parallel_adjacency_deterministic_tiebreak() {
        // Test that equal-count UMIs are handled deterministically
        let assigner = ParallelAdjacencyAssigner::new(1, 2);

        // AAAAAA and AAAGAC both have count=2, AAAAAC has count=1
        // Both are within 1 edit of AAAAAC
        // With lexicographic tie-breaking, AAAAAA should capture AAAAAC
        let umis: Vec<String> = vec![
            "AAAAAA", "AAAAAA", // count=2
            "AAAGAC", "AAAGAC", // count=2
            "AAAAAC", // count=1
        ]
        .into_iter()
        .map(String::from)
        .collect();

        let assignments1 = assigner.assign(&umis).expect("assign should succeed");
        let assignments2 = assigner.assign(&umis).expect("assign should succeed");

        // Should be deterministic. Compare the induced partition, not the raw ids:
        // successive `assign()` calls draw from disjoint id blocks by design (see
        // `test_successive_assign_calls_use_disjoint_molecule_ids`), so identical
        // labels would mean the counter was NOT advancing between calls.
        assert!(
            same_partition(&assignments1, &assignments2),
            "repeated assign() must group identically;\n  run1={assignments1:?}\n  \
             run2={assignments2:?}"
        );

        // AAAAAA and AAAAAC should be grouped (AAAAAA is lexicographically first)
        assert_eq!(assignments1[0], assignments1[4]);
    }

    /// Successive `assign()` calls on one assigner must hand out molecule ids from
    /// disjoint ranges.
    ///
    /// `group` reuses a single assigner across the pair-orientation subgroups of a
    /// position group (see `assign_umi_groups_impl`), then derives that group's MI
    /// offset from `max(id) + 1` over all of its templates. An assigner whose
    /// counter restarts at 0 on every call therefore hands the same local id to an
    /// FR template and an RF template with unrelated UMIs, and the shared offset
    /// merges them into one MI tag. The sequential assigners carry an `AtomicU64`
    /// across calls for exactly this reason; the parallel ones must match.
    #[rstest]
    #[case::identity_sequential(
        || Box::new(IdentityUmiAssigner::new()) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::identity_parallel(
        || Box::new(ParallelIdentityAssigner::new(2)) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::edit_sequential(
        || Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::edit_parallel(
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::adjacency_sequential(
        || Box::new(AdjacencyUmiAssigner::new(1, 1, 100)) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::adjacency_parallel(
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "CCCC"], &["GGGG", "TTTT"]
    )]
    #[case::paired_sequential(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        &["AAAA-CCCC", "CCCC-AAAA"], &["GGGG-TTTT", "TTTT-GGGG"]
    )]
    #[case::paired_parallel(
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA-CCCC", "CCCC-AAAA"], &["GGGG-TTTT", "TTTT-GGGG"]
    )]
    fn test_successive_assign_calls_use_disjoint_molecule_ids(
        #[case] make_assigner: fn() -> Box<dyn UmiAssigner>,
        #[case] first_umis: &[&str],
        #[case] second_umis: &[&str],
    ) {
        let to_umis = |xs: &[&str]| -> Vec<Umi> { xs.iter().map(|s| (*s).to_string()).collect() };
        let assigner = make_assigner();

        let first = assigner.assign(&to_umis(first_umis)).expect("assign should succeed");
        let second = assigner.assign(&to_umis(second_umis)).expect("assign should succeed");

        let first_ids: AHashSet<u64> = first.iter().filter_map(MoleculeId::id).collect();
        let second_ids: AHashSet<u64> = second.iter().filter_map(MoleculeId::id).collect();

        assert!(!first_ids.is_empty(), "first call assigned no molecule ids");
        assert!(!second_ids.is_empty(), "second call assigned no molecule ids");

        let overlap: Vec<u64> = first_ids.intersection(&second_ids).copied().collect();
        assert!(
            overlap.is_empty(),
            "successive assign() calls reused molecule ids {overlap:?};\n  \
             first  umis={first_umis:?} -> {first:?}\n  \
             second umis={second_umis:?} -> {second:?}"
        );
    }

    /// A pool that mixes dash layouts is assigned one layout at a time, but the parallel
    /// assigners still number its molecules densely: a fresh assigner's first call uses exactly
    /// `0..n`, the next call `n..2n`, and after `reset` numbering starts at 0 again. The pool has
    /// four molecules: `{AC-GT, AC-GA}`, `{ACG-T}`, `{ACGT}` and the non-encodable `{ACGN}`.
    #[rstest]
    #[case::edit(|| Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>)]
    #[case::adjacency(|| Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>)]
    fn test_mixed_layout_ids_are_dense_and_disjoint(
        #[case] make_assigner: fn() -> Box<dyn UmiAssigner>,
    ) {
        let umis: Vec<Umi> =
            ["AC-GT", "ACG-T", "AC-GA", "ACGN", "ACGT"].iter().map(|s| (*s).to_string()).collect();
        let ids_of = |ids: &[MoleculeId]| -> std::collections::BTreeSet<u64> {
            ids.iter().filter_map(MoleculeId::id).collect()
        };
        let assigner = make_assigner();

        let first = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(
            ids_of(&first),
            (0..4).collect::<std::collections::BTreeSet<u64>>(),
            "{first:?}"
        );
        assert_eq!(first[0], first[2], "AC-GT and AC-GA are one edit apart in one layout");

        let second = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(
            ids_of(&second),
            (4..8).collect::<std::collections::BTreeSet<u64>>(),
            "{second:?}"
        );

        assigner.reset();
        let after_reset = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(
            ids_of(&after_reset),
            (0..4).collect::<std::collections::BTreeSet<u64>>(),
            "{after_reset:?}"
        );
    }

    /// Returns true iff two assignment vectors induce the same partition of input
    /// indices (i.e. identical grouping structure), ignoring the concrete
    /// `MoleculeId` labels. Strand-sensitive: reads on opposite strands of the same
    /// molecule are treated as different groups (their `MoleculeId`s differ).
    fn same_partition(a: &[MoleculeId], b: &[MoleculeId]) -> bool {
        a.len() == b.len()
            && (0..a.len()).all(|i| (0..a.len()).all(|j| (a[i] == a[j]) == (b[i] == b[j])))
    }

    /// Returns true iff two assignment vectors induce the same *base-molecule*
    /// partition (ignoring the `/A` `/B` strand suffix). This is what detects
    /// molecule over-splitting: two reads of one molecule on opposite strands share
    /// a base id but not a full `MoleculeId`, so [`same_partition`] alone misses a
    /// split that lands them in different base molecules (GRP3-01).
    fn same_base_partition(a: &[MoleculeId], b: &[MoleculeId]) -> bool {
        let base_same = |xs: &[MoleculeId], i: usize, j: usize| {
            xs[i].base_id_string() == xs[j].base_id_string()
        };
        a.len() == b.len()
            && (0..a.len()).all(|i| (0..a.len()).all(|j| base_same(a, i, j) == base_same(b, i, j)))
    }

    /// Full parallel-vs-sequential equivalence: identical base-molecule partition,
    /// identical strand partition, AND identical ABSOLUTE strand orientation
    /// (`PairedA` vs `PairedB` vs `Single`) at every read position.
    ///
    /// The base-molecule and strand partitions are compared up to molecule-id
    /// relabeling, but the strand is pinned absolutely. `same_partition` alone still
    /// passes under a per-molecule A<->B swap, so an inversion in the root-relative
    /// strand logic (palindrome roots/children especially) would slip through every
    /// caller. Requiring the [`MoleculeId`] enum discriminants to match
    /// position-by-position closes that gap: any caller asserting
    /// `assignments_equivalent(sequential, parallel)` is now asserting the parallel
    /// assigner reproduces the sequential assigner's exact `/A` `/B` labeling, not merely
    /// a partition that agrees up to strand relabeling.
    fn assignments_equivalent(a: &[MoleculeId], b: &[MoleculeId]) -> bool {
        same_base_partition(a, b)
            && same_partition(a, b)
            && a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(left, right)| std::mem::discriminant(left) == std::mem::discriminant(right))
    }

    // ==================== Mixed-case parity (sequential vs parallel) ====================
    //
    // fgbio baseline for the three parity tests below. fgbio's `GroupReadsByUmi` CLI
    // uppercases every UMI before assignment (`canonicalize(rawTag.toUpperCase)`), so at the
    // user-facing level fgbio groups mixed-case input case-insensitively. fgumi folds case
    // inside the assigner instead, producing the SAME grouping as fgbio's CLI — these tests
    // pin the concrete grouping that fgbio's CLI emits, so they are a real fgbio-derived
    // expected output, not just a sequential-vs-parallel cross-check.
    //
    // The expected groupings below were captured by driving fgbio's actual assigner classes
    // (fgbio @ src/main/scala/com/fulcrumgenomics/umi/GroupReadsByUmi.scala) on these exact
    // inputs, uppercased as the CLI does:
    //   * edit  [ACGT, acgt]                        -> 1 molecule {ACGT, acgt}
    //   * adjacency [AAAaAA x2, AAAGAC x2, AAAAAC]  -> {AAAAAA(<-AAAaAA), AAAAAC}, {AAAGAC}
    //   * paired [ACGT-TGCA, acgt-tgca, TGCA-ACGT]  -> one molecule, fwd spellings on strand
    //                                                  A, reverse spelling on strand B
    // On UPPERCASE input case folding is a no-op, so fgumi == fgbio there trivially too. The
    // only place fgumi differs from fgbio is fgbio's raw assigner *classes* (case-sensitive
    // counting/tie-break), which fgbio never reaches with mixed case because its CLI
    // pre-uppercases; fgumi moving the fold into the assigner is the safer, equivalent choice.

    #[test]
    fn test_sequential_and_parallel_adjacency_agree_on_mixed_case() {
        // The sequential and parallel adjacency assigners are documented to produce
        // identical groupings. Counting is case-insensitive in both (BitEnc folds case),
        // so their equal-count tie-break must also be case-insensitive to agree.
        //
        // This is the same topology as `test_parallel_adjacency_deterministic_tiebreak`
        // (AAAAAA & AAAGAC both count=2, AAAAAC count=1 within 1 edit of both), but the
        // first node's reads are spelled "AAAaAA". Raw-string ordering sorts "AAAaAA"
        // AFTER "AAAGAC" ('a' > 'G'), while case-folded ordering sorts "AAAAAA" BEFORE
        // "AAAGAC". A raw tie-break would make AAAGAC the root (capturing AAAAAC); a
        // case-folded tie-break makes AAAAAA the root. The two assigners must agree.
        let umis: Vec<String> = vec!["AAAaAA", "AAAaAA", "AAAGAC", "AAAGAC", "AAAAAC"]
            .into_iter()
            .map(String::from)
            .collect();

        let sequential = crate::umi::AdjacencyUmiAssigner::new(1, 1, 100)
            .assign(&umis)
            .expect("assign should succeed");
        let parallel =
            ParallelAdjacencyAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        assert!(
            same_partition(&sequential, &parallel),
            "sequential and parallel adjacency must group mixed-case UMIs identically;\n  \
             sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );

        // Pin the full fgbio-CLI grouping: {AAAAAA(<-AAAaAA), AAAAAC} and {AAAGAC} separate.
        // The case-folded root (AAAAAA, from "AAAaAA") captures AAAAAC, and AAAGAC stays in
        // its own molecule, in both implementations.
        assert_eq!(sequential[0], sequential[4], "sequential: AAAaAA should capture AAAAAC");
        assert_eq!(parallel[0], parallel[4], "parallel: AAAaAA should capture AAAAAC");
        assert_ne!(sequential[0], sequential[2], "sequential: AAAGAC is a separate molecule");
        assert_ne!(parallel[0], parallel[2], "parallel: AAAGAC is a separate molecule");
    }

    #[test]
    fn test_sequential_and_parallel_edit_agree_on_mixed_case() {
        // The parallel edit assigner uppercases before matching, so "ACGT" and "acgt"
        // are the same molecule. The sequential edit assigner must agree: matching is
        // case-insensitive. Without case folding, "ACGT" and "acgt" differ at all four
        // positions (case-sensitive), so the sequential assigner would split them.
        let umis: Vec<String> = vec!["ACGT", "acgt"].into_iter().map(String::from).collect();

        let sequential = crate::umi::SimpleErrorUmiAssigner::new(1)
            .assign(&umis)
            .expect("assign should succeed");
        let parallel =
            ParallelEditAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        assert!(
            same_partition(&sequential, &parallel),
            "sequential and parallel edit must group mixed-case UMIs identically;\n  \
             sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
        assert_eq!(sequential[0], sequential[1], "ACGT and acgt are the same molecule");
    }

    #[test]
    fn test_sequential_and_parallel_paired_agree_on_mixed_case() {
        // The parallel paired assigner canonicalizes to uppercase, so forward,
        // reversed, and lowercase spellings of the same molecule group together with
        // consistent strand (A/B) assignment. The sequential paired assigner must agree.
        // Without case folding it counts/matches on the raw string, splitting "acgt-tgca"
        // from "ACGT-TGCA".
        //
        // All three spell the same molecule: "ACGT-TGCA" (fwd), "acgt-tgca" (fwd, lower),
        // "TGCA-ACGT" (reverse strand). Expected: indices 0,1 share a strand, index 2 the
        // opposite strand.
        let umis: Vec<String> =
            vec!["ACGT-TGCA", "acgt-tgca", "TGCA-ACGT"].into_iter().map(String::from).collect();

        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        let parallel =
            ParallelPairedAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        assert!(
            same_partition(&sequential, &parallel),
            "sequential and parallel paired must group mixed-case UMIs identically \
             (including strand);\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
        // 0 and 1 (both forward) share a strand; 2 (reverse) is the opposite strand of the
        // SAME molecule. Assert the full expected grouping (not just sequential/parallel
        // parity): all three indices must share one base molecule ID, with index 2 on the
        // opposite A/B strand. `same_partition` alone would still pass if index 2 were
        // assigned to an unrelated molecule, so pin the base-molecule and strand
        // relationships explicitly for both implementations.
        //
        // Pin the ABSOLUTE A/B orientation, not just "same"/"opposite": the canonical form of
        // this molecule is "ACGT-TGCA" (the lexicographically smaller of ACGT-TGCA / TGCA-ACGT,
        // uppercased), so the forward spellings (0, 1) match the canonical and land on strand A
        // while the reverse spelling (2) lands on strand B. A global A/B inversion would still
        // satisfy the same/opposite checks below but would diverge from this fgbio-derived
        // expectation, so assert the concrete PairedA/PairedB variants.
        assert!(
            matches!(sequential[0], MoleculeId::PairedA(_))
                && matches!(sequential[1], MoleculeId::PairedA(_))
                && matches!(sequential[2], MoleculeId::PairedB(_)),
            "sequential: expected fwd,fwd,rev => A,A,B; got {sequential:?}"
        );
        assert!(
            matches!(parallel[0], MoleculeId::PairedA(_))
                && matches!(parallel[1], MoleculeId::PairedA(_))
                && matches!(parallel[2], MoleculeId::PairedB(_)),
            "parallel: expected fwd,fwd,rev => A,A,B; got {parallel:?}"
        );
        assert_eq!(sequential[0], sequential[1], "forward spellings share a strand");
        assert_eq!(parallel[0], parallel[1], "parallel: forward spellings share a strand");
        assert_eq!(
            sequential[0].base_id_string(),
            sequential[2].base_id_string(),
            "sequential: reverse spelling should share the base molecule"
        );
        assert_eq!(
            parallel[0].base_id_string(),
            parallel[2].base_id_string(),
            "parallel: reverse spelling should share the base molecule"
        );
        assert_ne!(sequential[0], sequential[2], "reverse spelling is the opposite strand");
        assert_ne!(parallel[0], parallel[2], "parallel: reverse spelling is the opposite strand");
    }

    // ==================== Cross-assigner parity (sequential vs parallel) ====================
    //
    // Production selects between the sequential and parallel assigners purely on the worker
    // thread count (`create_umi_assigner` in `commands/group.rs`: `use_parallel && threads > 1`
    // picks the parallel struct, otherwise the sequential one). The two MUST induce the same
    // partition of the input UMIs for every strategy, or the same reads group differently
    // depending only on `--threads` -- a silent, user-visible correctness bug.
    //
    // Invalid (non-ACGT-encodable, e.g. `N`-containing) UMIs are the sharp edge. fgbio's
    // assigner returns a `Map[Umi, MoleculeId]` keyed by the UMI string, so *every* UMI it sees
    // gets a molecule: identical strings always share, distinct strings never merge. fgumi
    // mirrors that model: an invalid UMI forms its own molecule keyed by its uppercased string --
    // distinct from every valid molecule and from every other distinct invalid string, with
    // identical invalid strings sharing. The one thing fgumi cannot mirror is fgbio grouping a
    // near (within-threshold) `N`-neighbour -- fgbio treats `N` as a mismatch character, but
    // `BitEnc` cannot represent `N`, so fgumi isolates such a UMI instead. Both fgumi assigners
    // agree on that isolation, which is what this harness pins.
    //
    // These inputs are rare but reachable: fgumi (like fgbio) filters only `N`/`n` UMIs upstream
    // (`validate_umi` -> `discarded_ns_in_umi`), so a UMI with a non-ACGT IUPAC base passes the
    // filter (as it does in fgbio) and reaches `assign()` as non-encodable, as does any UMI handed
    // to the assigners directly. The two implementations must therefore agree on it.
    //
    // `same_partition` compares grouping structure only, ignoring concrete `MoleculeId`
    // labels, so it is robust to the two assigners numbering molecules in different orders.
    #[rstest]
    // --- Edit strategy ---
    #[case::edit_valid_grouping(
        || Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACGT", "ACGT", "ACGA", "TTTT"]
    )]
    #[case::edit_duplicate_invalid(
        || Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "NNN", "NNN"]
    )]
    #[case::edit_distinct_invalid(
        || Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "NNNN", "XXXX"]
    )]
    #[case::edit_invalid_within_threshold(
        || Box::new(SimpleErrorUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelEditAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACGT", "ACGN", "ACGT"]
    )]
    // --- Adjacency strategy ---
    #[case::adjacency_valid_grouping(
        || Box::new(AdjacencyUmiAssigner::new(1, 1, 100)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAAA", "AAAT"]
    )]
    #[case::adjacency_single_invalid(
        || Box::new(AdjacencyUmiAssigner::new(1, 1, 100)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "NNN"]
    )]
    #[case::adjacency_duplicate_invalid_fast_path(
        || Box::new(AdjacencyUmiAssigner::new(1, 1, 100)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "AAAA", "NNN", "NNN"]
    )]
    #[case::adjacency_duplicate_invalid_normal_path(
        || Box::new(AdjacencyUmiAssigner::new(1, 1, 100)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelAdjacencyAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["AAAA", "GGGG", "NNN", "NNN"]
    )]
    // --- Paired strategy ---
    #[case::paired_valid_grouping(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACT-ACT", "ACT-ACT", "ACT-TGA"]
    )]
    #[case::paired_duplicate_invalid(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACT-ACT", "NN-NN", "NN-NN"]
    )]
    // Same-length invalid neighbour: `ACGN-TTTT` is a 1-mismatch neighbour of the valid
    // `ACGT-TTTT` (and, unlike `NN-NN` vs `ACT-ACT` above, the SAME length, so it can string-
    // match). The parallel paired assigner drops it before grouping (not BitEnc-encodable) and
    // gives it its own `Single`; the sequential paired assigner must agree. Before the paired-path
    // GRP-01 fix the sequential assigner counted invalid UMIs into `umi_counts`, so this invalid
    // neighbour string-matched into the valid molecule (index 1 joined index 0) -- diverging from
    // the parallel path depending only on `--threads`. With one valid UMI it exercises the
    // `umi_counts.len() == 1` fast path.
    #[case::paired_invalid_neighbor_fast_path(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACGT-TTTT", "ACGN-TTTT"]
    )]
    // As above but with two distinct valid molecules, exercising the adjacency-graph path
    // (`umi_counts.len() > 1`) rather than the fast path. `ACGN-TTTT` is a 1-mismatch neighbour
    // of `ACGT-TTTT`; it must still be isolated as its own `Single` in both assigners while the
    // two valid UMIs (>1 mismatch apart) stay in separate molecules.
    #[case::paired_invalid_neighbor_graph_path(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACGT-TTTT", "GGGG-TTTT", "ACGN-TTTT"]
    )]
    // Reversed invalid UMIs beside a valid one: `ACGN-TTTT` and `TTTT-ACGN` are reverses of each
    // other and both non-encodable. fgumi keys each distinct invalid UMI by its raw uppercase
    // string (not its canonical form), so the two reverses land in DISTINCT molecules -- matching
    // the sequential assigner and the all-invalid branch. Before the fix the parallel main-path
    // fallback keyed by canonical form, merging the two reverses into one molecule whenever a
    // valid UMI was also present (so the all-invalid fast path was not taken) -- a
    // `--threads`-dependent divergence. A valid `ACGT-ACGT` keeps that main path live.
    #[case::paired_reversed_invalid(
        || Box::new(PairedUmiAssigner::new(1)) as Box<dyn UmiAssigner>,
        || Box::new(ParallelPairedAssigner::new(1, 2)) as Box<dyn UmiAssigner>,
        &["ACGT-ACGT", "ACGN-TTTT", "TTTT-ACGN"]
    )]
    fn test_sequential_and_parallel_assigners_induce_same_partition(
        #[case] make_sequential: fn() -> Box<dyn UmiAssigner>,
        #[case] make_parallel: fn() -> Box<dyn UmiAssigner>,
        #[case] umis: &[&str],
    ) {
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        let sequential = make_sequential().assign(&umis).expect("assign should succeed");
        let parallel = make_parallel().assign(&umis).expect("assign should succeed");

        assert_eq!(sequential.len(), umis.len());
        assert_eq!(parallel.len(), umis.len());
        assert!(
            same_partition(&sequential, &parallel),
            "sequential and parallel assigners must induce the same partition;\n  \
             umis:       {umis:?}\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
    }

    /// GRP3-01: canonicalization is NOT sufficient to capture reverse-orientation
    /// adjacency. A single mismatch can flip which half is lexically smaller, so two
    /// reads of the same molecule land in canonical forms that are far apart FORWARD
    /// but 1 apart REVERSED. "CAAA-GTTT" and "ATTT-CAAA" are the same molecule (the
    /// reverse of "CAAA-GTTT" is "GTTT-CAAA", which is Hamming-1 from "ATTT-CAAA"),
    /// but their canonical forms "CAAA-GTTT" and "ATTT-CAAA" differ at every base
    /// forward. The sequential `PairedUmiAssigner` groups them via its reverse check;
    /// the parallel assigner must too, or it over-splits the molecule.
    #[test]
    fn test_parallel_paired_groups_reverse_orientation_edge() {
        let umis: Vec<String> =
            vec!["CAAA-GTTT", "ATTT-CAAA"].into_iter().map(String::from).collect();

        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        let parallel =
            ParallelPairedAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        // Sanity: the sequential assigner groups them into one molecule.
        assert_eq!(
            sequential[0].base_id_string(),
            sequential[1].base_id_string(),
            "sequential should group the reverse-orientation pair; got {sequential:?}"
        );
        // The parallel assigner must match the sequential base-molecule partition
        // (they are one molecule) AND the strand partition (opposite strands).
        assert!(
            assignments_equivalent(&sequential, &parallel),
            "parallel paired must group the reverse-orientation pair like sequential;\n  \
             sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
    }

    /// `group` sends the paired assigners orientation-prefixed keys: each half carries a
    /// prefix naming whether it came from the genomically earlier (`aa:`) or later (`bb:`)
    /// read, so a molecule's two strands are `aa:X-bb:Y` (R1 earlier) and `bb:Y-aa:X`
    /// (R1 later). The parallel assigner must group these exactly like the sequential one,
    /// including the absolute `/A` (`aa:` first) vs `/B` labels -- whatever order the UMI
    /// bases sort in, and even when both halves are identical so the unprefixed spellings of
    /// the two strands would be the same string.
    #[rstest]
    #[case::identical_halves(&["aa:ACGT-bb:ACGT", "bb:ACGT-aa:ACGT", "aa:ACGT-bb:ACGT"])]
    #[case::halves_sort_descending(&["aa:TTTT-bb:AAAA", "bb:AAAA-aa:TTTT"])]
    #[case::adjacency_chain(&[
        "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC",
        "aa:AAAT-bb:CCCC", "aa:AAAT-bb:CCCC", "aa:AATT-bb:CCCC", "bb:CCCC-aa:AATT",
    ])]
    #[case::invalid_umis(&["aa:ACGT-bb:TTTT", "aa:ACGN-bb:TTTT", "bb:TTTT-aa:ACGN"])]
    #[case::asymmetric_halves(&["aa:AC-bb:GTA", "bb:GTA-aa:AC", "aa:ACG-bb:TA"])]
    #[case::mixed_case(&["aa:acgt-bb:TTTT", "bb:tttt-aa:ACGT"])]
    fn test_parallel_paired_prefixed_keys_match_sequential(#[case] umis: &[&str]) {
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        for threads in [2usize, 4] {
            let parallel = ParallelPairedAssigner::new(1, threads)
                .assign(&umis)
                .expect("assign should succeed");
            assert!(
                assignments_equivalent(&sequential, &parallel),
                "threads={threads}\n  umis:       {umis:?}\n  sequential: {sequential:?}\n  \
                 parallel:   {parallel:?}"
            );
        }
    }

    /// Prefixed pools whose prefixes do NOT rule out reverse matches must still group exactly
    /// like the sequential assigner, which compares the full keys. With one-character prefixes
    /// and two edits, `A:CCCC-B:AAAA` is two mismatches (just the prefixes) from the reverse of
    /// `A:AAAA-B:CCCC`, so the sequential assigner pulls it into that molecule as the other
    /// strand; a forward-only fast path would split it off. A pool mixing prefixed and plain
    /// keys (never produced by `group`) has no common prefix pair and takes the same exact route.
    #[rstest]
    #[case::prefixes_within_threshold(
        2,
        &["A:AAAA-B:CCCC", "A:AAAA-B:CCCC", "A:AAAA-B:CCCC", "A:CCCC-B:AAAA"]
    )]
    #[case::prefixed_and_plain(1, &["aa:ACGT-bb:TTTT", "aa:ACGT-bb:TTTT", "ACGT-TTTT", "TTTT-ACGT"])]
    fn test_parallel_paired_prefixed_full_string_fallback_matches_sequential(
        #[case] edits: u32,
        #[case] umis: &[&str],
    ) {
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();
        let sequential =
            crate::umi::PairedUmiAssigner::new(edits).assign(&umis).expect("assign should succeed");
        let parallel =
            ParallelPairedAssigner::new(edits, 2).assign(&umis).expect("assign should succeed");
        assert!(
            assignments_equivalent(&sequential, &parallel),
            "umis: {umis:?}\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
    }

    /// With orientation-prefixed keys the strand is the read orientation: the key whose
    /// earlier-read (`aa:`) half comes first is `/A`, its other strand `/B`, and both share one
    /// molecule -- also when the two halves are identical.
    #[test]
    fn test_parallel_paired_prefixed_identical_halves_split_strands() {
        let umis: Vec<Umi> = vec!["aa:ACGT-bb:ACGT".to_string(), "bb:ACGT-aa:ACGT".to_string()];
        let ids = ParallelPairedAssigner::new(1, 2).assign(&umis).expect("assign should succeed");
        match (ids[0], ids[1]) {
            (MoleculeId::PairedA(a), MoleculeId::PairedB(b)) => assert_eq!(a, b, "{ids:?}"),
            _ => panic!("expected one molecule with /A then /B, got {ids:?}"),
        }
    }

    /// The prefixes `group` builds for the parallel paired assigner match the sequential one's,
    /// so both assigners see identical keys for the same reads.
    #[rstest]
    #[case(0)]
    #[case(1)]
    #[case(3)]
    fn test_parallel_paired_prefixes_match_sequential(#[case] edits: u32) {
        let parallel = ParallelPairedAssigner::new(edits, 2);
        let sequential = crate::umi::PairedUmiAssigner::new(edits);
        assert_eq!(parallel.lower_read_umi_prefix(), sequential.lower_read_umi_prefix());
        assert_eq!(parallel.higher_read_umi_prefix(), sequential.higher_read_umi_prefix());
    }

    /// A paired UMI's `-` split point is dropped by `BitEnc::from_umi_str`, so two
    /// DISTINCT canonical forms with the same concatenated bases but different split
    /// points encode to the same `BitEnc`. This is only possible with ASYMMETRIC halves
    /// (read-1 UMI length != read-2 UMI length); with symmetric halves the dash sits at a
    /// fixed position, so distinct forms can never share concatenated bases.
    ///
    /// fgbio (`GroupReadsByUmi.PairedUmiAssigner`) and fgumi's sequential
    /// `PairedUmiAssigner` compare the dash-delimited string byte-for-byte (dash-sensitive,
    /// both orientations), so they keep such forms in separate molecules. The parallel
    /// path's `BitEnc`-keyed edge discovery cannot see the dash: an error-neighbour of the
    /// shared encoding bridges the two forms in `BitEnc` space, over-merging (or, via the
    /// `umi_to_idx` collision losing an index, mis-partitioning) versus the sequential
    /// reference -- a `--threads`-dependent divergence.
    ///
    /// Here `AC-GTT` (x4) is a dash-sensitive 1-neighbour of `AC-GTA` but NOT of `ACG-TA`
    /// (their dashes are at different positions -> >=2 mismatches). All three encode with
    /// `AC-GTA` and `ACG-TA` colliding on `ACGTA`. The sequential/fgbio partition is
    /// `{AC-GTT, AC-GTA}` + `{ACG-TA}`; the un-guarded parallel path instead isolates
    /// `AC-GTA` and groups `ACG-TA` with `AC-GTT`. Because the pool has asymmetric halves it
    /// takes the native dash-aware path (`discover_paired_edges_dash_aware`), which compares the
    /// full dash-delimited canonical strings position-for-position, restoring parity without
    /// falling back to the sequential assigner.
    #[test]
    fn test_parallel_paired_mixed_half_length_collision_matches_sequential() {
        let umis: Vec<String> = vec!["AC-GTT", "AC-GTT", "AC-GTT", "AC-GTT", "AC-GTA", "ACG-TA"]
            .into_iter()
            .map(String::from)
            .collect();

        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        let parallel =
            ParallelPairedAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        // Sanity: the sequential (fgbio-faithful) partition keeps `ACG-TA` (index 5)
        // separate from the `AC-GTT`/`AC-GTA` molecule (indices 0-4).
        assert_ne!(
            sequential[4].base_id_string(),
            sequential[5].base_id_string(),
            "sequential should keep the different-split-point form separate; got {sequential:?}"
        );
        assert_eq!(
            sequential[0].base_id_string(),
            sequential[4].base_id_string(),
            "sequential should group AC-GTT with its 1-neighbour AC-GTA; got {sequential:?}"
        );

        // The parallel assigner must induce the same base-molecule partition despite the
        // `BitEnc` collision between `AC-GTA` and `ACG-TA`.
        assert!(
            same_partition(&sequential, &parallel),
            "parallel paired must match the sequential partition on mixed-half-length \
             collisions;\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
    }

    /// Asymmetric halves can diverge WITHOUT a forward-encoding collision. Dropping the
    /// `-` moves the split, so the halves-swapped reverse encoding used by
    /// [`discover_paired_reverse_edges`] no longer corresponds to a dash-sensitive reverse:
    /// it can spuriously fall within threshold of another form's forward encoding, forging a
    /// reverse edge that fgbio and the sequential `PairedUmiAssigner` (both dash-sensitive in
    /// each orientation) never draw.
    ///
    /// At `max_mismatches = 1`, `A-AC` (x2) and `A-CT` are distinct molecules sequentially:
    /// `matches_paired` compares `A-AC`/`A-CT` (2 mismatches) and `AC-A`/`A-CT` (2
    /// mismatches), both above threshold. But their forward encodings `AAC` and `ACT` are
    /// distinct (no collision to catch), while the reverse encoding of `A-AC` is `ACA`, which
    /// is Hamming-1 from `ACT` -> the parallel reverse pass forges an `A-AC`--`A-CT` edge and
    /// over-merges. A collision-only guard misses this; routing every asymmetric-halves pool
    /// through the native dash-aware `discover_paired_edges_dash_aware` (which compares the full
    /// dash-delimited strings position-for-position) covers it.
    #[test]
    fn test_parallel_paired_asymmetric_noncollision_matches_sequential() {
        let umis: Vec<String> =
            vec!["A-AC", "A-AC", "A-CT"].into_iter().map(String::from).collect();

        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        let parallel =
            ParallelPairedAssigner::new(1, 2).assign(&umis).expect("assign should succeed");

        // Sanity: sequentially `A-CT` (index 2) is its own molecule, distinct from the
        // `A-AC` pair (indices 0-1) -- no forward-encoding collision is involved.
        assert_ne!(
            sequential[0].base_id_string(),
            sequential[2].base_id_string(),
            "sequential should keep A-AC and A-CT separate; got {sequential:?}"
        );

        assert!(
            assignments_equivalent(&sequential, &parallel),
            "parallel paired must match sequential on asymmetric-halves pools even without \
             a forward-encoding collision;\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
        );
    }

    /// Native (no-fallback) dash-aware parity on asymmetric-halves pools whose grouping
    /// depends on the DIRECTED, dynamic structure of the sequential adjacency BFS. Each case
    /// pins a distinct way the dash-blind or naively-symmetric parallel path diverged before
    /// #586; the parallel assigner must reproduce the sequential assigner's exact base-molecule
    /// AND strand partition (`assignments_equivalent`) at every thread count.
    ///
    /// - `directional_reverse_edge`: with asymmetric halves `reverse()` moves the dash, so
    ///   `matches_paired` is not symmetric. `matches_paired("TC-TCT", "T-TCTC")` holds but the
    ///   reverse order does not; since `T-TCTC` (count 2) is the parent, no edge is drawn and
    ///   the forms stay separate. A parallel path that drew the reverse edge undirected would
    ///   over-merge them.
    /// - `dynamic_reparent_higher_index`: `C-CG` is within 1 of the higher-count `C-CT`, but
    ///   the sequential BFS reaches `A-GC` first and absorbs `C-CG` through `C-GC` (a node of
    ///   *higher* index than `C-CG`). So the parent is not the lowest-indexed neighbour, and
    ///   `C-CG` lands with `A-GC`'s molecule, not `C-CT`'s. Only a directed BFS over every
    ///   ordered `matches_paired(parent, child)` pair reproduces this.
    #[rstest]
    #[case::directional_reverse_edge(2, &["TC-TCT", "TCTC-T", "TCTC-T"])]
    #[case::dynamic_reparent_higher_index(2, &["CT-C", "C-CT", "CG-C", "C-GC", "GC-A", "GC-A"])]
    fn test_parallel_paired_asymmetric_directed_bfs_matches_sequential(
        #[case] max_mismatches: u32,
        #[case] umis: &[&str],
    ) {
        let umis: Vec<String> = umis.iter().map(|s| String::from(*s)).collect();
        let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches)
            .assign(&umis)
            .expect("assign should succeed");
        for threads in [1usize, 4, 16] {
            let parallel = ParallelPairedAssigner::new(max_mismatches, threads)
                .assign(&umis)
                .expect("assign should succeed");
            assert!(
                assignments_equivalent(&sequential, &parallel),
                "threads={threads}\n  sequential: {sequential:?}\n  parallel:   {parallel:?}"
            );
        }
    }

    /// Parity on an asymmetric-halves pool with **>= 100 unique canonical forms** — past the
    /// sequential assigner's `DEFAULT_INDEX_THRESHOLD` (100), the size at which its adjacency
    /// build would switch from the reverse-aware linear-scan matcher to an N-gram / BK-tree
    /// index. That switch never actually happens for paired UMIs (`NgramIndex::new` /
    /// `BkTree::from_umis` decline the non-`ACGT` `-`, so the sequential paired path always
    /// stays on the reverse-aware linear scan), but pinning parity at this scale guards the
    /// exact-parity contract against a future change that made dash-delimited forms indexable —
    /// which would silently draw forward-only edges and drop the reverse-orientation (GRP3-01)
    /// edges the parallel path keeps. Each molecule is emitted in both orientations so
    /// reverse-orientation edges are present in the pool.
    #[test]
    fn test_parallel_paired_asymmetric_ge_index_threshold_matches_sequential() {
        const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
        // 150 distinct 7-base molecules (positions 0-3 vary over `i`, 4-6 are `A`), split 3/4 so
        // the halves are asymmetric, each emitted `L-R` and `R-L`.
        let mut umis: Vec<String> = Vec::new();
        for i in 0..150u32 {
            let seq: String = (0..7).map(|p| BASES[((i >> (2 * p)) & 0b11) as usize]).collect();
            let (l, r) = seq.split_at(3);
            umis.push(format!("{l}-{r}"));
            umis.push(format!("{r}-{l}"));
        }
        // Precondition: comfortably past the index threshold in unique canonical forms.
        let uniq: std::collections::HashSet<String> =
            umis.iter().map(|u| ParallelPairedAssigner::canonicalize(u)).collect();
        assert!(uniq.len() >= 100, "need >= 100 unique canonical forms, got {}", uniq.len());

        let sequential =
            crate::umi::PairedUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        for threads in [1usize, 4, 16] {
            let parallel = ParallelPairedAssigner::new(1, threads)
                .assign(&umis)
                .expect("assign should succeed");
            assert!(
                assignments_equivalent(&sequential, &parallel),
                "threads={threads}: parallel must match sequential on a >=100-unique \
                 asymmetric-halves pool ({} unique forms)",
                uniq.len()
            );
        }
    }

    /// Assert `actual` matches a hand-derived fgbio oracle.
    ///
    /// `expected[i] = (group, strand)`, where `group` is an arbitrary label shared by
    /// every read fgbio places in one *base* molecule and `strand` is fgbio's absolute
    /// duplex suffix (`'A'` for `/A` / [`MoleculeId::PairedA`], `'B'` for `/B` /
    /// [`MoleculeId::PairedB`]). This checks the base-molecule partition and each read's
    /// absolute strand, but not the concrete numeric molecule id (a relabeling).
    ///
    /// The oracle values are derived by hand from fgbio's `PairedUmiAssigner`
    /// (`GroupReadsByUmi.assignIdsToNodes`): the canonical (lexically-smaller-half-first)
    /// spelling of a cluster's root maps to `/A` and its reverse to `/B`; a descendant
    /// takes `/A` for the orientation closer to the root and `/B` for the other; and
    /// fgbio's `Map` last-write-wins gives the palindrome quirks (a palindrome root
    /// canonical spelling resolves to `/B`, a palindrome descendant to `/A`). Because the
    /// oracle is independent of BOTH fgumi assigners, a shared sequential/parallel defect
    /// cannot satisfy it.
    fn assert_matches_fgbio_oracle(actual: &[MoleculeId], expected: &[(u32, char)]) {
        assert_eq!(
            actual.len(),
            expected.len(),
            "length mismatch: actual={actual:?} expected={expected:?}"
        );
        // Base-molecule partition: reads i and j share a base id IFF the oracle groups match.
        for i in 0..actual.len() {
            for j in 0..actual.len() {
                let actual_same = actual[i].base_id_string() == actual[j].base_id_string();
                let expected_same = expected[i].0 == expected[j].0;
                assert_eq!(
                    actual_same, expected_same,
                    "base-partition mismatch at ({i},{j}); actual={actual:?} expected={expected:?}"
                );
            }
        }
        // Absolute strand per read.
        for (i, (id, &(_, strand))) in actual.iter().zip(expected).enumerate() {
            let actual_strand = match id {
                MoleculeId::PairedA(_) => 'A',
                MoleculeId::PairedB(_) => 'B',
                other => panic!("read {i}: expected a paired strand, got {other:?}"),
            };
            assert_eq!(
                actual_strand, strand,
                "strand mismatch at read {i}; actual={actual:?} expected={expected:?}"
            );
        }
    }

    /// GRP3-01 fgbio oracle: pin the fgbio-derived base-molecule partition AND absolute
    /// `/A` `/B` strand for the reverse-aware paired cases, and assert BOTH the sequential
    /// `PairedUmiAssigner` and the parallel `ParallelPairedAssigner` reproduce it.
    ///
    /// The other reverse-orientation suites compare parallel against the sequential
    /// assigner only, so a defect shared by both would pass. This table's expectations
    /// are hand-derived from fgbio's `PairedUmiAssigner` (see
    /// [`assert_matches_fgbio_oracle`]), giving an oracle independent of either fgumi
    /// implementation. Each case carries its own `max_mismatches` threshold. Covers reverse
    /// edges, palindrome roots, palindrome children, equal-count tie-breaking, the child-count
    /// threshold boundary (inclusion and exclusion) at `max_mismatches = 1`, and a reverse-only
    /// edge at `max_mismatches = 2`, per the grouping path's fgbio-parity requirement.
    #[rstest]
    // Reverse-orientation edge that canonicalization alone misses; equal counts, so the
    // root is the lexically-smaller canonical "ATTT-CAAA" (=> /A) and "CAAA-GTTT" the
    // reversed descendant (=> /B). The tie-break choosing the root is what fixes strand
    // here: rooting on the other member would invert both labels.
    #[case::reverse_edge_equal_count_tiebreak(
        &["CAAA-GTTT", "ATTT-CAAA"],
        &[(0, 'B'), (0, 'A')],
        1,
    )]
    // Palindrome root (halves equal => umi == reverse(umi)): fgbio maps the root canonical
    // spelling then its (identical) reverse, so last-write-wins lands the palindrome root
    // on /B. Its non-palindrome descendant "ACGT-ACGA", reached in the reverse spelling,
    // takes /A.
    #[case::palindrome_root(
        &["ACGT-ACGT", "ACGT-ACGT", "ACGT-ACGA"],
        &[(0, 'B'), (0, 'B'), (0, 'A')],
        1,
    )]
    // Palindrome descendant "AAAA-AAAA" under a non-palindrome root "AAAA-AAAC": fgbio's
    // else-branch maps the palindrome child to /B then its identical reverse to /A, so
    // last-write-wins lands the palindrome child on /A. The reverse spelling of the root
    // ("AAAC-AAAA", index 2) is the strand-/B counterpart, so not every read is /A.
    #[case::palindrome_child(
        &["AAAA-AAAC", "AAAA-AAAC", "AAAC-AAAA", "AAAA-AAAA"],
        &[(0, 'A'), (0, 'A'), (0, 'B'), (0, 'A')],
        1,
    )]
    // Threshold boundary, INCLUDED: descendant count 3 == root_count(5)/2 + 1 == 3, so the
    // "AAAA-CCCG" node joins the "AAAA-CCCC" molecule (one group).
    #[case::threshold_boundary_included(
        &[
            "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC",
            "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG",
        ],
        &[(0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A')],
        1,
    )]
    // Threshold boundary, EXCLUDED: descendant count 4 > root_count(5)/2 + 1 == 3, so the
    // "AAAA-CCCG" node splits off into its own molecule (group 1), each a /A root.
    #[case::threshold_boundary_excluded(
        &[
            "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC",
            "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG",
        ],
        &[(0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (1, 'A'), (1, 'A'), (1, 'A'), (1, 'A')],
        1,
    )]
    // Reverse-only edge that needs BOTH orientation-awareness AND a distance-2 threshold: the
    // two canonical forms "ATTT-CAAA" and "CAAT-GTTT" are 7 mismatches apart forward, so they
    // never draw a forward edge, but reverse("ATTT-CAAA") = "CAAA-ATTT" is exactly 2 mismatches
    // from "CAAT-GTTT" (positions 4 and 6). At max_mismatches = 1 they are separate molecules;
    // at max_mismatches = 2 the reverse edge merges them. Equal counts, so the root is the
    // lexically-smaller canonical "ATTT-CAAA" (=> /A); its reverse-orientation descendant
    // "CAAT-GTTT" is closer to the root's reverse than to the root, so its canonical spelling
    // takes /B. This exercises the k=2 fgbio oracle path, which the other reverse cases (all
    // k=1) leave to sequential-vs-parallel parity only.
    #[case::reverse_only_distance_two(
        &["ATTT-CAAA", "CAAT-GTTT"],
        &[(0, 'A'), (0, 'B')],
        2,
    )]
    fn test_paired_matches_fgbio_oracle(
        #[case] umis: &[&str],
        #[case] expected: &[(u32, char)],
        #[case] max_mismatches: u32,
    ) {
        let umis: Vec<Umi> = umis.iter().map(|s| (*s).to_string()).collect();

        // Both the sequential assigner AND the parallel assigner (at multiple thread
        // counts) must reproduce the independent fgbio oracle at the case's threshold.
        let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches)
            .assign(&umis)
            .expect("assign should succeed");
        assert_matches_fgbio_oracle(&sequential, expected);
        for threads in [1usize, 4, 16] {
            let parallel = ParallelPairedAssigner::new(max_mismatches, threads)
                .assign(&umis)
                .expect("assign should succeed");
            assert_matches_fgbio_oracle(&parallel, expected);
        }
    }

    #[test]
    fn test_parallel_adjacency_empty() {
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        let umis: Vec<String> = vec![];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert!(assignments.is_empty());
    }

    #[test]
    fn test_parallel_adjacency_single() {
        let assigner = ParallelAdjacencyAssigner::new(1, 2);
        let umis: Vec<String> = vec!["ACGT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(assignments.len(), 1);
    }

    // ==================== Paired Assigner Tests ====================

    #[test]
    fn test_parallel_paired_basic() {
        let assigner = ParallelPairedAssigner::new(1, 2);
        let umis: Vec<String> = vec![
            "AAAA-CCCC".to_string(), // Top strand
            "CCCC-AAAA".to_string(), // Bottom strand (same molecule!)
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Both should be same base molecule but different strands
        match (&assignments[0], &assignments[1]) {
            (MoleculeId::PairedA(a), MoleculeId::PairedB(b))
            | (MoleculeId::PairedB(a), MoleculeId::PairedA(b)) => assert_eq!(a, b),
            _ => unreachable!("Expected PairedA and PairedB, got {assignments:?}"),
        }
    }

    #[test]
    fn test_parallel_paired_with_errors() {
        let assigner = ParallelPairedAssigner::new(1, 2);
        let umis: Vec<String> = vec![
            "AAAA-CCCC".to_string(),
            "AAAA-CCCC".to_string(),
            "AAAT-CCCC".to_string(), // 1 error in first half
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // All should be same molecule (error corrected)
        let base_id = match &assignments[0] {
            MoleculeId::PairedA(id) | MoleculeId::PairedB(id) => *id,
            _ => unreachable!("Expected paired ID"),
        };

        for assignment in &assignments {
            match assignment {
                MoleculeId::PairedA(id) | MoleculeId::PairedB(id) => {
                    assert_eq!(*id, base_id);
                }
                _ => unreachable!("Expected paired ID"),
            }
        }
    }

    #[test]
    fn test_parallel_paired_canonicalization() {
        // Test that canonicalization works correctly
        assert_eq!(
            ParallelPairedAssigner::canonicalize("AAAA-CCCC"),
            "AAAA-CCCC" // Already canonical (A < C)
        );
        assert_eq!(
            ParallelPairedAssigner::canonicalize("CCCC-AAAA"),
            "AAAA-CCCC" // Reversed to canonical
        );
        assert_eq!(
            ParallelPairedAssigner::canonicalize("TTTT-AAAA"),
            "AAAA-TTTT" // Reversed to canonical (A < T)
        );
    }

    #[test]
    fn test_parallel_paired_canonicalization_mixed_case() {
        // Test that mixed-case input is handled correctly (uppercased before canonicalization)
        // This is a regression test for a bug where mixed-case wasn't uppercased before reversing
        assert_eq!(ParallelPairedAssigner::canonicalize("aaaa-cccc"), "AAAA-CCCC");
        assert_eq!(ParallelPairedAssigner::canonicalize("cccc-aaaa"), "AAAA-CCCC");
        assert_eq!(ParallelPairedAssigner::canonicalize("Tttt-Aaaa"), "AAAA-TTTT");
        // Mixed case should produce same result as uppercase
        assert_eq!(
            ParallelPairedAssigner::canonicalize("aaaa-CCCC"),
            ParallelPairedAssigner::canonicalize("AAAA-cccc")
        );
    }

    // ==================== Equivalence Verification ====================

    #[test]
    fn test_edit_equivalence_with_sequential() {
        // This test verifies parallel Edit produces same groupings as expected
        let parallel = ParallelEditAssigner::new(1, 4);

        let umis: Vec<String> = vec!["AAAAAA", "AAAAAT", "AAAATT", "TTTTTT", "TTTTTA", "GGGGGG"]
            .into_iter()
            .map(String::from)
            .collect();

        let parallel_result = parallel.assign(&umis).expect("assign should succeed");

        // Verify expected groupings
        // AAAAAA-AAAAAT-AAAATT form a chain
        assert_eq!(parallel_result[0], parallel_result[1]);
        assert_eq!(parallel_result[1], parallel_result[2]);
        // TTTTTT-TTTTTA form a chain
        assert_eq!(parallel_result[3], parallel_result[4]);
        // GGGGGG is isolated
        assert_ne!(parallel_result[5], parallel_result[0]);
        assert_ne!(parallel_result[5], parallel_result[3]);
        // The two chains are separate
        assert_ne!(parallel_result[0], parallel_result[3]);
    }

    /// Helper to check if two assignment vectors produce the same groupings.
    /// Molecule IDs may differ, but the grouping structure must match.
    fn assert_same_groupings(a: &[MoleculeId], b: &[MoleculeId]) {
        assert_eq!(a.len(), b.len());

        // Build equivalence classes for both
        let mut a_groups: AHashMap<MoleculeId, Vec<usize>> = AHashMap::new();
        let mut b_groups: AHashMap<MoleculeId, Vec<usize>> = AHashMap::new();

        for (i, (ma, mb)) in a.iter().zip(b.iter()).enumerate() {
            a_groups.entry(*ma).or_default().push(i);
            b_groups.entry(*mb).or_default().push(i);
        }

        // Sort and compare
        let mut a_sorted: Vec<Vec<usize>> = a_groups.into_values().collect();
        let mut b_sorted: Vec<Vec<usize>> = b_groups.into_values().collect();

        for v in &mut a_sorted {
            v.sort_unstable();
        }
        for v in &mut b_sorted {
            v.sort_unstable();
        }
        a_sorted.sort();
        b_sorted.sort();

        assert_eq!(a_sorted, b_sorted, "Groupings do not match");
    }

    #[test]
    fn test_parallel_edit_vs_parallel_edit_deterministic() {
        // Run the same assignment twice to verify determinism
        let umis: Vec<String> = vec![
            "AAAAAA", "AAAAAT", "AAAATT", "TTTTTT", "TTTTTA", "GGGGGG", "CCCCCC", "CCCCCG",
            "CCCCGG",
        ]
        .into_iter()
        .map(String::from)
        .collect();

        let assigner1 = ParallelEditAssigner::new(1, 4);
        let assigner2 = ParallelEditAssigner::new(1, 4);

        let result1 = assigner1.assign(&umis).expect("assign should succeed");
        let result2 = assigner2.assign(&umis).expect("assign should succeed");

        assert_same_groupings(&result1, &result2);
    }

    #[test]
    fn test_parallel_adjacency_vs_parallel_adjacency_deterministic() {
        // Run the same assignment twice to verify determinism
        let mut umis: Vec<String> = Vec::new();
        umis.extend(std::iter::repeat_n("AAAAAA".to_string(), 10));
        umis.extend(std::iter::repeat_n("AAAAAT".to_string(), 3));
        umis.extend(std::iter::repeat_n("TTTTTT".to_string(), 8));
        umis.extend(std::iter::repeat_n("TTTTTA".to_string(), 2));

        let assigner1 = ParallelAdjacencyAssigner::new(1, 4);
        let assigner2 = ParallelAdjacencyAssigner::new(1, 4);

        let result1 = assigner1.assign(&umis).expect("assign should succeed");
        let result2 = assigner2.assign(&umis).expect("assign should succeed");

        assert_same_groupings(&result1, &result2);
    }

    /// GRP3-T2: parallel-vs-sequential PAIRED parity property test.
    ///
    /// Builds a pool of paired UMIs from a handful of random molecules, emitting each
    /// molecule in both orientations (`L-R` and `R-L`) and occasionally mutating a
    /// single base — the exact shape that produces reverse-orientation adjacency
    /// edges (GRP3-01). The parallel `ParallelPairedAssigner` must produce a grouping
    /// equivalent to the sequential `PairedUmiAssigner` (identical base-molecule AND
    /// strand partition) at every thread count, which also pins thread-determinism
    /// (threads 1 ≡ 4 ≡ 16).
    mod paired_parity_proptest {
        use super::*;
        use proptest::prelude::*;

        const BASES: [char; 4] = ['A', 'C', 'G', 'T'];

        /// Build the UMI pool from random molecules and per-read (molecule, orientation,
        /// optional single-base mutation) descriptors.
        fn build_pool(
            molecules: &[(Vec<u8>, Vec<u8>)],
            reads: &[(usize, bool, Option<usize>)],
        ) -> Vec<String> {
            let half = |v: &[u8]| -> String { v.iter().map(|&b| BASES[b as usize]).collect() };
            let mols: Vec<(String, String)> =
                molecules.iter().map(|(l, r)| (half(l), half(r))).collect();
            reads
                .iter()
                .map(|&(mi, reversed, mutate)| {
                    let (l, r) = &mols[mi % mols.len()];
                    let mut chars: Vec<char> = if reversed {
                        format!("{r}-{l}").chars().collect()
                    } else {
                        format!("{l}-{r}").chars().collect()
                    };
                    if let Some(pos) = mutate {
                        // Map a base index 0..8 to a string index, skipping the dash at 4.
                        let idx = if pos < 4 { pos } else { pos + 1 };
                        if let Some(cur) = chars.get(idx).copied()
                            && cur != '-'
                        {
                            let ci = BASES.iter().position(|&c| c == cur).unwrap_or(0);
                            chars[idx] = BASES[(ci + 1) % 4];
                        }
                    }
                    chars.into_iter().collect()
                })
                .collect()
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            #[test]
            fn prop_parallel_paired_matches_sequential(
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 4), prop::collection::vec(0u8..4, 4)),
                    1..=5,
                ),
                reads in prop::collection::vec(
                    (0usize..5, any::<bool>(), prop::option::of(0usize..8)),
                    1..=24,
                ),
                // Exercise the k=2 reverse-edge path (`generate_neighbors_k`, k>1) too,
                // not just the k=1 fast path. These pools stay well under the sequential
                // assigner's index threshold, so the sequential also uses its matcher
                // (reverse-aware) path and remains the correct oracle at k=2.
                max_mismatches in 1u32..=2,
            ) {
                let umis = build_pool(&molecules, &reads);
                let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches).assign(&umis).expect("assign should succeed");
                for threads in [1usize, 4, 16] {
                    let parallel = ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&sequential, &parallel),
                        "max_mismatches={max_mismatches} threads={threads}\n  umis={umis:?}\n  \
                         seq={sequential:?}\n  par={parallel:?}"
                    );
                    // Same thread count, run twice: the two runs build independent
                    // edge-set `AHashMap`s/`AHashSet`s (seeded per process at runtime), so
                    // this is the direct probe for the adjacency-order nondeterminism the
                    // adjacency-bucket sort in `ParallelPairedAssigner::assign` guards
                    // against: without that sort, a threshold-boundary assignment could
                    // differ between these two runs.
                    let parallel_again =
                        ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&parallel, &parallel_again),
                        "same-thread nondeterminism: max_mismatches={max_mismatches} \
                         threads={threads}\n  umis={umis:?}\n  run1={parallel:?}\n  \
                         run2={parallel_again:?}"
                    );
                }
            }
        }

        /// Add `group`'s orientation prefixes to each key of an unprefixed pool. `r1_earlier[i]`
        /// says whether key `i`'s first half came from the genomically earlier read; it is
        /// drawn independently of the spelling so both strands of a molecule, identical halves,
        /// and swapped-UMI molecules all occur. Prefix length is `max_mismatches + 1`, as
        /// `group` builds it.
        fn prefix_pool(umis: &[String], r1_earlier: &[bool], max_mismatches: u32) -> Vec<String> {
            let len = max_mismatches as usize + 1;
            let (lower, higher) = ("a".repeat(len), "b".repeat(len));
            umis.iter()
                .enumerate()
                .map(|(i, umi)| {
                    let (first, second) = umi.split_once('-').expect("paired UMI");
                    let (p1, p2) = if r1_earlier[i % r1_earlier.len()] {
                        (&lower, &higher)
                    } else {
                        (&higher, &lower)
                    };
                    format!("{p1}:{first}-{p2}:{second}")
                })
                .collect()
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            /// Parallel-vs-sequential PAIRED parity on the orientation-prefixed keys `group`
            /// actually sends: same base molecules, same strand partition, and the same
            /// absolute `/A` `/B` label on every read, at every thread count.
            #[test]
            fn prop_parallel_paired_prefixed_matches_sequential(
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 4), prop::collection::vec(0u8..4, 4)),
                    1..=5,
                ),
                reads in prop::collection::vec(
                    (0usize..5, any::<bool>(), prop::option::of(0usize..8)),
                    1..=24,
                ),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 1u32..=2,
            ) {
                let umis = prefix_pool(&build_pool(&molecules, &reads), &r1_earlier, max_mismatches);
                let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches).assign(&umis).expect("assign should succeed");
                for threads in [1usize, 4, 16] {
                    let parallel = ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&sequential, &parallel),
                        "prefixed: max_mismatches={max_mismatches} threads={threads}\n  \
                         umis={umis:?}\n  seq={sequential:?}\n  par={parallel:?}"
                    );
                }
            }
        }

        /// Build an ASYMMETRIC-halves pool: every UMI shares one total base length (so the
        /// sequential assigner's uniform-length guard admits the pool) but the split point
        /// varies per molecule, so `L-R` spellings collide under the dash-blind `BitEnc`
        /// encoding (`AC-GTA` / `ACG-TA`) -- the exact shape #586 is about. This drives the
        /// native dash-aware branch (`discover_paired_edges_dash_aware`) rather than the
        /// `BitEnc` fast path.
        ///
        /// `total_bases` fixes the shared base length; each molecule contributes its bases
        /// (normalized to that length) and a split fraction mapped into `1..total_bases`.
        fn build_pool_asymmetric(
            total_bases: usize,
            molecules: &[(Vec<u8>, u8)],
            reads: &[(usize, bool, Option<usize>)],
        ) -> Vec<String> {
            let mols: Vec<(String, String)> = molecules
                .iter()
                .map(|(bases, split)| {
                    let seq: String =
                        (0..total_bases).map(|i| BASES[bases[i % bases.len()] as usize]).collect();
                    // Split point in 1..total_bases keeps both halves non-empty; varying it
                    // across molecules is what makes the pool asymmetric.
                    let s = 1 + (*split as usize % (total_bases - 1));
                    (seq[..s].to_string(), seq[s..].to_string())
                })
                .collect();
            reads
                .iter()
                .map(|&(mi, reversed, mutate)| {
                    let (l, r) = &mols[mi % mols.len()];
                    let mut chars: Vec<char> = if reversed {
                        format!("{r}-{l}").chars().collect()
                    } else {
                        format!("{l}-{r}").chars().collect()
                    };
                    if let Some(ord) = mutate {
                        // Mutate the `ord`-th base (skipping the dash), keeping total length.
                        let base_positions: Vec<usize> =
                            (0..chars.len()).filter(|&i| chars[i] != '-').collect();
                        let idx = base_positions[ord % base_positions.len()];
                        let cur = chars[idx];
                        let ci = BASES.iter().position(|&c| c == cur).unwrap_or(0);
                        chars[idx] = BASES[(ci + 1) % 4];
                    }
                    chars.into_iter().collect()
                })
                .collect()
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            /// GRP3-#586: parallel-vs-sequential PAIRED parity on ASYMMETRIC-halves pools.
            ///
            /// The pool shares one total base length but mixes split points, so the dash-blind
            /// `BitEnc` encoding collides distinct canonical forms and its halves-swapped
            /// reverse can forge spurious edges. The native dash-aware branch must reproduce
            /// the sequential `PairedUmiAssigner`'s exact base-molecule AND strand partition at
            /// every thread count, with no fallback to the sequential assigner, and pin
            /// thread-determinism (1 ≡ 4 ≡ 16).
            #[test]
            fn prop_parallel_paired_asymmetric_matches_sequential(
                total_bases in 3usize..=8,
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 1..=8), 0u8..=255),
                    1..=5,
                ),
                reads in prop::collection::vec(
                    (0usize..5, any::<bool>(), prop::option::of(0usize..8)),
                    1..=24,
                ),
                max_mismatches in 1u32..=2,
            ) {
                let umis = build_pool_asymmetric(total_bases, &molecules, &reads);
                let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches).assign(&umis).expect("assign should succeed");
                for threads in [1usize, 4, 16] {
                    let parallel = ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&sequential, &parallel),
                        "asymmetric: max_mismatches={max_mismatches} threads={threads}\n  \
                         umis={umis:?}\n  seq={sequential:?}\n  par={parallel:?}"
                    );
                    let parallel_again =
                        ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&parallel, &parallel_again),
                        "asymmetric same-thread nondeterminism: max_mismatches={max_mismatches} \
                         threads={threads}\n  umis={umis:?}\n  run1={parallel:?}\n  \
                         run2={parallel_again:?}"
                    );
                }
            }
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            /// As `prop_parallel_paired_prefixed_matches_sequential`, on ASYMMETRIC-halves pools
            /// (the dash-aware branch), with exact `/A` `/B` labels.
            #[test]
            fn prop_parallel_paired_prefixed_asymmetric_matches_sequential(
                total_bases in 3usize..=8,
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 1..=8), 0u8..=255),
                    1..=5,
                ),
                reads in prop::collection::vec(
                    (0usize..5, any::<bool>(), prop::option::of(0usize..8)),
                    1..=24,
                ),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 1u32..=2,
            ) {
                let pool = build_pool_asymmetric(total_bases, &molecules, &reads);
                let umis = prefix_pool(&pool, &r1_earlier, max_mismatches);
                let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches).assign(&umis).expect("assign should succeed");
                for threads in [1usize, 4, 16] {
                    let parallel = ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&sequential, &parallel),
                        "prefixed asymmetric: max_mismatches={max_mismatches} threads={threads}\n  \
                         umis={umis:?}\n  seq={sequential:?}\n  par={parallel:?}"
                    );
                }
            }
        }

        /// Build a pool of SYMMETRIC paired UMIs whose halves are `half_len` bases each, so the
        /// pair does not fit in one 2-bit `BitEnc` (over 32 bases) once `half_len` exceeds 16.
        /// Each half cycles its molecule's random bases; a read may change one base.
        fn build_pool_long(
            half_len: usize,
            molecules: &[(Vec<u8>, Vec<u8>)],
            reads: &[(usize, bool, Option<usize>)],
        ) -> Vec<String> {
            let half = |v: &[u8]| -> String {
                (0..half_len).map(|i| BASES[v[i % v.len()] as usize]).collect()
            };
            let mols: Vec<(String, String)> =
                molecules.iter().map(|(l, r)| (half(l), half(r))).collect();
            reads
                .iter()
                .map(|&(mi, reversed, mutate)| {
                    let (l, r) = &mols[mi % mols.len()];
                    let mut chars: Vec<char> = if reversed {
                        format!("{r}-{l}").chars().collect()
                    } else {
                        format!("{l}-{r}").chars().collect()
                    };
                    if let Some(ord) = mutate {
                        // Mutate the `ord`-th base, skipping the dash.
                        let base = ord % (2 * half_len);
                        let idx = if base < half_len { base } else { base + 1 };
                        let ci = BASES.iter().position(|&c| c == chars[idx]).unwrap_or(0);
                        chars[idx] = BASES[(ci + 1) % 4];
                    }
                    chars.into_iter().collect()
                })
                .collect()
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(100))]
            /// Parallel-vs-sequential PAIRED parity on paired UMIs longer than 32 bases in total
            /// (each half at most 32), plain and with `group`'s orientation prefixes: these keys
            /// do not fit in one `BitEnc`, so the parallel assigner must still group them, with
            /// strands, exactly as the sequential assigner does rather than isolate them.
            #[test]
            fn prop_parallel_paired_long_matches_sequential(
                half_len in 17usize..=32,
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 1..=8), prop::collection::vec(0u8..4, 1..=8)),
                    1..=5,
                ),
                reads in prop::collection::vec(
                    (0usize..5, any::<bool>(), prop::option::of(0usize..64)),
                    1..=24,
                ),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 1u32..=2,
                prefixed in any::<bool>(),
            ) {
                let pool = build_pool_long(half_len, &molecules, &reads);
                let umis =
                    if prefixed { prefix_pool(&pool, &r1_earlier, max_mismatches) } else { pool };
                let sequential = crate::umi::PairedUmiAssigner::new(max_mismatches).assign(&umis).expect("assign should succeed");
                for threads in [1usize, 4] {
                    let parallel = ParallelPairedAssigner::new(max_mismatches, threads).assign(&umis).expect("assign should succeed");
                    prop_assert!(
                        assignments_equivalent(&sequential, &parallel),
                        "long: max_mismatches={max_mismatches} threads={threads}\n  \
                         umis={umis:?}\n  seq={sequential:?}\n  par={parallel:?}"
                    );
                }
            }
        }
    }

    // ==================== Dashed UMIs: grouping within dash layouts (#1034) ====================
    //
    // Edit and adjacency compare a non-paired UMI only with UMIs that have the same dash layout:
    // the same dash-delimited segment lengths, empty segments counted (fgbio #1185's rule, its
    // `split("-", -1)`). Bases are never compared across a segment boundary. The encodable UMIs
    // at one position must all have the same number of bases, or assignment fails (`Multiple
    // UMI lengths`). The oracle below splits a pool by segment lengths and runs a naive port of fgbio's
    // edit or adjacency assigner on each part; every edit/adjacency assigner, sequential and
    // parallel, must agree with it.
    mod dash_parity {
        use super::*;
        use proptest::collection::vec;
        use proptest::option;
        use proptest::prelude::*;
        use proptest::sample::{Index, select};
        use std::collections::{BTreeMap, BTreeSet};

        use crate::umi::Strategy as UmiStrategy;

        /// Groups of input indices that share a molecule, each sorted, groups sorted.
        fn partition(ids: &[MoleculeId]) -> Vec<Vec<usize>> {
            let mut groups: Vec<Vec<usize>> = Vec::new();
            for (i, id) in ids.iter().enumerate() {
                match groups.iter_mut().find(|group| ids[group[0]] == *id) {
                    Some(group) => group.push(i),
                    None => groups.push(vec![i]),
                }
            }
            groups.sort();
            groups
        }

        /// Whether fgumi groups this (upper-cased) UMI, rather than giving it its own molecule.
        /// Written independently of production code: bases and dashes only, at most 32 bases,
        /// at most 64 characters.
        fn encodable(upper: &str) -> bool {
            upper.len() <= 64 && BitEnc::from_umi_str(upper).is_some()
        }

        /// Union-find root of `i`, compressing the path.
        fn find(root: &mut [usize], i: usize) -> usize {
            if root[i] == i {
                i
            } else {
                let r = find(root, root[i]);
                root[i] = r;
                r
            }
        }

        fn string_hamming(a: &str, b: &str) -> usize {
            a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count()
        }

        /// A naive port of fgbio's edit (or, with `adjacency`, adjacency) assigner over UMIs that
        /// share one dash layout: one label per element of `umis`, equal labels meaning one
        /// molecule.
        fn naive_fgbio(umis: &[&str], k: usize, adjacency: bool) -> Vec<usize> {
            let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
            for &umi in umis {
                *counts.entry(umi).or_default() += 1;
            }
            let distinct: Vec<&str> = counts.keys().copied().collect();
            let mut label: BTreeMap<&str, usize> = BTreeMap::new();
            if adjacency {
                let mut order = distinct.clone();
                order.sort_by(|a, b| counts[b].cmp(&counts[a]).then_with(|| a.cmp(b)));
                let mut next = 0;
                for &root in &order {
                    if label.contains_key(root) {
                        continue;
                    }
                    label.insert(root, next);
                    let mut queue = std::collections::VecDeque::from([root]);
                    while let Some(parent) = queue.pop_front() {
                        let max_child = counts[parent] / 2 + 1;
                        for &child in &order {
                            if !label.contains_key(child)
                                && counts[child] <= max_child
                                && string_hamming(parent, child) <= k
                            {
                                label.insert(child, next);
                                queue.push_back(child);
                            }
                        }
                    }
                    next += 1;
                }
            } else {
                let mut root: Vec<usize> = (0..distinct.len()).collect();
                for i in 0..distinct.len() {
                    for j in (i + 1)..distinct.len() {
                        if string_hamming(distinct[i], distinct[j]) <= k {
                            let (ri, rj) = (find(&mut root, i), find(&mut root, j));
                            root[ri] = rj;
                        }
                    }
                }
                for (i, &umi) in distinct.iter().enumerate() {
                    label.insert(umi, find(&mut root, i));
                }
            }
            umis.iter().map(|umi| label[umi]).collect()
        }

        /// The expected grouping: an error if the encodable UMIs have more than one base count;
        /// otherwise the UMIs are split by their dash-delimited segment lengths (empty segments
        /// counted, as fgbio's `split("-", -1)`), and each part is grouped by a naive port of
        /// fgbio's edit or adjacency assigner. A non-encodable UMI gets a group per distinct
        /// string.
        fn partitioned_groups(
            umis: &[String],
            k: u32,
            adjacency: bool,
        ) -> std::result::Result<Vec<Vec<usize>>, String> {
            let upper: Vec<String> = umis.iter().map(|umi| umi.to_uppercase()).collect();
            let base_counts: BTreeSet<usize> = upper
                .iter()
                .filter(|umi| encodable(umi))
                .map(|umi| umi.bytes().filter(|&b| b != b'-').count())
                .collect();
            if base_counts.len() > 1 {
                let listed: Vec<String> = base_counts.iter().map(ToString::to_string).collect();
                return Err(format!("Multiple UMI lengths: {}", listed.join(", ")));
            }

            let mut ids = vec![MoleculeId::None; upper.len()];
            let mut buckets: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
            let mut fresh: BTreeMap<&str, u64> = BTreeMap::new();
            for (i, umi) in upper.iter().enumerate() {
                if encodable(umi) {
                    buckets.entry(umi.split('-').map(str::len).collect()).or_default().push(i);
                } else {
                    let n = fresh.len() as u64;
                    let n = *fresh.entry(umi.as_str()).or_insert(n);
                    ids[i] = MoleculeId::Single((1 << 62) + n);
                }
            }
            for (bucket_no, indices) in buckets.values().enumerate() {
                let strings: Vec<&str> = indices.iter().map(|&i| upper[i].as_str()).collect();
                let labels = naive_fgbio(&strings, k as usize, adjacency);
                for (&i, label) in indices.iter().zip(labels) {
                    ids[i] = MoleculeId::Single(((bucket_no as u64) << 32) + label as u64);
                }
            }
            Ok(partition(&ids))
        }

        fn expected_edit(umis: &[String], k: u32) -> std::result::Result<Vec<Vec<usize>>, String> {
            partitioned_groups(umis, k, false)
        }

        fn expected_adjacency(
            umis: &[String],
            k: u32,
        ) -> std::result::Result<Vec<Vec<usize>>, String> {
            partitioned_groups(umis, k, true)
        }

        /// Spell a UMI from its bases and its dash slots: a `-` goes before base slot `p` for
        /// each `p` in `dashes`, and `p == bases.len()` is a trailing dash.
        fn spell(bases: &[char], dashes: &[usize]) -> String {
            let mut umi = String::new();
            for slot in 0..=bases.len() {
                for _ in dashes.iter().filter(|&&p| p == slot) {
                    umi.push('-');
                }
                if let Some(&base) = bases.get(slot) {
                    umi.push(base);
                }
            }
            umi
        }

        /// Pools that share one base count and use one to three dash layouts, so grouping (not
        /// the length error) is what is compared: 3..=6 bases over `{A, C}`, 0..=2 dashes per
        /// layout, 2..=12 distinct (bases, layout) UMIs each repeated 1..=3 times (so the
        /// adjacency count gate both admits and rejects), shuffled. One time in ten a UMI gains
        /// or loses a base (the length error), one time in ten a base becomes `N` (a
        /// non-encodable UMI). k is 0..=2.
        fn dashed_pool() -> impl Strategy<Value = (Vec<String>, u32)> {
            (3usize..=6, 2usize..=12)
                .prop_flat_map(|(bases, n)| {
                    (
                        vec(vec(0..=bases, 0..=2), 1..=3),
                        vec((vec(select(vec!['A', 'C']), bases), any::<Index>(), 1usize..=3), n),
                        option::weighted(0.1, (0..n, any::<bool>())),
                        option::weighted(0.1, 0..n),
                        0u32..=2,
                    )
                })
                .prop_flat_map(|(layouts, distinct, resize, invalid, k)| {
                    let mut spelled: Vec<(String, usize)> = distinct
                        .iter()
                        .map(|(bases, which, copies)| {
                            let layout: &Vec<usize> = which.get(&layouts);
                            (spell(bases, layout), *copies)
                        })
                        .collect();
                    let first_base =
                        |umi: &str| umi.find(|c: char| c != '-').expect("at least 3 bases");
                    if let Some((i, longer)) = resize {
                        if longer {
                            spelled[i].0.push('A');
                        } else {
                            let at = first_base(&spelled[i].0);
                            spelled[i].0.remove(at);
                        }
                    }
                    if let Some(i) = invalid {
                        let at = first_base(&spelled[i].0);
                        spelled[i].0.replace_range(at..=at, "N");
                    }
                    let umis: Vec<String> = spelled
                        .iter()
                        .flat_map(|(umi, copies)| std::iter::repeat_n(umi.clone(), *copies))
                        .collect();
                    (Just(umis).prop_shuffle(), Just(k))
                })
        }

        /// Both group identically, or the assigner fails with exactly the oracle's error: the
        /// oracle's `Multiple UMI lengths: ...` followed by the `--min-umi-length` hint, so a
        /// length list that merely starts with the oracle's (e.g. `3, 4, 5` for `3, 4`) fails.
        fn agrees(
            got: anyhow::Result<Vec<MoleculeId>>,
            expected: &std::result::Result<Vec<Vec<usize>>, String>,
        ) -> bool {
            match (got, expected) {
                (Ok(ids), Ok(groups)) => partition(&ids) == *groups,
                (Err(err), Err(message)) => {
                    format!("{err:#}")
                        == format!("{message} {}", fgumi_umi::assigner::MIN_UMI_LENGTH_HINT)
                }
                _ => false,
            }
        }

        /// A UMI of four bases and 61 dashes: 65 bytes, too long for a `DashLayout`, so every
        /// edit/adjacency assigner treats it as non-encodable (its own molecule).
        const LONG_DASHED: &str =
            "ACGT-------------------------------------------------------------";

        /// `LONG_DASHED` with its last base changed: one base from it, in the same dash layout.
        const LONG_DASHED_ONE_OFF: &str =
            "ACGA-------------------------------------------------------------";

        type Expected = std::result::Result<Vec<Vec<usize>>, &'static str>;

        fn assert_groups(got: anyhow::Result<Vec<MoleculeId>>, expected: Expected) {
            match expected {
                Ok(groups) => assert_eq!(partition(&got.expect("assign")), groups),
                Err(prefix) => {
                    let message = format!("{:#}", got.expect_err("mixed lengths must error"));
                    assert!(message.starts_with(prefix), "got: {message}");
                }
            }
        }

        /// The parallel edit or adjacency assigner with `edits` on four threads.
        fn parallel_assigner(strategy: UmiStrategy, edits: u32) -> Box<dyn UmiAssigner> {
            match strategy {
                UmiStrategy::Edit => Box::new(ParallelEditAssigner::new(edits, 4)),
                UmiStrategy::Adjacency => Box::new(ParallelAdjacencyAssigner::new(edits, 4)),
                UmiStrategy::Identity | UmiStrategy::Paired => {
                    unreachable!("edit and adjacency only")
                }
            }
        }

        /// UMIs are grouped only within one dash layout (see the module comment). Every UMI here
        /// appears once, except in `mixed_case`, whose case-folded counts (2 and 1) still pass
        /// the adjacency count gate (1 <= 2/2 + 1), so both strategies give the same grouping.
        #[rstest]
        #[case::dash_swap_k1(&["ACGT-ACGT", "ACGTA-CGT"], 1, Ok(vec![vec![0], vec![1]]))]
        #[case::three_layouts_k1(&["AC-GA", "AC-GT", "ACG-T"], 1, Ok(vec![vec![0, 1], vec![2]]))]
        #[case::bases_close_string_far(&["A-AAAA", "AA-AAC"], 1, Ok(vec![vec![0], vec![1]]))]
        #[case::string_close_across_layouts_k2(
            &["A-ACAA", "ACAC-A"],
            2,
            Ok(vec![vec![0], vec![1]])
        )]
        #[case::trailing_dash_vs_inner(&["ACGT-A", "ACGTA-"], 1, Ok(vec![vec![0], vec![1]]))]
        #[case::same_bases_different_layouts(
            &["AC-GT", "ACG-T", "ACGT"],
            1,
            Ok(vec![vec![0], vec![1], vec![2]])
        )]
        #[case::edits0_dash_position_splits(&["AC-GT", "ACG-T"], 0, Ok(vec![vec![0], vec![1]]))]
        #[case::base_count_equal_layout_differs(
            &["ACGTACGT-A", "ACGTACGTA"],
            1,
            Ok(vec![vec![0], vec![1]])
        )]
        #[case::two_layouts_each_grouped(
            &["AAAA-A", "AAAA-C", "AAAAA", "AAAAC"],
            1,
            Ok(vec![vec![0, 1], vec![2, 3]])
        )]
        #[case::empty_segments_count(
            &["ACGT-", "-ACGT", "ACGT"],
            1,
            Ok(vec![vec![0], vec![1], vec![2]])
        )]
        #[case::mostly_dashes(&["-A--", "-C--", "A---"], 1, Ok(vec![vec![0, 1], vec![2]]))]
        // Case is folded before comparing: `acgt-a` and `ACGT-A` are one UMI, `ACGT-C` is one
        // base from it in the same layout (the gate admits a count of 1 under a count of 2), and
        // `acgta-` is in another layout.
        #[case::mixed_case(
            &["acgt-a", "ACGT-A", "ACGT-C", "acgta-"],
            1,
            Ok(vec![vec![0, 1, 2], vec![3]])
        )]
        // fgumi treats a UMI over 64 characters as non-encodable (its own molecule).
        #[case::over_64_bytes_is_own_molecule(
            &[LONG_DASHED, "ACGT"],
            1,
            Ok(vec![vec![0], vec![1]])
        )]
        // Over 64 characters, two UMIs one base apart in one layout are still not corrected.
        #[case::over_64_bytes_not_corrected(
            &[LONG_DASHED, LONG_DASHED_ONE_OFF],
            1,
            Ok(vec![vec![0], vec![1]])
        )]
        // Non-encodable UMIs (over 64 characters; an N) beside a pool that mixes dash layouts
        // each get their own molecule; the encodable ones group within their layouts.
        #[case::mixed_layouts_with_invalid(
            &["ACGT-A", "ACGT-C", "ACGTA-", LONG_DASHED, "ACGN-A"],
            1,
            Ok(vec![vec![0, 1], vec![2], vec![3], vec![4]])
        )]
        #[case::base_count_differs(
            &["ACGT-A", "ACGTAA"],
            1,
            Err("Multiple UMI lengths: 5, 6 (use --min-umi-length")
        )]
        #[case::zero_and_one_base(
            &["----", "---A"],
            1,
            Err("Multiple UMI lengths: 0, 1 (use --min-umi-length")
        )]
        #[case::extra_dash_later(
            &["AC-GT", "A--GT"],
            1,
            Err("Multiple UMI lengths: 3, 4 (use --min-umi-length")
        )]
        fn test_parallel_groups_within_dash_layouts(
            #[case] umis: &[&str],
            #[case] edits: u32,
            #[case] expected: Expected,
            #[values(UmiStrategy::Edit, UmiStrategy::Adjacency)] strategy: UmiStrategy,
        ) {
            let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
            assert_groups(parallel_assigner(strategy, edits).assign(&umis), expected);
        }

        /// The adjacency count gate applies within a dash layout: a child joins when its count
        /// is at most its parent's count / 2 + 1, and never across layouts.
        #[rstest]
        // 2 <= 2 / 2 + 1: the gate admits.
        #[case::gate_admits_within_layout(
            &["ACGT-A", "ACGT-A", "ACGT-C"],
            1,
            Ok(vec![vec![0, 1, 2]])
        )]
        // 3 > 3 / 2 + 1: the gate rejects, so equal-count neighbours stay apart.
        #[case::gate_rejects_within_layout(
            &["ACGT-A", "ACGT-A", "ACGT-A", "ACGT-C", "ACGT-C", "ACGT-C"],
            1,
            Ok(vec![vec![0, 1, 2], vec![3, 4, 5]])
        )]
        // `ACGTA-` is two characters from `ACGT-A` as written, but in another layout.
        #[case::no_capture_across_layouts_k2(
            &["ACGT-A", "ACGT-A", "ACGT-A", "ACGT-A", "ACGTA-"],
            2,
            Ok(vec![vec![0, 1, 2, 3], vec![4]])
        )]
        fn test_parallel_adjacency_count_gate_within_dash_layouts(
            #[case] umis: &[&str],
            #[case] edits: u32,
            #[case] expected: Expected,
        ) {
            let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
            assert_groups(ParallelAdjacencyAssigner::new(edits, 4).assign(&umis), expected);
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(500))]
            #[test]
            fn prop_assigners_group_within_dash_layouts((umis, k) in dashed_pool()) {
                let edit = expected_edit(&umis, k);
                let got = SimpleErrorUmiAssigner::new(k).assign(&umis);
                prop_assert!(agrees(got, &edit), "sequential edit k={k} umis={umis:?} expected={edit:?}");
                let adjacency = expected_adjacency(&umis, k);
                for threshold in [fgumi_umi::IndexThreshold::Never, fgumi_umi::IndexThreshold::Always] {
                    let got = AdjacencyUmiAssigner::new(k, 1, threshold).assign(&umis);
                    prop_assert!(
                        agrees(got, &adjacency),
                        "sequential adjacency {threshold:?} k={k} umis={umis:?} expected={adjacency:?}"
                    );
                }
                for threads in [1usize, 4] {
                    for run in 0..2 {
                        let got = ParallelEditAssigner::new(k, threads).assign(&umis);
                        prop_assert!(
                            agrees(got, &edit),
                            "parallel edit threads={threads} run={run} k={k} umis={umis:?} expected={edit:?}"
                        );
                        let got = ParallelAdjacencyAssigner::new(k, threads).assign(&umis);
                        prop_assert!(
                            agrees(got, &adjacency),
                            "parallel adjacency threads={threads} run={run} k={k} umis={umis:?} \
                             expected={adjacency:?}"
                        );
                    }
                }
            }
        }
    }
}

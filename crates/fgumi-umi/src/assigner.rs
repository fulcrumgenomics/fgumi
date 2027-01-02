// Copyright (c) 2025, Fulcrum Genomics LLC
// All rights reserved.

//! # UMI Assignment Strategies
//!
//! This module provides algorithms for grouping sequencing reads by their Unique Molecular
//! Identifiers (UMIs). UMIs are short random sequences added during library preparation to
//! tag individual DNA/RNA molecules, enabling accurate removal of PCR duplicates and
//! quantification of original molecules.
//!
//! ## Overview
//!
//! UMI assignment is the process of determining which reads originate from the same source
//! molecule by comparing their UMI sequences. This is complicated by sequencing errors in
//! the UMIs themselves, which can cause reads from the same molecule to appear to have
//! different UMIs. The strategies in this module balance error correction against
//! over-correction (incorrectly merging distinct molecules).
//!
//! ## Algorithms
//!
//! Four complementary strategies are provided, each with different error tolerance and
//! computational characteristics:
//!
//! ### Identity Strategy
//!
//! Groups only reads with identical UMI sequences (case-insensitive). This is the fastest
//! strategy but provides no error correction. Each unique UMI sequence receives a distinct
//! molecule ID.
//!
//! **Algorithm**: Direct hash-based grouping after uppercasing.
//!
//! **Complexity**: O(n) time, O(u) space where n = read count, u = unique UMI count.
//!
//! **When to use**: High-quality UMIs (Q30+), maximum specificity required, or as a
//! baseline for comparison.
//!
//! ### Edit Distance Strategy
//!
//! Groups UMIs that are within a specified Hamming distance (mismatches). Uses iterative
//! clustering where UMIs matching any member of a group are added to that group. This can
//! lead to transitive clustering: if UMI A matches B and B matches C, all three are grouped
//! even if A and C differ by more than the threshold.
//!
//! **Algorithm**:
//! 1. For each UMI, find all existing groups containing at least one UMI within threshold
//! 2. If no matches, create a new group
//! 3. If one match, add UMI to that group
//! 4. If multiple matches, merge all matching groups
//!
//! **Complexity**: O(n * u * m) worst case, where m = UMI length.
//!
//! **When to use**: Moderate error rates, smaller datasets, or when transitive clustering
//! is acceptable.
//!
//! ### Adjacency Strategy
//!
//! Implements the directed adjacency graph method from Smith et al. (2017). This method
//! prevents over-correction by using a count gradient: a UMI can only be "captured" by
//! another UMI if (a) they are within edit distance and (b) the child UMI has count
//! at most `parent_count / 2 + 1` (integer division). This keeps UMIs with
//! similar high counts apart, though the `+ 1` lets near-equal low counts merge
//! (e.g. 2 and 2, or 4 and 3).
//!
//! The count rule is fgbio's (`GroupReadsByUmi`), not UMI-tools'. UMI-tools links a
//! child only when `parent_count >= 2 * child_count - 1`, i.e. `child_count <=
//! (parent_count + 1) / 2`; the two agree for odd parent counts, and for even ones
//! fgumi and fgbio admit a child one count larger (2 and 2, or 4 and 3, merge here but
//! not in UMI-tools).
//!
//! **Algorithm**:
//! 1. Count UMIs and sort by decreasing abundance
//! 2. Build directed graph where edges represent "captures":
//!    - Process UMIs in order of abundance (most abundant first)
//!    - Each unassigned UMI becomes a root node
//!    - Search remaining unassigned UMIs for potential children
//!    - Add directed edge if distance <= threshold AND `child_count` <= `parent_count/2` + 1
//!    - Recursively process children as potential parents
//! 3. Assign same molecule ID to each root and all its descendants
//!
//! **Mathematical basis**: The count gradient condition approximates a 2:1 evidence ratio.
//! If a true UMI appears 100 times and an error appears 45 times, they will merge (45 <= 51).
//! But if both appear 50 times, they stay separate, preventing false merges of distinct
//! molecules that happen to have similar UMIs.
//!
//! **Complexity**: O(u^2 * m) worst case, O(u log u + u * k * m) typical case where
//! k << u is the average number of candidates within count threshold.
//!
//! **When to use**: High-depth sequencing (>10x per molecule), moderate to high error
//! rates, or when conservative grouping is critical (e.g., variant calling).
//!
//! ### Paired Strategy
//!
//! Extends the adjacency method for paired UMIs in duplex sequencing. Paired UMIs have
//! the form "AAAA-CCCC" where the two parts come from opposite ends of the original
//! molecule. Critically, reads from opposite strands have reversed UMI pairs: "AAAA-CCCC"
//! and "CCCC-AAAA" represent the same molecule.
//!
//! **Algorithm**:
//! 1. Canonicalize UMIs (use lexically lower of A-B and B-A) for counting
//! 2. Build adjacency graph on canonical forms (as in Adjacency strategy)
//! 3. For each root and its descendants:
//!    - Compare each UMI to root to determine strand assignment
//!    - If closer to root, assign /A suffix; if closer to reverse, assign /B suffix
//! 4. Map both orientations to appropriate strand-specific molecule IDs
//!
//! **Matching**: When checking if UMIs are adjacent, considers both A-B and B-A forms
//! (up to 2x edits allowed across the pair).
//!
//! **Complexity**: Similar to Adjacency, with 2x cost for reverse comparisons.
//!
//! **When to use**: Duplex sequencing libraries where both strands are sequenced
//! independently, enabling strand-aware consensus calling and error correction.
//!
//! ## Algorithm References
//!
//! The Adjacency and Paired strategies implement the directed adjacency graph method
//! described in:
//!
//! - Smith, T., Heger, A., & Sudbery, I. (2017). "UMI-tools: modeling sequencing errors
//!   in Unique Molecular Identifiers to improve quantification accuracy."
//!   *Genome Research*, 27(3), 491-499.
//!   DOI: [10.1101/gr.209601.116](https://doi.org/10.1101/gr.209601.116)
//!
//! The count gradient approach is key to preventing over-correction while still
//! allowing error correction. fgumi uses fgbio's form of it (`child_count <=
//! parent_count / 2 + 1`), which is slightly looser than the paper's and UMI-tools'
//! `parent_count >= 2 * child_count - 1` at even parent counts (see the Adjacency
//! Strategy section above).
//!
//! ## Usage Examples
//!
//! ### Basic Usage - Identity Strategy
//!
//! ```
//! use fgumi_umi::assigner::{Strategy, UmiAssigner};
//!
//! let strategy = Strategy::Identity;
//! let assigner = strategy.new_assigner(0); // No mismatches allowed
//!
//! let umis = vec![
//!     "ACGT".to_string(),
//!     "ACGT".to_string(),  // Same as first
//!     "ACTT".to_string(),  // Different - will not group with first
//! ];
//!
//! let assignments = assigner.assign(&umis)?;
//! // Returns a HashMap mapping each input UMI to its molecule ID
//! // Two ACGT UMIs map to one ID, one ACTT UMI maps to a different ID
//! use std::collections::HashSet;
//! let unique_ids: HashSet<_> = assignments.iter().collect();
//! assert_eq!(unique_ids.len(), 2); // Two unique molecule IDs
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! ### Error-Tolerant Assignment - Adjacency Strategy
//!
//! ```
//! use fgumi_umi::assigner::{Strategy, UmiAssigner};
//!
//! let strategy = Strategy::Adjacency;
//! let assigner = strategy.new_assigner(1); // Allow 1 mismatch
//!
//! let umis = vec![
//!     "ACGT".to_string(),
//!     "ACGT".to_string(),
//!     "ACGT".to_string(),
//!     "ACTT".to_string(),  // 1 mismatch from ACGT, low abundance
//! ];
//!
//! let assignments = assigner.assign(&umis)?;
//! // ACGT appears 3 times, ACTT appears 1 time
//! // Since 1 <= 3/2 + 1 = 2 (integer division), ACTT will be captured by ACGT
//! // All reads get the same molecule ID
//! assert!(assignments.iter().all(|id| *id == assignments[0]));
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! ### Paired UMI Assignment - Duplex Sequencing
//!
//! ```
//! use fgumi_umi::assigner::{Strategy, UmiAssigner, TOP_STRAND_DUPLEX, BOTTOM_STRAND_DUPLEX};
//!
//! let strategy = Strategy::Paired;
//! let assigner = strategy.new_assigner(1); // Allow 1 mismatch per UMI half
//!
//! let umis = vec![
//!     "AAAA-CCCC".to_string(),  // Top strand read
//!     "CCCC-AAAA".to_string(),  // Bottom strand read (same molecule!)
//! ];
//!
//! let assignments = assigner.assign(&umis)?;
//! // Both UMIs get same base molecule ID but different suffixes:
//! // "AAAA-CCCC" -> "0/A"
//! // "CCCC-AAAA" -> "0/B"
//! // This enables separate consensus calling per strand before duplex consensus
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! ## Performance Characteristics
//!
//! | Strategy   | Time Complexity      | Space | Best For                    |
//! |------------|---------------------|-------|------------------------------|
//! | Identity   | O(n)                | O(u)  | Q30+ UMIs, maximum speed     |
//! | Edit       | O(n * u * m) worst  | O(u)  | Small datasets, simple logic |
//! | Adjacency  | O(u^2 * m) worst    | O(u)  | High depth, conservative     |
//! |            | O(u log u) typical  |       | grouping                     |
//! | Paired     | O(u^2 * m) worst    | O(u)  | Duplex sequencing           |
//!
//! Where: n = total reads, u = unique UMIs, m = UMI length
//!
//! **Neighbour-hash**: on large position groups, the sequential Edit and Adjacency
//! assigners can instead enumerate the `N(m, k)` sequences within `k` mismatches of each UMI and
//! look each one up, in O(u * N(m, k)) time, when `--index-threshold` is numeric and a cost
//! gate says it is cheaper (see `NeighbourHash::chooses`): at one mismatch only in place of
//! the N-gram index, once the index's expected candidates per UMI outweigh the
//! enumeration or once the discovery is large enough to run on an attached pool; at two or
//! more, for Edit once `N(m, k)` is a small enough fraction of `u`, and for Adjacency once
//! its count-gated scan would visit enough more pairs than neighbour-hash makes probes; for
//! both, only while the pool is not so dense that its edges swamp the enumeration (the
//! density guard). A discovery large enough to run on an attached pool of `T` threads checks
//! those k>=2 terms with the enumeration's side divided by `min(T, C, 16) / 2`, where `C`
//! is the number of UMIs per discovery chunk (at least two for this override)
//! (`DiscoveryRouting::pooled_multi_prefers_neighbour_hash`). It yields the same molecule ids
//! as the other paths. The Paired assigner enumerates too, when its keys make the reverse-aware
//! match a Hamming relation on their bases (see "Neighbour-hash discovery" on
//! [`PairedUmiAssigner`]).
//!
//! **Multi-threading**: edge discovery is single-threaded unless a shared [`AssignerPool`] is
//! attached (see "Parallel discovery" on [`Strategy::new_assigner_with_pool`]).
//!
//! ## Choosing a Strategy
//!
//! - **Use Identity** if: UMI quality is very high (Q35+), you want maximum speed, or
//!   you need to exactly match reference implementations.
//!
//! - **Use Edit** if: You have moderate error rates and transitive clustering is
//!   acceptable for your application. Small position groups use the incremental
//!   set-merge. A large group, under a numeric `--index-threshold` (the default),
//!   finds its neighbours by neighbour-hash -- enumerating every sequence within
//!   `--edits` of each UMI and looking it up -- once that enumeration costs less
//!   than the alternative: at one mismatch only where the index below would run,
//!   and at two or more in place of the set-merge. Otherwise, at one mismatch (`--edits 1`),
//!   once a position reaches `--index-threshold` distinct UMIs -- a numeric
//!   threshold being floored at [`EDIT_INDEX_THRESHOLD`], edit's own measured
//!   crossover -- candidate neighbours come from an N-gram index rather than from
//!   the set-merge, so large position groups no longer cost quadratic time. Other
//!   `--edits` values never index, whatever the threshold: the crossover was
//!   measured at one mismatch, and past it the index's partitions get too short
//!   to be selective while single linkage collapses the group, which makes the
//!   scan cheaper rather than dearer. An explicit `--index-threshold always` or
//!   `never` turns neighbour-hash off, so the index or the set-merge is used as
//!   stated.
//!
//! - **Use Adjacency** if: You have high sequencing depth (10-100x+ per molecule),
//!   need conservative error correction, or are doing variant calling where
//!   over-correction could introduce false negatives.
//!
//! - **Use Paired** if: You are processing duplex sequencing data where both strands
//!   are tagged with dual UMIs and you need strand-aware consensus calling.

use ahash::AHashMap;
use anyhow::{Result, bail, ensure};
use std::any::Any;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::MoleculeId;
use crate::dash_layout::{DashLayout, encode_single_umi, has_uniform_dash_layout};
use fgumi_dna::BitEnc;

use crate::index_threshold::{DEFAULT_INDEX_THRESHOLD, IndexThreshold};
#[cfg(test)]
use crate::neighbour_hash::index_build_probe;
use crate::neighbour_hash::{
    NeighbourIndex, discover_cross_edges, discover_cross_edges_chunked, discover_edges,
    discover_edges_chunked, neighbour_count,
};
use crate::pool::{AssignerPool, NeighbourRetention};
use rayon::iter::Either;

/// Minimum distinct UMIs before the `Edit` strategy builds its N-gram index.
///
/// Higher than [`DEFAULT_INDEX_THRESHOLD`] because edit's crossover is further
/// out. Measured on a c8g.4xlarge over the `umi_assigner_threshold` sweep, index
/// vs. scan at one mismatch:
///
/// | distinct UMIs | indexed | scan | |
/// |---|---|---|---|
/// | 118 | 104.9 us | 98.5 us | index **loses** 6.5% |
/// | 213 | 203.7 us | 275.8 us | index wins 26% |
/// | 898 | 1.08 ms | 3.63 ms | 3.4x |
/// | 3,493 | 7.08 ms | 78.5 ms | 11x |
/// | 12,967 | 61.6 ms | 961 ms | 15.6x |
///
/// So the crossover sits between 118 and 213; 200 clears the losing band while
/// giving up none of the wins. Adjacency and paired keep
/// [`DEFAULT_INDEX_THRESHOLD`] -- their crossovers were not re-measured here.
///
/// One shape defeats the index: if a UMI half has much lower entropy than the
/// whole (a constant anchor or linker, say), every UMI lands in one partition
/// bucket and each lookup degenerates to a full scan *plus* the per-query
/// bookkeeping. Measured at 4,000 distinct 16-base UMIs with only 8 distinct
/// first halves, indexing is ~1.7x slower than scanning, and ~6x slower with a
/// constant first half. Raising `--index-threshold` above the largest position
/// restores the scan for such designs.
pub const EDIT_INDEX_THRESHOLD: usize = 200;

/// Distinct-UMI count at which the `Edit` strategy stops merging and simply
/// counts, deferring the choice of algorithm until the position is fully read.
///
/// The deferred choice is between resuming the merge, the N-gram index and
/// neighbour-hash. Deliberately far below [`EDIT_INDEX_THRESHOLD`]: the point of
/// stopping early is that whichever way the count lands, little work is in flight.
/// When neither the index nor neighbour-hash is chosen, the merge resumes from here
/// and nothing is repeated; when one is, the only cost is having merged this many
/// UMIs the slow way -- a couple of
/// thousand comparisons against a job orders of magnitude larger.
///
/// Stopping *at* the crossover instead would be far worse: merging 200 UMIs is
/// most of the work for a position holding 213, so it would be paid twice.
const MERGE_DEFER_POINT: usize = 64;

/// The k=1 constant of the neighbour-hash cost gate (see [`NeighbourHash::chooses`]): at one
/// mismatch neighbour-hash replaces only the N-gram index, and is chosen when
/// `N * 4^(L/2) < NH_K1_INDEX_COST * 2 * U`, where `N = neighbour_count(L, 1)`, `U` is the
/// distinct UMI count and `2 * U / 4^(L/2)` the index's modelled candidates per query (two
/// partitions of `L / 2` bases). Shared by `Edit` and `Adjacency`.
///
/// Fitted on EC2 c6a.8xlarge `umi_assigner_threshold` runs 1 and 2 (2026-11-30), with the
/// measured times corrected for the neighbour-hash table's load penalty that
/// `neighbour_hash::build_index` now removes (those runs predate that fix; run 3 confirmed
/// it, taking forced neighbour-hash at 7/8-load sizes from 1.11-1.49x the index to
/// 0.85-1.13x): the corrected crossovers are below 210 distinct at L6/L8/L9, ~1,200 (edit)
/// to ~1,500 (adjacency) at L10, ~4,500 (edit) to ~6,500 (adjacency) at L12, and above 58k at
/// L16. 8 puts every one of them below the threshold with 25% to 2x margin; 16 sat on edit's
/// break-even and chose neighbour-hash early for adjacency (L12 / 5,439 distinct, 7.8%
/// slower). Thresholds (distinct UMIs): L6 72 (so the index floor decides), L8 384, L9 432,
/// L10 1,920, L12 9,216, L16 196,608. It forgoes 9 to 12% wins at L8 / 213 and edit L10 /
/// 1,816. Re-checked on EC2 c6a.8xlarge and c7g.8xlarge on 2026-12-02: the default lost >5%
/// only at ~210 distinct (under 26 us) and on three large rows by 5-8% (edit L20 and L24 at
/// ~935k distinct on c6a, 183-190 ms; edit L16 at 58k on c7g, 11 ms), which `--threads > 1`
/// sends to pooled neighbour-hash anyway.
pub(crate) const NH_K1_INDEX_COST: u128 = 8;

/// The `Edit` strategy's k=2 neighbour-hash cost, as `(numerator, denominator)`: chosen when
/// `N < (num / den) * U` (with the density guard, [`NH_DENSITY_GUARD`] and
/// [`NH_EDGE_COST`]), compared as `N * den < num * U` so the boundary is exact. The quadratic
/// competitor is the set-merge.
///
/// Fitted on EC2 c6a.8xlarge runs 1 and 2 (2026-11-30): the measured k=2 crossovers are
/// ~900 distinct at L12 (`N / U` ~ 0.7) and ~450 at L8 (~0.6), so `2 * N < U` (L12 1,260,
/// L8 552) leaves 1.2 to 1.4x margin. It forgoes 11 to 18% wins at L12 / 925 to 1,133.
pub(crate) const EDIT_NH_K2_COST: (u128, u128) = (1, 2);

/// The `Edit` strategy's neighbour-hash cost at three or more mismatches, as
/// `(numerator, denominator)`: `N < U`, the k>=3 counterpart of [`EDIT_NH_K2_COST`].
///
/// Fitted on EC2 c6a.8xlarge runs 1 and 2 (2026-11-30): the L12 k=3 crossover is ~4,300
/// distinct (`N / U` ~ 1.5), so `N < U` (L12 6,570) leaves 1.5x margin; it rests on five
/// winning rows of that one shape (0.43 to 0.82x the set-merge at 7,268 to 57,880 distinct).
/// k=4 is unmeasured; the density guard keeps L12 k=4 off neighbour-hash.
pub(crate) const EDIT_NH_K3_COST: (u128, u128) = (1, 1);

/// The probe term of the k>=2 density guard: neighbour-hash is chosen only when
/// `N^2 * (4^L + NH_EDGE_COST * U) < NH_DENSITY_GUARD * 4^(2L)` (with the left side divided by
/// the pool's modelled speedup when the discovery runs on a pool, [`NhSpeedup::pooled`]), i.e.
/// its `N` probes per UMI
/// plus its edges per UMI (`U * N / 4^L`, weighted by [`NH_EDGE_COST`]) stay below the
/// set-merge's ~`NH_DENSITY_GUARD * 4^L / N` compares per UMI once the pool percolates and
/// each insert stops at its first match. As `U` shrinks it reduces to `N^2 < 3 * 4^L`.
///
/// Calibrated on EC2 c6a.8xlarge runs 1 and 2 (2026-11-30): edit L12 k=3 at 57,880 distinct
/// (`N^2 / 4^L` = 2.57, ~23 edges per UMI) still ran neighbour-hash at 0.82x the set-merge,
/// and at the same edges per UMI L8 k=2 (5,148 distinct) agreed at 0.80x. That L8 row
/// calibrates this guard only: [`NH_EDGE_COST`] is set to keep clear of the losing L8 k=2 row
/// at 3,493 distinct without relying on the load fix, so the gate forgoes it.
pub(crate) const NH_DENSITY_GUARD: u128 = 3;

/// The edge term of the k>=2 density guard (see [`NH_DENSITY_GUARD`]): the cost of one
/// materialised edge, in probes. Neighbour-hash materialises every edge; the set-merge does
/// not, so on a dense pool its cost per UMI grows with `U` (edit L8 k=2: 3.4 us per UMI at
/// 898 distinct, 10.3 at 38,134) while the set-merge's stays flat.
///
/// Calibrated on EC2 c6a.8xlarge runs 1 and 2 (2026-11-30): the physical ratio is ~5 to 15;
/// 32 is the smallest power of two that keeps neighbour-hash off every measured losing row
/// without relying on the load fix (16 lets in edit L8 k=2 / 3,493 distinct). Windows it
/// leaves (distinct UMIs, with the cost term): L8 k=2 553 to 3,237; L12 k=3 6,571 to 87,048;
/// L12 k=2 1,261 to 65,961,675 (effectively unbounded); never L8 k=3, L10 k=3, L6 k=2 or L7
/// k=2 (`N^2 >= 3 * 4^L`, or at L7 k=2 a guard edge of 58 below the cost edge of 420).
pub(crate) const NH_EDGE_COST: u128 = 32;

/// The `Adjacency` strategy's k>=2 neighbour-hash cost, in scan pairs per probe: chosen when
/// `ADJ_NH_PAIR_COST * N * U < P` (with the density guard, [`NH_DENSITY_GUARD`] and
/// [`NH_EDGE_COST`]), where `P` is [`scan_pairs_from_index`], the `(parent, candidate)` pairs the
/// count-gated scan visits, and `U * N` the probes neighbour-hash makes. Unlike `U`, `P`
/// follows the count distribution: from ~0.02 `N * U` on a pool with few low-count UMIs to
/// ~58 on a large singleton-heavy one.
///
/// Fitted on the adjacency k=2 rows of EC2 c6a.8xlarge `umi_assigner_threshold` runs 1 to 3
/// (2026-11-30 to 12-01; `run1/results/crossover.txt`, `run2-sweep/results/table.txt`,
/// `run3/results/table.txt`), with `P` from the bench's `FGUMI_BENCH_PAIRS` mode. The L12
/// k=2 rows where neighbour-hash lost by more than 8% all have `P / (N * U)` at most 4.33
/// (standard pool, 5,439 distinct, 1.36x the scan); the wins the gate must take have at
/// least 5.79 (standard 7,268 distinct, 0.72x; singleton-heavy 5,540, 0.65x; the run 2 deep
/// pool at 8,361 to 11,185, 0.47 to 0.57x). 5 sits between; no power of two does. It admits
/// the run 2 deep row at 4,101 distinct (5.29, 1.07x, within noise). The density guard keeps
/// L8 k=2 off above 3,237 distinct, where every losing L8 row has a high `P / (N * U)` (6.0
/// to 22.3, up to 3.0x the scan) because neighbour-hash's cost per probe grows with its edges
/// there; it forgoes the one winning L8 row (38,134 distinct, 0.83x). k=3 adjacency is
/// unmeasured. The paired strategy has its own cost, [`PAIRED_NH_PAIR_COST`].
pub(crate) const ADJ_NH_PAIR_COST: u128 = 5;

/// The paired strategy's neighbour-hash cost, in scan pairs per probe: chosen when
/// `PAIRED_NH_PAIR_COST * passes * N * U < P`, with no density guard, where `P` is
/// [`scan_pairs_from_index`] for the reverse-aware scan and `passes` 1, or 2 when the reverse
/// encodings are probed too.
///
/// Fitted on EC2 c6a.8xlarge and c7g.8xlarge on 2026-12-02, from the paired
/// `sequential_nh_always` / `sequential_nh_never` ratio against `P / (passes * N * U)`: the
/// rows separate at 1. Every row above 1.0 ran neighbour-hash at 0.97x (c6a) / 1.04x (c7g) the
/// scan at 1.06 and 0.12-0.84x above 1.30; every row below 1.0 was 1.18-9.17x slower. The
/// adjacency cost of 5 ([`ADJ_NH_PAIR_COST`]) forwent the 0.38-0.84x rows at 1.74-4.41: the
/// paired scan makes up to two string compares per pair, not one `BitEnc` compare.
pub(crate) const PAIRED_NH_PAIR_COST: u128 = 1;

/// The k>=2 cost term of [`NeighbourHash::chooses`], specific to the strategy's quadratic
/// competitor. The density guard ([`NH_DENSITY_GUARD`], [`NH_EDGE_COST`]) applies to both.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MultiMismatchCost {
    /// `Edit`'s set-merge: neighbour-hash when `N * den < num * U` ([`EDIT_NH_K2_COST`],
    /// [`EDIT_NH_K3_COST`]).
    Edit { num: u128, den: u128 },
    /// `Adjacency`'s count-gated scan visiting this many pairs ([`scan_pairs_from_index`]):
    /// neighbour-hash when `ADJ_NH_PAIR_COST * N * U < pairs` ([`ADJ_NH_PAIR_COST`]).
    ScanPairs(u128),
}

impl MultiMismatchCost {
    /// `Edit`'s cost from an `(numerator, denominator)` constant.
    const fn edit((num, den): (u128, u128)) -> Self {
        Self::Edit { num, den }
    }
}

/// The count-gated scan's lookup table over counts sorted descending: one `(count, first
/// index)` entry per distinct count, in order.
fn count_index(counts_desc: impl IntoIterator<Item = usize>) -> Vec<(usize, usize)> {
    let mut index: Vec<(usize, usize)> = Vec::new();
    for (idx, count) in counts_desc.into_iter().enumerate() {
        if index.last().is_none_or(|&(last, _)| last != count) {
            index.push((count, idx));
        }
    }
    index
}

/// The most reads a UMI may have to be an error of one with `parent` reads: the count test of
/// the adjacency and paired strategies.
#[must_use]
pub fn max_child_count(parent: usize) -> usize {
    parent / 2 + 1
}

/// Where the count-gated scan starts for a parent whose children may have at most
/// `max_child_count` reads: the first index (of `len` nodes, counts descending) whose count
/// is at most `max_child_count`, or `len` when there is none.
fn scan_start(count_index: &[(usize, usize)], len: usize, max_child_count: usize) -> usize {
    let ci_pos = count_index.partition_point(|(count, _)| *count > max_child_count);
    count_index.get(ci_pos).map_or(len, |&(_, idx)| idx)
}

/// The `(parent, candidate)` index pairs the sequential `BitEnc` adjacency scan visits on
/// nodes with these counts (sorted descending): every node is dequeued exactly once, whatever
/// the BFS order, and from a node of count `c` the scan walks `[scan_start(c / 2 + 1), U)`. So
/// this is the sum over nodes of `U - scan_start(count / 2 + 1)`. The scan's `!assigned`
/// filter skips candidates inside that range without shortening it, so it does not enter.
/// One partition point per distinct count.
///
/// Takes the position's [`count_index`] over its `len` nodes, which the scan builds anyway.
fn scan_pairs_from_index(index: &[(usize, usize)], len: usize) -> u128 {
    let mut tiers = index.iter().map(|&(_, idx)| idx).skip(1).chain(std::iter::once(len));
    index
        .iter()
        .map(|&(count, first)| {
            let tier = tiers.next().expect("one end per tier") - first;
            let range = len - scan_start(index, len, max_child_count(count));
            tier as u128 * range as u128
        })
        .sum()
}

/// [`scan_pairs_from_index`] from the counts (sorted descending) alone.
#[cfg(test)]
pub(crate) fn scan_pairs(counts_desc: &[usize]) -> u128 {
    scan_pairs_from_index(&count_index(counts_desc.iter().copied()), counts_desc.len())
}

/// When a sequential assigner discovers edges by neighbour-hash (enumerate each UMI's
/// neighbours and look them up) rather than through the index or the pairwise scan.
///
/// Every policy yields identical molecule ids; this only picks the discovery algorithm.
/// Exposed for benchmarks and tests, not as a user-facing option.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NeighbourHash {
    /// Use neighbour-hash when the cost gate says it is cheaper.
    #[default]
    Auto,
    /// Use neighbour-hash whenever the assigner reaches its discovery decision.
    Always,
    /// Never use neighbour-hash: exactly the behaviour from before it existed.
    Never,
}

impl NeighbourHash {
    /// Whether this policy could ever choose neighbour-hash at `max_mismatches` under
    /// `index_threshold`.
    ///
    /// `Auto` applies only with a numeric [`IndexThreshold::MinUmis`] (the default): an
    /// explicit `--index-threshold always` or `never` states which of the index or the scan
    /// to use, so `Auto` steps aside for it. `Always` and `Never` force their choice
    /// regardless of the threshold.
    pub(crate) fn possible(self, max_mismatches: u32, index_threshold: IndexThreshold) -> bool {
        match self {
            Self::Always => true,
            Self::Never => false,
            Self::Auto => {
                max_mismatches >= 1 && matches!(index_threshold, IndexThreshold::MinUmis(_))
            }
        }
    }

    /// Whether a pool of `distinct` UMIs of `len` bases (the `BitEnc` base count, not the
    /// string length, which includes dashes) discovers its edges by neighbour-hash.
    ///
    /// The single cost gate for every sequential assigner. Under `Auto`, when neighbour-hash
    /// is [possible](Self::possible), with `N = neighbour_count(len, k)`, `U = distinct` and
    /// `p = 4^len`:
    ///
    /// - k=1: neighbour-hash replaces only the N-gram index, so it needs `uses_index` (the
    ///   strategy's own index gate, which for `Edit` includes [`EDIT_INDEX_THRESHOLD`]'s
    ///   floor) and `N * 4^(L/2) < NH_K1_INDEX_COST * 2 * U` ([`NH_K1_INDEX_COST`]).
    /// - k>=2: the strategy's cost term, then the density guard. The cost term is
    ///   `N * den < num * U` for [`MultiMismatchCost::Edit`] (`Edit`: [`EDIT_NH_K2_COST`] at
    ///   k=2, [`EDIT_NH_K3_COST`] above) and `ADJ_NH_PAIR_COST * N * U < pairs` for
    ///   [`MultiMismatchCost::ScanPairs`] (`Adjacency`: [`ADJ_NH_PAIR_COST`] against
    ///   [`scan_pairs_from_index`]). The guard is `N^2 < 3 * p` and
    ///   `(32 * U * N^2) >> 2L < 3 * p - N^2` ([`NH_DENSITY_GUARD`], [`NH_EDGE_COST`]); the
    ///   last is exactly `N^2 * (p + 32 * U) < 3 * p^2` (`a >> s < b` iff `a < b * 2^s`),
    ///   without forming `3 * p^2`, which overflows `u128` at L = 32.
    ///
    /// The arithmetic is exact integer arithmetic in `u128`; a saturated `N`, or a product or
    /// power that overflows, never reads as cheap.
    pub(crate) fn chooses(
        self,
        max_mismatches: u32,
        index_threshold: IndexThreshold,
        distinct: usize,
        len: usize,
        uses_index: bool,
        multi_mismatch_cost: MultiMismatchCost,
    ) -> bool {
        match self {
            Self::Always => true,
            Self::Never => false,
            Self::Auto => {
                self.possible(max_mismatches, index_threshold)
                    && (max_mismatches > 1 || uses_index)
                    && neighbour_hash_is_cheaper(
                        max_mismatches,
                        distinct,
                        len,
                        multi_mismatch_cost,
                        NhSpeedup::SEQUENTIAL,
                    )
            }
        }
    }
}

/// Minimum neighbour-hash probes (`U * neighbour_count(L, k)`) before [`ParallelDiscovery::Auto`]
/// runs a position's discovery on the shared [`AssignerPool`]: 2^18 = 262,144.
///
/// At the ~7-9 ns per probe measured in `umi_assigner_threshold` run 3, that is about 2 ms of
/// single-thread neighbour-hash, against 20-65 us to dispatch onto a rayon pool
/// (`umi_assigner_threshold`'s `install_par_iter_14` arm). Fitted on EC2 c6a.8xlarge (`x86_64`,
/// 16 cores) and c7g.8xlarge (Graviton3, 32 cores) on 2026-12-02, at k=1 and at k>=2, from
/// the `pooled_nh_always` arm: at k=1 against the default sequential assigner, at k>=2
/// against the same arm on one thread (`pooled_nh_always/t1`):
///
/// - k=1 (edit and adjacency, L6-L24, 64 to 4M templates): every row at or above 2^18
///   probes ran faster on an 8-thread pool (`t8`) than the default sequential assigner, by at
///   least 1.09x (c6a) and 1.22x (c7g); at `t16` by at least 1.09x and 1.23x. The gains are
///   1.1-1.4x on c6a because the k=1 index path is already fast; `t1` to `t8` of pooled
///   neighbour-hash is 1.2-1.4x. 2^16 still never lost
///   (1.03x / 1.11x minimum), but at 2^15 c6a `t16` lost 9-12% (L16, 919 distinct, 44k
///   probes). It forgoes 16 (c6a) and 28 (c7g) rows below 2^18 with >10% wins, all under
///   4 ms.
/// - k>=2: no row at or above 2^18 ran slower on `t8` than on `t1`; the only rows under 2x
///   are `adjacency_len12_k2_low_singleton` (1.62-1.68x on both instances).
///
/// The same threshold applies at every mismatch count from one up. It sits above break-even
/// on purpose: in production the pool competes with the pipeline's own threads. The paired
/// reverse-aware scan has its own threshold, [`PAR_MIN_SCAN_PAIRS`], which also sends a paired
/// neighbour-hash discovery below this one to the pool when it replaces a pooled scan.
pub(crate) const PAR_MIN_PROBES: u64 = 1 << 18;

/// The fewest count-gated scan pairs ([`scan_pairs_from_index`]) at which `Auto` splits the
/// paired reverse-aware scan's BFS rows over the shared [`AssignerPool`]
/// (`PairedUmiAssigner::pooled_scan`, with the per-row floor [`PAR_MIN_SCAN_ROW`]): 2^18 =
/// 262,144.
///
/// Fitted on EC2 c6a.8xlarge and c7g.8xlarge on 2026-12-02, from the paired
/// `pooled_nh_never/t8` arm against `sequential_nh_never` on five paired shapes: ~1.9k pairs
/// ran 0.50-0.60x (c6a) / 0.69-0.78x (c7g), 24k-30k pairs 1.02-1.26x / 1.37-1.52x, 437k-440k
/// pairs 1.97-2.40x / 2.55-2.90x, and 6.6M-6.8M pairs 3.63-4.31x / 3.94-4.40x. 2^18 sits
/// between the break-even (~26k pairs on c6a) and the 2x rows, with headroom for the pool
/// competing with the pipeline's threads. The fit was measured on an earlier form of the pooled
/// scan that built every row's list up front; the per-row form keeps the threshold, unmeasured.
pub(crate) const PAR_MIN_SCAN_PAIRS: u128 = 1 << 18;

/// How many times faster neighbour-hash discovery is taken to run than on one thread, as
/// `num / den`: the factor [`neighbour_hash_is_cheaper`] divides neighbour-hash's side of the
/// k>=2 cost and density terms by.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct NhSpeedup {
    num: u128,
    den: u128,
}

impl NhSpeedup {
    /// On the calling thread: the sequential gate's terms, unscaled.
    const SEQUENTIAL: Self = Self { num: 1, den: 1 };

    /// For `threads` usable workers (at most the pool size and UMIs per discovery chunk):
    /// `min(threads, POOLED_NH_MAX_THREADS) /
    /// POOLED_NH_SPEEDUP_DIVISOR` ([`POOLED_NH_MAX_THREADS`], [`POOLED_NH_SPEEDUP_DIVISOR`]).
    fn pooled(threads: usize) -> Self {
        let threads = threads.min(POOLED_NH_MAX_THREADS);
        Self { num: threads as u128, den: POOLED_NH_SPEEDUP_DIVISOR }
    }
}

/// The thread count at which [`NhSpeedup::pooled`] stops growing: 16.
///
/// The largest pool measured (EC2 c6a.8xlarge and c7g.8xlarge, 2026-12-02). Past it the
/// modelled speedup is not extrapolated, so a larger pool routes as a 16-thread one.
const POOLED_NH_MAX_THREADS: usize = 16;

/// The divisor of [`NhSpeedup::pooled`]: `T` usable workers, capped by the pool size,
/// discovery chunk width and [`POOLED_NH_MAX_THREADS`], model neighbour-hash as `T / 2`
/// times faster than one thread at k>=2.
///
/// Fitted on EC2 c6a.8xlarge (`x86_64`, 16 cores / 32 SMT) and c7g.8xlarge (Graviton3, 32
/// cores) on 2026-12-02, from the k>=2 edit and adjacency rows of the `umi_assigner_threshold`
/// sweep that the sequential gate keeps off neighbour-hash and that reach [`PAR_MIN_PROBES`]
/// (25 rows per instance). For each row, `S*` is the smallest factor by which neighbour-hash's
/// side must shrink for the gate to pass, and the measured ratio is `pooled_nh_always/t<T>`
/// over the faster of `sequential` and `pooled_auto/t<T>`:
///
/// - `t8` (modelled 4x): the ten rows with `S* <= 4` run 0.16-0.88x (c6a) / 0.22-0.95x (c7g);
///   the next rows up are a 1.13-1.15x loss (`adjacency_len12_k2` 925 distinct, `S*` 6.58) and
///   a 0.89-1.03x tie (`edit_len12_k3` 925, 7.11), so 4 is the largest factor that loses
///   nowhere at `t8`. It forgoes 6-7 winning rows with `S*` 4.42-7.61 (0.31-0.90x).
/// - `t16` (modelled 8x): the eighteen rows with `S* <= 8` run 0.12-0.97x / 0.13-0.99x; the
///   next is `edit_len10_k3` at 56,384 distinct (`S*` 11.69, 0.51-0.68x, forgone), then the
///   1.07-3.76x losses at `S*` 22.68 and above.
///
/// The measured `t1 -> t8` speedup of pooled neighbour-hash at k>=2 is 1.62-7.12x (the
/// low-singleton adjacency pool lowest), so `T / 2` is below every measured speedup at `t8` but
/// one (low-singleton, 1.62-2.00x, whose rows route only from `S*` 3.08, where they win). Thread
/// counts 2 and 4 were not measured on EC2; at 2 the factor is 1, the sequential gate.
const POOLED_NH_SPEEDUP_DIVISOR: u128 = 2;

/// When an edit, adjacency or paired assigner runs its neighbour-hash discovery on the attached
/// [`AssignerPool`] rather than on the calling thread.
///
/// Every policy yields identical molecule ids; only speed changes. Without a pool, with at most
/// one pool thread, or when the pool cannot be built, discovery is sequential whatever the policy.
/// Adjacency's retained-entry prediction, cap and admission also apply under every policy: a
/// predicted overflow or unavailable admission selects on-demand lookup before pool construction.
/// Exposed for benchmarks and tests, not as a user-facing option.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ParallelDiscovery {
    /// Run on the pool at one or more mismatches once a position's probes reach
    /// [`PAR_MIN_PROBES`] (see [`parallel_discovery_pays`]); a paired position runs on the pool
    /// once its reverse-aware scan's pairs reach [`PAR_MIN_SCAN_PAIRS`], whether it keeps the
    /// scan or takes neighbour-hash.
    #[default]
    Auto,
    /// Bypass `Auto`'s mismatch-count, probe and paired-scan dispatch thresholds, but not
    /// pool availability or adjacency/paired retention prediction, cap and admission.
    /// For tests and benchmarks only.
    Always,
    /// Never run on the pool.
    Never,
}

impl ParallelDiscovery {
    /// Whether this policy permits a neighbour-hash discovery of `distinct` UMIs of `len` bases
    /// at `max_mismatches` to use the pool, subject to pool availability and adjacency's retention
    /// guards.
    fn routes(self, max_mismatches: u32, distinct: usize, len: usize) -> bool {
        match self {
            Self::Auto => parallel_discovery_pays(max_mismatches, distinct, len),
            Self::Always => true,
            Self::Never => false,
        }
    }
}

/// Where an edit, adjacency or paired assigner runs its neighbour-hash discovery: the shared
/// pool it holds (if any) and the [`ParallelDiscovery`] policy that routes discoveries to it.
#[derive(Clone, Debug, Default)]
struct DiscoveryRouting {
    pool: Option<AssignerPool>,
    policy: ParallelDiscovery,
}

impl DiscoveryRouting {
    /// The pool a neighbour-hash discovery of `distinct` UMIs of `len` bases at
    /// `max_mismatches` runs on: the attached pool when the policy routes it there and the
    /// pool builds, else `None` (sequential).
    fn pool_for(
        &self,
        max_mismatches: u32,
        distinct: usize,
        len: usize,
    ) -> Option<&rayon::ThreadPool> {
        if !self.routes(max_mismatches, distinct, len) {
            return None;
        }
        self.pool.as_ref()?.get()
    }

    /// Whether [`Self::pool_for`] would try the pool for this discovery: a pool of two or more
    /// threads is attached and the policy routes the discovery there. Does not build the pool,
    /// so a caller can decide against the discovery before paying for the build.
    fn routes(&self, max_mismatches: u32, distinct: usize, len: usize) -> bool {
        self.pool.as_ref().is_some_and(|pool| pool.threads() > 1)
            && self.policy.routes(max_mismatches, distinct, len)
    }

    /// Whether a one-mismatch position that would use the N-gram index (`uses_index`) takes
    /// neighbour-hash instead because its discovery runs on the pool: the index search is
    /// single-threaded, so once [`Self::pool_for`] would send the discovery to a pool of two
    /// or more threads, neighbour-hash is the parallel choice whatever the sequential cost
    /// term says. Only under [`NeighbourHash::Auto`] with a numeric `--index-threshold`
    /// ([`NeighbourHash::possible`]: an explicit `always` asks for the index); builds the pool
    /// when it routes there, after `can_retain` confirms that retained discovery is viable.
    ///
    /// The sequential k=1 cost term ([`NH_K1_INDEX_COST`]) was fitted on uniformly random
    /// UMIs of at most 16 bases, where the two methods run within about 25% of each other on
    /// one thread. Real kits skew the index's partitions: on a 1.45M-distinct pool of 24-base
    /// (`12-12`) UMIs one partition key held 4,724 UMIs and a lookup scanned about 50
    /// candidates, so the index took 4.3 s against neighbour-hash's 0.8 s on one thread
    /// (0.35 s on 8). Both give the same edges, so molecule ids do not change.
    fn pooled_k1_prefers_neighbour_hash(
        &self,
        neighbour_hash: NeighbourHash,
        index_threshold: IndexThreshold,
        max_mismatches: u32,
        uses_index: bool,
        shape: (usize, usize),
        can_retain: impl FnOnce() -> bool,
    ) -> bool {
        let (distinct, len) = shape;
        neighbour_hash == NeighbourHash::Auto
            && neighbour_hash.possible(max_mismatches, index_threshold)
            && max_mismatches == 1
            && uses_index
            && self.routes(max_mismatches, distinct, len)
            && can_retain()
            && self.pool_for(max_mismatches, distinct, len).is_some()
    }

    /// Whether a position at two or more mismatches that the sequential gate keeps off
    /// neighbour-hash (on the set-merge or the count-gated scan, both single-threaded) takes
    /// neighbour-hash because it would run on the pool: the strategy's cost term and the density
    /// guard hold once neighbour-hash's side is divided by the pool's modelled speedup
    /// ([`NhSpeedup::pooled`], `min(T, C, 16) / 2` for a pool of `T` threads and `C` UMIs
    /// per discovery chunk), chunks contain at least two UMIs, and [`Self::pool_for`] sends it there
    /// (`U * N >= PAR_MIN_PROBES` under `Auto`). Chunks run sequentially, so a chunk of one UMI
    /// cannot use multiple workers and receives no pooled-only override.
    /// Only under [`NeighbourHash::Auto`] when neighbour-hash is
    /// [possible](NeighbourHash::possible); builds the pool only after `can_retain` permits
    /// retained discovery, so adjacency can keep its sequential route when admission declines.
    ///
    /// It picks the thread and the discovery method, never an answer: neighbour-hash finds the
    /// same edges as the set-merge or the scan, so molecule ids do not change. See
    /// [`POOLED_NH_SPEEDUP_DIVISOR`] for the fit.
    fn pooled_multi_prefers_neighbour_hash(
        &self,
        neighbour_hash: NeighbourHash,
        max_mismatches: u32,
        index_threshold: IndexThreshold,
        shape: (usize, usize),
        multi_mismatch_cost: MultiMismatchCost,
        can_retain: impl FnOnce() -> bool,
    ) -> bool {
        let (distinct, len) = shape;
        let Some(pool) = self.pool.as_ref() else {
            return false;
        };
        let chunk_umis =
            usize::try_from(PAR_CHUNK_PROBES / neighbour_count(len, max_mismatches).max(1))
                .unwrap_or(usize::MAX);
        neighbour_hash == NeighbourHash::Auto
            && max_mismatches >= 2
            && pool.threads() > 1
            && neighbour_hash.possible(max_mismatches, index_threshold)
            && chunk_umis > 1
            && neighbour_hash_is_cheaper(
                max_mismatches,
                distinct,
                len,
                multi_mismatch_cost,
                NhSpeedup::pooled(pool.threads().min(chunk_umis)),
            )
            && self.routes(max_mismatches, distinct, len)
            && can_retain()
            && self.pool_for(max_mismatches, distinct, len).is_some()
    }
}

/// Whether a neighbour-hash discovery of `distinct` UMIs of `len` bases at `max_mismatches` is
/// large enough to run on the shared pool under [`ParallelDiscovery::Auto`]: one or more
/// mismatches, and `U * neighbour_count(L, k) >= PAR_MIN_PROBES`. Zero mismatches never pays. A
/// saturated `neighbour_count`, or a product that overflows `u64`, counts as large: the work
/// is huge.
pub(crate) fn parallel_discovery_pays(max_mismatches: u32, distinct: usize, len: usize) -> bool {
    max_mismatches >= 1
        && u64::try_from(distinct)
            .ok()
            .and_then(|u| u.checked_mul(neighbour_count(len, max_mismatches)))
            .is_none_or(|probes| probes >= PAR_MIN_PROBES)
}

/// The most distinct-UMI slots the edit assigner reserves up front for a position, whatever its
/// read count: 4,096 slots, about 100 KiB. Past it the map grows as distinct UMIs arrive.
const EDIT_SEEN_INITIAL_CAPACITY: usize = 4096;

/// The most neighbour entries retained by a shared pool's one admitted adjacency or paired position:
/// 2^24 = 16,777,216, 128 MiB of `usize` on 64-bit targets. With the pinned toolchain's minimum
/// capacity of four and doubling growth, total list capacity is at most four times the entries
/// pushed before deduplication: at most 512 MiB, plus 24 bytes per distinct UMI for list headers.
/// The lease spans discovery and BFS; concurrent positions use on-demand lookup. The neighbour
/// index, graph and temporary discovery chunks are separate allocations, not part of this cap.
///
/// Past it the position drops its lists and looks each node's neighbours up as the BFS reaches
/// it (see `AdjacencyUmiAssigner::neighbours` and `PairedUmiAssigner::neighbours`): the same
/// ids, on one thread. The paired reverse-aware scan retains no lists and is not capped here. The cap binds on a saturated pool, such as 262,144 distinct 18-base UMIs that
/// vary at only nine bases, where every UMI has 351 neighbours at k=2: 92M entries, about
/// 1 GiB as lists.
const NH_MAX_RETAINED_NEIGHBOURS: usize = 1 << 24;

/// The most nodes [`sampled_entries_exceed`] probes to predict a pooled discovery's retained
/// entries: at most 1,024, and never more than one node in 64, so the sample costs at most
/// 1/64 of the discovery it may skip.
const RETAINED_SAMPLE_NODES: usize = 1024;

/// Whether `distinct` nodes would retain more than `cap` entries, estimated from an evenly
/// spaced sample of at most [`RETAINED_SAMPLE_NODES`] nodes (`U / 64` when that is fewer, at
/// least one); `entries(i)` is node `i`'s retained entries. The sample depends only on
/// `distinct`, so the answer is the same at every thread count.
///
/// A pooled discovery that trips its cap has done its work for nothing, then looks every
/// node up again on one thread: on a saturated 262,144-UMI paired pool at k=2 that took 14.5 s
/// on 8 threads, against 8.5 s looking up on demand from the start. Predicting the trip skips
/// the wasted discovery; a wrong guess either way changes only speed, because the cap still
/// bounds the lists and both forms give the same candidates.
fn sampled_entries_exceed(
    distinct: usize,
    cap: usize,
    mut entries: impl FnMut(usize) -> usize,
) -> bool {
    let nodes = (distinct / 64).clamp(1, RETAINED_SAMPLE_NODES).min(distinct);
    if nodes == 0 {
        return false;
    }
    let sampled: u128 = (0..nodes)
        .map(|k| {
            let i = usize::try_from(k as u128 * distinct as u128 / nodes as u128)
                .expect("sample index is below distinct");
            entries(i) as u128
        })
        .sum();
    sampled * distinct as u128 > cap as u128 * nodes as u128
}

/// One linear-scan row of `build_adjacency_graph`: every node in `[search_from, end)` that is
/// unassigned, has at most `max_child_count` reads and `matches`, ascending. Every node from
/// `end` on must be assigned, so the row is the same as over `[search_from, U)`.
///
/// Dispatch requires at least the pool's row floor of unassigned, count-eligible nodes.
/// Preflight retains at most that floor; a sparse row or failed pool build reuses the checked
/// indices and continues the same iterator, rather than walking the suffix twice. A dense row
/// stops preflight at the floor, then matches those checked candidates before the untouched
/// suffix on the pool. Eligibility is checked once per node, and matches stay in index order.
fn scan_row<M>(
    nodes: &[Node],
    umi_counts: &[(Umi, usize, Option<usize>)],
    search_from: usize,
    end: usize,
    max_child_count: usize,
    matches: M,
    pooled_scan: Option<(&AssignerPool, usize)>,
) -> Vec<usize>
where
    M: Fn(&str) -> bool + Sync,
{
    #[cfg(test)]
    let visit_counter = scan_visit_probe::counter();
    let mut candidates = (search_from..end).filter(|&child| {
        #[cfg(test)]
        scan_visit_probe::record_caller(visit_counter.as_deref());
        !nodes[child].assigned && nodes[child].count <= max_child_count
    });
    let matching = |child: &usize| matches(&umi_counts[*child].0);
    if let Some((pool, min_row)) = pooled_scan
        && end - search_from >= min_row
    {
        let checked: Vec<_> = candidates.by_ref().take(min_row).collect();
        if checked.len() == min_row
            && let Some(pool) = pool.get()
        {
            use rayon::prelude::*;
            #[cfg(test)]
            parallel_probe::record_row();
            let remaining_start = checked.last().map_or(search_from, |&child| child + 1);
            return pool.install(|| {
                checked
                    .into_par_iter()
                    .chain((remaining_start..end).into_par_iter().filter(|&child| {
                        #[cfg(test)]
                        scan_visit_probe::record(visit_counter.as_deref());
                        !nodes[child].assigned && nodes[child].count <= max_child_count
                    }))
                    .filter(matching)
                    .collect()
            });
        }
        return checked.into_iter().chain(candidates).filter(matching).collect();
    }
    candidates.filter(matching).collect()
}

/// One past the highest unassigned node at or after `search_from`, lowered from `end` (every
/// node from `end` on already assigned); `search_from` or less when there is none.
fn unassigned_end_from(nodes: &[Node], search_from: usize, mut end: usize) -> usize {
    #[cfg(test)]
    let visit_counter = scan_visit_probe::counter();
    while end > search_from {
        #[cfg(test)]
        scan_visit_probe::record_tail_read(visit_counter.as_deref());
        if !nodes[end - 1].assigned {
            break;
        }
        end -= 1;
    }
    end
}

/// How the adjacency BFS finds a node's neighbour-hash candidates, ascending either way.
enum AdjacencyNeighbours {
    /// Discovered up front on the pool: each node's neighbours the count rule can admit.
    Lists {
        lists: Vec<Vec<usize>>,
        /// Dropped after `lists`, returning shared admission only after deallocation.
        _retention: NeighbourRetention,
    },
    /// Looked up when the node is dequeued.
    Probe(NeighbourIndex),
}

/// The fewest nodes a row of the paired reverse-aware scan must test before
/// [`ParallelDiscovery::Auto`] splits it over the pool (`PairedUmiAssigner::pooled_scan`): a
/// row with fewer unassigned, count-eligible nodes runs on the calling thread, where it
/// costs less than handing it to the pool. `2^8`, half the side of a [`PAR_MIN_SCAN_PAIRS`] square
/// (`512^2`), so a position of singleton forms that first reaches that many pairs pools its
/// rows while at least 256 forms are unassigned. Provisional, unmeasured.
const PAR_MIN_SCAN_ROW: usize = 1 << 8;

/// How the paired BFS finds a node's candidates when it does not scan, ascending either way.
enum PairedNeighbours {
    /// Built up front on the pool by neighbour-hash: each node's matching forms the count rule
    /// can admit.
    Lists {
        lists: Vec<Vec<usize>>,
        /// Dropped after `lists`, returning shared admission only after deallocation.
        _retention: NeighbourRetention,
    },
    /// No node has a candidate: at zero edits every canonical form is its own molecule.
    Isolated,
    /// Looked up by neighbour-hash when the node is dequeued: node `i`'s matches are the forward
    /// encodings within `max_mismatches` of `forward[i]` and, for an unprefixed pool, of
    /// `reverse[i]`, less `i` itself.
    Probe { index: NeighbourIndex, forward: Vec<BitEnc>, reverse: Option<Vec<BitEnc>> },
}

impl PairedNeighbours {
    /// Node `i`'s candidates, ascending and each once; `scratch` holds a looked-up list.
    ///
    /// The reverse lookup finds every cross match of `i` in both directions: the halves have
    /// equal length, so `reverse[q]` is within `k` of `forward[i]` exactly when `forward[q]` is
    /// within `k` of `reverse[i]`.
    fn candidates<'a>(&'a self, i: usize, scratch: &'a mut Vec<usize>) -> &'a [usize] {
        match self {
            Self::Lists { lists, .. } => &lists[i],
            Self::Isolated => &[],
            Self::Probe { index, forward, reverse } => {
                scratch.clear();
                index.push_neighbours_of(&forward[i], scratch);
                if let Some(reverse) = reverse {
                    index.push_neighbours_of(&reverse[i], scratch);
                    scratch.retain(|&j| j != i);
                }
                scratch.sort_unstable();
                scratch.dedup();
                scratch
            }
        }
    }
}

/// Neighbour-hash probes per chunk of a pooled discovery: 2^21 = 2,097,152, eight times
/// [`PAR_MIN_PROBES`].
///
/// [`discover_edges_on`] gives each chunk `PAR_CHUNK_PROBES / neighbour_count(L, k)` UMIs (at
/// least one), so a chunk's edge list holds at most `max(PAR_CHUNK_PROBES, neighbour_count(L,
/// k))` pairs (each probe finds at most one; the second term only when one UMI alone has more
/// neighbours than this): 32 MiB at 16 bytes per pair in the first case. This caps the list a
/// chunk yields, not the allocator's peak: while a chunk is collected, rayon holds its
/// per-task `Vec`s (with their spare capacity) beside the reserved result they are
/// concatenated into, so the transient peak is about twice the chunk's edges. Both are fixed
/// by `L` and `k`, not by the position's size or UMI distribution. A chunk is about
/// 16 ms of single-thread neighbour-hash at the ~8 ns per probe of `PAR_MIN_PROBES`' fit, so
/// the 20-65 us dispatch is paid at most once per ~2 ms of work on an 8-thread pool.
const PAR_CHUNK_PROBES: u64 = 1 << 21;

/// Every pair of `umis` within `max_mismatches`, in [`discover_edges`]'s order: on `pool` when
/// given, else lazily on the calling thread.
///
/// On the pool, discovery runs in chunks of `PAR_CHUNK_PROBES / neighbour_count(L, k)` UMIs
/// ([`discover_edges_chunked`]): each chunk's edges are found in parallel and yielded in order
/// before the next chunk starts, so the sequence is the streamed one and edge storage is one
/// chunk's (see [`PAR_CHUNK_PROBES`] for the bound, about twice that transiently while rayon
/// concatenates the chunk's per-task pieces), not the position's whole edge list. The
/// streamed path holds no edges beyond one UMI's.
///
/// `index`, when given, is an index already built over `umis` at `max_mismatches`; the pooled
/// path reuses it rather than building its own. The streamed path ignores it.
fn discover_edges_on<'a>(
    pool: Option<&'a rayon::ThreadPool>,
    umis: &'a [BitEnc],
    max_mismatches: u32,
    index: Option<&'a NeighbourIndex>,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    match pool {
        Some(pool) => {
            // On the calling thread: the probe is per thread.
            #[cfg(test)]
            parallel_probe::record();
            let len = umis.first().map_or(0, BitEnc::len);
            let per_umi = neighbour_count(len, max_mismatches).max(1);
            let chunk_umis = usize::try_from(PAR_CHUNK_PROBES / per_umi).unwrap_or(usize::MAX);
            Either::Left(match index {
                Some(index) => Either::Left(index.discover_edges_chunked(pool, umis, chunk_umis)),
                None => {
                    Either::Right(discover_edges_chunked(pool, umis, max_mismatches, chunk_umis))
                }
            })
        }
        None => Either::Right(discover_edges(umis, max_mismatches)),
    }
}

/// [`discover_cross_edges`] on `pool` when one is given (in chunks of
/// `PAR_CHUNK_PROBES / neighbour_count(L, k)` queries, as [`discover_edges_on`]), else lazily on
/// the calling thread: the identical `(q, t)` sequence either way. `index`, when given, is an
/// index already built over `targets` at `max_mismatches`; the pooled path reuses it, as in
/// [`discover_edges_on`].
fn discover_cross_edges_on<'a>(
    pool: Option<&'a rayon::ThreadPool>,
    targets: &'a [BitEnc],
    queries: &'a [BitEnc],
    max_mismatches: u32,
    index: Option<&'a NeighbourIndex>,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    match pool {
        Some(pool) => {
            // On the calling thread: the probe is per thread.
            #[cfg(test)]
            parallel_probe::record_cross();
            let len = targets.first().map_or(0, BitEnc::len);
            let per_query = neighbour_count(len, max_mismatches).max(1);
            let chunk_queries = usize::try_from(PAR_CHUNK_PROBES / per_query).unwrap_or(usize::MAX);
            Either::Left(match index {
                Some(index) => Either::Left(index.discover_cross_edges_chunked(
                    pool,
                    targets,
                    queries,
                    chunk_queries,
                )),
                None => Either::Right(discover_cross_edges_chunked(
                    pool,
                    targets,
                    queries,
                    max_mismatches,
                    chunk_queries,
                )),
            })
        }
        None => Either::Right(discover_cross_edges(targets, queries, max_mismatches)),
    }
}

/// The cost terms of [`NeighbourHash::chooses`] (everything but the policy and the k=1
/// `uses_index` condition), in exact `u128` arithmetic. False for a zero length, a saturated
/// `neighbour_count`, and any product or power that does not fit. At k=1
/// `multi_mismatch_cost` and `speedup` are not read.
///
/// At k>=2 neighbour-hash's side of every term (the cost term and both density-guard terms)
/// is divided by `speedup`: [`NhSpeedup::SEQUENTIAL`] (1) for the sequential gate, or the
/// pool's [`NhSpeedup::pooled`] for [`DiscoveryRouting::pooled_multi_prefers_neighbour_hash`].
fn neighbour_hash_is_cheaper(
    max_mismatches: u32,
    distinct: usize,
    len: usize,
    multi_mismatch_cost: MultiMismatchCost,
    speedup: NhSpeedup,
) -> bool {
    let n = neighbour_count(len, max_mismatches);
    if len == 0 || n == u64::MAX {
        return false;
    }
    let n = u128::from(n);
    let Ok(u) = u128::try_from(distinct) else {
        return false;
    };
    let pow4 = |exp: usize| u32::try_from(exp).ok().and_then(|exp| 4_u128.checked_pow(exp));
    // `lhs < rhs`, false when either side does not fit.
    let less =
        |lhs: Option<u128>, rhs: Option<u128>| matches!((lhs, rhs), (Some(l), Some(r)) if l < r);
    if max_mismatches == 1 {
        // The index splits each UMI into 2 (k + 1) partitions of `len / 2` bases.
        return less(
            pow4(len / 2).and_then(|p| n.checked_mul(p)),
            (NH_K1_INDEX_COST * 2).checked_mul(u),
        );
    }
    // `nh / speedup < other`, compared as `nh * speedup.den < other * speedup.num`.
    let NhSpeedup { num: s_num, den: s_den } = speedup;
    let cost_term = match multi_mismatch_cost {
        MultiMismatchCost::Edit { num, den } => less(
            n.checked_mul(den).and_then(|c| c.checked_mul(s_den)),
            num.checked_mul(u).and_then(|c| c.checked_mul(s_num)),
        ),
        MultiMismatchCost::ScanPairs(pairs) => less(
            ADJ_NH_PAIR_COST
                .checked_mul(n)
                .and_then(|c| c.checked_mul(u))
                .and_then(|c| c.checked_mul(s_den)),
            pairs.checked_mul(s_num),
        ),
    };
    cost_term && density_guard_holds(n, u, len, speedup)
}

/// The paired strategy's neighbour-hash cost term, at every `max_mismatches >= 1` (its
/// competitor is always the reverse-aware scan, never an index, so k=1 has no index-cost
/// rule): `PAIRED_NH_PAIR_COST * passes * N * U < pairs` ([`PAIRED_NH_PAIR_COST`]), where
/// `passes` is the neighbour-hash passes per UMI (1 forward, or 2 when the reverse encodings
/// are probed too) and `pairs` the scan's [`scan_pairs_from_index`]. False at zero mismatches,
/// for a zero length, a saturated `neighbour_count`, and any product that does not fit.
///
/// There is no density guard. Edit's and adjacency's guard keeps neighbour-hash off dense
/// pools where the set-merge or the `BitEnc` scan stops early; the paired scan compares
/// strings and visits every count-eligible pair, so on a dense pool of short UMIs
/// neighbour-hash stays far cheaper. On one thread, 65,536 distinct 4+4 forms at two
/// mismatches (`N = 276`, the whole 8-base space) take 7.5 s on the scan and 0.27 s by
/// neighbour-hash; at three mismatches, where `N = 1,788` and every form matches every other,
/// both take 5.1 s. Neither the density nor the retained cap gates the choice: past the cap,
/// the discovery looks each node's matches up on demand, holding no lists.
fn paired_neighbour_hash_is_cheaper(
    max_mismatches: u32,
    distinct: usize,
    len: usize,
    passes: u128,
    pairs: u128,
) -> bool {
    let n = neighbour_count(len, max_mismatches);
    if max_mismatches == 0 || len == 0 || n == u64::MAX {
        return false;
    }
    let n = u128::from(n);
    let Ok(u) = u128::try_from(distinct) else {
        return false;
    };
    let cost = passes
        .checked_mul(n)
        .and_then(|p| p.checked_mul(u))
        .and_then(|p| PAIRED_NH_PAIR_COST.checked_mul(p));
    cost.is_some_and(|cost| cost < pairs)
}

/// The k>=2 density guard of [`NeighbourHash::chooses`] for `n = neighbour_count(len, k)` and
/// `u` distinct UMIs: `N^2 < 3 * p` and `N^2 * (p + 32 * U) < 3 * p^2`, `p = 4^len`
/// ([`NH_DENSITY_GUARD`], [`NH_EDGE_COST`]), with neighbour-hash's side (the left) divided by
/// `speedup` (`S = num / den`): `den * N^2 < num * 3 * p` and
/// `den * N^2 * (p + 32 * U) < num * 3 * p^2`. False when a power or product does not fit.
fn density_guard_holds(n: u128, u: u128, len: usize, speedup: NhSpeedup) -> bool {
    let less =
        |lhs: Option<u128>, rhs: Option<u128>| matches!((lhs, rhs), (Some(l), Some(r)) if l < r);
    let Some(p) = u32::try_from(len).ok().and_then(|exp| 4_u128.checked_pow(exp)) else {
        return false;
    };
    let nn = n.checked_mul(n).and_then(|nn| nn.checked_mul(speedup.den));
    let three_p = p.checked_mul(NH_DENSITY_GUARD).and_then(|t| t.checked_mul(speedup.num));
    // `den * N^2 * (p + 32 * U) < num * 3 * p^2`, as
    // `(32 * U * den * N^2) >> 2L < num * 3 * p - den * N^2`: `p = 2^(2L)` fits, so `2L < 128`
    // and the shift is in range.
    let edges = nn
        .and_then(|nn| NH_EDGE_COST.checked_mul(u)?.checked_mul(nn))
        .and_then(|e| e.checked_shr(u32::try_from(2 * len).ok()?));
    less(nn, three_p) && less(edges, three_p.zip(nn).and_then(|(t, nn)| t.checked_sub(nn)))
}

/// A node in the BK-tree.
///
/// Each node stores a UMI's `BitEnc` encoding and its index in the original list.
/// Children are organized by their Hamming distance to this node's UMI.
struct BkNode {
    /// `BitEnc` encoding for fast Hamming distance
    encoded: BitEnc,
    /// Index in the original UMI list
    index: usize,
    /// Children indexed by Hamming distance
    children: BTreeMap<u32, Box<BkNode>>,
}

/// BK-tree for efficient Hamming distance queries on UMIs.
///
/// A BK-tree (Burkhard-Keller tree) is a metric tree that exploits the triangle
/// inequality to efficiently find all strings within a given edit distance.
/// For Hamming distance queries with threshold k, it achieves O(k * log n)
/// average case complexity instead of O(n) for linear scan.
///
/// This implementation uses `BitEnc` for O(1) Hamming distance computation.
///
/// # Algorithm
///
/// The tree is built by inserting UMIs one by one:
/// 1. The first UMI becomes the root
/// 2. For each subsequent UMI, traverse from root following edges labeled
///    with the Hamming distance to each node's UMI
/// 3. Insert as a new child when no edge exists for that distance
///
/// To query for all UMIs within distance k of a query:
/// 1. Compute distance d from query to current node
/// 2. If d <= k, include this node in results
/// 3. Recursively search children with edge labels in range [d-k, d+k]
///    (triangle inequality guarantees other children can't contain matches)
pub struct BkTree {
    root: Option<Box<BkNode>>,
    size: usize,
}

impl BkTree {
    /// Create a new empty BK-tree.
    #[must_use]
    pub fn new() -> Self {
        Self { root: None, size: 0 }
    }

    /// Build a BK-tree from a list of UMIs with their indices.
    ///
    /// Returns None if any UMI cannot be encoded: it contains a byte that is not a base
    /// (`ACGT`, either case), including `-`, or is longer than 32 bases.
    #[must_use]
    pub fn from_umis(umis: &[(usize, &str)]) -> Option<Self> {
        let mut tree = Self::new();
        for &(idx, umi) in umis {
            let encoded = BitEnc::from_bytes(umi.as_bytes())?;
            tree.insert(encoded, idx);
        }
        Some(tree)
    }

    /// Insert a UMI with its index into the tree.
    fn insert(&mut self, encoded: BitEnc, index: usize) {
        self.size += 1;
        match self.root {
            Some(ref mut root) => Self::insert_into(root, encoded, index),
            None => {
                self.root = Some(Box::new(BkNode { encoded, index, children: BTreeMap::new() }));
            }
        }
    }

    /// Recursively insert a UMI into the subtree rooted at `node`.
    fn insert_into(node: &mut BkNode, encoded: BitEnc, index: usize) {
        let dist = node.encoded.hamming_distance(&encoded);
        match node.children.get_mut(&dist) {
            Some(child) => Self::insert_into(child, encoded, index),
            None => {
                node.children
                    .insert(dist, Box::new(BkNode { encoded, index, children: BTreeMap::new() }));
            }
        }
    }

    /// Find all UMIs within the given Hamming distance of the query.
    ///
    /// Returns a vector of (index, distance) pairs for all matching UMIs.
    /// Returns empty if the query cannot be encoded: it contains a byte that is not a base
    /// (`ACGT`, either case), including `-`, or is longer than 32 bases.
    #[must_use]
    pub fn find_within(&self, query: &str, max_distance: u32) -> Vec<(usize, u32)> {
        let Some(query_enc) = BitEnc::from_bytes(query.as_bytes()) else {
            return Vec::new();
        };

        let mut results = Vec::new();
        if let Some(ref root) = self.root {
            Self::find_within_recursive(root, &query_enc, max_distance, &mut results);
        }
        results
    }

    fn find_within_recursive(
        node: &BkNode,
        query: &BitEnc,
        max_distance: u32,
        results: &mut Vec<(usize, u32)>,
    ) {
        let dist = node.encoded.hamming_distance(query);

        if dist <= max_distance {
            results.push((node.index, dist));
        }

        // Triangle inequality: only search children with distances in [dist-k, dist+k]
        let min_child_dist = dist.saturating_sub(max_distance);
        let max_child_dist = dist + max_distance;

        for (&child_dist, child) in &node.children {
            if child_dist >= min_child_dist && child_dist <= max_child_dist {
                Self::find_within_recursive(child, query, max_distance, results);
            }
        }
    }

    /// Returns the number of UMIs in the tree.
    #[must_use]
    pub fn len(&self) -> usize {
        self.size
    }

    /// Returns true if the tree is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.size == 0
    }
}

impl Default for BkTree {
    fn default() -> Self {
        Self::new()
    }
}

/// Counts eligibility visits and suffix endpoint reads for one caller without timing tests.
/// Workers share the caller's counter, so sharing a pool cannot mix unrelated tests' visits.
#[cfg(test)]
mod scan_visit_probe {
    use std::cell::RefCell;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// One caller's eligibility work, its portion before dispatch, and suffix endpoint reads.
    #[derive(Default)]
    pub(super) struct Counter {
        total: AtomicUsize,
        caller: AtomicUsize,
        tail_reads: AtomicUsize,
    }

    thread_local! {
        static VISITS: RefCell<Option<Arc<Counter>>> = const { RefCell::new(None) };
    }

    /// Start an isolated observation on the calling thread.
    pub(super) fn start() {
        VISITS.with(|visits| *visits.borrow_mut() = Some(Arc::new(Counter::default())));
    }

    /// Capture the caller's observation so workers record to the same counter.
    pub(super) fn counter() -> Option<Arc<Counter>> {
        VISITS.with(|visits| visits.borrow().clone())
    }

    /// Count a real eligibility check, whether in preflight, serial scan or pooled scan.
    pub(super) fn record(counter: Option<&Counter>) {
        if let Some(counter) = counter {
            counter.total.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Also count caller-side checks to verify preflight stops at the dispatch floor.
    pub(super) fn record_caller(counter: Option<&Counter>) {
        record(counter);
        if let Some(counter) = counter {
            counter.caller.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Count each node read while lowering the carried suffix endpoint.
    pub(super) fn record_tail_read(counter: Option<&Counter>) {
        if let Some(counter) = counter {
            counter.tail_reads.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Read the suffix inspections before `take` ends the observation.
    pub(super) fn tail_reads() -> usize {
        VISITS.with(|visits| {
            visits.borrow().as_ref().map_or(0, |count| count.tail_reads.load(Ordering::Relaxed))
        })
    }

    /// Stop observation and return `(total, caller)` after all scan work has joined.
    pub(super) fn take() -> (usize, usize) {
        VISITS.with(|visits| {
            visits.borrow_mut().take().map_or((0, 0), |count| {
                (count.total.load(Ordering::Relaxed), count.caller.load(Ordering::Relaxed))
            })
        })
    }
}

/// Counts the candidate indexes the sequential edit, adjacency and paired assigners actually
/// build (an N-gram index, or for paired at k>1 a BK-tree), so tests can tell an indexed
/// assignment from one that fell back to the scan: both produce the same molecule ids, so the
/// output alone cannot. Per thread, and compiled only for tests.
#[cfg(test)]
pub(crate) mod index_probe {
    use std::cell::Cell;

    thread_local! {
        static BUILDS: Cell<usize> = const { Cell::new(0) };
    }

    /// Record one index build on this thread.
    pub(crate) fn record() {
        BUILDS.with(|builds| builds.set(builds.get() + 1));
    }

    /// The builds recorded on this thread since the last call, resetting the count.
    pub(crate) fn take() -> usize {
        BUILDS.with(|builds| builds.replace(0))
    }
}

/// Counts the neighbour-hash edge discoveries the sequential assigners run, so tests can tell
/// a neighbour-hash assignment from one through the index or the scan: all produce the same
/// molecule ids, so the output alone cannot. Per thread, and compiled only for tests.
#[cfg(test)]
pub(crate) mod neighbour_hash_probe {
    use std::cell::Cell;

    thread_local! {
        static RUNS: Cell<usize> = const { Cell::new(0) };
    }

    /// Record one neighbour-hash discovery on this thread.
    pub(crate) fn record() {
        RUNS.with(|runs| runs.set(runs.get() + 1));
    }

    /// The discoveries recorded on this thread since the last call, resetting the count.
    pub(crate) fn take() -> usize {
        RUNS.with(|runs| runs.replace(0))
    }
}

/// Test-only record of which form each adjacency neighbour-hash position took: retained lists
/// or on-demand lookup.
#[cfg(test)]
pub(crate) mod neighbour_form_probe {
    use std::cell::Cell;

    thread_local! {
        static FORMS: Cell<(usize, usize)> = const { Cell::new((0, 0)) };
    }

    /// Record one position's form on this thread.
    pub(crate) fn record(lists: bool) {
        FORMS.with(|forms| {
            let (l, p) = forms.get();
            forms.set(if lists { (l + 1, p) } else { (l, p + 1) });
        });
    }

    /// `(lists, probes)` recorded on this thread since the last call, resetting the count.
    pub(crate) fn take() -> (usize, usize) {
        FORMS.with(|forms| forms.replace((0, 0)))
    }
}

/// Observes retention sampling and admission at the paired strand-mapping boundary. These
/// operations do not affect molecule IDs, so output comparisons alone cannot detect extra work
/// or a lease held beyond its last use. Per thread and compiled only for tests.
#[cfg(test)]
mod retention_probe {
    use std::cell::Cell;

    thread_local! {
        static SAMPLES: Cell<usize> = const { Cell::new(0) };
        static STRAND_MAP_ADMITTED: Cell<Option<bool>> = const { Cell::new(None) };
    }

    /// Record an actual adjacency retention sample, not a bound-only check.
    pub(super) fn sample() {
        SAMPLES.with(|samples| samples.set(samples.get() + 1));
    }

    /// Reset and return this thread's sample count.
    pub(super) fn take_samples() -> usize {
        SAMPLES.with(|samples| samples.replace(0))
    }

    /// Observe whether another position can acquire admission as strand mapping starts.
    pub(super) fn strand_map(pool: Option<&super::AssignerPool>) {
        let admitted = pool.is_some_and(|pool| pool.try_retain_neighbours().is_some());
        STRAND_MAP_ADMITTED.with(|value| value.set(Some(admitted)));
    }

    /// Reset and return the last strand-mapping observation, if that boundary was reached.
    pub(super) fn take_strand_map() -> Option<bool> {
        STRAND_MAP_ADMITTED.with(|value| value.replace(None))
    }
}

/// Counts the neighbour-hash discoveries the edit, adjacency and paired assigners run on the shared
/// [`AssignerPool`], so tests can tell a pooled discovery from a sequential one: both produce
/// the same molecule ids, so the output alone cannot. Per thread (recorded on the thread that
/// called `assign`, not on a pool worker), and compiled only for tests.
#[cfg(test)]
pub(crate) mod parallel_probe {
    use std::cell::Cell;

    thread_local! {
        static RUNS: Cell<usize> = const { Cell::new(0) };
        static CROSS_RUNS: Cell<usize> = const { Cell::new(0) };
        static ROWS: Cell<usize> = const { Cell::new(0) };
    }

    /// Record one pooled discovery on this thread.
    pub(crate) fn record() {
        RUNS.with(|runs| runs.set(runs.get() + 1));
    }

    /// The pooled discoveries recorded on this thread since the last call, resetting the count.
    pub(crate) fn take() -> usize {
        RUNS.with(|runs| runs.replace(0))
    }

    /// Record one scan row split over the pool on this thread.
    pub(crate) fn record_row() {
        ROWS.with(|rows| rows.set(rows.get() + 1));
    }

    /// The pooled scan rows recorded on this thread since the last call, resetting the count.
    pub(crate) fn take_rows() -> usize {
        ROWS.with(|rows| rows.replace(0))
    }

    /// The pooled scan rows recorded on this thread since the last `take_rows`, unchanged.
    pub(crate) fn peek_rows() -> usize {
        ROWS.with(Cell::get)
    }

    /// Record one pooled paired cross-edge (reverse) pass on this thread. Counted apart from
    /// [`record`] because it belongs to the same discovery as that pool's forward pass.
    pub(crate) fn record_cross() {
        CROSS_RUNS.with(|runs| runs.set(runs.get() + 1));
    }

    /// The pooled cross-edge passes recorded on this thread since the last call, resetting the
    /// count.
    pub(crate) fn take_cross() -> usize {
        CROSS_RUNS.with(|runs| runs.replace(0))
    }
}

/// N-gram index for fast candidate filtering using the pigeonhole principle.
///
/// For UMIs of length M and max mismatches k, if two UMIs differ by at most k positions,
/// at least one of their k+1 equal-length partitions must match exactly. This allows
/// using hash table lookups instead of tree traversal for candidate generation.
///
/// # Algorithm
///
/// 1. Split each UMI into k+1 non-overlapping partitions of length ⌊M/(k+1)⌋
/// 2. Build k+1 hash tables mapping partition values to UMI indices
/// 3. To query: look up query's partitions in each hash table, union candidates
/// 4. Verify each candidate with actual Hamming distance
///
/// # Complexity
///
/// - Build: O(n) where n = number of UMIs
/// - Query: O(k + c) where k = max mismatches, c = candidates to verify
///
/// For typical parameters (12bp UMIs, k=1), this gives O(1) expected query time
/// due to hash table lookups, compared to O(log n) for BK-tree.
pub struct NgramIndex {
    /// Number of bases in every indexed UMI
    umi_len: usize,
    /// Length of each partition in bases
    partition_len: usize,
    /// For each partition position: `partition_bits` → `Vec<(index, BitEnc)>`
    /// Uses `AHashMap` for faster lookups than std `HashMap`
    partitions: Vec<AHashMap<u32, Vec<(usize, BitEnc)>>>,
}

impl NgramIndex {
    /// Build an N-gram index from UMIs with their indices.
    ///
    /// Returns None if:
    /// - The UMI list is empty
    /// - Any UMI contains a byte that is not a base (`ACGT`, either case), including `-`, or
    ///   is longer than 32 bases
    /// - UMIs have inconsistent lengths
    /// - The UMIs are too short to split into `max_mismatches + 1` non-empty partitions,
    ///   or a partition would exceed 16 bases
    ///
    /// # Arguments
    ///
    /// * `umis` - Slice of (index, UMI string) pairs
    /// * `max_mismatches` - Maximum allowed mismatches (determines partition count)
    #[must_use]
    pub fn new(umis: &[(usize, &str)], max_mismatches: u32) -> Option<Self> {
        let encoded: Vec<(usize, BitEnc)> = umis
            .iter()
            .map(|&(idx, umi)| BitEnc::from_bytes(umi.as_bytes()).map(|enc| (idx, enc)))
            .collect::<Option<_>>()?;
        Self::from_encoded(&encoded, max_mismatches)
    }

    /// Build an N-gram index from already-encoded UMIs with their indices.
    ///
    /// The index compares encoded bases only. For UMIs that share one [`DashLayout`] (dashes at
    /// the same positions) that equals their string Hamming distance, but not across layouts:
    /// [`BitEnc::from_umi_str`] drops dashes, so `AC-GT` and `ACG-T` encode identically. Callers
    /// must index, and query with, UMIs of one layout.
    ///
    /// Returns None if:
    /// - The UMI list is empty
    /// - UMIs have inconsistent base counts
    /// - The UMIs are too short to split into `max_mismatches + 1` non-empty partitions,
    ///   or a partition would exceed 16 bases
    ///
    /// # Arguments
    ///
    /// * `umis` - Slice of (index, encoded UMI) pairs
    /// * `max_mismatches` - Maximum allowed mismatches (determines partition count)
    #[must_use]
    pub(crate) fn from_encoded(umis: &[(usize, BitEnc)], max_mismatches: u32) -> Option<Self> {
        let umi_len = umis.first()?.1.len();
        let num_partitions = (max_mismatches + 1) as usize;
        let partition_len = umi_len / num_partitions;

        // Need at least 1 base per partition for meaningful filtering, and at
        // most 16: `extract_bits` packs 2 bits per base into a `u32`, so a wider
        // partition would silently truncate the key (and trips its own
        // `debug_assert!` in debug builds). Every caller in this crate gates on
        // `max_mismatches == 1`, so `partition_len == umi_len / 2`, and the two
        // arms differ in reachability:
        //
        // - `== 0` is live: a 1-base UMI splits into two 0-base pieces. The build
        //   declines and the caller stays on its linear scan.
        // - `> 16` is not: a `BitEnc` holds at most 32 bases, so half of one is
        //   always at most 16. It guards the `pub` `NgramIndex::new`, whose
        //   `max_mismatches == 0` gives `partition_len == umi_len`.
        if partition_len == 0 || partition_len > 16 {
            return None;
        }

        let mut partitions: Vec<AHashMap<u32, Vec<(usize, BitEnc)>>> = (0..num_partitions)
            .map(|_| AHashMap::with_hasher(crate::hashing::deterministic_state()))
            .collect();

        for &(idx, full_enc) in umis {
            // Verify consistent length
            if full_enc.len() != umi_len {
                return None;
            }

            for (p, partition_map) in partitions.iter_mut().enumerate() {
                let start_base = p * partition_len;
                let partition_bits = full_enc.extract_bits(start_base, partition_len);

                partition_map.entry(partition_bits).or_default().push((idx, full_enc));
            }
        }

        Some(Self { umi_len, partition_len, partitions })
    }

    /// Find all UMIs within the given Hamming distance of the query.
    ///
    /// Returns a vector of (index, distance) pairs for all matching UMIs.
    /// Returns empty if the query cannot be encoded (as for [`Self::new`]) or its length differs
    /// from the indexed UMIs'.
    ///
    /// The query is encoded as [`Self::new`] encodes, so a dashed query always returns empty.
    /// In particular, a dashed query cannot search an index built by `from_encoded` from dashed
    /// UMIs (whose encodings drop the dashes), though a dash-free query with the same base count
    /// is compared on its bases; such an index is queried in-crate with `find_within_encoded`.
    /// The paired strategy relies on this method and
    /// [`Self::new`] rejecting `-`: its indexed search is forward-Hamming only, so dashed
    /// paired forms must stay on its reverse-aware scan.
    #[must_use]
    pub fn find_within(&self, query: &str, max_distance: u32) -> Vec<(usize, u32)> {
        let Some(query_enc) = BitEnc::from_bytes(query.as_bytes()) else {
            return Vec::new();
        };
        self.find_within_encoded(&query_enc, max_distance)
    }

    /// Find all indexed UMIs within the given Hamming distance of an encoded query.
    ///
    /// Returns a vector of (index, distance) pairs for all matching UMIs, or empty if the
    /// query's base count differs from the indexed UMIs'. As for [`Self::from_encoded`], the
    /// distance is over bases only, so the query must share the indexed UMIs' dash layout.
    #[must_use]
    pub(crate) fn find_within_encoded(
        &self,
        query: &BitEnc,
        max_distance: u32,
    ) -> Vec<(usize, u32)> {
        if query.len() != self.umi_len {
            return Vec::new();
        }

        let mut seen = HashSet::new();
        let mut results = Vec::new();

        // Check each partition - pigeonhole guarantees at least one will match
        for (p, partition_map) in self.partitions.iter().enumerate() {
            let start_base = p * self.partition_len;
            let query_partition = query.extract_bits(start_base, self.partition_len);

            if let Some(candidates) = partition_map.get(&query_partition) {
                for &(idx, ref full_enc) in candidates {
                    // Deduplicate candidates found via multiple partitions
                    if seen.insert(idx) {
                        let dist = query.hamming_distance(full_enc);
                        if dist <= max_distance {
                            results.push((idx, dist));
                        }
                    }
                }
            }
        }

        results
    }
}

/// Type representing a UMI sequence
pub type Umi = String;

// Note: MoleculeId enum is imported from crate::template

/// Suffix for top strand duplex molecules
///
/// Used by the `Paired` strategy to distinguish reads originating from the top strand
/// of duplex molecules. Top strand reads have their molecule ID suffixed with "/A".
pub const TOP_STRAND_DUPLEX: &str = "/A";

/// Suffix for bottom strand duplex molecules  
///
/// Used by the `Paired` strategy to distinguish reads originating from the bottom strand
/// of duplex molecules. Bottom strand reads have their molecule ID suffixed with "/B".
pub const BOTTOM_STRAND_DUPLEX: &str = "/B";

/// The UMI assignment strategy
///
/// Determines how reads are grouped based on their UMI sequences. Each strategy makes
/// different tradeoffs between speed, error tolerance, and grouping behavior.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum Strategy {
    /// Only reads with identical UMI sequences are grouped together
    ///
    /// The fastest strategy but provides no error correction. Two UMIs that differ by even
    /// a single base will be assigned to different molecules. Best used when UMI quality
    /// is very high or when maximum specificity is required.
    Identity,

    /// Cluster reads based on mismatches between UMIs
    ///
    /// Groups UMIs that are within a specified edit distance. Uses a simple clustering
    /// algorithm that can merge groups transitively. For example, if A matches B and B
    /// matches C, all three will be grouped together even if A and C differ by more than
    /// the threshold. More permissive than adjacency method.
    Edit,

    /// Directed adjacency method from `umi_tools` that allows errors with count gradient
    ///
    /// Implements the directed adjacency graph method where high-abundance UMIs can "capture"
    /// lower-abundance UMIs that are within edit distance. A UMI can only be assigned to
    /// another UMI if its count is at most half of the parent's count plus one (fgbio's rule,
    /// slightly looser than `umi_tools`' at even parent counts). This prevents
    /// over-correction and is more conservative than the simple edit distance method.
    Adjacency,

    /// Similar to adjacency but for paired UMIs (A-B related to B-A)
    ///
    /// Extends the adjacency method for paired UMIs (e.g., "ACGT-TGCA"). Treats A-B and
    /// B-A as related molecules from opposite strands of duplex sequencing. Assigns
    /// strand-specific molecule IDs with /A and /B suffixes to enable duplex consensus
    /// calling.
    Paired,
}

impl Strategy {
    /// Whether this strategy consults the UMI index at all, at `edits`.
    ///
    /// `Identity` has no index code path. `Edit` and `Adjacency` index only at
    /// `edits == 1`. `Paired` never indexes: its index constructors decline the `-` that every
    /// paired canonical form carries (see [`PairedUmiAssigner::uses_index`]), so it always
    /// runs the reverse-aware scan or neighbour-hash discovery.
    ///
    /// Both `edits == 1` gates are read from the assigner that enforces them
    /// (`SimpleErrorUmiAssigner::indexes_at_edit_distance` and
    /// `AdjacencyUmiAssigner::indexes_at_edit_distance`) rather than restated here, so
    /// what this reports and what the assigner does cannot drift apart. Restating them
    /// is how the two came to disagree once already: the N-gram index *can* serve k>1,
    /// but neither assigner *reaches* it there.
    ///
    /// Callers use this to reject an [`IndexThreshold`] that
    /// [demands indexing](IndexThreshold::demands_indexing) under a configuration that
    /// cannot deliver it.
    ///
    /// Neighbour-hash discovery is not an index and is not reported here. Under the
    /// default [`NeighbourHash::Auto`] it never pre-empts an explicit
    /// [`IndexThreshold::Always`], so what this reports for `always` is what happens.
    #[must_use]
    pub fn can_use_index(&self, edits: u32) -> bool {
        match self {
            Strategy::Identity | Strategy::Paired => false,
            Strategy::Edit => SimpleErrorUmiAssigner::indexes_at_edit_distance(edits),
            Strategy::Adjacency => AdjacencyUmiAssigner::indexes_at_edit_distance(edits),
        }
    }

    /// Create a new UMI assigner for this strategy
    ///
    /// # Arguments
    ///
    /// * `edits` - Maximum number of mismatches allowed between UMIs. Must be 0 for Identity strategy.
    ///
    /// # Returns
    ///
    /// A boxed trait object implementing the `UmiAssigner` trait.
    ///
    /// # Panics
    ///
    /// Panics if `edits` is non-zero when using the Identity strategy.
    #[must_use]
    pub fn new_assigner(&self, edits: u32) -> Box<dyn UmiAssigner> {
        self.new_assigner_full(edits, IndexThreshold::default())
    }

    /// Create a new UMI assigner with all parameters specified
    ///
    /// # Arguments
    ///
    /// * `edits` - Maximum number of mismatches allowed between UMIs
    /// * `index_threshold` - When a position group is matched through an index rather
    ///   than by comparing every pair; see [`SimpleErrorUmiAssigner::uses_index`],
    ///   [`AdjacencyUmiAssigner::uses_index`] and [`PairedUmiAssigner::uses_index`] for
    ///   the per-strategy gate. `Edit` floors a numeric value at [`EDIT_INDEX_THRESHOLD`].
    ///
    /// # Returns
    ///
    /// A boxed trait object implementing the `UmiAssigner` trait
    ///
    /// # Panics
    ///
    /// Panics if `edits` is non-zero with the `Identity` strategy.
    #[must_use]
    pub fn new_assigner_full<T: Into<IndexThreshold>>(
        &self,
        edits: u32,
        index_threshold: T,
    ) -> Box<dyn UmiAssigner> {
        self.build_assigner(edits, index_threshold.into(), None)
    }

    /// Create a new UMI assigner as [`Self::new_assigner_full`] does, sharing `pool` for parallel
    /// work.
    ///
    /// The pool is used by `Edit`, `Adjacency` and `Paired` ([`SimpleErrorUmiAssigner::with_pool`],
    /// [`AdjacencyUmiAssigner::with_pool`], [`PairedUmiAssigner::with_pool`]); `Identity` ignores
    /// it. Molecule ids are identical with or without it.
    ///
    /// # Parallel discovery
    ///
    /// Under the default policies, an edit, adjacency or paired position's neighbour-hash edge
    /// discovery runs on the pool when all four hold:
    ///
    /// 1. one or more mismatches (`edits >= 1`);
    /// 2. the position discovers by neighbour-hash: the sequential cost gate chose it, or, for
    ///    edit and adjacency, conditions 3 and 4 hold and either the position would otherwise
    ///    use the single-threaded N-gram index (one mismatch) or, at two or more, the gate's
    ///    terms hold with neighbour-hash's side divided by `min(T, C, 16) / 2` for a pool of `T`
    ///    threads and `C` UMIs per discovery chunk (`C > 1`; `POOLED_NH_SPEEDUP_DIVISOR`).
    ///    Never with [`IndexThreshold::Always`] or
    ///    [`IndexThreshold::Never`], which turn neighbour-hash off under the default
    ///    [`NeighbourHash::Auto`];
    /// 3. `U * neighbour_count(L, k) >= PAR_MIN_PROBES` (2^18 probes), for `U` distinct
    ///    UMIs of `L` bases;
    /// 4. the pool has more than one thread and builds (it is built on first use; a failed
    ///    build falls back to sequential).
    ///
    /// `Adjacency` also skips the pool, without building it, when a sample of its nodes
    /// predicts that their retained neighbours would pass the 2^24-entry cap (see "Parallel
    /// discovery" on [`AdjacencyUmiAssigner`]); it then looks each node's neighbours up on the
    /// calling thread. For example, at k=2 a position of two reads per UMI covering all
    /// 262,144 combinations of nine of 18 bases passes all four conditions, but is predicted
    /// to pass the cap. Adjacency and paired lists share one retention admission held through
    /// the graph walk; concurrent enumerations use on-demand lookup without waiting (see
    /// `NH_MAX_RETAINED_NEIGHBOURS` for the aggregate memory bound).
    ///
    /// At one or more mismatches, a paired position whose reverse-aware scan visits at least
    /// `PAR_MIN_SCAN_PAIRS` (2^18) count-eligible pairs, including assigned nodes, can use the
    /// pool under condition 4, whether it keeps the scan (its BFS rows of at least
    /// `PAR_MIN_SCAN_ROW` unassigned, count-eligible nodes are split over the pool) or the gate
    /// takes neighbour-hash instead (even below condition 3). Scan rows below the row floor
    /// run on the calling thread. Paired neighbour-hash still falls back to calling-thread
    /// lookup if the retained-entry prediction declines, shared retention admission is busy,
    /// or discovery exceeds the retained-entry cap.
    ///
    /// Otherwise neighbour-hash discovery runs on the calling thread. The pool runs it in
    /// chunks of UMIs and yields the edges in the sequential order, so molecule ids are the
    /// same either way; only speed changes.
    ///
    /// # Panics
    ///
    /// Panics if `edits` is non-zero with the `Identity` strategy.
    #[must_use]
    pub fn new_assigner_with_pool<T: Into<IndexThreshold>>(
        &self,
        edits: u32,
        index_threshold: T,
        pool: AssignerPool,
    ) -> Box<dyn UmiAssigner> {
        self.build_assigner(edits, index_threshold.into(), Some(pool))
    }

    /// The assigner for [`Self::new_assigner_full`] and [`Self::new_assigner_with_pool`], with
    /// `pool` attached to `Edit`, `Adjacency` and `Paired` when given.
    fn build_assigner(
        self,
        edits: u32,
        index_threshold: IndexThreshold,
        pool: Option<AssignerPool>,
    ) -> Box<dyn UmiAssigner> {
        match self {
            Strategy::Identity => {
                assert_eq!(edits, 0, "Edits should be zero when using the identity UMI assigner");
                Box::new(IdentityUmiAssigner::new())
            }
            // Edit's index crossover is further out than adjacency's, so the
            // shared `--index-threshold` is floored at `EDIT_INDEX_THRESHOLD`.
            // Asking edit for a lower value only buys a slower run; a higher one
            // is honoured.
            Strategy::Edit => {
                let assigner = SimpleErrorUmiAssigner::new_with_index_threshold(
                    edits,
                    index_threshold.floored_at(EDIT_INDEX_THRESHOLD),
                );
                Box::new(assigner.with_pool(pool))
            }
            Strategy::Adjacency => {
                let assigner = AdjacencyUmiAssigner::new(edits, index_threshold);
                Box::new(assigner.with_pool(pool))
            }
            Strategy::Paired => {
                let assigner = PairedUmiAssigner::new_with_index_threshold(edits, index_threshold);
                Box::new(assigner.with_pool(pool))
            }
        }
    }
}

/// Count mismatches between two sequences
///
/// Compares two sequences position by position and counts the number of positions where
/// the characters differ. If the sequences have different lengths, returns `usize::MAX`.
///
/// # Arguments
///
/// * `a` - First sequence
/// * `b` - Second sequence
///
/// # Returns
///
/// Number of mismatched positions, or `usize::MAX` if lengths differ.
///
/// # Examples
///
/// ```
/// use fgumi_umi::assigner::count_mismatches;
///
/// assert_eq!(count_mismatches("ACGT", "ACGT"), 0);
/// assert_eq!(count_mismatches("ACGT", "ACTT"), 1);
/// assert_eq!(count_mismatches("ACGT", "TGCA"), 4);
/// assert_eq!(count_mismatches("ACG", "ACGT"), usize::MAX);
/// ```
#[must_use]
pub fn count_mismatches(a: &str, b: &str) -> usize {
    if a.len() != b.len() {
        return usize::MAX;
    }
    a.as_bytes().iter().zip(b.as_bytes()).filter(|(x, y)| x != y).count()
}

/// Check that every UMI in a position group shares the same length.
///
/// Mirrors fgbio's `require(orderedNodes.forall(_.umi.length == umiLength),
/// "Multiple UMI lengths: ...")` in `GroupReadsByUmi` (and the `require` in
/// `Sequences.countMismatches`). [`count_mismatches`] returns [`usize::MAX`] for
/// UMIs of differing length, which every mismatch-based matcher reads as "no
/// match"; without this guard a differing-length UMI would silently form its own
/// molecule (under-grouping) instead of surfacing the malformed input as an
/// error the way fgbio does (tracker GRP-01).
///
/// `lengths` are base counts (dashes in paired UMIs excluded). For the
/// single-dash paired UMIs the `Paired` strategy enforces, the base count
/// differs iff the full `A-B` string length differs, so this matches fgbio's
/// string-length check. Assigners that skip invalid UMIs should pass only the
/// retained (encodable) UMIs' lengths, so the guard mirrors fgbio's per-group
/// check over the UMIs it actually groups.
///
/// # Errors
///
/// Returns `"Multiple UMI lengths: {lengths}"` if any length differs from the
/// first, where `{lengths}` lists every distinct length in ascending order (e.g.
/// `"Multiple UMI lengths: 5, 6"`), so the message does not depend on the order
/// the UMIs were counted in.
pub fn check_uniform_umi_length(lengths: impl IntoIterator<Item = usize>) -> Result<()> {
    let mut lengths = lengths.into_iter();
    let Some(expected) = lengths.next() else { return Ok(()) };
    let Some(differing) = lengths.by_ref().find(|&len| len != expected) else { return Ok(()) };
    let distinct: BTreeSet<usize> = [expected, differing].into_iter().chain(lengths).collect();
    let listed: Vec<String> = distinct.iter().map(ToString::to_string).collect();
    bail!("Multiple UMI lengths: {}", listed.join(", "))
}

/// Hint appended to the mixed-length error for the single-UMI strategies (edit, adjacency).
pub const MIN_UMI_LENGTH_HINT: &str = "(use --min-umi-length to truncate UMIs to a common length)";

/// [`check_uniform_umi_length`] for the single-UMI strategies (edit, adjacency).
///
/// The message starts with fgbio's `"Multiple UMI lengths: ..."` wording and ends with
/// [`MIN_UMI_LENGTH_HINT`]. The paired strategy calls [`check_uniform_umi_length`] directly,
/// because `group` and `dedup` reject `--min-umi-length` for it.
///
/// # Errors
///
/// Returns `"Multiple UMI lengths: {lengths} {MIN_UMI_LENGTH_HINT}"` if any length differs.
pub fn check_uniform_single_umi_length(lengths: impl IntoIterator<Item = usize>) -> Result<()> {
    check_uniform_umi_length(lengths).map_err(|e| anyhow::anyhow!("{e} {MIN_UMI_LENGTH_HINT}"))
}

/// Assign molecules to a pool whose encodable UMIs do not share one [`DashLayout`], one
/// layout at a time.
///
/// UMIs are only ever compared within a layout: with the same length and the same dash
/// positions, their dash-delimited segments have the same lengths, so no base is compared
/// across a segment boundary. Within a layout `BitEnc` comparison is exact, so
/// `assign_bucket` can be the caller's ordinary single-layout path.
///
/// `assign_bucket` is called once per layout, in ascending layout order, and then once for
/// the UMIs [`encode_single_umi`] rejects, if there are any. It gets the bucket's UMIs in
/// input order and must return exactly one id per UMI, with no id also returned for another
/// bucket.
///
/// # Errors
///
/// Returns `Multiple UMI lengths: ...` if the encodable UMIs have more than one base count,
/// before any bucket is assigned; the first error `assign_bucket` returns; or an error if
/// `assign_bucket` returns the wrong number of ids for a bucket, or an id it also returned for
/// an earlier bucket.
pub(crate) fn assign_per_layout<F>(
    raw_umis: &[Umi],
    mut assign_bucket: F,
) -> Result<Vec<MoleculeId>>
where
    F: FnMut(&[Umi]) -> Result<Vec<MoleculeId>>,
{
    let mut buckets: BTreeMap<DashLayout, Vec<usize>> = BTreeMap::new();
    let mut unencodable: Vec<usize> = Vec::new();
    let mut base_counts: BTreeSet<usize> = BTreeSet::new();
    for (i, umi) in raw_umis.iter().enumerate() {
        match encode_single_umi(umi).zip(DashLayout::of(umi)) {
            Some((encoding, layout)) => {
                base_counts.insert(encoding.len());
                buckets.entry(layout).or_default().push(i);
            }
            None => unencodable.push(i),
        }
    }
    check_uniform_single_umi_length(base_counts)?;

    let mut ids = vec![MoleculeId::None; raw_umis.len()];
    // Ids handed out for earlier buckets; this path runs only for mixed-layout pools.
    let mut used: HashSet<MoleculeId> = HashSet::new();
    let unencodable = (!unencodable.is_empty()).then_some(&unencodable);
    for indices in buckets.values().chain(unencodable) {
        let bucket: Vec<Umi> = indices.iter().map(|&i| raw_umis[i].clone()).collect();
        let bucket_ids = assign_bucket(&bucket)?;
        ensure!(
            bucket_ids.len() == bucket.len(),
            "assign_per_layout: got {} molecule ids for a bucket of {} UMIs",
            bucket_ids.len(),
            bucket.len()
        );
        let distinct: HashSet<MoleculeId> = bucket_ids.iter().copied().collect();
        ensure!(
            distinct.is_disjoint(&used),
            "assign_per_layout: a molecule id was returned for two dash layouts"
        );
        used.extend(distinct);
        for (&i, id) in indices.iter().zip(bucket_ids) {
            ids[i] = id;
        }
    }
    Ok(ids)
}

/// The `(umi, bases)` pairs [`has_uniform_dash_layout`] reads, for the UMIs whose encoding (from
/// [`encode_single_umi`]) is `Some`.
fn encoded_pairs<'a>(
    umis: &'a [Umi],
    encodings: &'a [Option<BitEnc>],
) -> impl Iterator<Item = (&'a [u8], usize)> {
    umis.iter().zip(encodings).filter_map(|(umi, enc)| enc.map(|enc| (umi.as_bytes(), enc.len())))
}

/// Build the per-input `MoleculeId` vector, resolving each raw UMI with `resolve` and falling
/// back to a per-string molecule for the ones `resolve` cannot place.
///
/// `resolve` is called with each UMI's position in `raw_umis` and the UMI itself. It returns
/// `Some(id)` for a UMI that the strategy grouped (an encodable/valid UMI) and `None` for one it
/// could not (a non-`BitEnc`-encodable, invalid UMI). The position lets callers read a
/// precomputed per-UMI encoding instead of re-deriving it inside the closure. Every distinct invalid
/// UMI string gets its own molecule from `mint`, with identical (case-folded) invalid strings
/// sharing -- mirroring fgbio's `Map[Umi, MoleculeId]`, where every UMI it sees is assigned a
/// molecule and identical strings collapse. This ensures an invalid UMI never joins a valid
/// molecule, whether or not the assigner runs on a pool.
fn assign_with_invalid_fallback(
    raw_umis: &[Umi],
    mut resolve: impl FnMut(usize, &str) -> Option<MoleculeId>,
    mut mint: impl FnMut() -> MoleculeId,
) -> Vec<MoleculeId> {
    let mut invalid_to_id: AHashMap<String, MoleculeId> =
        AHashMap::with_hasher(crate::hashing::deterministic_state());
    raw_umis
        .iter()
        .enumerate()
        .map(|(idx, umi)| {
            resolve(idx, umi).unwrap_or_else(|| {
                *invalid_to_id.entry(umi.to_uppercase()).or_insert_with(&mut mint)
            })
        })
        .collect()
}

/// Check if two UMI sequences match within a maximum mismatch threshold.
///
/// This is an optimized version that exits early when the mismatch count exceeds
/// the threshold, avoiding unnecessary comparisons. Use this instead of
/// `count_mismatches(a, b) <= max` when you only need a boolean result.
///
/// # Arguments
///
/// * `a` - First UMI sequence
/// * `b` - Second UMI sequence
/// * `max_mismatches` - Maximum number of allowed mismatches
///
/// # Returns
///
/// `true` if the sequences are the same length and differ by at most `max_mismatches`
/// positions, `false` otherwise.
///
/// # Examples
///
/// ```
/// use fgumi_umi::assigner::matches_within_threshold;
///
/// assert!(matches_within_threshold("ACGT", "ACGT", 1));
/// assert!(matches_within_threshold("ACGT", "ACTT", 1));
/// assert!(!matches_within_threshold("ACGT", "AATT", 1));
/// assert!(!matches_within_threshold("ACG", "ACGT", 1)); // different lengths
/// ```
///
/// # Panics
///
/// Does not panic in practice; internal slice indexing is guaranteed by length checks.
#[must_use]
pub fn matches_within_threshold(a: &str, b: &str, max_mismatches: usize) -> bool {
    if a.len() != b.len() {
        return false;
    }

    let a_bytes = a.as_bytes();
    let b_bytes = b.as_bytes();
    let len = a_bytes.len();
    let too_many = max_mismatches + 1;
    let mut mismatches = 0;

    // Process 8 bytes at a time using u64 XOR (finds differing bytes quickly)
    let chunks = len / 8;
    for i in 0..chunks {
        let offset = i * 8;
        // Safe: we know offset + 8 <= len because i < chunks = len / 8
        let a_chunk = u64::from_ne_bytes(
            a_bytes[offset..offset + 8].try_into().expect("slice is exactly 8 bytes"),
        );
        let b_chunk = u64::from_ne_bytes(
            b_bytes[offset..offset + 8].try_into().expect("slice is exactly 8 bytes"),
        );
        let diff = a_chunk ^ b_chunk;
        if diff != 0 {
            // Count differing bytes in this chunk
            // Each differing byte contributes at least 1 to popcount of byte-masked diff
            for j in 0..8 {
                if (diff >> (j * 8)) & 0xFF != 0 {
                    mismatches += 1;
                    if mismatches >= too_many {
                        return false;
                    }
                }
            }
        }
    }

    // Handle remaining bytes
    for i in (chunks * 8)..len {
        if a_bytes[i] != b_bytes[i] {
            mismatches += 1;
            if mismatches >= too_many {
                return false;
            }
        }
    }

    true
}

/// Trait for UMI assignment strategies
///
/// Defines the interface for assigning molecular identifiers to reads based on their UMI
/// sequences. Implementations provide different strategies for grouping UMIs that may
/// differ due to sequencing errors.
///
/// All implementations must be thread-safe (`Send + Sync`) to enable parallel processing.
pub trait UmiAssigner: Send + Sync {
    /// Assign molecule IDs to UMIs
    ///
    /// Takes a slice of raw UMI sequences and returns a Vec where `result[i]` is the
    /// `MoleculeId` assigned to `raw_umis[i]`. UMIs that should be grouped together will
    /// receive the same molecule ID.
    ///
    /// # Arguments
    ///
    /// * `raw_umis` - Slice of UMI sequences to assign. May contain duplicates.
    ///
    /// # Returns
    ///
    /// `Ok(Vec<MoleculeId>)` where `result[i]` is the assignment for `raw_umis[i]`.
    ///
    /// # Errors
    ///
    /// Returns an error if the UMIs cannot be grouped together, e.g. when a
    /// mismatch-based strategy is given UMIs of differing lengths (see
    /// [`check_uniform_umi_length`]) or the paired strategy is given a UMI
    /// without exactly one `-`.
    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>>;

    /// Reset any internal per-run state (e.g. a monotonic molecule-id counter)
    /// so the assigner can be reused across batches within one chain run.
    ///
    /// Default is a no-op; assigners that carry a counter override this to zero
    /// it. See `chains/commands/{group,dedup}.rs`, which reset the assigner
    /// between position groups.
    fn reset(&self) {}

    /// Check if two UMIs are the same
    ///
    /// Default implementation uses simple string equality. Override for custom
    /// matching logic (e.g., treating A-B equal to B-A in paired UMIs).
    ///
    /// # Arguments
    ///
    /// * `a` - First UMI
    /// * `b` - Second UMI
    ///
    /// # Returns
    ///
    /// `true` if the UMIs should be considered the same, `false` otherwise.
    fn is_same_umi(&self, a: &str, b: &str) -> bool {
        a == b
    }

    /// Get canonical form of UMI
    ///
    /// Returns a canonical representation of the UMI for comparison and deduplication.
    /// Default implementation returns the UMI unchanged. Override to implement custom
    /// canonicalization (e.g., lexical ordering for paired UMIs).
    ///
    /// # Arguments
    ///
    /// * `umi` - UMI sequence to canonicalize
    ///
    /// # Returns
    ///
    /// Canonical form of the UMI
    fn canonicalize(&self, umi: &str) -> String {
        umi.to_string()
    }

    /// Whether to split templates by pair orientation
    ///
    /// Returns `true` if templates should be split based on whether read pairs are in
    /// F1R2 or F2R1 orientation. Returns `false` for paired UMI strategies where both
    /// orientations are intentionally combined.
    ///
    /// # Returns
    ///
    /// `true` if templates should be split by orientation, `false` otherwise.
    fn split_templates_by_pair_orientation(&self) -> bool {
        true
    }

    /// Whether this assigner groups only identical UMIs: the identity strategy, or a
    /// mismatch-based single-UMI strategy with zero edits.
    ///
    /// With `--min-umi-length`, `group` and `dedup` split such an assigner's UMIs by their
    /// first `--min-umi-length` bases and truncate each split on its own, matching fgbio's
    /// `GroupReadsByUmi.assignUmiGroups`. Default `false`. The paired strategy keeps the
    /// default because it rejects `--min-umi-length`.
    fn groups_identical_umis_only(&self) -> bool {
        false
    }

    /// Downcast to concrete type (for pattern matching)
    ///
    /// Returns a reference to the trait object as `Any`, enabling runtime type checking
    /// and downcasting to concrete types.
    ///
    /// # Returns
    ///
    /// Reference to self as `&dyn Any`
    fn as_any(&self) -> &dyn Any;
}

/// Identity UMI assigner - only exact matches
///
/// Groups reads only when their UMI sequences are identical (after converting to uppercase).
/// This is the fastest strategy but provides no error correction. Each unique UMI sequence
/// is assigned a separate molecule ID.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct IdentityUmiAssigner {
    counter: AtomicU64,
}

impl IdentityUmiAssigner {
    /// Create a new identity UMI assigner
    ///
    /// # Returns
    ///
    /// A new `IdentityUmiAssigner` instance with counter initialized to 0.
    #[must_use]
    pub fn new() -> Self {
        Self { counter: AtomicU64::new(0) }
    }

    /// Generate the next unique molecule ID
    ///
    /// Atomically increments the counter and returns the previous value.
    ///
    /// # Returns
    ///
    /// A unique molecule ID as u64
    fn next_id(&self) -> u64 {
        self.counter.fetch_add(1, Ordering::SeqCst)
    }
}

impl Default for IdentityUmiAssigner {
    fn default() -> Self {
        Self::new()
    }
}

impl UmiAssigner for IdentityUmiAssigner {
    fn reset(&self) {
        self.counter.store(0, Ordering::SeqCst);
    }

    fn groups_identical_umis_only(&self) -> bool {
        true
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Uppercase each UMI once and collect unique canonicals
        let canonicals: Vec<String> = raw_umis.iter().map(|umi| umi.to_uppercase()).collect();
        let mut unique_canonicals: Vec<&str> =
            canonicals.iter().map(String::as_str).collect::<HashSet<_>>().into_iter().collect();

        // Sort for deterministic ID assignment
        unique_canonicals.sort_unstable();

        // Assign IDs in sorted order
        let canonical_to_id: HashMap<&str, MoleculeId> = unique_canonicals
            .into_iter()
            .map(|c| (c, MoleculeId::Single(self.next_id())))
            .collect();

        // Build result Vec indexed by input position
        Ok(canonicals.iter().map(|c| canonical_to_id[c.as_str()]).collect())
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// Disjoint-set forest over UMI indices, used to build connected components.
///
/// Path halving plus union by size, so a group of `n` UMIs costs effectively
/// `O(n)` for the merges regardless of the order edges arrive in — which is what
/// makes the indexed and unindexed neighbour searches interchangeable.
struct UnionFind {
    parent: Vec<usize>,
    size: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect(), size: vec![1; n] }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let (mut ra, mut rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        if self.size[ra] < self.size[rb] {
            std::mem::swap(&mut ra, &mut rb);
        }
        self.parent[rb] = ra;
        self.size[ra] += self.size[rb];
    }
}

/// Simple error-tolerant UMI assigner
///
/// Groups UMIs that are within a specified edit distance using a simple clustering algorithm.
/// When a new UMI is encountered, it is compared against existing groups. If it matches any
/// UMI in a group, it is added to that group. If it matches multiple groups, those groups
/// are merged. This can lead to transitive clustering where UMIs are grouped together even
/// if they differ by more than the threshold. UMIs with different dash layouts are never
/// grouped.
///
/// # Algorithm
///
/// 1. For each UMI, find all existing groups that contain at least one UMI within threshold
/// 2. If no matches, create a new group
/// 3. If one match, add to that group
/// 4. If multiple matches, merge all matching groups
///
/// # Case sensitivity
///
/// UMI matching is case-insensitive: bases are folded to uppercase before comparison.
///
/// # Parallel discovery
///
/// With a shared [`AssignerPool`] attached ([`Self::with_pool`]), a large neighbour-hash edge
/// discovery at one or more mismatches runs on that pool; see
/// [`Strategy::new_assigner_with_pool`] for when. Molecule ids are the same either way.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct SimpleErrorUmiAssigner {
    max_mismatches: u32,
    index_threshold: IndexThreshold,
    neighbour_hash: NeighbourHash,
    discovery: DiscoveryRouting,
    counter: AtomicU64,
}

impl SimpleErrorUmiAssigner {
    /// Create a new simple error-tolerant UMI assigner using edit's own N-gram
    /// index threshold ([`EDIT_INDEX_THRESHOLD`]), which is higher than the
    /// shared [`DEFAULT_INDEX_THRESHOLD`] because edit's crossover is further out.
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed between UMIs in the same group
    ///
    /// # Returns
    ///
    /// A new `SimpleErrorUmiAssigner` instance
    #[must_use]
    pub fn new(max_mismatches: u32) -> Self {
        Self::new_with_index_threshold(max_mismatches, EDIT_INDEX_THRESHOLD)
    }

    /// Create a new simple error-tolerant UMI assigner with an explicit N-gram
    /// index threshold.
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed between UMIs in the same group
    /// * `index_threshold` - When to build the N-gram index rather than merge UMIs
    ///   into sets pairwise. Consulted only once a position exceeds
    ///   `MERGE_DEFER_POINT` distinct UMIs, so every [`IndexThreshold::MinUmis`] at
    ///   or below `MERGE_DEFER_POINT` — including `0` — behaves identically, as does
    ///   [`IndexThreshold::Always`]. [`IndexThreshold::Never`] never indexes. Under the
    ///   default [`NeighbourHash::Auto`], an explicit `Always` or `Never` also turns
    ///   neighbour-hash discovery off.
    #[must_use]
    pub fn new_with_index_threshold<T: Into<IndexThreshold>>(
        max_mismatches: u32,
        index_threshold: T,
    ) -> Self {
        Self {
            max_mismatches,
            index_threshold: index_threshold.into(),
            neighbour_hash: NeighbourHash::default(),
            discovery: DiscoveryRouting::default(),
            counter: AtomicU64::new(0),
        }
    }

    /// Set when edges are discovered by neighbour-hash (default [`NeighbourHash::Auto`]).
    /// Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_neighbour_hash(mut self, policy: NeighbourHash) -> Self {
        self.neighbour_hash = policy;
        self
    }

    /// Share `pool` for parallel neighbour-hash discovery (see "Parallel discovery" on the type);
    /// `None` detaches it. The pool is built only when a discovery is first sent to it.
    /// Molecule ids are identical with or without it.
    #[must_use]
    pub fn with_pool(mut self, pool: impl Into<Option<AssignerPool>>) -> Self {
        self.discovery.pool = pool.into();
        self
    }

    /// Set when a neighbour-hash discovery runs on the attached pool (default
    /// [`ParallelDiscovery::Auto`]). Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_parallel_discovery(mut self, policy: ParallelDiscovery) -> Self {
        self.discovery.policy = policy;
        self
    }

    /// Whether neighbour-hash could ever be chosen at `max_mismatches`, i.e. whether
    /// `assign` must track distinct UMIs and defer merging so the choice can be made.
    /// Under [`NeighbourHash::Auto`], false with an explicit [`IndexThreshold::Always`] or
    /// [`IndexThreshold::Never`] (see [`NeighbourHash::possible`]).
    fn neighbour_hash_possible(&self) -> bool {
        self.neighbour_hash.possible(self.max_mismatches, self.index_threshold)
    }

    /// Whether a deferred position of `distinct` UMIs of `len` bases (the `BitEnc` base
    /// count, not the string length, which includes dashes) discovers its edges by
    /// neighbour-hash: [`NeighbourHash::chooses`] with [`Self::uses_index`] and
    /// [`EDIT_NH_K2_COST`] at two mismatches or [`EDIT_NH_K3_COST`] above. At one mismatch it
    /// only ever replaces the index. With a pool attached it is also taken where the pool would
    /// run it: at one mismatch in place of the index
    /// ([`DiscoveryRouting::pooled_k1_prefers_neighbour_hash`]), and at two or more when the
    /// same terms hold with neighbour-hash's side divided by the pool's modelled speedup
    /// ([`DiscoveryRouting::pooled_multi_prefers_neighbour_hash`]).
    fn uses_neighbour_hash(&self, distinct: usize, len: usize) -> bool {
        // Read only at two or more mismatches; at one, `chooses` uses the k=1 index cost.
        let multi_mismatch_cost = match self.max_mismatches {
            2 => MultiMismatchCost::edit(EDIT_NH_K2_COST),
            _ => MultiMismatchCost::edit(EDIT_NH_K3_COST),
        };
        let uses_index = self.uses_index(distinct);
        self.neighbour_hash.chooses(
            self.max_mismatches,
            self.index_threshold,
            distinct,
            len,
            uses_index,
            multi_mismatch_cost,
        ) || self.discovery.pooled_k1_prefers_neighbour_hash(
            self.neighbour_hash,
            self.index_threshold,
            self.max_mismatches,
            uses_index,
            (distinct, len),
            || true,
        ) || self.discovery.pooled_multi_prefers_neighbour_hash(
            self.neighbour_hash,
            self.max_mismatches,
            self.index_threshold,
            (distinct, len),
            multi_mismatch_cost,
            || true,
        )
    }

    /// Whether the edit strategy consults its N-gram index at all, at `max_mismatches`.
    ///
    /// This is the single source of truth for edit's edit-distance gate on the index:
    /// `assign` defers merging when it holds (or when neighbour-hash is possible),
    /// [`Self::uses_index`] folds it in to decide the index, and
    /// [`Strategy::can_use_index`] reports it to the CLI. Binding all three to one
    /// predicate is deliberate — when the gate lived only in `assign` as a bare
    /// `max_mismatches == 1`, the docs, the startup log line and the index/scan parity
    /// test all drifted into claiming the opposite.
    ///
    /// [`NgramIndex`] itself is not so limited: it partitions into `max_mismatches + 1`
    /// pieces and its pigeonhole recall holds at any distance. The restriction is a
    /// measured one, not a capability one — [`EDIT_INDEX_THRESHOLD`]'s crossover was
    /// measured at one mismatch only, and above it the index loses: the pieces get too
    /// short to be selective (4 bases at k=1 but 2 at k=2 for an 8-base UMI) while
    /// single linkage collapses the group into one component, which makes the set-merge's
    /// early-exiting scan *cheaper*. Widening this needs a `-e 2`/`-e 3` benchmark arm
    /// first; `benches/umi_assigner_threshold.rs` sweeps one mismatch only.
    #[must_use]
    pub const fn indexes_at_edit_distance(max_mismatches: u32) -> bool {
        max_mismatches == 1
    }

    /// Whether a position group of `num_umis` distinct UMIs is *eligible* to be matched
    /// through the N-gram index rather than by merging UMIs into sets pairwise.
    ///
    /// As for [`AdjacencyUmiAssigner::uses_index`], this is the threshold *and* an
    /// edit-distance condition: see [`Self::indexes_at_edit_distance`]. (The paired
    /// strategy is the only one with no such condition — see
    /// [`PairedUmiAssigner::uses_index`].)
    ///
    /// Eligibility is necessary but not sufficient. The index is only *reached* once a
    /// position exceeds `MERGE_DEFER_POINT` distinct UMIs; neighbour-hash, when its cost
    /// gate picks it (only ever under a numeric threshold with the default policy), then
    /// pre-empts the index; and `NgramIndex::from_encoded` declines UMIs too short to split
    /// into `max_mismatches + 1` pieces — after which the paused set-merge resumes. Dashed
    /// UMIs are indexed on their bases (see `components_via_index`); non-encodable UMIs never
    /// reach the index.
    #[must_use]
    pub fn uses_index(&self, num_umis: usize) -> bool {
        self.index_threshold.admits(num_umis) && Self::indexes_at_edit_distance(self.max_mismatches)
    }

    /// Add one UMI to the accumulated groups, merging any it bridges.
    ///
    /// This is the incremental single-linkage step: find every existing group
    /// holding a UMI within `max_mismatches`, and fold them together with this
    /// one. `any()` stops at a group's first match, so a lightly-clustered
    /// position costs about `distinct x groups` rather than `distinct^2 / 2`.
    fn merge_umi_into_sets(umi: &Umi, max_mismatches: u32, umi_sets: &mut Vec<BTreeSet<Umi>>) {
        let mut matched_sets = Vec::new();

        // Find all sets that match this UMI
        for (idx, set) in umi_sets.iter().enumerate() {
            if set.iter().any(|other| matches_within_threshold(other, umi, max_mismatches as usize))
            {
                matched_sets.push(idx);
            }
        }

        match matched_sets.len() {
            0 => {
                // No matches - create new set
                umi_sets.push(BTreeSet::from([umi.clone()]));
            }
            1 => {
                // One match - add to that set
                umi_sets[matched_sets[0]].insert(umi.clone());
            }
            _ => {
                // Collect UMIs from all matched sets
                let mut merged = BTreeSet::from([umi.clone()]);

                for &idx in matched_sets.iter().rev() {
                    let set = umi_sets.remove(idx);
                    merged.extend(set);
                }

                umi_sets.push(merged);
            }
        }
    }

    /// Build the components for a group diverse enough to index, if the index
    /// can be built at all.
    ///
    /// An N-gram index supplies each UMI's exact neighbours -- `find_within_encoded`
    /// verifies each candidate's Hamming distance before returning it -- and
    /// union-find assembles them. The index is built over `distinct` and queried
    /// with `distinct`: indexing a subset while querying the whole set would
    /// under-merge.
    ///
    /// `distinct` pairs each distinct UMI with its encoding from [`encode_single_umi`],
    /// which drops dashes, and the index compares only those bases. That is exact because
    /// `assign` reaches here only for a pool with one dash layout (a mixed pool is split by
    /// [`assign_per_layout`] first): every UMI has its dashes at the same positions, so
    /// its string Hamming distance to another equals the distance between their bases.
    ///
    /// Returns `None` when [`NgramIndex::from_encoded`] declines, which for one dash
    /// layout happens only for UMIs of at most one base (too short to partition, and too
    /// few to pass `MERGE_DEFER_POINT`); the caller then resumes the paused incremental
    /// merge, exactly as below the crossover.
    fn components_via_index(&self, distinct: &[(&Umi, BitEnc)]) -> Option<Vec<usize>> {
        debug_assert!(
            has_uniform_dash_layout(distinct.iter().map(|(umi, enc)| (umi.as_bytes(), enc.len()))),
            "the edit index compares bases only, so it must only see one dash layout"
        );
        let encoded: Vec<(usize, BitEnc)> =
            distinct.iter().enumerate().map(|(i, &(_, enc))| (i, enc)).collect();
        let index = NgramIndex::from_encoded(&encoded, self.max_mismatches)?;
        #[cfg(test)]
        index_probe::record();

        let edges = distinct.iter().enumerate().flat_map(|(i, (_, enc))| {
            index
                .find_within_encoded(enc, self.max_mismatches)
                .into_iter()
                .map(move |(j, _)| (i, j))
        });
        Some(Self::components_from_edges(distinct.len(), edges))
    }

    /// Build the components by neighbour-hash: every pair within `max_mismatches` comes from
    /// [`discover_edges_on`] and goes straight into union-find as it is found (no edge list is
    /// held beyond one pooled chunk's), exactly as in [`Self::components_via_index`].
    ///
    /// `discover_edges` needs distinct UMIs of one length. `assign` reaches here only for one
    /// dash layout of distinct upper-cased UMIs, so their encodings are distinct and share a
    /// base count, and base distance equals string distance (see `components_via_index`).
    fn components_via_neighbour_hash(&self, distinct: &[(&Umi, BitEnc)]) -> Vec<usize> {
        debug_assert!(
            has_uniform_dash_layout(distinct.iter().map(|(umi, enc)| (umi.as_bytes(), enc.len()))),
            "neighbour-hash compares bases only, so it must only see one dash layout"
        );
        #[cfg(test)]
        neighbour_hash_probe::record();

        let encoded: Vec<BitEnc> = distinct.iter().map(|&(_, enc)| enc).collect();
        let pool = self.discovery.pool_for(
            self.max_mismatches,
            encoded.len(),
            encoded.first().map_or(0, BitEnc::len),
        );
        Self::components_from_edges(
            distinct.len(),
            discover_edges_on(pool, &encoded, self.max_mismatches, None),
        )
    }

    /// The connected components of `n` distinct UMIs under `edges` (pairs of indices in
    /// `0..n`), assembled by union-find: element `i` is the root index of UMI `i`'s
    /// component, so two UMIs share a component exactly when they share a root. Roots are
    /// arbitrary members; [`Self::number_components`] numbers them by smallest UMI.
    fn components_from_edges(
        n: usize,
        edges: impl IntoIterator<Item = (usize, usize)>,
    ) -> Vec<usize> {
        let mut components = UnionFind::new(n);
        for (i, j) in edges {
            components.union(i, j);
        }
        (0..n).map(|i| components.find(i)).collect()
    }

    /// The molecule of each distinct UMI, given each one's component root (from
    /// [`Self::components_from_edges`]).
    ///
    /// Components are numbered from [`Self::next_id`] in the string order of their smallest
    /// UMI, exactly as `assign` numbers its string sets: walking the distinct UMIs in string
    /// order, a component's first member met is its smallest. The strings are compared once,
    /// in one sort of indices, rather than cloned into per-component sets.
    fn number_components(&self, distinct: &[(&Umi, BitEnc)], roots: &[usize]) -> Vec<MoleculeId> {
        debug_assert_eq!(distinct.len(), roots.len());
        // Sort on each UMI's first eight bytes, big-endian and zero-padded, held inline so most
        // comparisons touch no string; equal prefixes fall back to the whole string. UMIs hold
        // no NUL byte, so the padded prefixes order exactly as the strings do, and distinct
        // strings never tie, so an unstable sort gives the one string order.
        let mut by_umi: Vec<(u64, usize)> = distinct
            .iter()
            .enumerate()
            .map(|(i, (umi, _))| {
                let mut prefix = [0_u8; 8];
                let bytes = umi.as_bytes();
                let n = bytes.len().min(8);
                prefix[..n].copy_from_slice(&bytes[..n]);
                (u64::from_be_bytes(prefix), i)
            })
            .collect();
        by_umi.sort_unstable_by(|&(pa, a), &(pb, b)| {
            pa.cmp(&pb).then_with(|| distinct[a].0.cmp(distinct[b].0))
        });

        let mut root_id: Vec<Option<MoleculeId>> = vec![None; distinct.len()];
        for &(_, i) in &by_umi {
            root_id[roots[i]].get_or_insert_with(|| MoleculeId::Single(self.next_id()));
        }
        roots.iter().map(|&root| root_id[root].expect("every root is numbered")).collect()
    }

    /// Generate the next unique molecule ID
    ///
    /// Atomically increments the counter and returns the previous value.
    ///
    /// # Returns
    ///
    /// A unique molecule ID as u64
    fn next_id(&self) -> u64 {
        self.counter.fetch_add(1, Ordering::SeqCst)
    }
}

impl UmiAssigner for SimpleErrorUmiAssigner {
    fn reset(&self) {
        self.counter.store(0, Ordering::SeqCst);
    }

    fn groups_identical_umis_only(&self) -> bool {
        self.max_mismatches == 0
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Match case-insensitively: `BitEnc` encodes the uppercase form, so folding case here
        // keeps the string scan and the encoded neighbour search in agreement on mixed-case
        // input. It is a no-op for the uppercase UMIs the CLI emits.
        let upper_umis: Vec<Umi> = raw_umis.iter().map(|umi| umi.to_uppercase()).collect();

        // Encode each UMI exactly once and reuse the result for both the dash-layout check below
        // and the per-UMI encodability check in the matching loop. `BitEnc` is a 16-byte `Copy`
        // struct, so caching it costs less than re-running the per-byte encode twice.
        // `encode_single_umi` decides encodability for every edit/adjacency assigner (a UMI over
        // 64 characters, possible only with dashes, is non-encodable).
        let encodings: Vec<Option<BitEnc>> =
            upper_umis.iter().map(|umi| encode_single_umi(umi)).collect();

        // UMIs are only compared within one dash layout (the same length, with dashes at the
        // same positions). Every real UMI kit has one layout, and the check costs O(dashes)
        // per UMI. A pool that mixes layouts is assigned one layout at a time. A pool whose
        // encodable UMIs differ in base count is never uniform, so the `Multiple UMI lengths`
        // error is raised there, in `assign_per_layout`. It covers only the encodable UMIs,
        // so mixed valid and invalid input such as ["AAAA", "NNN"] does not fail (GRP-01).
        if !has_uniform_dash_layout(encoded_pairs(&upper_umis, &encodings)) {
            return assign_per_layout(raw_umis, |bucket| self.assign(bucket));
        }

        // Group the distinct UMIs into connected components under the
        // "within `max_mismatches`" relation, in a single pass over the records.
        //
        // Two methods, and which one is right depends on the *distinct* UMI
        // count -- which is not known until the position has been read:
        //
        // - The incremental set-merge. It is not an all-pairs scan: it walks the
        //   existing sets and `any()` stops at a set's first match, so a
        //   lightly-clustered position costs about `distinct x sets`.
        // - An N-gram index plus union-find, once the position is diverse enough
        //   for the quadratic term to dominate (`index_threshold`).
        //
        // The count arriving late is the whole difficulty. Pre-counting in a
        // separate pass would cost every position, including the many that never
        // index. So merging runs immediately and simply *pauses* at
        // `MERGE_DEFER_POINT` -- far below the decision point -- after which the
        // loop only collects. Then little work is in flight whichever way the
        // count lands:
        //
        // - below `index_threshold`, the merge resumes from where it paused, and
        //   because the set-merge is incremental and order-independent nothing is
        //   repeated;
        // - at or above it, the only waste is having merged `MERGE_DEFER_POINT`
        //   UMIs the slow way.
        //
        // Pausing *at* the decision point instead measured 32% slower at 213
        // distinct UMIs: merging 200 of them is most of the work for a position
        // holding 213, so it gets paid for twice.
        //
        // A third method, neighbour-hash, enumerates each UMI's neighbours and looks
        // them up; it wins once the pool is large relative to the neighbourhood
        // (`uses_neighbour_hash`). It is chosen at the same deferred decision point,
        // before the index.
        //
        // The defer gate is `can_defer`: `distinct` is tracked, and merging paused,
        // only when indexing or neighbour-hash is possible at all, so when neither is
        // (e.g. `max_mismatches != 1` with `--index-threshold always` or `never`, or
        // `max_mismatches != 1` under `NeighbourHash::Never`) the position pays nothing
        // for any of this.
        //
        // `test_edit_matches_brute_force_across_regimes` checks all three
        // regimes against an independent oracle.
        //
        // The index decision alone is bound to `indexes_at_edit_distance` (through
        // `uses_index`), not to a bare `max_mismatches == 1` written out here, so that
        // `Strategy::can_use_index` (which the CLI validates `--index-threshold always`
        // against) reports exactly when this branch can index.
        let can_defer =
            Self::indexes_at_edit_distance(self.max_mismatches) || self.neighbour_hash_possible();
        let mut distinct: Vec<(&Umi, BitEnc)> = Vec::new();
        // Each distinct valid UMI's index in first-seen order (its index in `distinct` when
        // `can_defer`), so that a rebuilt group's components are numbered by index, not by
        // string. Invalid UMIs are never keys. Only looked up, never iterated, so neither the
        // hasher nor the capacity can change any id. The reservation is capped because reads
        // can far outnumber distinct UMIs (a deep position of one UMI would otherwise reserve
        // a bucket per read); the map grows as distinct UMIs arrive.
        let mut seen: AHashMap<&str, u32> = AHashMap::with_capacity_and_hasher(
            upper_umis.len().min(EDIT_SEEN_INITIAL_CAPACITY),
            crate::hashing::deterministic_state(),
        );
        let mut umi_sets: Vec<BTreeSet<Umi>> = Vec::new();
        let mut deferred = false;

        for (idx, umi) in upper_umis.iter().enumerate() {
            // Skip invalid (non-encodable) UMIs: they cannot be reliably compared (BitEnc
            // can't represent them) and are left unassigned (MoleculeId::None). Without this,
            // a same-length invalid UMI such as "ACGN" would string-match a valid neighbour
            // like "ACGT" within threshold and silently group with it, diverging from the
            // encoded neighbour search (which cannot see "ACGN" at all).
            let Some(encoding) = encodings[idx] else {
                continue;
            };

            // Skip duplicate UMIs - they're already in a set
            let next = u32::try_from(seen.len()).expect("fewer than u32::MAX distinct UMIs");
            if *seen.entry(umi.as_str()).or_insert(next) != next {
                continue;
            }

            if can_defer {
                distinct.push((umi, encoding));

                if !deferred && distinct.len() > MERGE_DEFER_POINT {
                    // Enough diversity that this *might* end up indexed or
                    // matched by neighbour-hash. Stop
                    // merging and just keep collecting, so that little work is
                    // in flight whichever way the count lands. Nothing is
                    // discarded: if the group turns out to be small the merge
                    // resumes below from exactly here.
                    //
                    // The test is `>` so that exactly `MERGE_DEFER_POINT` UMIs
                    // have been merged when it fires -- this UMI is the first
                    // deferred one, and the resume slice starts at its index.
                    deferred = true;
                }

                if deferred {
                    continue;
                }
            }

            Self::merge_umi_into_sets(umi, self.max_mismatches, &mut umi_sets);
        }

        if deferred {
            // Diverse enough for neighbour-hash or the index to pay for itself? The
            // paused merge covered at most `MERGE_DEFER_POINT` UMIs, so discarding it
            // and rebuilding every component is cheap relative to the position being
            // grouped. Neighbour-hash is preferred to the index. Either way the
            // components are numbered by their smallest UMI (by index in
            // `number_components`, by string set below otherwise), so the ids do not
            // depend on which method found them.
            //
            // One dash layout means one base count, so the first UMI's is everyone's.
            let len = distinct[0].1.len();
            let rebuilt = if self.uses_neighbour_hash(distinct.len(), len) {
                Some(self.components_via_neighbour_hash(&distinct))
            } else if self.uses_index(distinct.len()) {
                self.components_via_index(&distinct)
            } else {
                None
            };

            if let Some(roots) = rebuilt {
                // Number the rebuilt components by index, then resolve each input position
                // through its UMI's distinct index; `distinct` holds every distinct valid UMI
                // here, in first-seen order, so `seen`'s index addresses it directly. An
                // invalid UMI is not in `seen` and falls back to the invalid ids.
                let ids = self.number_components(&distinct, &roots);
                return Ok(assign_with_invalid_fallback(
                    &upper_umis,
                    |_, umi| seen.get(umi).map(|&d| ids[d as usize]),
                    || MoleculeId::Single(self.next_id()),
                ));
            }

            // Neither neighbour-hash nor the index was chosen (below both
            // gates), or the index declined the input (UMIs too short to
            // partition, which in one dash layout cannot outnumber
            // `MERGE_DEFER_POINT`, so in practice never). Either way, resume the
            // merge for the UMIs set aside while counting. The set-merge is
            // incremental and order-independent, so this costs exactly what
            // it would have cost had it never paused -- no work is repeated,
            // and in particular the already-merged prefix is not rebuilt.
            for (umi, _) in &distinct[MERGE_DEFER_POINT..] {
                Self::merge_umi_into_sets(umi, self.max_mismatches, &mut umi_sets);
            }
        }

        // Sort UMI sets by their smallest UMI for deterministic ID assignment
        umi_sets.sort_by(|a, b| {
            let a_min = a.iter().next();
            let b_min = b.iter().next();
            a_min.cmp(&b_min)
        });

        // Build map from UMI string to MoleculeId
        let mut umi_to_id: AHashMap<String, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for set in umi_sets {
            let id = MoleculeId::Single(self.next_id());
            for umi in set {
                umi_to_id.insert(umi, id);
            }
        }

        // Build result Vec indexed by input position. Invalid UMIs were skipped above and are
        // absent from `umi_to_id`; each distinct invalid string gets its own molecule (see
        // `assign_with_invalid_fallback`). Invalid UMIs never join a valid molecule because they
        // were excluded from matching above.
        Ok(assign_with_invalid_fallback(
            &upper_umis,
            |_, umi| umi_to_id.get(umi).copied(),
            || MoleculeId::Single(self.next_id()),
        ))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// Node in the adjacency graph
///
/// Represents a UMI in the directed adjacency graph. Each node tracks its
/// count (number of times observed), child nodes, and assignment status.
/// The UMI string is not stored; use the node index to look up the UMI
/// from the original `umi_counts` slice.
#[derive(Debug)]
struct Node {
    /// Number of times this UMI was observed
    count: usize,
    /// Indices of child nodes in the graph
    children: Vec<usize>,
    /// Whether this node has been assigned to a molecule
    assigned: bool,
}

/// Adjacency UMI assigner using directed graph method
///
/// Implements the directed adjacency graph method from UMI-tools, with fgbio's count rule
/// (see the module docs for how it differs from UMI-tools'). This method builds a
/// directed graph where high-abundance UMIs can "capture" lower-abundance UMIs that are
/// within edit distance. A key constraint is that a UMI can only be a child of another
/// UMI if its count is at most half of the parent's count plus one (`child_count <= parent_count / 2 + 1`).
///
/// This prevents over-correction by keeping UMIs with similar high counts apart, even if
/// they are within edit distance; the `+ 1` still lets near-equal low counts merge (e.g.
/// 2 and 2, or 4 and 3). The method is more
/// conservative than simple edit distance clustering.
///
/// # Algorithm
///
/// 1. Count UMIs and sort by decreasing abundance
/// 2. Process UMIs in order of abundance
/// 3. For each unassigned UMI (becomes a root):
///    - Search for unassigned UMIs with `count <= root_count / 2 + 1`
///    - If within edit distance, add as child and continue recursively
/// 4. Assign same molecule ID to root and all its descendants
///
/// # Case sensitivity
///
/// UMI matching, counting, and the equal-count tie-break are all case-insensitive: bases
/// are compared after folding to uppercase. This mirrors the parallel implementation so the
/// two agree on mixed-case input.
///
/// This matches fgbio's user-facing output: fgbio's `GroupReadsByUmi` uppercases every UMI
/// before assignment (`canonicalize(rawTag.toUpperCase)`), so its assigner only ever sees
/// uppercase UMIs. fgumi folds case inside the assigner instead of relying on the caller,
/// which is a no-op on the uppercase data both tools group in practice and keeps the library
/// API from being misused case-sensitively. (fgbio's raw `AdjacencyUmiAssigner` *class*
/// counts and tie-breaks on the case-sensitive string — its `countMismatches` folds case but
/// its counting and ordering do not — but that path is never reached with mixed case because
/// the CLI pre-uppercases.)
///
/// # Parallel discovery
///
/// With a shared [`AssignerPool`] attached ([`Self::with_pool`]), a large neighbour-hash edge
/// discovery at one or more mismatches runs on that pool; see
/// [`Strategy::new_assigner_with_pool`] for when. Molecule ids are the same either way.
///
/// A pooled discovery keeps each node's admissible neighbours for the BFS. One position at a
/// time may retain lists across the shared pool, at most 2^24 entries; its admission lasts
/// until the BFS drops the lists. Capacity is at most 512 MiB plus 24 bytes per distinct UMI
/// for headers on 64-bit targets (see `NH_MAX_RETAINED_NEIGHBOURS`). A discovery already
/// selected by the sequential cost gate uses on-demand lookup if admission is busy, a sample
/// predicts the cap would be passed, or discovery actually passes it. A pooled-only override
/// instead keeps the N-gram index or count-gated scan when its sample or admission declines,
/// without building the pool. Both routes preserve molecule ids.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct AdjacencyUmiAssigner {
    max_mismatches: u32,
    index_threshold: IndexThreshold,
    neighbour_hash: NeighbourHash,
    discovery: DiscoveryRouting,
    /// The most neighbour entries a pooled discovery retains ([`NH_MAX_RETAINED_NEIGHBOURS`]).
    retained_cap: usize,
    /// Whether a pooled discovery that could pass `retained_cap` first predicts it from a
    /// sample ([`sampled_entries_exceed`]); off only in tests that need the cap itself to trip.
    #[cfg(test)]
    predict_retained: bool,
    counter: AtomicU64,
}

impl AdjacencyUmiAssigner {
    /// Create a new adjacency UMI assigner
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed for UMIs to be adjacent
    /// * `index_threshold` - When a position group is matched through the N-gram index
    ///   rather than by a linear scan; see [`AdjacencyUmiAssigner::uses_index`]. Under the
    ///   default [`NeighbourHash::Auto`], an explicit [`IndexThreshold::Always`] or
    ///   [`IndexThreshold::Never`] also turns neighbour-hash discovery off.
    ///
    /// # Returns
    ///
    /// A new `AdjacencyUmiAssigner` instance
    #[must_use]
    pub fn new<T: Into<IndexThreshold>>(max_mismatches: u32, index_threshold: T) -> Self {
        Self {
            max_mismatches,
            index_threshold: index_threshold.into(),
            neighbour_hash: NeighbourHash::default(),
            discovery: DiscoveryRouting::default(),
            retained_cap: NH_MAX_RETAINED_NEIGHBOURS,
            #[cfg(test)]
            predict_retained: true,
            counter: AtomicU64::new(0),
        }
    }

    /// Set the most neighbour entries a pooled discovery retains before it falls back to
    /// on-demand lookup (default [`NH_MAX_RETAINED_NEIGHBOURS`]).
    #[cfg(test)]
    fn with_retained_neighbour_cap(mut self, cap: usize) -> Self {
        self.retained_cap = cap;
        self
    }

    /// Turn the sampled prediction of the retained cap off, so the cap itself trips.
    #[cfg(test)]
    fn without_retained_prediction(mut self) -> Self {
        self.predict_retained = false;
        self
    }

    /// Whether a pooled discovery should be skipped for on-demand lookup because its retained
    /// entries are predicted to pass `retained_cap`: only when they could (`U * N` above the
    /// cap, `N` the neighbours of one UMI), then from a sample of nodes looked up in the index
    /// `index` builds, called only then.
    fn predicts_retained_overflow<'a>(
        &self,
        umi_counts: &[(BitEnc, usize, usize)],
        index: impl FnOnce() -> &'a NeighbourIndex,
    ) -> bool {
        #[cfg(test)]
        if !self.predict_retained {
            return false;
        }
        let len = umi_counts.first().map_or(0, |(enc, _, _)| enc.len());
        let bound =
            u128::from(neighbour_count(len, self.max_mismatches)) * umi_counts.len() as u128;
        if bound <= self.retained_cap as u128 {
            return false;
        }
        let index = index();
        let mut found = Vec::new();
        #[cfg(test)]
        retention_probe::sample();
        sampled_entries_exceed(umi_counts.len(), self.retained_cap, |i| {
            index.neighbours_of(&umi_counts[i].0, &mut found);
            found.iter().filter(|&&j| umi_counts[j].1 <= max_child_count(umi_counts[i].1)).count()
        })
    }

    /// Set when edges are discovered by neighbour-hash (default [`NeighbourHash::Auto`]).
    /// Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_neighbour_hash(mut self, policy: NeighbourHash) -> Self {
        self.neighbour_hash = policy;
        self
    }

    /// Share `pool` for parallel neighbour-hash discovery (see "Parallel discovery" on the type);
    /// `None` detaches it. The pool is built only when a discovery is first sent to it.
    /// Molecule ids are identical with or without it.
    #[must_use]
    pub fn with_pool(mut self, pool: impl Into<Option<AssignerPool>>) -> Self {
        self.discovery.pool = pool.into();
        self
    }

    /// Set when a neighbour-hash discovery runs on the attached pool (default
    /// [`ParallelDiscovery::Auto`]). Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_parallel_discovery(mut self, policy: ParallelDiscovery) -> Self {
        self.discovery.policy = policy;
        self
    }

    /// Whether a position of `distinct` UMIs of `len` bases (the `BitEnc` base count, not
    /// the string length, which includes dashes) discovers its edges by neighbour-hash:
    /// [`NeighbourHash::chooses`] with [`Self::uses_index`] and, at two or more mismatches,
    /// [`MultiMismatchCost::ScanPairs`] of `pairs`, the [`scan_pairs_from_index`] of the
    /// position's counts (not read at one mismatch). Never with an explicit
    /// [`IndexThreshold::Always`] or [`IndexThreshold::Never`] under [`NeighbourHash::Auto`].
    /// Taken, it pre-empts the N-gram index. A pooled-only override calls `can_retain` before
    /// building the pool; a false result preserves the sequential gate's index or scan route.
    ///
    /// At two or more mismatches the competitor is the count-gated scan, which visits, for each
    /// node, every node whose count is at most `count / 2 + 1`, so its cost is set by the count
    /// distribution, not by `U`: no rule in `U` alone is safe on every pool (gate v2's
    /// `20 * N < U` was 1.38x slower on the low-singleton pool at 22,998 distinct). So `Auto`
    /// compares the scan's pairs with neighbour-hash's `U * N` probes
    /// ([`ADJ_NH_PAIR_COST`]), behind the same density guard as `Edit`. With a pool attached,
    /// the pool's routes apply as for `Edit`
    /// ([`DiscoveryRouting::pooled_k1_prefers_neighbour_hash`],
    /// [`DiscoveryRouting::pooled_multi_prefers_neighbour_hash`]). Both overrides check
    /// `can_retain` before building the pool, preserving the sequential route when it declines.
    fn uses_neighbour_hash(
        &self,
        distinct: usize,
        len: usize,
        pairs: u128,
        mut can_retain: impl FnMut() -> bool,
    ) -> bool {
        let uses_index = self.uses_index(distinct);
        self.neighbour_hash.chooses(
            self.max_mismatches,
            self.index_threshold,
            distinct,
            len,
            uses_index,
            MultiMismatchCost::ScanPairs(pairs),
        ) || self.discovery.pooled_k1_prefers_neighbour_hash(
            self.neighbour_hash,
            self.index_threshold,
            self.max_mismatches,
            uses_index,
            (distinct, len),
            &mut can_retain,
        ) || self.discovery.pooled_multi_prefers_neighbour_hash(
            self.neighbour_hash,
            self.max_mismatches,
            self.index_threshold,
            (distinct, len),
            MultiMismatchCost::ScanPairs(pairs),
            can_retain,
        )
    }

    /// Select neighbour-hash candidates for a position, admitting a pooled-only override
    /// before it builds the pool. Its retention prediction and discovery share one index
    /// and one owned admission through the graph walk.
    fn routed_neighbours(
        &self,
        umi_counts: &[(BitEnc, usize, usize)],
        pairs: u128,
    ) -> Option<AdjacencyNeighbours> {
        let mut neighbour_index = None;
        let mut retention = None;
        let use_neighbour_hash =
            self.uses_neighbour_hash(umi_counts.len(), umi_counts[0].0.len(), pairs, || {
                !self.predicts_retained_overflow(umi_counts, || {
                    let encoded: Vec<_> = umi_counts.iter().map(|&(enc, _, _)| enc).collect();
                    neighbour_index.insert(NeighbourIndex::new(&encoded, self.max_mismatches))
                }) && {
                    retention =
                        self.discovery.pool.as_ref().and_then(AssignerPool::try_retain_neighbours);
                    retention.is_some()
                }
            });
        use_neighbour_hash.then(|| self.neighbours(umi_counts, neighbour_index, retention))
    }

    /// How the BFS finds each node's neighbour-hash candidates (see [`AdjacencyNeighbours`]).
    ///
    /// On the calling thread, each node's neighbours are looked up when it is dequeued: every
    /// node is dequeued once, so that makes the same `U * N` probes as discovering every edge
    /// up front, and holds none of them. On the pool, discovery runs up front in parallel and
    /// each node keeps only the neighbours the BFS's count rule can ever admit as its children
    /// (`count <= parent_count / 2 + 1`; counts never change, so this drops nothing it reads).
    /// Past `retained_cap` entries, every list is dropped and the lookup is on demand instead:
    /// the edges arrive in the same `(i, j)` order at any thread count, so the cap trips at the
    /// same edge whatever the pool's size. When a sample predicts the cap would trip
    /// ([`sampled_entries_exceed`]), the discovery is skipped and the lookup is on demand from
    /// the start.
    ///
    /// Either way a node's candidates are its within-`max_mismatches` neighbours ascending,
    /// which the BFS filters as it would the scan's range, so molecule ids do not change.
    ///
    /// `index` and `retention` may already be prepared by the pooled-only override; reuse them
    /// rather than rebuilding the index or reacquiring admission.
    /// Precondition: `umi_counts` holds distinct encodings of one length, as `assign` builds it.
    fn neighbours(
        &self,
        umi_counts: &[(BitEnc, usize, usize)],
        mut index: Option<NeighbourIndex>,
        retention: Option<NeighbourRetention>,
    ) -> AdjacencyNeighbours {
        #[cfg(test)]
        neighbour_hash_probe::record();
        let encoded: Vec<BitEnc> = umi_counts.iter().map(|&(enc, _, _)| enc).collect();
        let len = encoded.first().map_or(0, BitEnc::len);
        // Built once per position, when first needed: by the prediction's sample, the pooled
        // discovery, or the on-demand lookup. Each later step reuses it, so a pooled discovery
        // whose cap trips falls back without building a second. The pooled override may have
        // already built it while predicting retention before selecting neighbour-hash.
        // The pool is built (`pool_for`) only after the prediction keeps the discovery, so a
        // run whose every routed position is predicted to trip never builds it.
        if self.discovery.routes(self.max_mismatches, encoded.len(), len)
            && (retention.is_some()
                || !self.predicts_retained_overflow(umi_counts, || {
                    index.get_or_insert_with(|| NeighbourIndex::new(&encoded, self.max_mismatches))
                }))
            && let Some(retention) = retention.or_else(|| {
                self.discovery.pool.as_ref().and_then(AssignerPool::try_retain_neighbours)
            })
            && let Some(pool) = self.discovery.pool_for(self.max_mismatches, encoded.len(), len)
            && let Some(lists) = self.retained_lists(
                Some(pool),
                umi_counts,
                &encoded,
                Some(
                    index.get_or_insert_with(|| NeighbourIndex::new(&encoded, self.max_mismatches)),
                ),
            )
        {
            #[cfg(test)]
            neighbour_form_probe::record(true);
            return AdjacencyNeighbours::Lists { lists, _retention: retention };
        }
        #[cfg(test)]
        neighbour_form_probe::record(false);
        AdjacencyNeighbours::Probe(
            index.unwrap_or_else(|| NeighbourIndex::new(&encoded, self.max_mismatches)),
        )
    }

    /// Every node's admissible neighbours from a discovery on `pool`, each list ascending, or
    /// `None` once they would exceed `retained_cap` entries. The partial lists are then dropped,
    /// all of them: a list cut short still ascends and would silently lose children. `index`,
    /// an index over `encoded`, is reused by the pooled discovery rather than built again.
    fn retained_lists(
        &self,
        pool: Option<&rayon::ThreadPool>,
        umi_counts: &[(BitEnc, usize, usize)],
        encoded: &[BitEnc],
        index: Option<&NeighbourIndex>,
    ) -> Option<Vec<Vec<usize>>> {
        let admits = |parent: usize, child: usize| {
            umi_counts[child].1 <= max_child_count(umi_counts[parent].1)
        };
        let mut lists = vec![Vec::new(); encoded.len()];
        let mut retained = 0usize;
        // Edges come sorted by `(i, j)` with `i < j`, so every list first receives its lower
        // neighbours in ascending order, then its higher ones in ascending order.
        for (i, j) in discover_edges_on(pool, encoded, self.max_mismatches, index) {
            for (parent, child) in [(i, j), (j, i)] {
                if admits(parent, child) {
                    if retained == self.retained_cap {
                        return None;
                    }
                    debug_assert!(lists[parent].last().is_none_or(|&last| last < child));
                    lists[parent].push(child);
                    retained += 1;
                }
            }
        }
        Some(lists)
    }

    /// Whether a position group of `num_umis` distinct UMIs is *eligible* to be
    /// matched through the N-gram index rather than a linear scan over all UMI pairs.
    ///
    /// An [`IndexThreshold::MinUmis`] is a MINIMUM, not a switch: the index is built
    /// once a group is at least that large, so `0` indexes every group exactly as
    /// [`IndexThreshold::Always`] does. [`IndexThreshold::Never`] is what turns the
    /// index off.
    ///
    /// The index is additionally limited to `max_mismatches == 1` (see
    /// [`Self::indexes_at_edit_distance`]); every other edit distance never indexes,
    /// whatever the threshold, and uses the linear scan or neighbour-hash. The edit strategy
    /// has the same condition ([`SimpleErrorUmiAssigner::uses_index`]); the paired strategy
    /// is the only one without it — see [`PairedUmiAssigner::uses_index`].
    ///
    /// Eligibility is necessary but not sufficient: neighbour-hash, when its cost gate
    /// picks it (only ever under a numeric threshold with the default policy), pre-empts the
    /// index, and `NgramIndex::from_encoded` declines UMIs too short to split into
    /// `max_mismatches + 1` pieces, after which the caller falls back to the linear scan. So
    /// `true` means "the threshold and edit-distance conditions permit indexing", not "an
    /// index was built". Dashed UMIs are indexed on their bases,
    /// which is exact because each pool reaching the index has one dash layout;
    /// non-encodable UMIs never reach the index.
    #[must_use]
    pub fn uses_index(&self, num_umis: usize) -> bool {
        self.index_admits(num_umis) && Self::indexes_at_edit_distance(self.max_mismatches)
    }

    /// Whether the adjacency strategy consults its N-gram index at all, at
    /// `max_mismatches`.
    ///
    /// The single source of truth for adjacency's edit-distance gate: [`Self::uses_index`]
    /// folds it in (and `build_adjacency_graph_bitenc` gates on `uses_index`), and
    /// [`Strategy::can_use_index`] reports it to the CLI, so what the CLI validates
    /// `--index-threshold always` against is what this assigner actually does. The
    /// BK-tree branch that would serve larger distances is reachable only from the
    /// generic `build_adjacency_graph` the paired strategy uses.
    #[must_use]
    pub const fn indexes_at_edit_distance(max_mismatches: u32) -> bool {
        max_mismatches == 1
    }

    /// Whether `index_threshold` alone admits a position group of `num_umis` distinct
    /// UMIs, before any edit-distance condition.
    ///
    /// This is the gate [`Self::build_adjacency_graph`] runs *and* the one
    /// [`PairedUmiAssigner::uses_index`] reports — the paired strategy drives that path
    /// and has no edit-distance condition of its own. Both go through here rather than
    /// spelling out `index_threshold.admits(..)` twice, so the paired `uses_index` tests
    /// exercise the live gate instead of a parallel copy of it.
    fn index_admits(&self, num_umis: usize) -> bool {
        self.index_threshold.admits(num_umis)
    }

    /// Generate the next unique molecule ID
    ///
    /// Atomically increments the counter and returns the previous value.
    ///
    /// # Returns
    ///
    /// A unique molecule ID as u64
    pub(crate) fn next_id(&self) -> u64 {
        self.counter.fetch_add(1, Ordering::SeqCst)
    }

    /// Assign IDs to nodes using `BitEnc`-based `umi_counts`.
    ///
    /// Returns a `Vec<MoleculeId>` where `result[i]` is the `MoleculeId` for `umi_counts[i]`.
    fn assign_ids_to_nodes_bitenc(
        &self,
        nodes: &[Node],
        roots: &[usize],
        umi_counts: &[(BitEnc, usize, usize)], // (encoded, count, first_raw_index)
    ) -> Vec<MoleculeId> {
        // Result Vec indexed by unique UMI index (same order as umi_counts)
        let mut result = vec![MoleculeId::None; umi_counts.len()];

        for &root_idx in roots {
            let id = MoleculeId::Single(self.next_id());
            let root = &nodes[root_idx];

            // Assign ID to root
            result[root_idx] = id;

            // Assign ID to all descendants
            let mut stack = root.children.clone();
            while let Some(child_idx) = stack.pop() {
                let child = &nodes[child_idx];
                result[child_idx] = id;
                stack.extend(&child.children);
            }
        }

        result
    }

    /// The N-gram index for [`Self::build_adjacency_graph_bitenc`], or `None` when the group
    /// is not [eligible](Self::uses_index) or [`NgramIndex::from_encoded`] declines it.
    ///
    /// It is built from the encodings already in `umi_counts`, which drop dashes, and compares
    /// bases only. That is exact, and agrees with the `BitEnc` scan it replaces, because
    /// `assign` reaches here only for a pool with one dash layout (a mixed pool is split by
    /// [`assign_per_layout`] first), so the dashes sit at the same positions in every UMI.
    ///
    /// Precondition: `umi_counts` encodes UMIs of one dash layout. The caller must uphold it;
    /// `assign` does so with its `has_uniform_dash_layout` guard.
    fn ngram_index_bitenc(
        &self,
        umi_counts: &[(BitEnc, usize, usize)], // (encoded, count, first_raw_index)
    ) -> Option<NgramIndex> {
        if !self.uses_index(umi_counts.len()) {
            return None;
        }
        let encoded: Vec<(usize, BitEnc)> =
            umi_counts.iter().enumerate().map(|(i, &(enc, _, _))| (i, enc)).collect();
        let index = NgramIndex::from_encoded(&encoded, self.max_mismatches)?;
        #[cfg(test)]
        index_probe::record();
        Some(index)
    }

    /// Build adjacency graph using `BitEnc` for efficient matching.
    ///
    /// Precondition: `umi_counts` encodes UMIs of one dash layout, because the `BitEnc`s drop
    /// dashes and are compared on bases only (see [`Self::ngram_index_bitenc`]). `assign`
    /// upholds it with its `has_uniform_dash_layout` guard, splitting a mixed pool with
    /// [`assign_per_layout`] first.
    fn build_adjacency_graph_bitenc(
        &self,
        umi_counts: &[(BitEnc, usize, usize)], // (encoded, count, first_raw_index)
    ) -> (Vec<Node>, Vec<usize>) {
        // Build nodes
        let mut nodes: Vec<Node> = umi_counts
            .iter()
            .map(|(_, count, _)| Node { count: *count, children: Vec::new(), assigned: false })
            .collect();

        // Build count index lookup for optimization
        let count_index = count_index(nodes.iter().map(|node| node.count));

        // Counts descend, so no node can be anyone's child when the smallest count exceeds the
        // largest count's child cap. Then every node is a root, in index order (the order the
        // BFS below would visit them), and no discovery, index or scan is worth building.
        let largest_child_cap = max_child_count(nodes[0].count);
        if nodes.last().is_some_and(|smallest| smallest.count > largest_child_cap) {
            for node in &mut nodes {
                node.assigned = true;
            }
            let roots = (0..nodes.len()).collect();
            return (nodes, roots);
        }

        let mut roots = Vec::new();
        let mut queue = VecDeque::new();

        // The scan's pair count is read only by `Auto`'s k>=2 gate, so k=1 and the forced
        // policies do not compute it.
        let pairs = if self.max_mismatches >= 2
            && self.neighbour_hash == NeighbourHash::Auto
            && self.neighbour_hash.possible(self.max_mismatches, self.index_threshold)
        {
            scan_pairs_from_index(&count_index, nodes.len())
        } else {
            0
        };
        // Neighbour-hash discovery, when the cost gate picks it, pre-empts the N-gram
        // index, so it is not built.
        let neighbours = self.routed_neighbours(umi_counts, pairs);
        // One node's on-demand neighbours, reused across nodes.
        let mut probed = Vec::new();

        // Try to build index for fast candidate search (if enough UMIs)
        let ngram_index =
            if neighbours.is_none() { self.ngram_index_bitenc(umi_counts) } else { None };

        // At k>1 without neighbour-hash, the linear scan with BitEnc is used (a BK-tree
        // would serve k>1, but it uses strings internally, so it would need refactoring too)

        // Build adjacency graph
        for root_idx in 0..nodes.len() {
            if nodes[root_idx].assigned {
                continue;
            }

            roots.push(root_idx);
            queue.push_back(root_idx);

            while let Some(idx) = queue.pop_front() {
                nodes[idx].assigned = true;

                let largest_child = max_child_count(nodes[idx].count);

                // Find where to start searching (for count constraint): the first node with
                // count <= largest_child, by binary search over count_index.
                let search_from = scan_start(&count_index, nodes.len(), largest_child);

                if search_from < nodes.len() {
                    let parent_enc = &umi_counts[idx].0;

                    // Find matching children using neighbour-hash, the index or a linear scan
                    if let Some(ref neighbours) = neighbours {
                        // Ascending, like the sequential scan. Every node the count gate
                        // admits sits at or after `search_from` (counts descend), so the
                        // count filter alone restricts to the scan's range. Filtering inside
                        // the loop equals filtering first: a list holds each node once, so
                        // marking one child assigned never changes a later entry's test.
                        let candidates = match neighbours {
                            AdjacencyNeighbours::Lists { lists, .. } => &lists[idx],
                            AdjacencyNeighbours::Probe(index) => {
                                index.neighbours_of(parent_enc, &mut probed);
                                &probed
                            }
                        };
                        for &child_idx in candidates {
                            if !nodes[child_idx].assigned && nodes[child_idx].count <= largest_child
                            {
                                nodes[idx].children.push(child_idx);
                                queue.push_back(child_idx);
                                nodes[child_idx].assigned = true;
                            }
                        }
                        continue;
                    }
                    let matching_indices: Vec<usize> = if let Some(ref index) = ngram_index {
                        // N-gram accelerated search
                        let candidates = index.find_within_encoded(parent_enc, self.max_mismatches);
                        candidates
                            .into_iter()
                            .filter_map(|(child_idx, _dist)| {
                                if !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= largest_child
                                {
                                    Some(child_idx)
                                } else {
                                    None
                                }
                            })
                            .collect()
                    } else {
                        // Sequential linear search using BitEnc hamming distance
                        let start_idx = search_from;
                        (start_idx..nodes.len())
                            .filter(|&child_idx| {
                                !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= largest_child
                                    && parent_enc.hamming_distance(&umi_counts[child_idx].0)
                                        <= self.max_mismatches
                            })
                            .collect()
                    };

                    // Add matching children
                    for child_idx in matching_indices {
                        nodes[idx].children.push(child_idx);
                        queue.push_back(child_idx);
                        nodes[child_idx].assigned = true;
                    }
                }
            }
        }

        (nodes, roots)
    }

    /// Build adjacency graph using BFS with a custom matcher function
    ///
    /// This is the core graph-building logic shared by both `AdjacencyUmiAssigner`
    /// and `PairedUmiAssigner`. The matcher function determines how UMIs are compared
    /// for adjacency.
    ///
    /// # Arguments
    ///
    /// * `umi_counts` - Pre-sorted vector of (UMI, count, underlying base length) tuples (sorted
    ///   by descending count). The third element is unused here and carried only so callers do
    ///   not have to rebuild the vector to drop it.
    /// * `matcher` - Function that returns true if two UMIs should be considered adjacent
    /// * `neighbours` - When given, every node's matching nodes: node `i`'s candidates must be
    ///   `{j != i : matcher(umi_counts[i], umi_counts[j])}`, ascending, restricted to any range
    ///   that contains every `j` the count gate admits from `i` (`scan_start(count_i / 2 + 1)`
    ///   onwards, or all of them). Each BFS step
    ///   then takes its children from that list (filtered by `!assigned` and the count gate)
    ///   instead of the index or the scan, and no index is built. The children are the scan's,
    ///   in the scan's order: every node the count gate admits sits at or after the scan's
    ///   start (counts descend), and the parent itself is already assigned.
    /// * `count_index` - The [`count_index`] of `umi_counts`' counts, which the caller has
    ///   already built for its own cost gate.
    /// * `pooled_scan` - When given, `(pool, min_row)`: a linear-scan row whose range holds at
    ///   least `min_row` unassigned, count-eligible nodes runs
    ///   its filter on the pool, collected in index order. The filter
    ///   reads only `assigned` and the counts, which no step changes while a row is scanned, so
    ///   the row's children (and their order) are the sequential scan's. The pool is built on
    ///   the first such row; a failed build scans on the calling thread.
    ///
    /// # Returns
    ///
    /// Tuple of (nodes, roots) where nodes is the built graph and roots are the root indices
    fn build_adjacency_graph<F>(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        matcher: F,
        neighbours: Option<&PairedNeighbours>,
        count_index: &[(usize, usize)],
        pooled_scan: Option<(&AssignerPool, usize)>,
    ) -> (Vec<Node>, Vec<usize>)
    where
        F: Fn(&str, &str) -> bool + Sync,
    {
        // Build nodes (UMI is not stored; use node index to look up from umi_counts)
        let mut nodes: Vec<Node> = umi_counts
            .iter()
            .map(|(_, count, _)| Node { count: *count, children: Vec::new(), assigned: false })
            .collect();

        let mut roots = Vec::new();
        let mut queue = VecDeque::new();
        let mut probed = Vec::new();
        #[cfg(test)]
        let rows_before = parallel_probe::peek_rows();
        // One past the highest unassigned node: rows only scan `[search_from, U)`, so a row
        // whose `search_from` is at or past it has nothing to test. Nodes are never unassigned,
        // so it only falls, and is lowered lazily when a row reads it.
        let mut unassigned_end = nodes.len();

        // Try to build index for fast candidate search (if enough UMIs).
        // Unlike `build_adjacency_graph_bitenc`, this path indexes at every edit
        // distance: N-gram for k=1 (most efficient), BK-tree for k>1. Only the
        // `index_threshold` minimum applies -- see `PairedUmiAssigner::uses_index`,
        // which reports this same `index_admits` gate.
        let (ngram_index, bktree) = if neighbours.is_none() && self.index_admits(nodes.len()) {
            let umis: Vec<(usize, &str)> =
                umi_counts.iter().enumerate().map(|(i, (umi, _, _))| (i, umi.as_str())).collect();

            if self.max_mismatches == 1 {
                // N-gram is most efficient for k=1
                (NgramIndex::new(&umis, self.max_mismatches), None)
            } else {
                // BK-tree for k>1
                (None, BkTree::from_umis(&umis))
            }
        } else {
            (None, None)
        };
        #[cfg(test)]
        if ngram_index.is_some() || bktree.is_some() {
            index_probe::record();
        }

        // Build adjacency graph
        for root_idx in 0..nodes.len() {
            if nodes[root_idx].assigned {
                continue;
            }

            roots.push(root_idx);
            queue.push_back(root_idx);

            while let Some(idx) = queue.pop_front() {
                nodes[idx].assigned = true;

                let largest_child = max_child_count(nodes[idx].count);

                // Find where to start searching (for count constraint).
                let search_from = scan_start(count_index, nodes.len(), largest_child);

                if search_from < nodes.len() {
                    let parent_umi = &umi_counts[idx].0;

                    // Find matching children using the neighbour lists, an index (N-gram or
                    // BK-tree) or the linear scan
                    if let Some(neighbours) = neighbours {
                        // Filtering inside the loop equals filtering first: a list holds each
                        // node once, so marking one child assigned never changes a later
                        // entry's test.
                        for &child_idx in neighbours.candidates(idx, &mut probed) {
                            if !nodes[child_idx].assigned && nodes[child_idx].count <= largest_child
                            {
                                nodes[idx].children.push(child_idx);
                                queue.push_back(child_idx);
                                nodes[child_idx].assigned = true;
                            }
                        }
                        continue;
                    }
                    // N-gram or BK-tree accelerated search: `find_within` already checked the
                    // Hamming distance, so the matcher is not called again.
                    let indexed = if let Some(ref index) = ngram_index {
                        Some(index.find_within(parent_umi, self.max_mismatches))
                    } else {
                        bktree
                            .as_ref()
                            .map(|tree| tree.find_within(parent_umi, self.max_mismatches))
                    };
                    let matching_indices: Vec<usize> = if let Some(candidates) = indexed {
                        candidates
                            .into_iter()
                            .map(|(child_idx, _dist)| child_idx)
                            .filter(|&child_idx| {
                                !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= largest_child
                            })
                            .collect()
                    } else {
                        // Every node of `[search_from, U)` assigned: nothing to test, so
                        // the row is skipped rather than walked or sent to the pool.
                        unassigned_end = unassigned_end_from(&nodes, search_from, unassigned_end);
                        if unassigned_end <= search_from {
                            continue;
                        }
                        scan_row(
                            &nodes,
                            umi_counts,
                            search_from,
                            unassigned_end,
                            largest_child,
                            |child| matcher(parent_umi, child),
                            pooled_scan,
                        )
                    };

                    // Add matching children
                    for child_idx in matching_indices {
                        nodes[idx].children.push(child_idx);
                        queue.push_back(child_idx);
                        nodes[child_idx].assigned = true;
                    }
                }
            }
        }
        // One pooled discovery per position, on the calling thread (the probe is per thread).
        #[cfg(test)]
        if parallel_probe::peek_rows() > rows_before {
            parallel_probe::record();
        }

        (nodes, roots)
    }
}

impl UmiAssigner for AdjacencyUmiAssigner {
    fn reset(&self) {
        self.counter.store(0, Ordering::SeqCst);
    }

    fn groups_identical_umis_only(&self) -> bool {
        self.max_mismatches == 0
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Profiling: track time spent in each phase
        #[cfg(feature = "profile-adjacency")]
        let t_start = std::time::Instant::now();

        // Encode each UMI exactly once with `encode_single_umi` (dashes are skipped; `None` means
        // the UMI holds a character other than a base or `-`, more than 32 bases, or more than
        // 64 characters). The counting pass below, the
        // single-molecule fast path, and the final result mapping all read from this rather
        // than re-encoding. `BitEnc` is a 16-byte `Copy` struct, so this costs far less than
        // repeating the per-byte encode.
        let encodings: Vec<Option<BitEnc>> =
            raw_umis.iter().map(|umi| encode_single_umi(umi)).collect();

        // UMIs are only compared within one dash layout. `BitEnc` drops dashes, so it identifies
        // a UMI only while every UMI has its dashes in the same places; a pool that mixes
        // layouts is assigned one layout at a time (which also raises the length error).
        if !has_uniform_dash_layout(encoded_pairs(raw_umis, &encodings)) {
            return assign_per_layout(raw_umis, |bucket| self.assign(bucket));
        }

        // Count UMIs using compact BitEnc representation (saves ~60-70% memory)
        // We store index into raw_umis to avoid cloning strings
        // Also build a map from BitEnc -> unique_index for result lookup
        let mut umi_counts: Vec<(BitEnc, usize, usize)> = {
            // Map from BitEnc -> (count, first_raw_index)
            let mut counts: AHashMap<BitEnc, (usize, usize)> = AHashMap::with_capacity_and_hasher(
                raw_umis.len() / 4,
                crate::hashing::deterministic_state(),
            ); // Estimate ~4 reads per UMI

            for (i, encoded) in encodings.iter().enumerate() {
                // Skip UMIs that contain invalid characters
                let Some(encoded) = *encoded else {
                    continue;
                };

                if let Some((count, _idx)) = counts.get_mut(&encoded) {
                    *count += 1;
                } else {
                    // Store index into raw_umis instead of cloning
                    counts.insert(encoded, (1, i));
                }
            }
            // Convert to Vec<(BitEnc, count, first_raw_index)>
            counts.into_iter().map(|(enc, (count, idx))| (enc, count, idx)).collect()
        };

        // Handle case where all UMIs had invalid characters: give each distinct invalid string
        // its own molecule (see `assign_with_invalid_fallback`).
        if umi_counts.is_empty() {
            return Ok(assign_with_invalid_fallback(
                raw_umis,
                |_, _| None,
                || MoleculeId::Single(self.next_id()),
            ));
        }

        #[cfg(feature = "profile-adjacency")]
        let t_after_count = std::time::Instant::now();

        // Sort by descending count, then by the case-folded UMI string for determinism.
        // Counting is case-insensitive (BitEnc folds case), so the tie-break must be too;
        // otherwise mixed-case inputs would order differently here than in the parallel
        // assigner (which keys on the uppercased UMI), producing divergent groupings.
        // Comparing the raw bytes uppercased on the fly avoids allocating per comparison
        // and is a no-op for the already-uppercase input the CLI provides.
        umi_counts.sort_by(|a, b| {
            b.1.cmp(&a.1).then_with(|| {
                raw_umis[a.2]
                    .bytes()
                    .map(|c| c.to_ascii_uppercase())
                    .cmp(raw_umis[b.2].bytes().map(|c| c.to_ascii_uppercase()))
            })
        });

        // Build lookup from BitEnc to sorted index (after sorting)
        let mut bitenc_to_unique_idx: AHashMap<BitEnc, usize> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        bitenc_to_unique_idx
            .extend(umi_counts.iter().enumerate().map(|(idx, (enc, _, _))| (*enc, idx)));

        #[cfg(feature = "profile-adjacency")]
        let t_after_sort = std::time::Instant::now();

        if umi_counts.len() == 1 {
            let id = MoleculeId::Single(self.next_id());
            // Only encodable UMIs belong to the single molecule; each distinct invalid
            // (non-encodable) UMI gets its own instead (see `assign_with_invalid_fallback`).
            // Without this guard the fast path would tag an invalid UMI (e.g. one that bypassed
            // the upstream N filter) as part of the real molecule.
            return Ok(assign_with_invalid_fallback(
                raw_umis,
                |idx, _| encodings[idx].is_some().then_some(id),
                || MoleculeId::Single(self.next_id()),
            ));
        }

        // Build adjacency graph using BitEnc-based matching
        let (nodes, roots) = self.build_adjacency_graph_bitenc(&umi_counts);

        #[cfg(feature = "profile-adjacency")]
        let t_after_graph = std::time::Instant::now();

        // Assign IDs to nodes and build result Vec
        let unique_assignments = self.assign_ids_to_nodes_bitenc(&nodes, &roots, &umi_counts);

        // Map each input UMI to its MoleculeId using BitEnc lookup; each distinct invalid
        // (non-encodable) UMI gets its own molecule (see `assign_with_invalid_fallback`).
        let result = assign_with_invalid_fallback(
            raw_umis,
            |raw_idx, _| {
                encodings[raw_idx].and_then(|enc| {
                    bitenc_to_unique_idx.get(&enc).map(|&idx| unique_assignments[idx])
                })
            },
            || MoleculeId::Single(self.next_id()),
        );

        #[cfg(feature = "profile-adjacency")]
        {
            let t_end = std::time::Instant::now();
            let num_unique = umi_counts.len();
            let num_reads = raw_umis.len();

            // Bucket by unique UMI count
            let bucket = match num_unique {
                0..=10 => "1-10",
                11..=50 => "11-50",
                51..=100 => "51-100",
                101..=500 => "101-500",
                501..=1000 => "501-1000",
                _ => "1000+",
            };

            eprintln!(
                "PROFILE bucket={} unique={} reads={} L={} count={:?} sort={:?} graph={:?} assign={:?} total={:?}",
                bucket,
                num_unique,
                num_reads,
                umi_counts[0].0.len(),
                t_after_count.duration_since(t_start),
                t_after_sort.duration_since(t_after_count),
                t_after_graph.duration_since(t_after_sort),
                t_end.duration_since(t_after_graph),
                t_end.duration_since(t_start),
            );
        }

        Ok(result)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// Paired UMI assigner for UMIs of form A-B
///
/// Extends the adjacency method for paired UMIs used in duplex sequencing. Paired UMIs have
/// the form "ACGT-TGCA" where the two parts come from opposite ends of the original molecule.
/// Importantly, A-B and B-A represent reads from opposite strands of the same molecule.
///
/// This assigner:
/// - Treats A-B and B-A as related (counts them together)
/// - Builds adjacency graph on canonical (lexically lower) forms
/// - Assigns strand-specific molecule IDs: `base_id/A` for top strand, `base_id/B` for bottom strand
/// - Determines strand assignment based on similarity to root UMI
///
/// # Algorithm
///
/// 1. Canonicalize paired UMIs (use lexically lower of A-B and B-A)
/// 2. Count canonical UMIs and build adjacency graph (similar to `AdjacencyUmiAssigner`)
/// 3. For each root and its descendants:
///    - Compare to root to determine strand (closer to root or its reverse)
///    - Assign /A suffix if closer to root, /B if closer to reverse
/// 4. Map both A-B and B-A forms to appropriate strand IDs
///
/// # Neighbour-hash discovery
///
/// Step 2 finds each BFS node's candidate children either by the reverse-aware linear scan
/// (`matches_paired` against every node the count gate admits) or, when a position's canonical
/// forms make `matches_paired` a plain Hamming relation on 2-bit encodings, by neighbour-hash.
/// That holds for `group`'s orientation-prefixed keys
/// (`aa:ACGT-bb:TTTT`, whose prefixes rule out every reverse match) and for unprefixed keys
/// (whose reverse matches are found by probing each form's halves-swapped encoding), when the
/// halves have equal length and the pair fits in 32 bases; see
/// `PairedUmiAssigner::neighbour_hash_encodings`. On the calling thread each node's matches are
/// looked up when the BFS reaches it; on the pool they are discovered up front, up to a cap of
/// 2^24 retained entries (see `PairedUmiAssigner::neighbours`). Other pools keep the scan.
/// Under the default [`NeighbourHash::Auto`] the cost gate picks neighbour-hash at one or more
/// mismatches when it probes fewer than the scan's pairs (`PairedUmiAssigner::uses_neighbour_hash`); with a shared
/// [`AssignerPool`] attached ([`Self::with_pool`]), a large discovery runs on that pool (see
/// [`Strategy::new_assigner_with_pool`]). A pool that keeps the scan splits each BFS row's
/// scan over the attached pool when the position and the row are large enough
/// (`PairedUmiAssigner::pooled_scan`). At zero mismatches no discovery runs: every canonical
/// form is its own molecule. Molecule ids are identical on every path.
///
/// # Case sensitivity
///
/// UMI counting, matching, and strand assignment are all case-insensitive: bases are folded
/// to uppercase before processing.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct PairedUmiAssigner {
    adjacency: AdjacencyUmiAssigner,
    lower_prefix: String,
    higher_prefix: String,
}

impl PairedUmiAssigner {
    /// Create a new paired UMI assigner
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed for UMIs to be adjacent
    ///
    /// # Returns
    ///
    /// A new `PairedUmiAssigner` instance
    #[must_use]
    pub fn new(max_mismatches: u32) -> Self {
        Self::new_with_index_threshold(max_mismatches, DEFAULT_INDEX_THRESHOLD)
    }

    /// Create a new paired UMI assigner with an explicit index threshold
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed for UMIs to be adjacent
    /// * `index_threshold` - When a position group is matched through an index rather
    ///   than by a linear scan; see [`PairedUmiAssigner::uses_index`]
    ///
    /// # Returns
    ///
    /// A new `PairedUmiAssigner` instance
    #[must_use]
    pub fn new_with_index_threshold<T: Into<IndexThreshold>>(
        max_mismatches: u32,
        index_threshold: T,
    ) -> Self {
        let prefix_len = max_mismatches as usize + 1;
        Self {
            adjacency: AdjacencyUmiAssigner::new(max_mismatches, index_threshold),
            lower_prefix: "a".repeat(prefix_len),
            higher_prefix: "b".repeat(prefix_len),
        }
    }

    /// Whether a position group of `num_umis` distinct UMIs is *eligible* to be
    /// matched through an index rather than a linear scan over all UMI pairs.
    ///
    /// As for [`AdjacencyUmiAssigner::uses_index`], an [`IndexThreshold::MinUmis`] is a
    /// MINIMUM: `0` indexes every group, and [`IndexThreshold::Never`] is what turns the
    /// index off. Unlike the adjacency and edit strategies, the paired strategy is index-
    /// *eligible* at every `--edits` value — N-gram for k=1, BK-tree for k>1 — so only the
    /// threshold applies. This reads the very gate `build_adjacency_graph` runs, not a copy
    /// of it.
    ///
    /// Eligibility is necessary but not sufficient: the paired strategy builds its index with
    /// [`NgramIndex::new`] or [`BkTree::from_umis`], and both decline UMIs they cannot encode (a
    /// byte that is not a base (`ACGT`, either case), including `-`, and for the N-gram index an
    /// empty group or inconsistent lengths), and the caller then falls back to the linear scan.
    /// For the paired strategy that fallback is not an edge case but the rule: a paired
    /// canonical form always carries the `-` separator between its halves, so those
    /// constructors invariably decline it. (The crate-internal `NgramIndex::from_encoded` does
    /// index dashed forms, on their bases; the paired strategy must not use it.) So although
    /// this returns `true` above the size threshold, the paired strategy in practice **never**
    /// builds an index: it runs its reverse-aware linear scan, or neighbour-hash discovery (which
    /// is not an index, and finds reverse matches itself; see "Neighbour-hash discovery" on the
    /// type) — see the `test_paired_forms_are_never_indexed_because_of_the_dash` and
    /// `test_paired_assigner_never_builds_an_index` regression tests. (The indexed candidate
    /// search is forward-Hamming only, so it would drop reverse matches.) For the same reason
    /// [`Strategy::can_use_index`] reports `false` for `Paired`, so the CLI rejects
    /// `--index-threshold always` with it.
    #[must_use]
    pub fn uses_index(&self, num_umis: usize) -> bool {
        self.adjacency.index_admits(num_umis)
    }

    /// Set when candidates are discovered by neighbour-hash (default [`NeighbourHash::Auto`]).
    /// Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_neighbour_hash(mut self, policy: NeighbourHash) -> Self {
        self.adjacency = self.adjacency.with_neighbour_hash(policy);
        self
    }

    /// Share `pool` for parallel neighbour-hash discovery (see "Neighbour-hash discovery" on
    /// the type); `None` detaches it. The pool is built only when a discovery is first sent to
    /// it. Molecule ids are identical with or without it.
    #[must_use]
    pub fn with_pool(mut self, pool: impl Into<Option<AssignerPool>>) -> Self {
        self.adjacency = self.adjacency.with_pool(pool);
        self
    }

    /// Set when a neighbour-hash discovery runs on the attached pool (default
    /// [`ParallelDiscovery::Auto`]). Every policy yields identical molecule ids.
    #[doc(hidden)]
    #[must_use]
    pub fn with_parallel_discovery(mut self, policy: ParallelDiscovery) -> Self {
        self.adjacency = self.adjacency.with_parallel_discovery(policy);
        self
    }

    /// Set the most entries a pooled neighbour-hash discovery retains before it falls back
    /// (default [`NH_MAX_RETAINED_NEIGHBOURS`]).
    #[cfg(test)]
    fn with_retained_neighbour_cap(mut self, cap: usize) -> Self {
        self.adjacency = self.adjacency.with_retained_neighbour_cap(cap);
        self
    }

    /// Turn the sampled prediction of the retained cap off, so the cap itself trips.
    #[cfg(test)]
    fn without_retained_prediction(mut self) -> Self {
        self.adjacency = self.adjacency.without_retained_prediction();
        self
    }

    /// Whether a position of `distinct` canonical forms of `len` prefix-stripped bases, whose
    /// count-gated scan visits `pairs` pairs ([`scan_pairs_from_index`]), discovers its
    /// candidates by neighbour-hash, given that its forms admit it (see
    /// [`Self::neighbour_hash_encodings`]). `reverse` says whether the reverse encodings are
    /// probed as well (the unprefixed pool), doubling the probes.
    ///
    /// `Always` and `Never` force the answer. Under `Auto`, neighbour-hash must be
    /// [possible](NeighbourHash::possible) (one or more mismatches and a numeric
    /// [`IndexThreshold::MinUmis`]) and cheaper than the scan by
    /// `paired_neighbour_hash_is_cheaper`: `PAIRED_NH_PAIR_COST * passes * N * U < pairs`, at
    /// every mismatch count, with no density guard. The paired scan never yields to an index
    /// (its index constructors decline the dash), so k=1 has no index-cost rule here.
    fn uses_neighbour_hash(&self, distinct: usize, len: usize, reverse: bool, pairs: u128) -> bool {
        let adjacency = &self.adjacency;
        match adjacency.neighbour_hash {
            NeighbourHash::Always => true,
            NeighbourHash::Never => false,
            NeighbourHash::Auto => {
                adjacency
                    .neighbour_hash
                    .possible(adjacency.max_mismatches, adjacency.index_threshold)
                    && paired_neighbour_hash_is_cheaper(
                        adjacency.max_mismatches,
                        distinct,
                        len,
                        if reverse { 2 } else { 1 },
                        pairs,
                    )
            }
        }
    }

    /// Split one half of a paired key into its orientation prefix (the text before the last
    /// `:`, empty when unprefixed) and its UMI sequence. DNA never contains `:`.
    fn split_orientation_prefix(half: &str) -> (&str, &str) {
        half.rsplit_once(':').unwrap_or(("", half))
    }

    /// The `BitEnc` encodings neighbour-hash discovers `umi_counts`' candidates on, when the
    /// relation `matches_paired` draws between their canonical keys is exactly a Hamming
    /// relation on those encodings; `None` otherwise (the pool keeps the reverse-aware scan).
    ///
    /// Returns the forward encodings (each key's prefix-stripped bases, first half then
    /// second) and, for an unprefixed pool, the reverse encodings (second half then first).
    /// Two cases qualify, and in both every half has the same number of bases (halves are
    /// symmetric within each key, and `assign` has already rejected differing totals), every
    /// pair fits one `BitEnc` (at most 32 bases) and the encodings are distinct:
    ///
    /// 1. *Prefixed*: every key carries the same pair of orientation prefixes, of equal length
    ///    and differing in more than `max_mismatches` positions, as `group` builds them
    ///    ([`Self::lower_read_umi_prefix`]). Then the forward string distance is the bases'
    ///    distance (the prefixes, `:` and `-` sit at fixed positions and agree), and a key's
    ///    reverse spelling puts the other prefix against each prefix, so the reverse half of
    ///    `matches_paired` never fires. No reverse encodings are returned.
    /// 2. *Unprefixed*: no key has a `:`. The dash sits at one fixed position, so the forward
    ///    string distance is the forward encodings' and `reverse(lhs)` against `rhs` is the
    ///    reverse encoding of `lhs` against the forward encoding of `rhs`. Swapping the halves
    ///    is one fixed permutation of positions applied to both sides, so the relation is
    ///    symmetric.
    ///
    /// Anything else (asymmetric halves, a pair over 32 bases, a mix of prefixed and plain
    /// keys, prefixes that differ between keys or could let a reverse match through) returns
    /// `None`.
    fn neighbour_hash_encodings(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
    ) -> Option<(Vec<BitEnc>, Option<Vec<BitEnc>>)> {
        let oriented = umi_counts.iter().any(|(umi, _, _)| umi.contains(':'));
        let mut prefixes: Option<(&str, &str)> = None;
        let mut forward = Vec::with_capacity(umi_counts.len());
        let mut reverse = (!oriented).then(|| Vec::with_capacity(umi_counts.len()));
        let mut bases = Vec::new();
        for (umi, _, _) in umi_counts {
            let (first, second) = umi.split_once('-')?;
            let (first_prefix, first) = Self::split_orientation_prefix(first);
            let (second_prefix, second) = Self::split_orientation_prefix(second);
            if first.len() != second.len() {
                return None;
            }
            if oriented {
                match prefixes {
                    None => {
                        let blocks = first_prefix.len() == second_prefix.len()
                            && count_mismatches(first_prefix, second_prefix)
                                > self.adjacency.max_mismatches as usize;
                        if !blocks {
                            return None;
                        }
                        prefixes = Some((first_prefix, second_prefix));
                    }
                    Some(pair) if pair != (first_prefix, second_prefix) => return None,
                    Some(_) => {}
                }
            }
            bases.clear();
            bases.extend_from_slice(first.as_bytes());
            bases.extend_from_slice(second.as_bytes());
            forward.push(BitEnc::from_bytes(&bases)?);
            if let Some(reverse) = reverse.as_mut() {
                bases.clear();
                bases.extend_from_slice(second.as_bytes());
                bases.extend_from_slice(first.as_bytes());
                reverse.push(BitEnc::from_bytes(&bases)?);
            }
        }
        Some((forward, reverse))
    }

    /// How the BFS finds each canonical form's matching forms by neighbour-hash, from
    /// [`Self::neighbour_hash_encodings`]: node `i`'s candidates are exactly
    /// `{j != i : matches_paired(key_i, key_j)}`, ascending, as
    /// `AdjacencyUmiAssigner::build_adjacency_graph` requires (see [`PairedNeighbours`]).
    ///
    /// The forward matches are those of `forward` within `max_mismatches`. With `reverse`, the
    /// cross matches between each form's reverse encoding and every forward encoding count both
    /// ways (the relation is symmetric there). Cross discovery skips distance 0 (a reverse
    /// encoding equal to a forward one), which loses nothing: `reverse(key_i) == key_j` means
    /// both canonicalise to the same form, so `j == i` (a palindrome such as `ACGT-ACGT`), and a
    /// self edge is not wanted. Cross matches at distance 1 or more from a form to itself are
    /// dropped for the same reason.
    ///
    /// On the calling thread, each node's matches are looked up when it is dequeued, holding no
    /// lists, as for adjacency (`AdjacencyUmiAssigner::neighbours`). When `pool` is `Some` (see
    /// [`Self::neighbour_hash_pool`]) and builds, discovery runs up front there and each node keeps only
    /// the matches the count rule can admit; past the adjacency assigner's retained cap
    /// (counting entries before deduplication) every list is dropped and the lookup is on
    /// demand instead. When a sample predicts the cap would trip
    /// ([`Self::predicts_retained_overflow`]), the discovery is skipped and the lookup is on
    /// demand from the start. The same shared retention admission as adjacency is held through
    /// the graph walk; a busy admission uses on-demand lookup without waiting. The candidates
    /// are the same either way.
    fn neighbours(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        forward: Vec<BitEnc>,
        reverse: Option<Vec<BitEnc>>,
        pool: Option<&AssignerPool>,
    ) -> PairedNeighbours {
        #[cfg(test)]
        neighbour_hash_probe::record();
        let max_mismatches = self.adjacency.max_mismatches;
        // Built once, when first needed: by the prediction's sample, the pooled discovery
        // (forward and cross both index `forward`), or the on-demand lookup. Each later step
        // reuses it, as for adjacency.
        let mut index = None;
        // The pool is built only after the prediction keeps the discovery, as for adjacency.
        if let Some(pool) = pool
            && !self.predicts_retained_overflow(umi_counts, &forward, reverse.as_deref(), || {
                index.insert(NeighbourIndex::new(&forward, max_mismatches))
            })
            && let Some(retention) = pool.try_retain_neighbours()
            && let Some(pool) = pool.get()
            && let Some(lists) = self.retained_lists(
                Some(pool),
                umi_counts,
                &forward,
                reverse.as_deref(),
                index.get_or_insert_with(|| NeighbourIndex::new(&forward, max_mismatches)),
            )
        {
            #[cfg(test)]
            neighbour_form_probe::record(true);
            return PairedNeighbours::Lists { lists, _retention: retention };
        }
        #[cfg(test)]
        neighbour_form_probe::record(false);
        let index = index.unwrap_or_else(|| NeighbourIndex::new(&forward, max_mismatches));
        PairedNeighbours::Probe { index, forward, reverse }
    }

    /// Whether a pooled discovery should be skipped for on-demand lookup because the entries
    /// [`Self::retained_lists`] pushes are predicted to pass the retained cap, as
    /// `AdjacencyUmiAssigner::predicts_retained_overflow` does for adjacency. Node `i` pushes
    /// its admissible forward matches once and its admissible cross matches (looked up from
    /// `reverse[i]`, less `i`) twice, once as each end of a cross pair, so the sample counts
    /// them that way and the pushes are at most `U * N * 3` (`U * N` when prefixed). The index
    /// `index` builds is called only when that bound passes the cap.
    fn predicts_retained_overflow<'a>(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        forward: &[BitEnc],
        reverse: Option<&[BitEnc]>,
        index: impl FnOnce() -> &'a NeighbourIndex,
    ) -> bool {
        let adjacency = &self.adjacency;
        #[cfg(test)]
        if !adjacency.predict_retained {
            return false;
        }
        let len = forward.first().map_or(0, BitEnc::len);
        let per_node = u128::from(neighbour_count(len, adjacency.max_mismatches))
            * if reverse.is_some() { 3 } else { 1 };
        if per_node * forward.len() as u128 <= adjacency.retained_cap as u128 {
            return false;
        }
        let index = index();
        let admits = |parent: usize, child: usize| {
            umi_counts[child].1 <= max_child_count(umi_counts[parent].1)
        };
        let mut found = Vec::new();
        sampled_entries_exceed(forward.len(), adjacency.retained_cap, |i| {
            found.clear();
            index.push_neighbours_of(&forward[i], &mut found);
            let mut entries = found.iter().filter(|&&j| admits(i, j)).count();
            if let Some(reverse) = reverse {
                found.clear();
                index.push_neighbours_of(&reverse[i], &mut found);
                entries += 2 * found.iter().filter(|&&j| j != i && admits(i, j)).count();
            }
            entries
        })
    }

    /// Every node's admissible matching forms from a discovery on `pool`, each list ascending
    /// and deduplicated, or `None` once more than the retained cap's entries would be pushed
    /// (a form reached both forward and by its reverse counts twice). The partial lists are
    /// then dropped, all of them: a list cut short would silently lose children. Both
    /// discoveries reuse `index`, an index over `forward`, rather than building their own.
    fn retained_lists(
        &self,
        pool: Option<&rayon::ThreadPool>,
        umi_counts: &[(Umi, usize, Option<usize>)],
        forward: &[BitEnc],
        reverse: Option<&[BitEnc]>,
        index: &NeighbourIndex,
    ) -> Option<Vec<Vec<usize>>> {
        let max_mismatches = self.adjacency.max_mismatches;
        let cap = self.adjacency.retained_cap;
        let admits = |parent: usize, child: usize| {
            umi_counts[child].1 <= max_child_count(umi_counts[parent].1)
        };
        let mut lists = vec![Vec::new(); forward.len()];
        let mut retained = 0usize;
        let mut push = |lists: &mut [Vec<usize>], parent: usize, child: usize| {
            if admits(parent, child) {
                if retained == cap {
                    return false;
                }
                lists[parent].push(child);
                retained += 1;
            }
            true
        };
        for (i, j) in discover_edges_on(pool, forward, max_mismatches, Some(index)) {
            if !push(&mut lists, i, j) || !push(&mut lists, j, i) {
                return None;
            }
        }
        if let Some(reverse) = reverse {
            for (q, t) in
                discover_cross_edges_on(pool, forward, reverse, max_mismatches, Some(index))
            {
                if q != t && (!push(&mut lists, q, t) || !push(&mut lists, t, q)) {
                    return None;
                }
            }
            for list in &mut lists {
                list.sort_unstable();
                list.dedup();
            }
        }
        // Forward-only lists ascend unsorted: edges come sorted by `(i, j)` with `i < j`.
        debug_assert!(lists.iter().all(|list| list.is_sorted()));
        Some(lists)
    }

    /// How the BFS finds `umi_counts`' candidates (sorted, encodable canonical forms of one base
    /// length, with their `count_index`) when neighbour-hash discovers them, or `None` for the
    /// reverse-aware scan: [`Self::uses_neighbour_hash`] must pick it and the forms must admit
    /// it ([`Self::neighbour_hash_encodings`]).
    ///
    /// The gate needs only `U`, the base length, the scan's pairs and whether the pool is
    /// prefixed (which decides whether the reverse encodings are probed), so it runs first and
    /// the encodings are built only when it picks neighbour-hash.
    fn neighbour_hash_lists(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        count_index: &[(usize, usize)],
    ) -> Option<PairedNeighbours> {
        let adjacency = &self.adjacency;
        if !adjacency.neighbour_hash.possible(adjacency.max_mismatches, adjacency.index_threshold) {
            return None;
        }
        // The retained forms share one base length (checked by `assign`); full encodability
        // (one `BitEnc` per pair) is checked by `neighbour_hash_encodings` below.
        let len = umi_counts.first().and_then(|&(_, _, len)| len)?;
        let reverse = !umi_counts.iter().any(|(umi, _, _)| umi.contains(':'));
        // The scan's pair count, read by `Auto`'s gate and by the pool routing.
        let pairs = scan_pairs_from_index(count_index, umi_counts.len());
        if !self.uses_neighbour_hash(umi_counts.len(), len, reverse, pairs) {
            return None;
        }
        let (forward, reverse) = self.neighbour_hash_encodings(umi_counts)?;
        let pool = self.neighbour_hash_pool(umi_counts.len(), len, pairs);
        Some(self.neighbours(umi_counts, forward, reverse, pool))
    }

    /// The pool a paired neighbour-hash discovery of `distinct` forms of `len` bases is sent to,
    /// given the reverse-aware scan's `pairs`, without building it: the attached pool when
    /// [`DiscoveryRouting::routes`] holds, or, under [`ParallelDiscovery::Auto`], when the scan
    /// it replaces would have run there ([`Self::pooled_scan`]: `pairs >= PAR_MIN_SCAN_PAIRS`)
    /// even though `U * N < PAR_MIN_PROBES`. `None` (the calling thread) otherwise, and always
    /// under `Never` or without a pool of two or more threads.
    ///
    /// Without the second rule, the gate taking neighbour-hash would move such a position from
    /// the pooled scan to a sequential neighbour-hash: on EC2 (2026-12-02) the unprefixed L18
    /// pool of 4,096 templates (923 distinct forms, `U * N` = 49,842 probes, `P` = 439,450,
    /// `P / (2 * N * U)` = 4.41) ran 1.92 ms (c6a)
    /// and 2.41 ms (c7g) sequentially against the pooled scan's 2.02 and 1.92 ms at 8 threads,
    /// while pooled neighbour-hash ran 1.59 and 1.68 ms. The rule mirrors
    /// [`DiscoveryRouting::pooled_k1_prefers_neighbour_hash`]; it picks a thread, not an
    /// answer, so molecule ids do not change.
    fn neighbour_hash_pool(
        &self,
        distinct: usize,
        len: usize,
        pairs: u128,
    ) -> Option<&AssignerPool> {
        let discovery = &self.adjacency.discovery;
        let pool = discovery.pool.as_ref().filter(|pool| pool.threads() > 1)?;
        let replaces_pooled_scan =
            discovery.policy == ParallelDiscovery::Auto && pairs >= PAR_MIN_SCAN_PAIRS;
        (discovery.routes(self.adjacency.max_mismatches, distinct, len) || replaces_pooled_scan)
            .then_some(pool)
    }

    /// The pool and the shortest row to scan on it, for a position whose forms neighbour-hash
    /// cannot take (asymmetric halves, a pair over 32 bases, mixed or non-blocking prefixes) or
    /// whose gate kept the reverse-aware scan; `None` to scan on the calling thread.
    ///
    /// The BFS scans each dequeued node's row (`[scan_start(count / 2 + 1), U)`) as it would
    /// sequentially, with the row's filter split over the pool and collected in index order, so
    /// rows after the first still skip the nodes earlier rows assigned (see
    /// `build_adjacency_graph`). Under [`ParallelDiscovery::Auto`] the position must visit at
    /// least [`PAR_MIN_SCAN_PAIRS`] count-eligible range visits, including assigned nodes
    /// ([`scan_pairs_from_index`]), and a row must have at least [`PAR_MIN_SCAN_ROW`] unassigned,
    /// count-eligible nodes. `Always` sends every nonempty eligible row, `Never` none. A pool of
    /// two or more threads must be attached; it is built on the first pooled row.
    fn pooled_scan<'a>(
        &'a self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        count_index: &[(usize, usize)],
    ) -> Option<(&'a AssignerPool, usize)> {
        let n = umi_counts.len();
        let min_row = match self.adjacency.discovery.policy {
            ParallelDiscovery::Auto
                if scan_pairs_from_index(count_index, n) >= PAR_MIN_SCAN_PAIRS =>
            {
                PAR_MIN_SCAN_ROW
            }
            ParallelDiscovery::Auto | ParallelDiscovery::Never => return None,
            ParallelDiscovery::Always => 1,
        };
        let pool = self.adjacency.discovery.pool.as_ref()?;
        (pool.threads() > 1).then_some((pool, min_row))
    }

    /// Build the graph from sorted, valid canonical forms of one underlying base length.
    /// Candidate lists and their shared admission drop here, before strand mapping starts.
    fn build_adjacency_graph(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
    ) -> (Vec<Node>, Vec<usize>) {
        // Candidate discovery: neighbour-hash when the forms admit it and the gate picks it,
        // else the reverse-aware scan. Either gives every BFS step the same children in the
        // same order, so only speed changes.
        let count_index = count_index(umi_counts.iter().map(|&(_, count, _)| count));
        // At zero edits no two canonical forms match: a forward match is the same string, and a
        // reverse match is the other spelling of the same form, which `count_paired` merged. So
        // every form is a root and no discovery runs.
        let neighbours = if self.adjacency.max_mismatches == 0 {
            Some(PairedNeighbours::Isolated)
        } else {
            self.neighbour_hash_lists(umi_counts, &count_index)
        };
        let pooled_scan = match neighbours {
            None => self.pooled_scan(umi_counts, &count_index),
            Some(_) => None,
        };
        self.adjacency.build_adjacency_graph(
            umi_counts,
            |lhs, rhs| self.matches_paired(lhs, rhs),
            neighbours.as_ref(),
            &count_index,
            pooled_scan,
        )
    }

    /// Get the prefix for lower-ordered reads in a pair
    ///
    /// # Returns
    ///
    /// String slice containing the lower prefix
    pub fn lower_read_umi_prefix(&self) -> &str {
        &self.lower_prefix
    }

    /// Get the prefix for higher-ordered reads in a pair
    ///
    /// # Returns
    ///
    /// String slice containing the higher prefix
    pub fn higher_read_umi_prefix(&self) -> &str {
        &self.higher_prefix
    }

    /// The orientation-prefixed key that `group` and `dedup` hand to [`assign`] for a paired
    /// UMI with halves `first` and `second`: `<lower>:first-<higher>:second` when the read's
    /// R1 is the genomically earlier read (or it has no mate), else
    /// `<higher>:first-<lower>:second`. The neighbour-hash path depends on this format (see
    /// "Neighbour-hash discovery" on the type).
    ///
    /// [`assign`]: UmiAssigner::assign
    #[must_use]
    pub fn orientation_key(&self, first: &str, second: &str, r1_earlier: bool) -> String {
        let (a, b) = if r1_earlier {
            (&self.lower_prefix, &self.higher_prefix)
        } else {
            (&self.higher_prefix, &self.lower_prefix)
        };
        format!("{a}:{first}-{b}:{second}")
    }

    /// Base length of the underlying (prefix-stripped) UMI, or `None` if it is not
    /// `BitEnc`-encodable (some base is not `A`/`C`/`G`/`T`).
    ///
    /// The group command tags each half of a paired UMI with an orientation prefix
    /// ([`lower_read_umi_prefix`](Self::lower_read_umi_prefix) /
    /// [`higher_read_umi_prefix`](Self::higher_read_umi_prefix), e.g. `aa:`/`bb:`) before
    /// calling [`assign`](UmiAssigner::assign), so a production key looks like
    /// `"aa:ACGT-bb:TTTT"`. DNA never contains `:`, so the sequence portion of each
    /// dash-delimited half is the text after the last `:` (and the whole half when no prefix
    /// was added, e.g. the clean UMIs the unit tests pass). Returns the summed base count of both halves (dashes excluded) when every base of
    /// both halves is `ACGT` and neither half exceeds 32 bases.
    ///
    /// A pair over 32 bases in total passes it even though it has no
    /// single `BitEnc` encoding. Without stripping the prefix, every production key (which always carries
    /// a `:`) would read as non-encodable, so a whole-key `BitEnc` check would either isolate
    /// every molecule (as a filter) or never fire (as the length guard).
    fn underlying_umi_len(key: &str) -> Option<usize> {
        let mut total = 0;
        let mut rest = key.as_bytes();
        loop {
            // Split off the next dash-delimited half via a byte search, avoiding the
            // `split('-')` iterator's per-call state on this hot path.
            let (half, more) = match rest.iter().position(|&b| b == b'-') {
                Some(pos) => (&rest[..pos], Some(&rest[pos + 1..])),
                None => (rest, None),
            };
            // The sequence is the bytes after the last ':' (orientation prefix), or the whole
            // half when unprefixed. `rposition` is a plain byte search (memrchr); crucially the
            // prefix bytes before it are never validated, so a prefix like `bb:` (containing the
            // non-base `b`) is correctly ignored rather than rejected.
            let seq = match half.iter().rposition(|&b| b == b':') {
                Some(pos) => &half[pos + 1..],
                None => half,
            };
            // Count ACGT bases and reject anything `BitEnc` cannot represent, matching
            // `BitEnc::from_umi_str` exactly (both cases accepted; >32 bases per half rejected)
            // without allocating the discarded 2-bit packing. This is the sole hot-path use of
            // the result, so the packed value was pure waste.
            let mut half_len = 0;
            for &b in seq {
                if !matches!(b, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't') {
                    return None;
                }
                if half_len >= 32 {
                    return None;
                }
                half_len += 1;
            }
            total += half_len;
            match more {
                Some(r) => rest = r,
                None => break,
            }
        }
        Some(total)
    }

    /// Whether a paired UMI's own orientation takes the `PairedA` strand, i.e. whether it sorts
    /// strictly before its reverse (`A-B` vs `B-A`). Exactly `umi < reverse(umi)` but with no
    /// allocation: `umi` is `first + "-" + second`, so its reverse is `second + "-" + first`, and
    /// comparing `umi`'s bytes against that virtual sequence is byte-for-byte identical to the
    /// allocating `umi < reverse(umi)` for *every* input. Ties (`umi == reverse(umi)`) return
    /// `false`.
    ///
    /// Comparing the halves directly (`first < second`) is *not* equivalent: when one half is a
    /// strict prefix of the other and the next byte sorts below `-` (`0x2D`), the separator
    /// reorders the whole-string comparison the other way. Valid `A`/`C`/`G`/`T`/`N` halves never
    /// trigger it (all sort above `-`), but `split`/`assign` do not constrain halves to those
    /// bases, so a leniently-accepted malformed UMI could otherwise flip the A/B strand versus the
    /// code this replaced.
    fn orientation_is_ab(umi: &str) -> bool {
        let (first, second) =
            Self::split(umi).expect("UMI should be valid paired format (validated above)");
        umi.bytes().cmp(second.bytes().chain(std::iter::once(b'-')).chain(first.bytes())).is_lt()
    }

    /// Split paired UMI into two parts
    ///
    /// Splits a paired UMI like "ACGT-TGCA" into its two components.
    ///
    /// # Arguments
    ///
    /// * `umi` - Paired UMI string (must contain exactly one '-')
    ///
    /// # Returns
    ///
    /// Result containing tuple of (first part, second part) as string slices
    ///
    /// # Errors
    ///
    /// Returns error if UMI doesn't contain exactly one '-'
    fn split(umi: &str) -> Result<(&str, &str)> {
        // Use byte operations for faster lookup since UMIs are ASCII
        let bytes = umi.as_bytes();
        if let Some(pos) = bytes.iter().position(|&b| b == b'-') {
            // Check for additional dashes after first
            if bytes[pos + 1..].contains(&b'-') {
                return Err(anyhow::anyhow!(
                    "UMI '{umi}' is not a valid paired UMI (expected format: 'A-B', found multiple '-')"
                ));
            }
            // SAFETY: '-' is a single byte ASCII, so splitting at its position is valid UTF-8
            Ok((&umi[..pos], &umi[pos + 1..]))
        } else {
            Err(anyhow::anyhow!("UMI '{umi}' is not a valid paired UMI (expected format: 'A-B')"))
        }
    }

    /// Reverse a paired UMI (A-B -> B-A)
    ///
    /// Swaps the two parts of a paired UMI, representing the read from the opposite strand.
    ///
    /// # Arguments
    ///
    /// * `umi` - Paired UMI to reverse
    ///
    /// # Returns
    ///
    /// Result containing the reversed UMI
    ///
    /// # Errors
    ///
    /// Returns error if UMI is not a valid paired UMI
    fn reverse(umi: &str) -> Result<String> {
        let (first, second) = Self::split(umi)?;
        // Pre-allocate exact capacity: second.len() + 1 (for '-') + first.len()
        let mut result = String::with_capacity(umi.len());
        result.push_str(second);
        result.push('-');
        result.push_str(first);
        Ok(result)
    }

    /// Get canonical form (lexically lower of A-B and B-A)
    ///
    /// Returns the lexically lower of the two orientations. This ensures that A-B and B-A
    /// map to the same canonical form for counting and grouping.
    ///
    /// # Arguments
    ///
    /// * `umi` - Paired UMI to canonicalize
    ///
    /// # Returns
    ///
    /// Result containing the canonical (lexically lower) form
    ///
    /// # Errors
    ///
    /// Returns error if UMI is not a valid paired UMI
    fn canonicalize_paired(umi: &str) -> Result<String> {
        let (first, second) = Self::split(umi)?;
        // Compare parts directly to avoid allocating reversed string when not needed
        // If first <= second, original "first-second" is canonical
        // If first > second, reversed "second-first" is canonical
        if first <= second {
            Ok(umi.to_string())
        } else {
            // Only allocate when we need the reversed form
            let mut result = String::with_capacity(umi.len());
            result.push_str(second);
            result.push('-');
            result.push_str(first);
            Ok(result)
        }
    }

    /// Count UMIs, treating A-B and B-A as the same
    ///
    /// Counts canonical forms of paired UMIs, so A-B and B-A contribute to the same count.
    ///
    /// Each entry also carries the canonical UMI's underlying (prefix-stripped) base length,
    /// taken from `underlying` rather than recomputed. That is sound because canonicalization
    /// only ever swaps the two halves (`A-B` <-> `B-A`), which leaves the base multiset — and
    /// therefore both `BitEnc`-encodability and the summed base count — unchanged. So every raw
    /// UMI folding into a canonical form contributes the same value, and taking the first is
    /// equivalent to recomputing it. See [`underlying_umi_len`](Self::underlying_umi_len).
    ///
    /// # Arguments
    ///
    /// * `umis` - Slice of paired UMI sequences
    /// * `underlying` - Per-UMI underlying base length (`None` if not `BitEnc`-encodable),
    ///   parallel to `umis`
    ///
    /// # Returns
    ///
    /// Vector of (canonical UMI, count, underlying base length) tuples
    fn count_paired(
        umis: &[Umi],
        underlying: &[Option<usize>],
    ) -> Vec<(Umi, usize, Option<usize>)> {
        let mut counts: AHashMap<Umi, (usize, Option<usize>)> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for (umi, len) in umis.iter().zip(underlying) {
            let canonical = Self::canonicalize_paired(umi)
                .expect("UMI should be valid paired format (validated in assign())");
            let entry = counts.entry(canonical).or_insert((0, *len));
            entry.0 += 1;
        }
        counts.into_iter().map(|(umi, (count, len))| (umi, count, len)).collect()
    }

    /// Check if UMIs match (including reversed)
    ///
    /// Returns true if the two UMIs are within edit distance, considering both the
    /// forward and reverse orientations. For example, "ACGT-TGCA" matches "TGCA-ACGT"
    /// with 0 edits even though they are different strings.
    ///
    /// # Arguments
    ///
    /// * `lhs` - First UMI
    /// * `rhs` - Second UMI
    ///
    /// # Returns
    ///
    /// `true` if UMIs match (forward or reversed) within threshold
    fn matches_paired(&self, lhs: &str, rhs: &str) -> bool {
        let max_mismatches = self.adjacency.max_mismatches as usize;
        if matches_within_threshold(lhs, rhs, max_mismatches) {
            return true;
        }
        // Compare `reverse(lhs)` against `rhs` without materializing the reversed string. This
        // runs once per candidate pair while building the adjacency graph, so the per-comparison
        // allocation `Self::reverse` used to incur was pure overhead.
        Self::reversed_matches_within(lhs, rhs, max_mismatches)
    }

    /// Whether `reverse(lhs)` (the `B-A` form of `lhs = "A-B"`) is within `max_mismatches` of
    /// `rhs`, computed allocation-free. Positionally equivalent to
    /// `matches_within_threshold(&reverse(lhs), rhs, max_mismatches)`: reversal preserves total
    /// length, so this requires `lhs.len() == rhs.len()` and then counts byte differences between
    /// the virtual `second-first` layout of `lhs` and `rhs`, short-circuiting past the threshold.
    /// Returns `false` for a non-paired `lhs` (no `-`), matching `reverse`'s error path.
    fn reversed_matches_within(lhs: &str, rhs: &str, max_mismatches: usize) -> bool {
        let lb = lhs.as_bytes();
        let rb = rhs.as_bytes();
        if lb.len() != rb.len() {
            return false;
        }
        let Some(dash) = lb.iter().position(|&b| b == b'-') else {
            return false;
        };
        let (first, second) = (&lb[..dash], &lb[dash + 1..]);
        let too_many = max_mismatches + 1;
        let mut mismatches = 0usize;
        // Virtual reverse is `second` ++ '-' ++ `first`; compare to `rhs` position-for-position.
        let mut check = |a: u8, b: u8| -> bool {
            if a != b {
                mismatches += 1;
            }
            mismatches < too_many
        };
        let sl = second.len();
        for i in 0..sl {
            if !check(second[i], rb[i]) {
                return false;
            }
        }
        if !check(b'-', rb[sl]) {
            return false;
        }
        for i in 0..first.len() {
            if !check(first[i], rb[sl + 1 + i]) {
                return false;
            }
        }
        mismatches <= max_mismatches
    }
}

impl UmiAssigner for PairedUmiAssigner {
    fn reset(&self) {
        // Molecule ids are produced via `self.adjacency.next_id()`, so the
        // counter that must be zeroed for per-position-group reuse lives in the
        // wrapped adjacency assigner. Delegate to its `reset` (a no-op default
        // here would leave the counter accumulating across groups, breaking the
        // chain's local-`0..k` per-group numbering that `distinct_mi_count` and
        // `assign_mi_offsets` rely on — see `chains/commands/{group,dedup}.rs`).
        self.adjacency.reset();
    }

    fn assign(&self, raw_umis: &[Umi]) -> Result<Vec<MoleculeId>> {
        if raw_umis.is_empty() {
            return Ok(Vec::new());
        }

        // Validate all are paired UMIs (exactly one '-'). Locate the first '-' and confirm no
        // second one, short-circuiting without the substring machinery of `split('-').count()`
        // on this per-UMI hot path.
        for umi in raw_umis {
            let bytes = umi.as_bytes();
            let is_paired = bytes
                .iter()
                .position(|&b| b == b'-')
                .is_some_and(|pos| !bytes[pos + 1..].contains(&b'-'));
            if !is_paired {
                bail!("UMI {umi} is not a paired UMI");
            }
        }

        // Work on uppercased UMIs so counting, matching, and strand assignment are all
        // case-insensitive. The CLI already emits uppercase UMIs, so when no input UMI contains a
        // lowercase byte -- the common case -- borrow `raw_umis` directly and allocate nothing.
        // Only when some UMI is mixed-case do we materialize an uppercased copy.
        let upper_owned: Vec<Umi>;
        let upper_umis: &[Umi] =
            if raw_umis.iter().any(|umi| umi.bytes().any(|b| b.is_ascii_lowercase())) {
                upper_owned = raw_umis.iter().map(|umi| umi.to_uppercase()).collect();
                &upper_owned
            } else {
                raw_umis
            };

        // Resolve each UMI's underlying (prefix-stripped) base length exactly once. `None` means
        // the UMI is not `BitEnc`-encodable. Every site below — the encodability filter, the
        // differing-length guard, and the per-UMI strand resolution in the single-molecule fast
        // path — reads this instead of re-running `underlying_umi_len`, which splits the key and
        // encodes both halves on every call.
        let underlying: Vec<Option<usize>> =
            upper_umis.iter().map(|umi| Self::underlying_umi_len(umi)).collect();

        // Count with A-B and B-A combined
        let mut umi_counts = Self::count_paired(upper_umis, &underlying);

        // Exclude paired UMIs whose underlying sequence is non-BitEnc-encodable before the
        // length guard, the `umi_counts.len() == 1` fast path, and adjacency grouping. Like the
        // edit and adjacency assigners, paired groups only encodable UMIs and routes each
        // distinct invalid UMI to its own `Single` molecule via `assign_with_invalid_fallback`,
        // so grouping does not depend on `--threads` or on which neighbour search runs. The check is prefix-aware
        // (`underlying_umi_len`) because production keys carry an orientation prefix
        // (`aa:ACGT-bb:TTTT`) that is never encodable as-is — a whole-key `BitEnc` check would
        // wrongly isolate every molecule. Without this filter an invalid canonical UMI would take
        // the fast path and get `PairedA`/`PairedB`, and a *same-length* invalid neighbour
        // (`ACGN-TTTT` beside `ACGT-TTTT`) would string-match into a valid molecule's adjacency
        // tree, while the neighbour-hash search (which encodes) isolates it.
        umi_counts.retain(|(_, _, underlying_len)| underlying_len.is_some());
        umi_counts.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        // All UMIs were invalid: give each distinct invalid string its own molecule, matching the
        // other assigners' all-invalid branch.
        if umi_counts.is_empty() {
            return Ok(assign_with_invalid_fallback(
                upper_umis,
                |_, _| None,
                || MoleculeId::Single(self.adjacency.next_id()),
            ));
        }

        // Reject differing-length paired UMIs the way fgbio does (see check_uniform_umi_length),
        // over the retained (encodable-underlying) UMIs. `underlying_umi_len` is the summed base
        // count of both halves (dashes and the orientation prefix excluded), with each half capped
        // at 32 bases. Because it strips the prefix, this
        // guard also fires on the prefixed production keys (a whole-key `BitEnc::from_umi_str`
        // returned `None` for them, so the guard was previously a silent no-op in production).
        // Genuinely differing-length *valid* paired UMIs still trip the guard.
        check_uniform_umi_length(umi_counts.iter().filter_map(|(_, _, len)| *len))?;

        if umi_counts.len() == 1 {
            let id = self.adjacency.next_id();
            let ab = MoleculeId::PairedA(id);
            let ba = MoleculeId::PairedB(id);

            // Only the single valid molecule's UMIs get a strand; each distinct invalid
            // (non-encodable) UMI gets its own `Single` (see `assign_with_invalid_fallback`),
            // as in the multi-molecule path. Strand is by the UMI's own orientation.
            return Ok(assign_with_invalid_fallback(
                upper_umis,
                |idx, umi| {
                    underlying[idx]
                        .is_some()
                        .then(|| if Self::orientation_is_ab(umi) { ab } else { ba })
                },
                || MoleculeId::Single(self.adjacency.next_id()),
            ));
        }

        let (nodes, roots) = self.build_adjacency_graph(&umi_counts);

        #[cfg(test)]
        retention_probe::strand_map(self.adjacency.discovery.pool.as_ref());

        // Assign IDs with A/B variants - build a map from UMI string to MoleculeId
        // Use owned strings since we need to store reversed UMIs
        let mut umi_to_id: AHashMap<String, MoleculeId> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());

        for &root_idx in &roots {
            let id = self.adjacency.next_id();
            let ab = MoleculeId::PairedA(id);
            let ba = MoleculeId::PairedB(id);

            let root = &nodes[root_idx];
            let root_umi = &umi_counts[root_idx].0;
            let root_rev = Self::reverse(root_umi)
                .expect("UMI should be valid paired format (validated above)");

            umi_to_id.insert(root_umi.clone(), ab);
            umi_to_id.insert(root_rev, ba);

            // Process descendants
            let mut stack = root.children.clone();
            while let Some(child_idx) = stack.pop() {
                let child = &nodes[child_idx];
                let child_umi = &umi_counts[child_idx].0;
                let child_rev = Self::reverse(child_umi)
                    .expect("UMI should be valid paired format (validated above)");

                // Determine which strand based on similarity to root
                if count_mismatches(root_umi, child_umi) < count_mismatches(root_umi, &child_rev) {
                    umi_to_id.insert(child_umi.clone(), ab);
                    umi_to_id.insert(child_rev, ba);
                } else {
                    umi_to_id.insert(child_umi.clone(), ba);
                    umi_to_id.insert(child_rev, ab);
                }

                stack.extend(&child.children);
            }
        }

        // Build result Vec indexed by input position. Each distinct invalid (non-encodable) UMI
        // gets its own molecule (see `assign_with_invalid_fallback`), as in the edit and
        // adjacency assigners. An unencodable UMI has no valid strand, so it is a plain `Single`.
        Ok(assign_with_invalid_fallback(
            upper_umis,
            |_, umi| umi_to_id.get(umi).copied(),
            || MoleculeId::Single(self.adjacency.next_id()),
        ))
    }

    fn is_same_umi(&self, a: &str, b: &str) -> bool {
        // Fold case so this helper matches `assign()` (which works on `upper_umis`); mixed-case
        // callers must not disagree.
        let a = a.to_uppercase();
        let b = b.to_uppercase();
        if a == b {
            return true;
        }
        // Check if A-B equals B-A
        if let (Ok((a1, a2)), Ok((b1, b2))) = (Self::split(&a), Self::split(&b)) {
            a1 == b2 && a2 == b1
        } else {
            false
        }
    }

    fn canonicalize(&self, umi: &str) -> String {
        // Fold case before canonicalizing so mixed-case spellings collapse to the same
        // uppercase canonical form, matching `assign()`.
        let upper = umi.to_uppercase();
        Self::canonicalize_paired(&upper).unwrap_or(upper)
    }

    fn split_templates_by_pair_orientation(&self) -> bool {
        false
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;
    use std::collections::{HashMap, HashSet};

    // ========================================================================
    // Helper Functions
    // ========================================================================

    /// Helper function to repeat an element n times
    fn repeat_n<T: Clone>(item: T, n: usize) -> Vec<T> {
        vec![item; n]
    }

    /// Helper to convert assignments to groups for easier testing
    /// Returns a vector of sets of UMIs that are assigned the same ID
    fn group_assignments(
        umis: &[Umi],
        assignments: &[MoleculeId],
        strip_suffix: bool,
    ) -> Vec<HashSet<String>> {
        let mut groups: HashMap<String, HashSet<String>> = HashMap::new();

        for (umi, id) in umis.iter().zip(assignments.iter()) {
            let group_key = if strip_suffix {
                // Strip /A or /B suffix
                id.base_id_string()
            } else {
                id.to_string()
            };
            groups.entry(group_key).or_default().insert(umi.clone());
        }

        groups.into_values().collect()
    }

    /// Helper to build a lookup map from UMI string to `MoleculeId` for test assertions
    fn build_assignment_map(
        umis: &[Umi],
        assignments: &[MoleculeId],
    ) -> HashMap<String, MoleculeId> {
        umis.iter().zip(assignments.iter()).map(|(umi, id)| (umi.clone(), *id)).collect()
    }

    /// Helper to check if two group collections are equivalent
    fn assert_groups_eq(groups: &[HashSet<String>], expected: &[HashSet<String>]) {
        assert_eq!(groups.len(), expected.len(), "Different number of groups");
        for exp_group in expected {
            assert!(
                groups.iter().any(|g| g == exp_group),
                "Expected group {exp_group:?} not found in actual groups"
            );
        }
    }

    // ========================================================================
    // Basic Function Tests
    // ========================================================================

    #[rstest]
    #[case("AAAA", "AAAA", 0, "identical sequences")]
    #[case("AAAA", "AAAC", 1, "one mismatch at end")]
    #[case("AAAA", "CCCC", 4, "all positions differ")]
    #[case("AAAA", "AACC", 2, "two mismatches")]
    #[case("AAA", "AAAA", usize::MAX, "different lengths")]
    #[case("", "", 0, "empty sequences")]
    #[case("A", "A", 0, "single character match")]
    #[case("A", "T", 1, "single character mismatch")]
    fn test_count_mismatches(
        #[case] a: &str,
        #[case] b: &str,
        #[case] expected: usize,
        #[case] description: &str,
    ) {
        assert_eq!(count_mismatches(a, b), expected, "Failed for: {description}");
    }

    /// The number of UMI bases in a (possibly paired) UMI string, excluding the
    /// `-` segment delimiter. Matches `BitEnc::len` for BitEnc-encoded UMIs
    /// (which also skips dashes), so string- and BitEnc-based assigners compute
    /// the same length for `check_uniform_umi_length`. Test-only reference for
    /// that equivalence; production code length-checks via `BitEnc::len`.
    fn base_umi_length(umi: &str) -> usize {
        umi.bytes().filter(|&b| b != b'-').count()
    }

    #[rstest]
    #[case("ACGT", 4, "unpaired UMI")]
    #[case("ACT-ACT", 6, "paired UMI, dash excluded")]
    #[case("ACT-AC", 5, "paired UMI, shorter second segment")]
    #[case("", 0, "empty")]
    #[case("-", 0, "lone delimiter")]
    fn test_base_umi_length(#[case] umi: &str, #[case] expected: usize, #[case] description: &str) {
        assert_eq!(base_umi_length(umi), expected, "Failed for: {description}");
    }

    #[rstest]
    #[case::empty(vec![])]
    #[case::single(vec![4])]
    #[case::all_equal(vec![6, 6, 6])]
    fn test_check_uniform_umi_length_ok(#[case] lengths: Vec<usize>) {
        check_uniform_umi_length(lengths).expect("absent or uniform lengths must pass");
    }

    /// The error lists every distinct length in ascending order, so it does not depend on the
    /// order the lengths arrive in (assigners feed them from hash-map iteration).
    #[rstest]
    #[case::second_differs(vec![6, 5], "Multiple UMI lengths: 5, 6")]
    #[case::later_differs(vec![6, 6, 5], "Multiple UMI lengths: 5, 6")]
    #[case::shorter_first(vec![5, 6], "Multiple UMI lengths: 5, 6")]
    #[case::three_lengths(vec![4, 4, 6, 5, 4], "Multiple UMI lengths: 4, 5, 6")]
    fn test_check_uniform_umi_length_errors(#[case] lengths: Vec<usize>, #[case] expected: &str) {
        let err = check_uniform_umi_length(lengths).expect_err("differing lengths must fail");
        assert_eq!(err.to_string(), expected);
    }

    /// fgbio's `GroupReadsByUmi` throws on UMIs of differing length
    /// (`GroupReadsByUmiTest.scala:513`, `Sequences.countMismatches`'s `require`).
    /// Every sequential mismatch-based assigner must reject them the same way
    /// rather than silently under-group via `count_mismatches` -> `usize::MAX`
    /// (tracker GRP-01). `Identity` groups by exact match and has no length
    /// constraint, matching fgbio's identity assigner.
    #[rstest]
    #[case::edit(
        crate::assigner::Strategy::Edit,
        vec!["AAAA".to_string(), "AAA".to_string()],
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    #[case::adjacency(
        crate::assigner::Strategy::Adjacency,
        vec!["AAAA".to_string(), "AAA".to_string()],
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    #[case::paired(
        crate::assigner::Strategy::Paired,
        vec!["ACT-ACT".to_string(), "ACT-AC".to_string()],
        "Multiple UMI lengths: 5, 6"
    )]
    fn test_sequential_assigner_rejects_differing_umi_lengths(
        #[case] strategy: crate::assigner::Strategy,
        #[case] umis: Vec<Umi>,
        #[case] expected: &str,
    ) {
        let assigner = strategy.new_assigner_full(1, 100);
        let err = assigner.assign(&umis).expect_err("differing UMI lengths must be an error");
        assert_eq!(err.to_string(), expected);
    }

    /// GRP-01 parity: a non-`BitEnc`-encodable UMI (invalid bases) whose base length differs
    /// from the valid UMIs must NOT trip the differing-length guard. The assigners exclude
    /// non-encodable UMIs from the length check (the encoded neighbour search never sees
    /// them), then give the invalid UMI its own molecule. Before this fix the `Edit`/`Paired`
    /// scans failed on `["AAAA", "NNN"]`-style input while the encoded paths continued on the
    /// valid subset. Differing-length *valid* UMIs are still an
    /// error (see `test_sequential_assigner_rejects_differing_umi_lengths`).
    ///
    /// Scoped to the `Edit` and `Paired` sequential paths this fix touched; the `Adjacency`
    /// path already length-checks over the encoded (encodable-only) set.
    ///
    /// fgbio divergence is *intentional* here, so these assertions encode fgumi's chosen
    /// behavior rather than fgbio parity: fgbio never drops non-encodable UMIs, so on this exact
    /// mixed input its assigners *reject* the whole family instead of grouping the valid subset.
    /// The `Edit` strategy (`SimpleErrorUmiAssigner`) throws via `Sequences.countMismatches`'s
    /// `require(s1.length == s2.length)` (`fgbio` `Sequences.scala:99`), and `Paired`
    /// (`PairedUmiAssigner extends AdjacencyUmiAssigner`) throws via the `umiLength` `require`
    /// (`fgbio` `GroupReadsByUmi.scala:283`) -- both see the length-3 `NNN` / length-5 `NN-NN`
    /// beside the length-4 `AAAA` / length-7 `ACT-ACT`. fgumi deliberately tolerates invalid-base
    /// UMIs of a differing length by excluding them from the guard (GRP-01) and grouping only the
    /// encodable UMIs. Differing-length *valid* UMIs still match fgbio by rejecting (see
    /// `test_sequential_assigner_rejects_differing_umi_lengths`).
    #[rstest]
    #[case::edit(
        crate::assigner::Strategy::Edit,
        vec!["AAAA".to_string(), "AAAA".to_string(), "NNN".to_string()]
    )]
    #[case::paired(
        crate::assigner::Strategy::Paired,
        vec!["ACT-ACT".to_string(), "ACT-ACT".to_string(), "NN-NN".to_string()]
    )]
    fn test_sequential_assigner_excludes_invalid_umis_from_length_guard(
        #[case] strategy: crate::assigner::Strategy,
        #[case] umis: Vec<Umi>,
    ) {
        // Must not fail on the mixed valid/invalid, differing-length input.
        let assigner = strategy.new_assigner_full(1, 100);
        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(ids.len(), umis.len());
        // The two identical valid UMIs share a molecule; the invalid UMI gets its own.
        assert_eq!(ids[0], ids[1], "identical valid UMIs must share a molecule");
        assert_ne!(ids[0], ids[2], "invalid-base UMI must not join the valid molecule");
        assert_ne!(
            ids[2],
            MoleculeId::None,
            "invalid-base UMI gets its own molecule (fgbio assigns every UMI a molecule)"
        );
    }

    /// `reset()` must return a reused assigner to its initial molecule-id
    /// numbering. The chain group/dedup loops reuse ONE assigner across
    /// position groups and call `reset()` per group so each group emits local
    /// ids `0..k` (which `distinct_mi_count` and the downstream
    /// `assign_mi_offsets` global rebase depend on). The trait's default
    /// `reset()` is a no-op, so an assigner that carries a counter but forgets
    /// to override it silently leaves the counter accumulating — corrupting the
    /// per-group MI numbering. This pins that every sequential strategy actually
    /// resets, including `Paired` (which delegates to its wrapped adjacency
    /// counter and would otherwise inherit the no-op default).
    #[rstest]
    #[case::identity(
        crate::assigner::Strategy::Identity,
        0,
        vec!["AAAA".to_string(), "AAAA".to_string(), "CCCC".to_string()]
    )]
    #[case::edit(
        crate::assigner::Strategy::Edit,
        1,
        vec!["AAAA".to_string(), "AAAT".to_string(), "CCCC".to_string()]
    )]
    #[case::adjacency(
        crate::assigner::Strategy::Adjacency,
        1,
        vec!["AAAA".to_string(), "AAAT".to_string(), "CCCC".to_string()]
    )]
    #[case::paired(
        crate::assigner::Strategy::Paired,
        1,
        vec!["ACT-ACT".to_string(), "ACT-ACT".to_string(), "TGA-TGA".to_string()]
    )]
    fn reset_restores_initial_molecule_numbering(
        #[case] strategy: crate::assigner::Strategy,
        #[case] edits: u32,
        #[case] umis: Vec<Umi>,
    ) {
        let assigner = strategy.new_assigner_full(edits, 100);
        let first = assigner.assign(&umis).expect("assign should succeed");
        // Advance the internal counter with an extra batch (no reset here).
        let _ = assigner.assign(&umis).expect("assign should succeed");
        // Without reset, the reused assigner's ids drift past the first block —
        // this guards against a no-op `reset()` making the assertion below pass
        // trivially.
        let reused = assigner.assign(&umis).expect("assign should succeed");
        assert_ne!(reused, first, "reused assign without reset must advance ids for {strategy:?}");
        // reset() must restore the initial local numbering, so a reused
        // (reset) assigner is byte-identical to a fresh one per group.
        assigner.reset();
        let after_reset = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(
            after_reset, first,
            "reset() must restore local `0..k` molecule numbering for {strategy:?}"
        );
    }

    // ========================================================================
    // IdentityUmiAssigner Tests
    // ========================================================================

    #[test]
    fn test_identity_assigner_basic() {
        let assigner = IdentityUmiAssigner::new();
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAAAT".to_string(),
            "ACGTAC".to_string(),
            "ACGTAC".to_string(),
            "AAAAAA".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Count unique IDs
        let unique_ids: HashSet<_> = assignments.iter().collect();
        assert_eq!(unique_ids.len(), 3);
    }

    #[test]
    fn test_identity_assigner_groups_exact_matches() {
        let assigner = IdentityUmiAssigner::new();
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAAAT".to_string(),
            "ACGTAC".to_string(),
            "ACGTAC".to_string(),
            "AAAAAA".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);

        // Should create 3 groups: {AAAAAA}, {AAAAAT}, {ACGTAC}
        assert_eq!(groups.len(), 3);

        let expected_groups: Vec<HashSet<String>> = vec![
            vec!["AAAAAA".to_string()].into_iter().collect(),
            vec!["AAAAAT".to_string()].into_iter().collect(),
            vec!["ACGTAC".to_string()].into_iter().collect(),
        ];

        assert_groups_eq(&groups, &expected_groups);
    }

    // ========================================================================
    /// `NgramIndex` packs each partition into a `u32` (2 bits/base), so a
    /// partition wider than 16 bases would silently truncate the key. At
    /// `max_mismatches == 0` the single partition spans the whole UMI, so this
    /// is reachable for any UMI longer than 16 bases; the constructor must
    /// decline rather than build a degenerate index.
    #[rstest]
    #[case::zero_mismatches_at_limit(0, 16, Some(()))]
    #[case::zero_mismatches_one_past_limit(0, 17, None)]
    #[case::zero_mismatches_long_umi(0, 20, None)]
    #[case::one_mismatch_long_umi(1, 20, Some(()))]
    fn test_ngram_index_declines_oversized_partitions(
        #[case] max_mismatches: u32,
        #[case] umi_len: usize,
        #[case] expected: Option<()>,
    ) {
        let umi = "ACGT".repeat(umi_len.div_ceil(4))[..umi_len].to_string();
        let other = format!("T{}", &umi[1..]);
        let umis = vec![(0usize, umi.as_str()), (1usize, other.as_str())];
        assert_eq!(NgramIndex::new(&umis, max_mismatches).map(|_| ()), expected);
    }

    /// `NgramIndex::from_encoded` declines what it cannot partition or compare: an empty list,
    /// mixed base counts, and UMIs too short to split into `max_mismatches + 1` pieces.
    #[rstest]
    #[case::empty(&[], 1, false)]
    #[case::mixed_base_counts(&["ACGT", "ACG"], 1, false)]
    #[case::too_short_to_partition(&["A", "C"], 1, false)]
    #[case::dashes_dropped(&["AC-GT", "AC-GA"], 1, true)]
    #[case::uniform(&["ACGT", "ACGA"], 1, true)]
    fn test_ngram_index_from_encoded_declines(
        #[case] umis: &[&str],
        #[case] max_mismatches: u32,
        #[case] builds: bool,
    ) {
        let encoded: Vec<(usize, BitEnc)> = umis
            .iter()
            .enumerate()
            .map(|(i, umi)| (i, BitEnc::from_umi_str(umi).expect("encodable")))
            .collect();
        assert_eq!(NgramIndex::from_encoded(&encoded, max_mismatches).is_some(), builds);
    }

    /// Both query methods return exactly the indexed UMIs within the distance, and nothing for
    /// a query whose base count differs from the indexed UMIs' (shorter or longer), rather
    /// than comparing unequal lengths.
    ///
    /// `too_short_indivisible` indexes 7-base UMIs, which split at k=1 into two 3-base
    /// partitions with a base left over. Its 6-base query is a prefix of `ACGTACG`, so it
    /// covers both partitions and matches both of `ACGTACG`'s; only a guard on the full length
    /// (not on the partitions' 6-base span) rejects it rather than comparing unequal lengths.
    #[rstest]
    #[case::exact(&["ACGTAC", "ACGTAG", "TTTTTT"], "ACGTAC", &[(0, 0), (1, 1)])]
    #[case::one_off(&["ACGTAC", "ACGTAG", "TTTTTT"], "ACGTAG", &[(0, 1), (1, 0)])]
    #[case::too_short(&["ACGTAC", "ACGTAG", "TTTTTT"], "ACGTA", &[])]
    #[case::too_long(&["ACGTAC", "ACGTAG", "TTTTTT"], "ACGTACG", &[])]
    #[case::too_short_indivisible(&["ACGTACG", "TTTTTTT"], "ACGTAC", &[])]
    fn test_ngram_index_find_within_length_guard(
        #[case] indexed: &[&str],
        #[case] query: &str,
        #[case] expected: &[(usize, u32)],
    ) {
        let umis: Vec<(usize, &str)> = indexed.iter().copied().enumerate().collect();
        let index = NgramIndex::new(&umis, 1).expect("index builds");
        let mut by_string = index.find_within(query, 1);
        let mut by_encoding =
            index.find_within_encoded(&BitEnc::from_bytes(query.as_bytes()).expect("ACGT"), 1);
        by_string.sort_unstable();
        by_encoding.sort_unstable();
        assert_eq!(by_string, expected);
        assert_eq!(by_encoding, expected);
    }

    /// Paired canonical forms always carry the `-` separator between the two halves, and `-`
    /// is not a base. The constructors the paired strategy uses, [`NgramIndex::new`] and
    /// [`BkTree::from_umis`], encode only bases (`ACGT`, either case), so they invariably
    /// decline dash-delimited forms. (`NgramIndex::from_encoded` does not: it indexes dashed
    /// forms on their bases, which is why the paired assigner itself is also pinned, by
    /// `test_paired_assigner_never_builds_an_index`.)
    ///
    /// This pins that invariant deliberately: the indexed candidate search
    /// (`find_within`) is forward-Hamming only, so were these constructors ever taught to accept
    /// dash-delimited forms (e.g. by stripping the dash for a perf win on large paired pools),
    /// the paired strategy would silently drop the reverse-orientation (`A-B` == `B-A`, GRP3-01)
    /// edges its matcher draws. A change that makes this test fail must also make the indexed
    /// path reverse-aware.
    #[test]
    fn test_paired_forms_are_never_indexed_because_of_the_dash() {
        let umis = vec![(0usize, "ACGT-TGCA"), (1usize, "AAAA-CCCC"), (2usize, "TTTT-GGGG")];
        assert!(
            NgramIndex::new(&umis, 1).is_none(),
            "NgramIndex::new must decline dash-delimited paired forms (`-` is not a base)"
        );
        assert!(
            BkTree::from_umis(&umis).is_none(),
            "BkTree::from_umis must decline dash-delimited paired forms (`-` is not a base)"
        );
    }

    /// The paired assigner never builds an index, even for a pool that
    /// [`IndexThreshold::Always`] admits, at k=1 (N-gram) or k>1 (BK-tree). Its indexed
    /// candidate search is forward-Hamming only, so an index would drop the reverse-orientation
    /// (`A-B` == `B-A`) edges; it stays on its reverse-aware scan because every paired form
    /// carries a `-` that its index constructors decline. This pins the invariant at the
    /// assigner, so routing the paired path through a dash-skipping encoding (as the edit and
    /// adjacency assigners do with `NgramIndex::from_encoded`) fails here.
    #[rstest]
    #[case::edits_one(1)]
    #[case::edits_two(2)]
    fn test_paired_assigner_never_builds_an_index(#[case] max_mismatches: u32) {
        let halves = umis_with_distinct(MERGE_DEFER_POINT * 2, 4, 0x9A1D);
        let umis: Vec<Umi> =
            halves.iter().zip(halves.iter().rev()).map(|(a, b)| format!("{a}-{b}")).collect();
        let assigner =
            PairedUmiAssigner::new_with_index_threshold(max_mismatches, IndexThreshold::Always);
        assert!(assigner.uses_index(umis.len()), "the pool must be index-eligible");
        index_probe::take();
        assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 0, "the paired assigner must not build an index");
    }

    /// A paired pool of `templates` reads from `molecules` random molecules with halves of
    /// `half_len` bases: each read takes one molecule in either orientation, and about a third
    /// carry one changed base, so the pool has forward and reverse-orientation (GRP3-01)
    /// one-mismatch families with skewed counts. With `prefix_len`, each key gets `group`'s
    /// orientation prefixes (`a`/`b` repeated `prefix_len` times), the first half from the
    /// earlier read on a random half of the reads.
    #[expect(
        clippy::cast_possible_truncation,
        reason = "values are reduced modulo the pool size, far below 2^32"
    )]
    fn paired_family_pool(
        half_len: usize,
        molecules: usize,
        templates: usize,
        prefix_len: Option<usize>,
        seed: u64,
    ) -> Vec<Umi> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut next = xorshift(seed);
        let mols: Vec<(Vec<u8>, Vec<u8>)> = (0..molecules)
            .map(|_| {
                let mut half =
                    || -> Vec<u8> { (0..half_len).map(|_| bases[(next() % 4) as usize]).collect() };
                (half(), half())
            })
            .collect();
        (0..templates)
            .map(|_| {
                // Skew toward low molecule indices so families have a dominant parent.
                let m = ((next() % molecules as u64) * (next() % molecules as u64)) as usize
                    / molecules;
                let (l, r) = &mols[m];
                let (mut first, mut second) = if next().is_multiple_of(2) {
                    (l.clone(), r.clone())
                } else {
                    (r.clone(), l.clone())
                };
                if next().is_multiple_of(3) {
                    let pos = (next() % (2 * half_len as u64)) as usize;
                    let half = if pos < half_len { &mut first } else { &mut second };
                    let at = pos % half_len;
                    let cur = bases.iter().position(|&b| b == half[at]).expect("base");
                    half[at] = bases[(cur + 1) % 4];
                }
                let (first, second) = (
                    String::from_utf8(first).expect("ASCII"),
                    String::from_utf8(second).expect("ASCII"),
                );
                match prefix_len {
                    None => format!("{first}-{second}"),
                    Some(len) => {
                        let (lower, higher) = ("a".repeat(len), "b".repeat(len));
                        if next().is_multiple_of(2) {
                            format!("{lower}:{first}-{higher}:{second}")
                        } else {
                            format!("{higher}:{first}-{lower}:{second}")
                        }
                    }
                }
            })
            .collect()
    }

    /// `(umi, copies)` pairs as a flat list of reads.
    fn reads_of(spec: &[(&str, usize)]) -> Vec<Umi> {
        spec.iter().flat_map(|&(umi, n)| std::iter::repeat_n(umi.to_string(), n)).collect()
    }

    /// The paired pools of [`test_paired_nh_matches_scan`], by label.
    fn paired_nh_case(label: &str) -> Vec<Umi> {
        match label {
            "prefixed_k1" => paired_family_pool(9, 40, 200, Some(2), 0xA11),
            "prefixed_k2" => paired_family_pool(9, 40, 200, Some(3), 0xA12),
            "unprefixed_symmetric_k1" => paired_family_pool(9, 40, 200, None, 0xA13),
            // `GAAA-CCCC` canonicalises to `CCCC-GAAA`, four or more mismatches from
            // `AAAA-CCCC` forward but one from its reverse `CCCC-AAAA`.
            "unprefixed_reverse_edge_grp3_01" => {
                reads_of(&[("AAAA-CCCC", 10), ("GAAA-CCCC", 2), ("TTTT-GGGG", 3)])
            }
            // `ACGTACGTA-ACGTACGTA` is its own reverse; its neighbours reach it forward and
            // through their reverse.
            "palindrome" => reads_of(&[
                ("ACGTACGTA-ACGTACGTA", 10),
                ("ACGTACGTA-ACGTACGTT", 2),
                ("ACGTACGTT-ACGTACGTA", 1),
                ("TCGTACGTA-ACGTACGTA", 2),
                ("GGGGGGGGG-CCCCCCCCC", 4),
            ]),
            "mixed_case" => reads_of(&[
                ("ACGTACGTA-TTTTCCCCA", 6),
                ("acgtacgta-ttttcccca", 4),
                ("TTTTCCCCA-ACGTACGTT", 3),
                ("ttttccccA-acgtacgta", 2),
                ("GGGGAAAAC-CCCCAAAAG", 3),
            ]),
            "invalid_umis_mixed_in" => reads_of(&[
                ("ACGT-TTTT", 10),
                ("ACGN-TTTT", 3),
                ("ACGA-TTTT", 2),
                ("TTTT-ACGA", 1),
                ("TTTT-NCGT", 1),
                ("GGCC-AATT", 4),
            ]),
            "asymmetric_halves_takes_scan" => {
                reads_of(&[("AC-GTA", 10), ("ACG-TA", 3), ("AC-GTT", 2), ("TA-ACG", 1)])
            }
            "mixed_prefixed_unprefixed_takes_scan" => reads_of(&[
                ("aa:ACGT-bb:TTTT", 10),
                ("aa:ACGA-bb:TTTT", 2),
                ("ACGT-TTTT", 3),
                ("TTTT-ACGA", 1),
            ]),
            // One-character prefixes at two mismatches: swapping the halves puts `b` against
            // `a` twice, two mismatches, within k. `a:ACGT-b:TGCA` and `a:TGCA-b:ACGT` are both
            // canonical and eight bases apart forward, but the reverse of the first equals the
            // second except at the two prefix positions, so the scan links them and a
            // forward-only neighbour-hash would not.
            "non_blocking_prefixes_takes_scan" => {
                reads_of(&[("a:ACGT-b:TGCA", 10), ("a:TGCA-b:ACGT", 2), ("a:GGGG-b:CCCC", 2)])
            }
            "over_32_bases_takes_scan" => paired_family_pool(17, 30, 200, None, 0xA14),
            // Two prefix pairs, each blocking on its own (`aa`/`bb` and `cc`/`dd` differ at
            // both positions): the encodings drop the prefixes, so neighbour-hash would link
            // `aa:ACGT-bb:TTTT` with `cc:ACGA-dd:TTTT`, which the scan compares with their
            // prefixes and keeps apart.
            "different_prefix_pairs_takes_scan" => reads_of(&[
                ("aa:ACGT-bb:TTTT", 10),
                ("aa:ACGA-bb:TTTT", 2),
                ("cc:ACGA-dd:TTTT", 3),
                ("cc:ACGT-dd:TTTA", 1),
            ]),
            other => panic!("unknown case {other}"),
        }
    }

    /// The paired assigner's neighbour-hash path (forced with [`NeighbourHash::Always`], with
    /// no pool or a 2-thread pool every discovery is sent to) gives exactly the ids of its
    /// reverse-aware scan ([`NeighbourHash::Never`]), `Vec` for `Vec`, strands included. The
    /// `*_takes_scan` pools are ones whose forms do not make `matches_paired` a Hamming
    /// relation on 2-bit encodings, so neighbour-hash must not run on them (their reverse-aware
    /// scan runs instead); it runs once on every other pool. On every pool, one discovery runs
    /// on the pool exactly when one is attached.
    ///
    /// `palindrome` also pins why the reverse cross discovery may skip distance 0: a form's
    /// reverse equals another canonical form only when the two are the same form (here
    /// `ACGTACGTA-ACGTACGTA`), so nothing is lost.
    #[rstest]
    #[case::prefixed_k1("prefixed_k1", 1, true)]
    #[case::prefixed_k2("prefixed_k2", 2, true)]
    #[case::unprefixed_symmetric_k1("unprefixed_symmetric_k1", 1, true)]
    #[case::unprefixed_reverse_edge_grp3_01("unprefixed_reverse_edge_grp3_01", 1, true)]
    #[case::palindrome("palindrome", 1, true)]
    #[case::mixed_case("mixed_case", 1, true)]
    #[case::invalid_umis_mixed_in("invalid_umis_mixed_in", 1, true)]
    #[case::asymmetric_halves_takes_scan("asymmetric_halves_takes_scan", 1, false)]
    #[case::mixed_prefixed_unprefixed_takes_scan("mixed_prefixed_unprefixed_takes_scan", 1, false)]
    #[case::non_blocking_prefixes_takes_scan("non_blocking_prefixes_takes_scan", 2, false)]
    #[case::over_32_bases_takes_scan("over_32_bases_takes_scan", 1, false)]
    #[case::different_prefix_pairs_takes_scan("different_prefix_pairs_takes_scan", 1, false)]
    fn test_paired_nh_matches_scan(
        #[case] label: &str,
        #[case] k: u32,
        #[case] expect_nh: bool,
        #[values(None, Some(2))] threads: Option<usize>,
    ) {
        let umis = paired_nh_case(label);
        let expected = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        let pool = threads.map(AssignerPool::new);
        neighbour_hash_probe::take();
        parallel_probe::take();
        parallel_probe::take_cross();
        let ids = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Always)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool.clone())
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), usize::from(expect_nh), "neighbour-hash runs");
        // A pool neighbour-hash cannot take runs the reverse-aware scan, on the pool when one
        // is attached; either way one discovery runs on the pool exactly when one is attached.
        assert_eq!(parallel_probe::take(), usize::from(pool.is_some()), "parallel discoveries");
        // Unprefixed neighbour-hash pools also probe the reverse encodings; that pass runs on
        // the pool exactly when the forward pass does.
        let cross = expect_nh && pool.is_some() && !umis.iter().any(|u| u.contains(':'));
        assert_eq!(parallel_probe::take_cross(), usize::from(cross), "pooled cross passes");
        assert_eq!(ids, expected, "neighbour-hash must not change molecule ids");
    }

    /// `distinct` unprefixed paired forms of two 6-base halves, each seen once. The halves start
    /// with `A` and `T`, so no form is another's swapped spelling and every form stays distinct;
    /// the other bases spell the form's index in base 4.
    fn singleton_paired_forms(distinct: usize) -> Vec<Umi> {
        (0..distinct)
            .map(|i| {
                let digits: String =
                    (0..10).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
                format!("A{}-T{}", &digits[..5], &digits[5..])
            })
            .collect()
    }

    /// Under [`ParallelDiscovery::Auto`], the reverse-aware scan runs its rows on the attached
    /// pool exactly when the scan would visit at least [`PAR_MIN_SCAN_PAIRS`] pairs. `distinct`
    /// singleton forms (every count 1, so every parent scans all `U` nodes) visit `U^2` pairs:
    /// 511 forms (261,121 pairs) fall one row short of `2^18`, 512 (262,144) reach it.
    /// Neighbour-hash is off so the scan always runs; the ids equal the calling-thread scan's
    /// either way.
    #[rstest]
    #[case::below(511, 0)]
    #[case::at(512, 1)]
    fn test_paired_pooled_scan_auto_threshold(#[case] distinct: usize, #[case] pooled: usize) {
        let umis = singleton_paired_forms(distinct);
        assert_eq!(scan_pairs(&vec![1; distinct]) >= PAR_MIN_SCAN_PAIRS, pooled == 1);
        let expected = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        parallel_probe::take();
        let ids = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .with_parallel_discovery(ParallelDiscovery::Auto)
            .with_pool(AssignerPool::new(2))
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(parallel_probe::take(), pooled, "pooled scans");
        assert_eq!(ids, expected);
    }

    /// Live paired neighbour lists share the run's retention admission: a contender uses
    /// on-demand lookups with identical ids, and can retain again after the owner is dropped.
    #[rstest]
    fn test_paired_retention_is_shared(
        #[values(1, 2)] k: u32,
        #[values(false, true)] prefixed: bool,
    ) {
        let key_assigner = PairedUmiAssigner::new(k);
        let umis: Vec<Umi> = ["AAAA", "AAAT", "AATT"]
            .into_iter()
            .map(|left| {
                if prefixed {
                    key_assigner.orientation_key(left, "CCCC", true)
                } else {
                    format!("{left}-CCCC")
                }
            })
            .collect();
        let counts: Vec<_> = umis.iter().map(|umi| (umi.clone(), 1, Some(8))).collect();
        let count_index = count_index([1, 1, 1]);
        let pool = AssignerPool::new(2);
        let make_assigner = || {
            PairedUmiAssigner::new(k)
                .with_neighbour_hash(NeighbourHash::Always)
                .with_parallel_discovery(ParallelDiscovery::Always)
                .with_pool(pool.clone())
        };
        let owner = make_assigner();
        let held = owner.neighbour_hash_lists(&counts, &count_index).unwrap();
        assert!(matches!(held, PairedNeighbours::Lists { .. }));
        let expected = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .unwrap();
        neighbour_form_probe::take();
        let contender = make_assigner();
        let ids = contender.assign(&umis).unwrap();
        assert_eq!(neighbour_form_probe::take(), (0, 1), "the live owner excludes retention");
        assert_eq!(ids, expected);
        drop(held);
        contender.reset();
        assert_eq!(contender.assign(&umis).unwrap(), expected);
        assert_eq!(neighbour_form_probe::take(), (1, 0), "dropping the lists releases admission");
    }

    /// Paired neighbour-hash gives the scan's ids on every form: on-demand lookup on the calling
    /// thread (no pool, or a one-thread pool), retained lists on the pool, and the pool's
    /// fallback to on-demand lookup when the retained entries reach the cap (at the first entry,
    /// part way through discovery, at the last entry, or never), and the skip straight to
    /// on-demand lookup when a sample predicts the cap would trip, for a prefixed pool (forward
    /// lookups only), an unprefixed one (forward and reverse) and a palindrome. `expected` is
    /// `(lists, probes, pooled discoveries)` from `neighbour_form_probe` and `parallel_probe`:
    /// a predicted trip runs no pooled discovery and leaves the pool unbuilt, a real one runs it
    /// and drops it. Every form builds one index over the forward encodings, which the sample,
    /// both pooled discoveries and the on-demand lookup share.
    ///
    /// The pooled discoveries push 159 (`prefixed_k2`), 66 (`unprefixed_symmetric_k1`, a form
    /// reached forward and by its reverse counting twice) and 6 (`palindrome`) admissible
    /// entries, so a cap one below that is the last entry's.
    #[rstest]
    #[case::prefixed_no_pool("prefixed_k2", 2, None, usize::MAX, false, (0, 1, 0))]
    #[case::prefixed_one_thread("prefixed_k2", 2, Some(1), usize::MAX, false, (0, 1, 0))]
    #[case::prefixed_pooled_uncapped("prefixed_k2", 2, Some(4), usize::MAX, false, (1, 0, 1))]
    #[case::prefixed_pooled_cap_exact("prefixed_k2", 2, Some(4), 159, false, (1, 0, 1))]
    #[case::prefixed_pooled_cap_last_entry("prefixed_k2", 2, Some(4), 158, false, (0, 1, 1))]
    #[case::prefixed_pooled_cap_mid("prefixed_k2", 2, Some(4), 80, false, (0, 1, 1))]
    #[case::prefixed_pooled_cap_zero("prefixed_k2", 2, Some(4), 0, false, (0, 1, 1))]
    #[case::unprefixed_no_pool("unprefixed_symmetric_k1", 1, None, usize::MAX, false, (0, 1, 0))]
    #[case::unprefixed_one_thread("unprefixed_symmetric_k1", 1, Some(1), usize::MAX, false, (0, 1, 0))]
    #[case::unprefixed_pooled_uncapped("unprefixed_symmetric_k1", 1, Some(4), usize::MAX, false, (1, 0, 1))]
    #[case::unprefixed_pooled_cap_exact("unprefixed_symmetric_k1", 1, Some(4), 66, false, (1, 0, 1))]
    #[case::unprefixed_pooled_cap_last_entry("unprefixed_symmetric_k1", 1, Some(4), 65, false, (0, 1, 1))]
    #[case::unprefixed_pooled_cap_mid("unprefixed_symmetric_k1", 1, Some(4), 33, false, (0, 1, 1))]
    #[case::unprefixed_pooled_cap_zero("unprefixed_symmetric_k1", 1, Some(4), 0, false, (0, 1, 1))]
    #[case::palindrome_no_pool("palindrome", 1, None, usize::MAX, false, (0, 1, 0))]
    #[case::palindrome_pooled_uncapped("palindrome", 1, Some(4), usize::MAX, false, (1, 0, 1))]
    #[case::palindrome_pooled_cap_last_entry("palindrome", 1, Some(4), 5, false, (0, 1, 1))]
    #[case::palindrome_pooled_cap_zero("palindrome", 1, Some(4), 0, false, (0, 1, 1))]
    // With the prediction on, a sampled pool whose cap is far below its entries skips the
    // pooled discovery; one uncapped keeps it, since no bound passes `usize::MAX`.
    #[case::prefixed_pooled_uncapped_predicted("prefixed_k2", 2, Some(4), usize::MAX, true, (1, 0, 1))]
    #[case::prefixed_pooled_cap_mid_predicted("prefixed_k2", 2, Some(4), 80, true, (0, 1, 0))]
    #[case::prefixed_pooled_cap_zero_predicted("prefixed_k2", 2, Some(4), 0, true, (0, 1, 0))]
    #[case::unprefixed_pooled_cap_mid_predicted("unprefixed_symmetric_k1", 1, Some(4), 33, true, (0, 1, 0))]
    #[case::unprefixed_pooled_cap_zero_predicted("unprefixed_symmetric_k1", 1, Some(4), 0, true, (0, 1, 0))]
    #[case::palindrome_pooled_cap_zero_predicted("palindrome", 1, Some(4), 0, true, (0, 1, 0))]
    fn test_paired_neighbour_forms_match_the_scan(
        #[case] label: &str,
        #[case] k: u32,
        #[case] threads: Option<usize>,
        #[case] cap: usize,
        #[case] predict: bool,
        #[case] expected: (usize, usize, usize),
    ) {
        let umis = paired_nh_case(label);
        let scan = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        neighbour_form_probe::take();
        parallel_probe::take();
        index_build_probe::take();
        let pool = threads.map(AssignerPool::new);
        let assigner = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Always)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_retained_neighbour_cap(cap)
            .with_pool(pool.clone());
        let assigner = if predict { assigner } else { assigner.without_retained_prediction() };
        let ids = assigner.assign(&umis).expect("assign should succeed");
        let (lists, probes) = neighbour_form_probe::take();
        assert_eq!((lists, probes, parallel_probe::take()), expected, "(lists, probes, pooled)");
        assert_eq!(
            index_build_probe::take(),
            1,
            "the sample, the forward and cross discoveries and the lookup share one index"
        );
        assert_eq!(
            pool.is_some_and(|pool| pool.is_built()),
            expected.2 > 0,
            "the pool is built only when a pooled discovery runs"
        );
        let molecules: HashSet<_> = ids.iter().map(MoleculeId::id).collect();
        let distinct: HashSet<_> = umis.iter().collect();
        assert!(molecules.len() < distinct.len(), "molecules span several distinct UMIs");
        assert_eq!(ids, scan, "every form must give the scan's ids");
    }

    /// The graph walk is the last consumer of retained candidates. Release its lists and
    /// admission before allocating the strand map, without changing either strand's IDs.
    #[rstest]
    #[case::one_edit(1)]
    #[case::two_edits(2)]
    fn test_paired_releases_retention_before_strand_mapping(
        #[case] edits: u32,
        #[values(2, 4)] threads: usize,
    ) {
        let umis = ["AAAA-CCCC", "AAAT-CCCC", "CCCC-AAAA", "CCCC-AAAT"].map(String::from);
        let pool = AssignerPool::new(threads);
        let assigner = PairedUmiAssigner::new(edits)
            .with_neighbour_hash(NeighbourHash::Always)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool);
        neighbour_form_probe::take();
        retention_probe::take_strand_map();
        let ids = assigner.assign(&umis).unwrap();
        assert_eq!(neighbour_form_probe::take(), (1, 0), "discovery must retain lists");
        assert_eq!(
            retention_probe::take_strand_map(),
            Some(true),
            "another position can retain before strand mapping starts"
        );
        assert_eq!(
            ids,
            [
                MoleculeId::PairedA(0),
                MoleculeId::PairedA(0),
                MoleculeId::PairedB(0),
                MoleculeId::PairedB(0),
            ]
        );
    }

    /// The reverse-aware scan run row by row on the pool gives the calling-thread scan's ids, on
    /// a prefixed pool, an unprefixed one and a palindrome. Each BFS row's filter is split over
    /// the pool, so rows still skip the nodes earlier rows assigned. A pool whose build fails
    /// scans on the calling thread.
    #[rstest]
    #[case::prefixed_k1("prefixed_k1", 1, false, 1)]
    #[case::prefixed_k2("prefixed_k2", 2, false, 1)]
    #[case::unprefixed_k1("unprefixed_symmetric_k1", 1, false, 1)]
    #[case::palindrome_k1("palindrome", 1, false, 1)]
    #[case::failed_build("unprefixed_symmetric_k1", 1, true, 0)]
    fn test_paired_pooled_scan_matches_the_serial_scan(
        #[case] label: &str,
        #[case] k: u32,
        #[case] failing: bool,
        #[case] pooled: usize,
    ) {
        let umis = paired_nh_case(label);
        let scan = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        parallel_probe::take();
        let pool = if failing { AssignerPool::failing(4) } else { AssignerPool::new(4) };
        let ids = PairedUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(parallel_probe::take(), pooled, "pooled scans");
        let molecules: HashSet<_> = ids.iter().map(MoleculeId::id).collect();
        let distinct: HashSet<_> = umis.iter().collect();
        assert!(molecules.len() < distinct.len(), "molecules span several distinct UMIs");
        assert_eq!(ids, scan, "the pooled scan must give the calling-thread scan's ids");
    }

    /// Every node in the range is checked for eligibility once in total, across preflight and
    /// workers. Already-checked candidates must not be rechecked after successful dispatch.
    #[rstest]
    #[case::sparse(&[(1, 2), (5, 6), (7, 8)], 4, false, 0..8, &[], &[1, 7], (8, 8, false, 0))]
    #[case::no_eligible(&[], 4, false, 0..8, &[], &[], (8, 8, false, 0))]
    #[case::below_range_floor(&[(1, 2), (5, 6), (7, 8)], 9, false, 0..8, &[], &[1, 7], (8, 8, false, 0))]
    #[case::floor_early_exit(&[(0, 3), (5, 6), (7, 8)], 2, false, 0..8, &[], &[0, 1, 2, 7], (8, 2, true, 1))]
    #[case::failed_pool(&[(0, 3), (5, 6), (7, 8)], 2, true, 0..8, &[], &[0, 1, 2, 7], (8, 8, true, 0))]
    #[case::assigned_prefix_ends_at_floor(&[(510, 512)], 2, false, 0..512, &[], &[511], (512, 512, true, 1))]
    #[case::assigned_prefix_and_suffix(&[(63, 68)], 1, false, 0..68, &[], &[63, 65], (68, 64, true, 1))]
    #[case::nonzero_bounded_range(&[(0, 3), (4, 10)], 1, false, 3..8, &[4], &[7], (5, 3, true, 1))]
    #[case::count_ineligible_suffix(&[(0, 8)], 1, false, 0..8, &[1, 7], &[0, 2], (8, 1, true, 1))]
    #[case::floor_256(&[(256, 514)], 256, false, 0..514, &[], &[511, 513], (514, 512, true, 1))]
    #[case::zero_floor(&[(0, 8)], 0, false, 3..8, &[], &[7], (5, 0, true, 1))]
    #[case::zero_floor_empty_range(&[], 0, false, 3..3, &[], &[], (0, 0, true, 1))]
    fn test_scan_row_reuses_preflight(
        #[case] unassigned: &[(usize, usize)],
        #[case] floor: usize,
        #[case] failing: bool,
        #[case] range: std::ops::Range<usize>,
        #[case] too_heavy: &[usize],
        #[case] expected: &[usize],
        #[case] observations: (usize, usize, bool, usize),
    ) {
        let nodes: Vec<_> = (0..1_024)
            .map(|i| Node {
                count: if too_heavy.contains(&i) { 2 } else { 1 },
                children: Vec::new(),
                assigned: !unassigned.iter().any(|&(start, end)| (start..end).contains(&i)),
            })
            .collect();
        let counts: Vec<_> = (0..1_024).map(|i| (i.to_string(), nodes[i].count, None)).collect();
        let pool = if failing { AssignerPool::failing(2) } else { AssignerPool::new(2) };
        scan_visit_probe::start();
        parallel_probe::take_rows();
        let found = scan_row(
            &nodes,
            &counts,
            range.start,
            range.end,
            1,
            |child| matches!(child, "0" | "1" | "2" | "7" | "63" | "65" | "511" | "513"),
            Some((&pool, floor)),
        );
        assert_eq!(found, expected, "matches stay in ascending candidate order");
        let (total, caller) = scan_visit_probe::take();
        assert_eq!(
            (total, caller, pool.is_built(), parallel_probe::take_rows()),
            observations,
            "(total eligibility visits, caller visits, pool built, pooled rows)"
        );
    }

    /// Under [`ParallelDiscovery::Auto`], a position past [`PAR_MIN_SCAN_PAIRS`] pools only rows of
    /// at least [`PAR_MIN_SCAN_ROW`] (256) nodes. 1,000 forms seen 10 times scan the singletons
    /// (count at most 10 / 2 + 1 = 6), and each singleton scans the singletons too, so every
    /// row's range is the `singletons` nodes: 1,255 * 255 = 320,025 pairs at 255, past `2^18`,
    /// with rows of 255 (none pooled) or of 256 (the heavy forms' rows pooled).
    #[rstest]
    #[case::rows_below_floor(255, 0)]
    #[case::rows_at_floor(256, 1)]
    fn test_paired_pooled_scan_row_floor(#[case] singletons: usize, #[case] pooled: usize) {
        let form = |i: usize| {
            let digits: String =
                (0..10).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
            format!("A{}-T{}", &digits[..5], &digits[5..])
        };
        let umis: Vec<Umi> = (0..1_000)
            .flat_map(|i| std::iter::repeat_n(form(i), 10))
            .chain((1_000..1_000 + singletons).map(form))
            .collect();
        let counts: Vec<usize> =
            std::iter::repeat_n(10, 1_000).chain(std::iter::repeat_n(1, singletons)).collect();
        assert!(scan_pairs(&counts) >= PAR_MIN_SCAN_PAIRS, "past the position floor");
        let expected = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        parallel_probe::take();
        let ids = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .with_parallel_discovery(ParallelDiscovery::Auto)
            .with_pool(AssignerPool::new(2))
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(parallel_probe::take(), pooled, "pooled scans");
        assert_eq!(ids, expected);
    }

    /// Only unassigned, count-eligible nodes count toward the scan's dispatch floor. The
    /// first root captures 255 of 256 singletons; the last remains unmatched, keeping the
    /// suffix wide while later heavy roots have just one eligible comparison each.
    #[rstest]
    #[case::all_captured(false, 256)]
    #[case::one_remaining(true, 255)]
    fn test_paired_pooled_scan_uses_eligible_unassigned_count(
        #[case] leave_one: bool,
        #[case] captured: usize,
    ) {
        let heavy = |i: usize| {
            let digits: String =
                (0..10).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
            format!("CCCCCCCCCCCC{}-GGGGGGGGGGGG{}", &digits[..5], &digits[5..])
        };
        let root = heavy(0);
        let mut singletons = Vec::new();
        // Mutate only fixed flank bases, never the heavy forms' variable bases.
        for first in 0..12 {
            for second in first + 1..12 {
                for a in ['A', 'G', 'T'] {
                    for b in ['A', 'G', 'T'] {
                        let mut form = root.as_bytes().to_vec();
                        form[first] = a as u8;
                        form[second] = b as u8;
                        singletons.push(String::from_utf8(form).unwrap());
                    }
                }
            }
        }
        singletons.truncate(256);
        if leave_one {
            singletons[255] = format!("{}-{}", "T".repeat(17), "T".repeat(17));
        }
        let umis: Vec<Umi> =
            (0..1_000).flat_map(|i| std::iter::repeat_n(heavy(i), 10)).chain(singletons).collect();
        let expected = PairedUmiAssigner::new(2)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .unwrap();
        parallel_probe::take_rows();
        let ids = PairedUmiAssigner::new(2)
            .with_neighbour_hash(NeighbourHash::Never)
            .with_pool(AssignerPool::new(2))
            .assign(&umis)
            .unwrap();
        assert_eq!(parallel_probe::take_rows(), 1, "only the first root has 256 candidates");
        assert_eq!(ids, expected);
        assert!(ids[10_000..10_000 + captured].iter().all(|id| *id == ids[0]));
        if leave_one {
            assert_ne!(ids[10_255], ids[0]);
        }
    }

    /// A scan row whose count-eligible range is already assigned is skipped, not sent to the
    /// pool. 1,000 forms seen 10 times sort before 12 singletons, each within one mismatch of
    /// the first heavy form, so that root's row takes them all. Every later row (the heavy
    /// forms', and the singletons', which scan the singletons too) has only assigned nodes to
    /// test. Without the suffix skip, preflight still rejects those rows for pooling but
    /// repeatedly walks the assigned singletons. Carrying the lowered endpoint also avoids
    /// rereading that tail: one initial unassigned-node check plus the 12 assigned tail reads.
    #[test]
    fn test_paired_pooled_scan_skips_assigned_rows() {
        let heavy = |i: usize| {
            let digits: String =
                (0..10).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
            format!("CC{}-GG{}", &digits[..5], &digits[5..])
        };
        // One mismatch from `heavy(0)` = `CCAAAAA-GGAAAAA` at one of its four flank bases
        // (`CC`, `GG`), which no heavy form varies, so none is a heavy form: 12 singletons.
        let root = heavy(0);
        let mut singletons = Vec::new();
        for p in [0, 1, 8, 9] {
            for b in ['A', 'C', 'G', 'T'] {
                let mut form: Vec<char> = root.chars().collect();
                if form[p] == b {
                    continue;
                }
                form[p] = b;
                singletons.push(form.into_iter().collect::<String>());
            }
        }
        assert_eq!(singletons.len(), 12);
        let umis: Vec<Umi> = (0..1_000)
            .flat_map(|i| std::iter::repeat_n(heavy(i), 10))
            .chain(singletons.iter().cloned())
            .collect();
        let expected = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        parallel_probe::take();
        parallel_probe::take_rows();
        scan_visit_probe::start();
        let ids = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(AssignerPool::new(2))
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(
            scan_visit_probe::tail_reads(),
            13,
            "one initial check and 12 assigned tail reads"
        );
        assert_eq!(scan_visit_probe::take().0, 12, "assigned suffixes are not scanned again");
        assert_eq!(parallel_probe::take(), 1, "the root's row is pooled");
        assert_eq!(parallel_probe::take_rows(), 1, "only the root's row has a node to test");
        assert_eq!(ids, expected);
        let root_id = ids[0];
        assert!(ids[10_000..].iter().all(|id| *id == root_id), "the root takes every singleton");
    }

    /// At zero edits no discovery runs, pooled or not, whatever the size: every canonical form
    /// is its own molecule. 512 singleton forms reach [`PAR_MIN_SCAN_PAIRS`] scanned pairs, which
    /// would send a scan to the pool.
    #[rstest]
    #[case::auto(ParallelDiscovery::Auto)]
    #[case::always(ParallelDiscovery::Always)]
    fn test_paired_zero_edits_skips_discovery(#[case] policy: ParallelDiscovery) {
        let umis: Vec<Umi> = (0..512)
            .map(|i: usize| {
                let digits: String =
                    (0..10).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
                format!("A{}-T{}", &digits[..5], &digits[5..])
            })
            .collect();
        scan_visit_probe::start();
        let sequential = PairedUmiAssigner::new(0)
            .with_parallel_discovery(policy)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(scan_visit_probe::take().0, 0, "candidate visits without a pool");
        parallel_probe::take();
        neighbour_hash_probe::take();
        scan_visit_probe::start();
        let pool = AssignerPool::new(4);
        let ids = PairedUmiAssigner::new(0)
            .with_parallel_discovery(policy)
            .with_pool(pool.clone())
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(parallel_probe::take(), 0, "pooled discoveries");
        assert_eq!(neighbour_hash_probe::take(), 0, "neighbour-hash discoveries");
        assert_eq!(scan_visit_probe::take().0, 0, "candidate visits");
        assert!(!pool.is_built(), "the pool is never built");
        let molecules: HashSet<_> = ids.iter().map(MoleculeId::id).collect();
        assert_eq!(molecules.len(), umis.len(), "every form is its own molecule");
        assert_eq!(ids, sequential, "the pool must not change the ids");
    }

    /// Under [`ParallelDiscovery::Auto`], a paired position the gate sends to neighbour-hash runs
    /// it on the pool when the scan it replaces would have run there (`pairs >=
    /// PAR_MIN_SCAN_PAIRS`), though its probes are far below [`PAR_MIN_PROBES`]. `distinct`
    /// unprefixed singleton forms of 12 bases visit `U^2` pairs against `2 * 36 * U` probes, so
    /// the gate takes neighbour-hash at both sizes (`U * N` = 18,432 at 512); 512 forms reach
    /// `2^18` pairs, 511 do not. A one-thread pool or [`ParallelDiscovery::Never`] stays on the
    /// calling thread. `expected` is `(neighbour-hash runs, pooled forward passes, pooled
    /// reverse passes)`; the ids equal the calling-thread scan's on every path.
    #[rstest]
    #[case::below(511, 2, ParallelDiscovery::Auto, (1, 0, 0))]
    #[case::at(512, 2, ParallelDiscovery::Auto, (1, 1, 1))]
    #[case::at_one_thread(512, 1, ParallelDiscovery::Auto, (1, 0, 0))]
    #[case::at_never(512, 2, ParallelDiscovery::Never, (1, 0, 0))]
    fn test_paired_neighbour_hash_takes_the_pool_of_the_scan_it_replaces(
        #[case] distinct: usize,
        #[case] threads: usize,
        #[case] policy: ParallelDiscovery,
        #[case] expected: (usize, usize, usize),
    ) {
        let umis = singleton_paired_forms(distinct);
        let probes = 36 * u64::try_from(distinct).expect("fits");
        assert!(probes < PAR_MIN_PROBES, "below the probe threshold");
        assert!(paired_neighbour_hash_is_cheaper(
            1,
            distinct,
            12,
            2,
            scan_pairs(&vec![1; distinct])
        ));
        let scan = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        neighbour_hash_probe::take();
        parallel_probe::take();
        parallel_probe::take_cross();
        let ids = PairedUmiAssigner::new(1)
            .with_parallel_discovery(policy)
            .with_pool(AssignerPool::new(threads))
            .assign(&umis)
            .expect("assign should succeed");
        let observed =
            (neighbour_hash_probe::take(), parallel_probe::take(), parallel_probe::take_cross());
        assert_eq!(observed, expected, "(neighbour-hash runs, pooled passes, pooled reverse)");
        assert_eq!(ids, scan, "the pool must not change molecule ids");
    }

    /// At zero mismatches no two canonical forms are linked (a reverse match at distance 0 is
    /// the same form), so discovery is skipped under every policy and
    /// [`NeighbourHash::Always`] equals [`NeighbourHash::Never`]; each distinct form is its own
    /// molecule.
    #[rstest]
    #[case::prefixed("prefixed_k1")]
    #[case::unprefixed("unprefixed_symmetric_k1")]
    #[case::palindrome("palindrome")]
    fn test_paired_nh_matches_scan_at_zero_mismatches(#[case] label: &str) {
        let umis = paired_nh_case(label);
        let assign = |policy| {
            PairedUmiAssigner::new(0)
                .with_neighbour_hash(policy)
                .assign(&umis)
                .expect("assign should succeed")
        };
        let ids = assign(NeighbourHash::Never);
        assert_eq!(assign(NeighbourHash::Always), ids);
        let molecules: HashSet<_> = ids.iter().map(MoleculeId::id).collect();
        let forms: HashSet<_> = umis
            .iter()
            .map(|umi| PairedUmiAssigner::canonicalize_paired(umi).expect("paired"))
            .collect();
        assert_eq!(molecules.len(), forms.len(), "one molecule per canonical form");
    }

    /// [`paired_neighbour_hash_is_cheaper`] on either side of
    /// `PAIRED_NH_PAIR_COST * passes * N * U == pairs` ([`PAIRED_NH_PAIR_COST`] = 1), at L18
    /// k=1 (`N` = 54) and 1,000 distinct: 54,000 probes for one
    /// pass, 108,000 for two. Equal is not cheaper. The `taken_old_cost_would_refuse` row
    /// (200,000 pairs, `P / (N * U)` = 3.70) is taken now; the former cost of 5 needed more
    /// than 270,000. This pins the function-level boundary that `test_paired_auto_gate` pins
    /// through the assigner.
    #[rstest]
    #[case::one_pass_at(1, 1_000, 18, 1, 54_000, false)]
    #[case::one_pass_above(1, 1_000, 18, 1, 54_001, true)]
    #[case::two_passes_at(1, 1_000, 18, 2, 108_000, false)]
    #[case::two_passes_above(1, 1_000, 18, 2, 108_001, true)]
    #[case::taken_old_cost_would_refuse(1, 1_000, 18, 1, 200_000, true)]
    fn test_paired_neighbour_hash_is_cheaper_at_fitted_cost(
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] len: usize,
        #[case] passes: u128,
        #[case] pairs: u128,
        #[case] expected: bool,
    ) {
        assert_eq!(paired_neighbour_hash_is_cheaper(k, distinct, len, passes, pairs), expected);
    }

    /// The paired strategy's neighbour-hash gate under `Auto`, hand computed from
    /// `N = neighbour_count(L, k)` (not through the gate): `passes * N * U < pairs`
    /// ([`PAIRED_NH_PAIR_COST`] = 1), with `passes` 2 when the reverse encodings are probed
    /// (the unprefixed pool) and 1 otherwise, with no density guard and no retained-cap
    /// condition. k=1 uses the same pair term (the paired scan never yields to an index). Zero
    /// pairs, zero mismatches and an explicit [`IndexThreshold::Always`] or
    /// [`IndexThreshold::Never`] never take it; `Always` and `Never` force it.
    #[rstest]
    // L18 (9 + 9) k=1: N = 54; 54 * 1,000 = 54,000.
    #[case::l18_k1_at_bound(1, 1_000, 18, false, 54_000, IndexThreshold::MinUmis(100), false)]
    #[case::l18_k1_above_bound(1, 1_000, 18, false, 54_001, IndexThreshold::MinUmis(100), true)]
    // Doubled probes for the reverse pass: 108,000.
    #[case::l18_k1_reverse_at_bound(
        1,
        1_000,
        18,
        true,
        108_000,
        IndexThreshold::MinUmis(100),
        false
    )]
    #[case::l18_k1_reverse_above_bound(
        1,
        1_000,
        18,
        true,
        108_001,
        IndexThreshold::MinUmis(100),
        true
    )]
    #[case::l18_k1_reverse_single_bound(
        1,
        1_000,
        18,
        true,
        54_001,
        IndexThreshold::MinUmis(100),
        false
    )]
    // L12 k=2: N = 630; 630 * 1,000 = 630,000 (1,260,000 doubled).
    #[case::l12_k2_at_bound(2, 1_000, 12, false, 630_000, IndexThreshold::MinUmis(100), false)]
    #[case::l12_k2_above_bound(2, 1_000, 12, false, 630_001, IndexThreshold::MinUmis(100), true)]
    #[case::l12_k2_reverse_above_bound(
        2,
        1_000,
        12,
        true,
        1_260_001,
        IndexThreshold::MinUmis(100),
        true
    )]
    // Dense short forms, where edit's and adjacency's density guard would refuse at any size:
    // only the pair term decides, past the retained cap (2^24) too. L8 k=2 (N = 276) at
    // 65,536 forms, the whole 8-base space: 276 * 65,536 = 18,087,936 against the scan's
    // 65,536^2 = 4,294,967,296 pairs.
    #[case::l8_k2_dense_past_cap(
        2,
        65_536,
        8,
        false,
        4_294_967_296,
        IndexThreshold::MinUmis(100),
        true
    )]
    #[case::l8_k2_dense_at_bound(
        2,
        65_536,
        8,
        false,
        18_087_936,
        IndexThreshold::MinUmis(100),
        false
    )]
    // With the reverse pass: 36,175,872.
    #[case::l8_k2_dense_reverse_past_cap(
        2,
        65_536,
        8,
        true,
        4_294_967_296,
        IndexThreshold::MinUmis(100),
        true
    )]
    // L8 k=3 (N = 1,788, `N^2 >= 3 * 4^8`): 1,788 * 65,536 = 117,178,368.
    #[case::l8_k3_dense(3, 65_536, 8, false, 4_294_967_296, IndexThreshold::MinUmis(100), true)]
    #[case::l8_k3_dense_at_bound(
        3,
        65_536,
        8,
        false,
        117_178_368,
        IndexThreshold::MinUmis(100),
        false
    )]
    #[case::zero_pairs(1, 1_000, 18, false, 0, IndexThreshold::MinUmis(100), false)]
    #[case::zero_mismatches(0, 1_000, 18, false, u128::MAX, IndexThreshold::MinUmis(100), false)]
    #[case::index_threshold_always(1, 1_000, 18, false, u128::MAX, IndexThreshold::Always, false)]
    #[case::index_threshold_never(1, 1_000, 18, false, u128::MAX, IndexThreshold::Never, false)]
    // The index threshold's size minimum does not apply: neighbour-hash is not the index.
    #[case::below_index_minimum(1, 10, 18, false, u128::MAX, IndexThreshold::MinUmis(100), true)]
    fn test_paired_auto_gate(
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] len: usize,
        #[case] reverse: bool,
        #[case] pairs: u128,
        #[case] threshold: IndexThreshold,
        #[case] expected: bool,
    ) {
        let assigner = |policy| {
            PairedUmiAssigner::new_with_index_threshold(k, threshold).with_neighbour_hash(policy)
        };
        assert_eq!(
            assigner(NeighbourHash::Auto).uses_neighbour_hash(distinct, len, reverse, pairs),
            expected
        );
        assert!(
            assigner(NeighbourHash::Always).uses_neighbour_hash(distinct, len, reverse, pairs),
            "Always"
        );
        assert!(
            !assigner(NeighbourHash::Never).uses_neighbour_hash(distinct, len, reverse, pairs),
            "Never"
        );
    }

    /// Through `assign` with every policy at its default: a prefixed pool the gate admits runs
    /// neighbour-hash, the same pool under an explicit [`IndexThreshold::Never`] keeps the scan,
    /// and both give the scan's ids.
    #[rstest]
    #[case::min_umis(IndexThreshold::MinUmis(DEFAULT_INDEX_THRESHOLD), 1)]
    #[case::never(IndexThreshold::Never, 0)]
    fn test_paired_auto_takes_neighbour_hash_on_a_large_pool(
        #[case] threshold: IndexThreshold,
        #[case] expected_nh: usize,
    ) {
        // 3,000 singleton-heavy distinct L18 forms: P is about U^2 = 9e6 > 54 * U = 1.62e5
        // (`PAIRED_NH_PAIR_COST` = 1).
        let umis = paired_family_pool(9, 3_000, 6_000, Some(2), 0xA15);
        let expected = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        neighbour_hash_probe::take();
        let ids = PairedUmiAssigner::new_with_index_threshold(1, threshold)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_nh, "neighbour-hash runs");
        assert_eq!(ids, expected);
    }

    /// `Strategy::Paired` attaches the shared pool: with every policy at its default, the cost
    /// gate takes neighbour-hash on a large prefixed pool, and [`ParallelDiscovery::Auto`]
    /// sends that discovery to the pool because its probes reach [`PAR_MIN_PROBES`] (thousands
    /// of distinct L18 forms at 54 probes each, past 262,144).
    #[test]
    fn test_paired_strategy_attaches_the_pool() {
        let umis = paired_family_pool(9, 20_000, 12_000, Some(2), 0xA16);
        let pool = AssignerPool::new(2);
        let assigner = super::Strategy::Paired.new_assigner_with_pool(
            1,
            DEFAULT_INDEX_THRESHOLD,
            pool.clone(),
        );
        let expected = PairedUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), 1, "neighbour-hash runs");
        assert_eq!(parallel_probe::take(), 1, "the discovery runs on the pool");
        assert!(pool.is_built());
        assert_eq!(ids, expected);
    }

    /// Paired pool generators, ported from the deleted threaded paired assigner's parity
    /// proptests, and the property that the sequential paired assigner's neighbour-hash path gives exactly
    /// the ids of its reverse-aware scan on them.
    mod paired_parity_proptest {
        use super::*;
        use proptest::prelude::*;

        const BASES: [char; 4] = ['A', 'C', 'G', 'T'];

        /// Build the UMI pool from random molecules and per-read (molecule, orientation,
        /// optional single-base mutation) descriptors. Halves are as long as the molecule's.
        pub(crate) fn build_pool(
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

        /// Add `group`'s orientation prefixes to each key of an unprefixed pool. `r1_earlier[i]`
        /// says whether key `i`'s first half came from the genomically earlier read. Prefix
        /// length is `max_mismatches + 1`, as `group` builds it.
        pub(crate) fn prefix_pool(
            umis: &[String],
            r1_earlier: &[bool],
            max_mismatches: u32,
        ) -> Vec<String> {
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

        /// Build an ASYMMETRIC-halves pool: every UMI shares `total_bases` bases but the split
        /// point varies per molecule (`AC-GTA` / `ACG-TA`).
        pub(crate) fn build_pool_asymmetric(
            total_bases: usize,
            molecules: &[(Vec<u8>, u8)],
            reads: &[(usize, bool, Option<usize>)],
        ) -> Vec<String> {
            let mols: Vec<(String, String)> = molecules
                .iter()
                .map(|(bases, split)| {
                    let seq: String =
                        (0..total_bases).map(|i| BASES[bases[i % bases.len()] as usize]).collect();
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
                        let base_positions: Vec<usize> =
                            (0..chars.len()).filter(|&i| chars[i] != '-').collect();
                        let idx = base_positions[ord % base_positions.len()];
                        let ci = BASES.iter().position(|&c| c == chars[idx]).unwrap_or(0);
                        chars[idx] = BASES[(ci + 1) % 4];
                    }
                    chars.into_iter().collect()
                })
                .collect()
        }

        /// Build a pool of SYMMETRIC paired UMIs whose halves are `half_len` bases each (over
        /// 32 bases in total once `half_len` exceeds 16). A read may change one base.
        pub(crate) fn build_pool_long(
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
                        let base = ord % (2 * half_len);
                        let idx = if base < half_len { base } else { base + 1 };
                        let ci = BASES.iter().position(|&c| c == chars[idx]).unwrap_or(0);
                        chars[idx] = BASES[(ci + 1) % 4];
                    }
                    chars.into_iter().collect()
                })
                .collect()
        }

        /// `NeighbourHash::Always` ids, with no pool and with a 2-thread pool every discovery
        /// is sent to, each run twice, each equal to `NeighbourHash::Never`'s.
        fn assert_nh_matches_scan(umis: &[String], k: u32) -> Result<(), TestCaseError> {
            let expected = PairedUmiAssigner::new(k)
                .with_neighbour_hash(NeighbourHash::Never)
                .assign(umis)
                .expect("assign should succeed");
            for pool in [None, Some(AssignerPool::new(2))] {
                // Two fresh assigners: each run builds its own hash maps, so this also probes
                // run-to-run nondeterminism in edge order.
                for run in 0..2 {
                    let ids = PairedUmiAssigner::new(k)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool.clone())
                        .assign(umis)
                        .expect("assign should succeed");
                    prop_assert_eq!(
                        &ids,
                        &expected,
                        "k={} pool={} run={} umis={:?}",
                        k,
                        pool.is_some(),
                        run,
                        umis
                    );
                }
            }
            Ok(())
        }

        fn molecules_4() -> impl proptest::strategy::Strategy<Value = Vec<(Vec<u8>, Vec<u8>)>> {
            prop::collection::vec(
                (prop::collection::vec(0u8..4, 4), prop::collection::vec(0u8..4, 4)),
                1..=5,
            )
        }

        fn reads(
            mutate_max: usize,
        ) -> impl proptest::strategy::Strategy<Value = Vec<(usize, bool, Option<usize>)>> {
            prop::collection::vec(
                (0usize..5, any::<bool>(), prop::option::of(0usize..mutate_max)),
                1..=24,
            )
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]

            /// Plain and `group`-prefixed symmetric pools.
            #[test]
            fn prop_paired_nh_matches_scan(
                molecules in molecules_4(),
                reads in reads(8),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 0u32..=2,
                prefixed in any::<bool>(),
            ) {
                let pool = build_pool(&molecules, &reads);
                let umis =
                    if prefixed { prefix_pool(&pool, &r1_earlier, max_mismatches) } else { pool };
                assert_nh_matches_scan(&umis, max_mismatches)?;
            }

            /// Asymmetric-halves pools, plain and prefixed (these keep the scan).
            #[test]
            fn prop_paired_nh_matches_scan_asymmetric(
                total_bases in 3usize..=8,
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 1..=8), 0u8..=255),
                    1..=5,
                ),
                reads in reads(8),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 0u32..=2,
                prefixed in any::<bool>(),
            ) {
                let pool = build_pool_asymmetric(total_bases, &molecules, &reads);
                let umis =
                    if prefixed { prefix_pool(&pool, &r1_earlier, max_mismatches) } else { pool };
                assert_nh_matches_scan(&umis, max_mismatches)?;
            }
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(100))]

            /// Long symmetric pools (halves of 12 to 32 bases, so pairs either side of 32
            /// bases), plain and prefixed.
            #[test]
            fn prop_paired_nh_matches_scan_long(
                half_len in 12usize..=32,
                molecules in prop::collection::vec(
                    (prop::collection::vec(0u8..4, 1..=8), prop::collection::vec(0u8..4, 1..=8)),
                    1..=5,
                ),
                reads in reads(64),
                r1_earlier in prop::collection::vec(any::<bool>(), 1..=24),
                max_mismatches in 0u32..=2,
                prefixed in any::<bool>(),
            ) {
                let pool = build_pool_long(half_len, &molecules, &reads);
                let umis =
                    if prefixed { prefix_pool(&pool, &r1_earlier, max_mismatches) } else { pool };
                assert_nh_matches_scan(&umis, max_mismatches)?;
            }
        }
    }

    /// Ports of the deleted threaded assigners' tests to the unified sequential assigners.
    ///
    /// Each scenario runs on up to three [`Path`]s: the reverse-aware or pairwise scan with no
    /// pool ([`Path::Scan`]: [`NeighbourHash::Never`]), neighbour-hash forced onto a 2-thread
    /// pool that every discovery is sent to ([`Path::Pooled`]: [`NeighbourHash::Always`] and
    /// [`ParallelDiscovery::Always`]), and the production builder
    /// ([`Path::Auto`]: [`Strategy::new_assigner_with_pool`]). Where the old test compared a
    /// threaded assigner with a sequential one, the port requires `Pooled` and `Auto` to give
    /// exactly the `Scan` ids, `Vec` for `Vec`.
    mod pooled {
        use super::*;
        use crate::assigner::Strategy;

        /// How a test assigner discovers its edges (see the module comment).
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub(super) enum Path {
            Scan,
            Pooled,
            Auto,
        }

        /// The `strategy` assigner at `k` mismatches on `path`. `Identity` has no discovery, so
        /// `Scan` and `Pooled` build the same assigner for it.
        pub(super) fn assigner(path: Path, strategy: Strategy, k: u32) -> Box<dyn UmiAssigner> {
            let pool = || AssignerPool::new(2);
            match (path, strategy) {
                (Path::Auto, _) => {
                    strategy.new_assigner_with_pool(k, DEFAULT_INDEX_THRESHOLD, pool())
                }
                (_, Strategy::Identity) => Box::new(IdentityUmiAssigner::new()),
                (Path::Scan, Strategy::Edit) => Box::new(
                    SimpleErrorUmiAssigner::new(k).with_neighbour_hash(NeighbourHash::Never),
                ),
                (Path::Scan, Strategy::Adjacency) => Box::new(
                    AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(NeighbourHash::Never),
                ),
                (Path::Scan, Strategy::Paired) => {
                    Box::new(PairedUmiAssigner::new(k).with_neighbour_hash(NeighbourHash::Never))
                }
                (Path::Pooled, Strategy::Edit) => Box::new(
                    SimpleErrorUmiAssigner::new(k)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
                (Path::Pooled, Strategy::Adjacency) => Box::new(
                    AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
                (Path::Pooled, Strategy::Paired) => Box::new(
                    PairedUmiAssigner::new(k)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
            }
        }

        /// `assigner(path, strategy, k).assign(umis)`, expected to succeed.
        fn ids(path: Path, strategy: Strategy, k: u32, umis: &[Umi]) -> Vec<MoleculeId> {
            assigner(path, strategy, k).assign(umis).expect("assign should succeed")
        }

        /// `assigner.assign(umis)` and the number of discoveries it ran on the pool
        /// ([`parallel_probe`]).
        fn assign_counting(
            assigner: &dyn UmiAssigner,
            umis: &[Umi],
        ) -> (Result<Vec<MoleculeId>>, usize) {
            parallel_probe::take();
            let result = assigner.assign(umis);
            (result, parallel_probe::take())
        }

        /// As [`ids`], also asserting that on [`Path::Pooled`] exactly `pooled` discoveries ran on
        /// the pool: proof that the pooled path was exercised (or, for `0`, that the input is
        /// too small to reach discovery, e.g. edit below [`MERGE_DEFER_POINT`] + 1 distinct
        /// UMIs).
        fn pooled_ids(
            path: Path,
            strategy: Strategy,
            k: u32,
            umis: &[Umi],
            pooled: usize,
        ) -> Vec<MoleculeId> {
            let (result, runs) = assign_counting(assigner(path, strategy, k).as_ref(), umis);
            if path == Path::Pooled {
                assert_eq!(runs, pooled, "pooled discoveries");
            }
            result.expect("assign should succeed")
        }

        /// Groups of input indices that share a base molecule (ignoring the `/A` `/B` strand),
        /// each sorted, groups sorted.
        fn base_partition(ids: &[MoleculeId]) -> Vec<Vec<usize>> {
            let mut groups: Vec<Vec<usize>> = Vec::new();
            for (i, id) in ids.iter().enumerate() {
                match groups
                    .iter_mut()
                    .find(|group| ids[group[0]].base_id_string() == id.base_id_string())
                {
                    Some(group) => group.push(i),
                    None => groups.push(vec![i]),
                }
            }
            groups.sort();
            groups
        }

        /// Behaviour of the identity, edit and adjacency assigners on every path: the grouping of
        /// input indices, and a second `assign` on the same assigner grouping identically (its
        /// ids come from a later block, so only the partition is compared).
        ///
        /// `pooled` is how many discoveries [`Path::Pooled`] runs on the pool. These inputs are
        /// small: identity never discovers, and edit runs discovery only past
        /// [`MERGE_DEFER_POINT`] distinct UMIs, so both are `0` (their pooled discovery is
        /// covered by the large cases of [`test_pooled_matches_scan`]); adjacency runs it once
        /// per layout with two or more distinct UMIs, at least one of which the count gate
        /// could admit as a child.
        #[rstest]
        #[case::identity_basic(Strategy::Identity, 0, umi_vec(&["AAAA", "AAAA", "TTTT"]), vec![vec![0, 1], vec![2]], 0)]
        #[case::identity_case_insensitive(Strategy::Identity, 0, umi_vec(&["ACGT", "acgt", "AcGt"]), vec![vec![0, 1, 2]], 0)]
        #[case::identity_empty(Strategy::Identity, 0, vec![], vec![], 0)]
        #[case::identity_single(Strategy::Identity, 0, umi_vec(&["ACGT"]), vec![vec![0]], 0)]
        #[case::identity_many_duplicates(
            Strategy::Identity,
            0,
            reads_of(&[("AAAAAA", 100), ("TTTTTT", 100), ("CCCCCC", 100)]),
            vec![(0..100).collect(), (100..200).collect(), (200..300).collect()], 0)]
        #[case::edit_basic(Strategy::Edit, 1, umi_vec(&["AAAA", "AAAT", "TTTT"]), vec![vec![0, 1], vec![2]], 0)]
        // AAAA-AATT and AATT-TTTT are each two edits apart, so all three join at k=2.
        #[case::edit_k2(Strategy::Edit, 2, umi_vec(&["AAAA", "AATT", "TTTT"]), vec![vec![0, 1, 2]], 0)]
        // A chain: AAAA~AAAT~AATT, with AAAA and AATT two apart.
        #[case::edit_transitive(Strategy::Edit, 1, umi_vec(&["AAAA", "AAAT", "AATT"]), vec![vec![0, 1, 2]], 0)]
        #[case::edit_empty(Strategy::Edit, 1, vec![], vec![], 0)]
        #[case::edit_single(Strategy::Edit, 1, umi_vec(&["ACGT"]), vec![vec![0]], 0)]
        #[case::edit_identical(Strategy::Edit, 1, umi_vec(&["ACGT", "ACGT", "ACGT"]), vec![vec![0, 1, 2]], 0)]
        // Regression: dashes once made every UMI invalid.
        #[case::edit_dashed(
            Strategy::Edit,
            1,
            umi_vec(&["ACGTACGT-TGCATGCA", "ACGTACGT-TGCATGCA", "ACGTACGT-TGCATGCT", "GGGGGGGG-CCCCCCCC"]),
            vec![vec![0, 1, 2], vec![3]], 0)]
        #[case::edit_case_insensitive(Strategy::Edit, 1, umi_vec(&["ACGT", "acgt", "AcGt"]), vec![vec![0, 1, 2]], 0)]
        // fgbio's CLI uppercases before assigning, so ACGT and acgt are one molecule.
        #[case::edit_mixed_case(Strategy::Edit, 1, umi_vec(&["ACGT", "acgt"]), vec![vec![0, 1]], 0)]
        // ACGN cannot be encoded: it gets its own molecule rather than joining its 1-mismatch
        // neighbour ACGT.
        #[case::edit_invalid_own_molecule(Strategy::Edit, 1, umi_vec(&["ACGT", "ACGN", "ACGT"]), vec![vec![0, 2], vec![1]], 0)]
        #[case::edit_two_chains(
            Strategy::Edit,
            1,
            umi_vec(&["AAAAAA", "AAAAAT", "AAAATT", "TTTTTT", "TTTTTA", "GGGGGG"]),
            vec![vec![0, 1, 2], vec![3, 4], vec![5]], 0)]
        // AAAT (count 1) is captured by AAAA (count 2): 1 <= 2/2 + 1.
        #[case::adjacency_basic(Strategy::Adjacency, 1, umi_vec(&["AAAA", "AAAA", "AAAT"]), vec![vec![0, 1, 2]], 1)]
        // AAAT joins AAAA (1 <= 4/2 + 1); TTTT is four edits away.
        #[case::adjacency_count_constraint(
            Strategy::Adjacency,
            1,
            reads_of(&[("AAAA", 4), ("AAAT", 1), ("TTTT", 4)]),
            vec![vec![0, 1, 2, 3, 4], vec![5, 6, 7, 8]], 1)]
        // A(10) -> B(4) -> C(1): 4 <= 10/2 + 1 and 1 <= 4/2 + 1.
        #[case::adjacency_cascade(
            Strategy::Adjacency,
            1,
            reads_of(&[("AAAA", 10), ("AAAT", 4), ("AATT", 1)]),
            vec![(0..15).collect()], 1)]
        // AAAAAA and AAAGAC both have count 2 and are one edit from AAAAAC: the lexically
        // smaller root, AAAAAA, captures it.
        #[case::adjacency_tiebreak(
            Strategy::Adjacency,
            1,
            umi_vec(&["AAAAAA", "AAAAAA", "AAAGAC", "AAAGAC", "AAAAAC"]),
            vec![vec![0, 1, 4], vec![2, 3]], 1)]
        // As `adjacency_tiebreak`, but the root is spelled AAAaAA: the tie-break is on the
        // case-folded UMI (raw order would put AAAGAC first and let it capture AAAAAC).
        #[case::adjacency_mixed_case(
            Strategy::Adjacency,
            1,
            umi_vec(&["AAAaAA", "AAAaAA", "AAAGAC", "AAAGAC", "AAAAAC"]),
            vec![vec![0, 1, 4], vec![2, 3]], 1)]
        #[case::adjacency_dashed(
            Strategy::Adjacency,
            1,
            umi_vec(&["ACGTACGT-TGCATGCA", "ACGTACGT-TGCATGCA", "ACGTACGT-TGCATGCT"]),
            vec![vec![0, 1, 2]], 1)]
        #[case::adjacency_empty(Strategy::Adjacency, 1, vec![], vec![], 0)]
        #[case::adjacency_single(Strategy::Adjacency, 1, umi_vec(&["ACGT"]), vec![vec![0]], 0)]
        fn test_pooled_groups(
            #[case] strategy: Strategy,
            #[case] k: u32,
            #[case] umis: Vec<Umi>,
            #[case] expected: Vec<Vec<usize>>,
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let assigner = assigner(path, strategy, k);
            let (first, runs) = assign_counting(assigner.as_ref(), &umis);
            let first = first.expect("assign should succeed");
            if path == Path::Pooled {
                assert_eq!(runs, pooled, "pooled discoveries");
            }
            assert_eq!(first.len(), umis.len());
            assert!(first.iter().all(|id| *id != MoleculeId::None), "{first:?}");
            assert_eq!(index_partition(&first), expected, "{path:?}: {first:?}");
            let again = assigner.assign(&umis).expect("assign should succeed");
            assert_eq!(index_partition(&again), expected, "{path:?} second assign: {again:?}");
        }

        /// 150 distinct 7-base molecules split 3/4 (asymmetric halves), each spelled `L-R` and
        /// `R-L`: past the sequential assigner's index threshold (100) in canonical forms.
        fn asymmetric_150() -> Vec<Umi> {
            const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
            let mut umis = Vec::new();
            for i in 0..150u32 {
                let seq: String = (0..7).map(|p| BASES[((i >> (2 * p)) & 0b11) as usize]).collect();
                let (l, r) = seq.split_at(3);
                umis.push(format!("{l}-{r}"));
                umis.push(format!("{r}-{l}"));
            }
            let forms: HashSet<String> =
                umis.iter().map(|u| PairedUmiAssigner::new(1).canonicalize(u)).collect();
            assert!(forms.len() >= 100, "need >= 100 canonical forms, got {}", forms.len());
            umis
        }

        /// The pooled and production assigners give exactly the scan's ids (strands included
        /// for paired), and a fresh pooled assigner gives them again.
        ///
        /// Invalid (non-encodable) UMIs are the sharp edge: each distinct one is its own
        /// molecule, keyed by its uppercased string, never merged into a valid neighbour.
        /// Paired keys appear plain and with `group`'s orientation prefixes (`aa:`/`bb:`).
        ///
        /// The last column is how many times [`Path::Pooled`] ran discovery on the pool. Edit
        /// runs it only past [`MERGE_DEFER_POINT`] distinct UMIs per layout (once per such
        /// layout), so its small cases are 0 and only the planted-family cases reach the pool.
        /// Paired is 0 where the pool has at most one valid canonical form, or takes the scan
        /// (asymmetric halves, prefixes that are not blocking, mixed prefixed and plain keys).
        #[rstest]
        #[case::identity_plain(Strategy::Identity, 0, umi_vec(&["CCCC", "AAAA", "TTTT", "GGGG", "AAAA", "CCCC"]), 0)]
        #[case::identity_dashed(Strategy::Identity, 0, umi_vec(&["AC-GT", "TT-AA", "AC-GT", "GG-CC", "TT-AA"]), 0)]
        #[case::identity_mixed_case(Strategy::Identity, 0, umi_vec(&["acgt", "TTTT", "ACGT", "tttt", "GgCc", "ggcc"]), 0)]
        #[case::identity_invalid_mixed(Strategy::Identity, 0, umi_vec(&["ACNT", "acnt", "AC.T", "ACGT", "AC.T", "NNNN"]), 0)]
        #[case::edit_mixed_case(Strategy::Edit, 1, umi_vec(&["ACGT", "acgt"]), 0)]
        #[case::edit_valid_grouping(Strategy::Edit, 1, umi_vec(&["ACGT", "ACGT", "ACGA", "TTTT"]), 0)]
        #[case::edit_duplicate_invalid(Strategy::Edit, 1, umi_vec(&["AAAA", "NNN", "NNN"]), 0)]
        #[case::edit_distinct_invalid(Strategy::Edit, 1, umi_vec(&["AAAA", "NNNN", "XXXX"]), 0)]
        #[case::edit_invalid_within_threshold(Strategy::Edit, 1, umi_vec(&["ACGT", "ACGN", "ACGT"]), 0)]
        #[case::edit_two_chains(Strategy::Edit, 1, umi_vec(&["AAAAAA", "AAAAAT", "AAAATT", "TTTTTT", "TTTTTA", "GGGGGG"]), 0)]
        #[case::edit_deterministic(
            Strategy::Edit,
            1,
            umi_vec(&["AAAAAA", "AAAAAT", "AAAATT", "TTTTTT", "TTTTTA", "GGGGGG", "CCCCCC", "CCCCCG", "CCCCGG"]), 0)]
        // Past MERGE_DEFER_POINT distinct UMIs, so edit defers merging and runs discovery on
        // the pool; the smaller edit inputs above stay on the sequential merge.
        #[case::edit_planted_families_k1(Strategy::Edit, 1, large_families(8, 150, 0x5EED), 1)]
        #[case::edit_planted_families_k2(Strategy::Edit, 2, large_families(8, 150, 0x5EED), 1)]
        #[case::edit_dashed_layout_issue_1034(Strategy::Edit, 1, dashed_pool(150, &[4], 0xDA5), 1)]
        #[case::edit_mixed_layout_issue_1034(
            Strategy::Edit,
            1,
            neighbour_hash_pool(NeighbourHashPool::MixedLayout, 5, 300, 0xDA5),
            2
        )]
        #[case::adjacency_planted_families_k1(
            Strategy::Adjacency,
            1,
            with_geometric_counts(&large_families(8, 150, 0x5EED), 0xC0), 1)]
        #[case::adjacency_planted_families_k2(
            Strategy::Adjacency,
            2,
            with_geometric_counts(&large_families(8, 150, 0x5EED), 0xC0), 1)]
        #[case::adjacency_mixed_case(Strategy::Adjacency, 1, umi_vec(&["AAAaAA", "AAAaAA", "AAAGAC", "AAAGAC", "AAAAAC"]), 1)]
        #[case::adjacency_valid_grouping(Strategy::Adjacency, 1, umi_vec(&["AAAA", "AAAA", "AAAT"]), 1)]
        #[case::adjacency_single_invalid(Strategy::Adjacency, 1, umi_vec(&["AAAA", "NNN"]), 0)]
        #[case::adjacency_duplicate_invalid_fast_path(Strategy::Adjacency, 1, umi_vec(&["AAAA", "AAAA", "NNN", "NNN"]), 0)]
        #[case::adjacency_duplicate_invalid_normal_path(Strategy::Adjacency, 1, umi_vec(&["AAAA", "GGGG", "NNN", "NNN"]), 1)]
        #[case::adjacency_deterministic(
            Strategy::Adjacency,
            1,
            reads_of(&[("AAAAAA", 10), ("AAAAAT", 3), ("TTTTTT", 8), ("TTTTTA", 2)]), 1)]
        // Several high-count UMIs compete for shared low-count neighbours, so the count gate
        // admits some edges and rejects others.
        #[case::adjacency_count_skewed_k1(Strategy::Adjacency, 1, count_skewed_pool(), 1)]
        #[case::adjacency_count_skewed_k2(Strategy::Adjacency, 2, count_skewed_pool(), 1)]
        #[case::paired_valid_grouping(Strategy::Paired, 1, umi_vec(&["ACT-ACT", "ACT-ACT", "ACT-TGA"]), 1)]
        #[case::paired_duplicate_invalid(Strategy::Paired, 1, umi_vec(&["ACT-ACT", "NN-NN", "NN-NN"]), 0)]
        // ACGN-TTTT is a same-length 1-mismatch neighbour of ACGT-TTTT but not encodable: it is
        // its own molecule, on the one-valid-UMI fast path and on the graph path.
        #[case::paired_invalid_neighbor_fast_path(Strategy::Paired, 1, umi_vec(&["ACGT-TTTT", "ACGN-TTTT"]), 0)]
        #[case::paired_invalid_neighbor_graph_path(Strategy::Paired, 1, umi_vec(&["ACGT-TTTT", "GGGG-TTTT", "ACGN-TTTT"]), 1)]
        // Two invalid UMIs that are reverses of each other stay distinct molecules.
        #[case::paired_reversed_invalid(Strategy::Paired, 1, umi_vec(&["ACGT-ACGT", "ACGN-TTTT", "TTTT-ACGN"]), 0)]
        #[case::paired_mixed_case(Strategy::Paired, 1, umi_vec(&["ACGT-TGCA", "acgt-tgca", "TGCA-ACGT"]), 0)]
        // GRP3-01: one mismatch flips which half is smaller, so the canonical forms are far
        // apart forward but one apart reversed.
        #[case::paired_reverse_orientation_edge_grp3_01(Strategy::Paired, 1, umi_vec(&["CAAA-GTTT", "ATTT-CAAA"]), 1)]
        #[case::paired_prefixed_identical_halves(Strategy::Paired, 1, umi_vec(&["aa:ACGT-bb:ACGT", "bb:ACGT-aa:ACGT", "aa:ACGT-bb:ACGT"]), 0)]
        #[case::paired_prefixed_halves_sort_descending(Strategy::Paired, 1, umi_vec(&["aa:TTTT-bb:AAAA", "bb:AAAA-aa:TTTT"]), 0)]
        #[case::paired_prefixed_adjacency_chain(
            Strategy::Paired,
            1,
            umi_vec(&[
                "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC", "aa:AAAA-bb:CCCC",
                "aa:AAAT-bb:CCCC", "aa:AAAT-bb:CCCC", "aa:AATT-bb:CCCC", "bb:CCCC-aa:AATT",
            ]), 1)]
        #[case::paired_prefixed_invalid_umis(Strategy::Paired, 1, umi_vec(&["aa:ACGT-bb:TTTT", "aa:ACGN-bb:TTTT", "bb:TTTT-aa:ACGN"]), 0)]
        #[case::paired_prefixed_asymmetric_halves(Strategy::Paired, 1, umi_vec(&["aa:AC-bb:GTA", "bb:GTA-aa:AC", "aa:ACG-bb:TA"]), 1)]
        #[case::paired_prefixed_mixed_case(Strategy::Paired, 1, umi_vec(&["aa:acgt-bb:TTTT", "bb:tttt-aa:ACGT"]), 0)]
        // One-character prefixes at two edits: A:CCCC-B:AAAA is two mismatches (the prefixes)
        // from the reverse of A:AAAA-B:CCCC, so it joins that molecule as the other strand.
        #[case::paired_prefixes_within_threshold(
            Strategy::Paired,
            2,
            umi_vec(&["A:AAAA-B:CCCC", "A:AAAA-B:CCCC", "A:AAAA-B:CCCC", "A:CCCC-B:AAAA"]), 1)]
        // A pool mixing prefixed and plain keys (never produced by `group`).
        #[case::paired_prefixed_and_plain(Strategy::Paired, 1, umi_vec(&["aa:ACGT-bb:TTTT", "aa:ACGT-bb:TTTT", "ACGT-TTTT", "TTTT-ACGT"]), 1)]
        // #586: an asymmetric-halves pool past the index threshold, both orientations present.
        #[case::paired_asymmetric_ge_index_threshold_issue_586(
            Strategy::Paired,
            1,
            asymmetric_150(),
            1
        )]
        fn test_pooled_matches_scan(
            #[case] strategy: Strategy,
            #[case] k: u32,
            #[case] umis: Vec<Umi>,
            #[case] pooled: usize,
            #[values(Path::Pooled, Path::Auto)] path: Path,
        ) {
            let expected = ids(Path::Scan, strategy, k, &umis);
            assert_eq!(expected.len(), umis.len());
            for run in 0..2 {
                assert_eq!(
                    pooled_ids(path, strategy, k, &umis, pooled),
                    expected,
                    "{path:?} run={run} umis={umis:?}"
                );
            }
        }

        /// `distinct` random `len`-base UMIs (two copies each) plus a one-base neighbour of
        /// each, so the pool is past [`MERGE_DEFER_POINT`] and every family has an edge.
        fn large_families(len: usize, distinct: usize, seed: u64) -> Vec<Umi> {
            let umis = umis_with_distinct(distinct, len, seed);
            let mut out = with_one_base_neighbours(&umis);
            out.extend(umis);
            out
        }

        /// The count-skewed adjacency pool of `test_pooled_matches_scan`.
        fn count_skewed_pool() -> Vec<Umi> {
            reads_of(&[
                ("AAAAAA", 20),
                ("AAAACC", 16),
                ("AAAGAA", 14),
                ("AAAAAC", 9),
                ("AAAAAG", 12),
                ("AAAACA", 8),
                ("AAAAAT", 11),
                ("AAAACT", 9),
                ("AAAACG", 10),
            ])
        }

        /// #586: asymmetric halves (read-1 and read-2 UMIs of different lengths). Dropping the
        /// `-` moves the split, so 2-bit encodings collide (`AC-GTA` / `ACG-TA`) or forge
        /// reverse matches; the assigners compare the dash-delimited strings, as fgbio does, in
        /// both orientations. The expected base-molecule groups are fgbio's. Asymmetric halves
        /// never take neighbour-hash; on the pooled path (`ParallelDiscovery::Always`) the
        /// reverse-aware scan runs on the pool instead, once per position, so the
        /// pooled-discovery column is 1.
        ///
        /// - `mixed_half_length_collision`: `AC-GTT` is one from `AC-GTA` but not from `ACG-TA`.
        /// - `noncollision`: the halves-swapped encoding of `A-AC` is one from `A-CT`, but the
        ///   two are two mismatches apart in each orientation.
        /// - `directional_reverse_edge`: `matches_paired` is not symmetric here; `T-TCTC`
        ///   (count 2) is the parent and does not match `TC-TCT`.
        /// - `dynamic_reparent_higher_index`: the BFS reaches `A-GC` first and absorbs `C-CG`
        ///   through `C-GC`, a node of higher index than `C-CG`.
        #[rstest]
        #[case::mixed_half_length_collision(
            1,
            &["AC-GTT", "AC-GTT", "AC-GTT", "AC-GTT", "AC-GTA", "ACG-TA"],
            vec![vec![0, 1, 2, 3, 4], vec![5]], 1)]
        #[case::noncollision(1, &["A-AC", "A-AC", "A-CT"], vec![vec![0, 1], vec![2]], 1)]
        #[case::directional_reverse_edge(2, &["TC-TCT", "TCTC-T", "TCTC-T"], vec![vec![0], vec![1, 2]], 1)]
        #[case::dynamic_reparent_higher_index(
            2,
            &["CT-C", "C-CT", "CG-C", "C-GC", "GC-A", "GC-A"],
            vec![vec![0, 1], vec![2, 3, 4, 5]], 1)]
        fn test_paired_asymmetric_halves_issue_586(
            #[case] k: u32,
            #[case] umis: &[&str],
            #[case] expected: Vec<Vec<usize>>,
            #[case] pooled: usize,
            #[values(Path::Pooled, Path::Auto)] path: Path,
        ) {
            let umis = umi_vec(umis);
            let scan = ids(Path::Scan, Strategy::Paired, k, &umis);
            assert_eq!(base_partition(&scan), expected, "scan: {scan:?}");
            assert_eq!(pooled_ids(path, Strategy::Paired, k, &umis, pooled), scan, "{path:?}");
        }

        /// Assert `actual` matches a hand-derived fgbio oracle.
        ///
        /// `expected[i] = (group, strand)`, where `group` is an arbitrary label shared by every
        /// read fgbio places in one *base* molecule and `strand` is fgbio's absolute duplex
        /// suffix (`'A'` for `/A` / [`MoleculeId::PairedA`], `'B'` for `/B` /
        /// [`MoleculeId::PairedB`]). This checks the base-molecule partition and each read's
        /// absolute strand, but not the concrete numeric molecule id (a relabeling).
        ///
        /// The oracle values are derived by hand from fgbio's `PairedUmiAssigner`
        /// (`GroupReadsByUmi.assignIdsToNodes`): the canonical (lexically-smaller-half-first)
        /// spelling of a cluster's root maps to `/A` and its reverse to `/B`; a descendant takes
        /// `/A` for the orientation closer to the root and `/B` for the other; and fgbio's `Map`
        /// last-write-wins gives the palindrome quirks (a palindrome root canonical spelling
        /// resolves to `/B`, a palindrome descendant to `/A`). The oracle is independent of every
        /// fgumi path, so a defect they share cannot satisfy it.
        fn assert_matches_fgbio_oracle(actual: &[MoleculeId], expected: &[(u32, char)]) {
            assert_eq!(
                actual.len(),
                expected.len(),
                "length mismatch: actual={actual:?} expected={expected:?}"
            );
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

        /// GRP3-01 fgbio oracle: the fgbio-derived base-molecule partition and absolute `/A`
        /// `/B` strand for reverse-aware paired cases (see [`assert_matches_fgbio_oracle`]), on
        /// every path. Covers reverse edges, palindrome roots and children, equal-count
        /// tie-breaking, the child-count threshold boundary (inclusion and exclusion) and a
        /// reverse-only edge at two mismatches.
        #[rstest]
        // Equal counts, so the root is the lexically-smaller canonical ATTT-CAAA (/A) and
        // CAAA-GTTT its reversed descendant (/B).
        #[case::reverse_edge_equal_count_tiebreak(&["CAAA-GTTT", "ATTT-CAAA"], &[(0, 'B'), (0, 'A')], 1, 1)]
        // Palindrome root: last-write-wins lands it on /B; its descendant ACGT-ACGA, reached in
        // the reverse spelling, takes /A.
        #[case::palindrome_root(
            &["ACGT-ACGT", "ACGT-ACGT", "ACGT-ACGA"],
            &[(0, 'B'), (0, 'B'), (0, 'A')],
            1, 1)]
        // Palindrome descendant AAAA-AAAA under AAAA-AAAC lands on /A; the root's reverse
        // spelling AAAC-AAAA is /B.
        #[case::palindrome_child(
            &["AAAA-AAAC", "AAAA-AAAC", "AAAC-AAAA", "AAAA-AAAA"],
            &[(0, 'A'), (0, 'A'), (0, 'B'), (0, 'A')],
            1, 1)]
        // Child count 3 == 5/2 + 1: included.
        #[case::threshold_boundary_included(
            &[
                "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC",
                "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG",
            ],
            &[(0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A')],
            1, 1)]
        // Child count 4 > 5/2 + 1: its own molecule.
        #[case::threshold_boundary_excluded(
            &[
                "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC",
                "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG", "AAAA-CCCG",
            ],
            &[(0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (0, 'A'), (1, 'A'), (1, 'A'), (1, 'A'), (1, 'A')],
            1, 1)]
        // Seven mismatches apart forward, but reverse(ATTT-CAAA) = CAAA-ATTT is two from
        // CAAT-GTTT: merged at k=2, with CAAT-GTTT on /B.
        #[case::reverse_only_distance_two(&["ATTT-CAAA", "CAAT-GTTT"], &[(0, 'A'), (0, 'B')], 2, 1)]
        fn test_paired_matches_fgbio_oracle_grp3_01(
            #[case] umis: &[&str],
            #[case] expected: &[(u32, char)],
            #[case] k: u32,
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let actual = pooled_ids(path, Strategy::Paired, k, &umi_vec(umis), pooled);
            assert_matches_fgbio_oracle(&actual, expected);
        }

        /// Paired strands on every path: a molecule's two spellings share a base id on
        /// opposite strands, the canonical (or, prefixed, the `aa:`-first) spelling on `/A`.
        #[rstest]
        #[case::basic(&["AAAA-CCCC", "CCCC-AAAA"], &[(0, 'A'), (0, 'B')], 0)]
        // AAAT-CCCC is one error from AAAA-CCCC, in the same orientation.
        #[case::with_errors(&["AAAA-CCCC", "AAAA-CCCC", "AAAT-CCCC"], &[(0, 'A'), (0, 'A'), (0, 'A')], 1)]
        // Case is folded: both forward spellings are /A, the reverse /B.
        #[case::mixed_case(&["ACGT-TGCA", "acgt-tgca", "TGCA-ACGT"], &[(0, 'A'), (0, 'A'), (0, 'B')], 0)]
        // With prefixes the strand is the read orientation, also when both halves are equal.
        #[case::prefixed_identical_halves(&["aa:ACGT-bb:ACGT", "bb:ACGT-aa:ACGT"], &[(0, 'A'), (0, 'B')], 0)]
        fn test_paired_strands(
            #[case] umis: &[&str],
            #[case] expected: &[(u32, char)],
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let actual = pooled_ids(path, Strategy::Paired, 1, &umi_vec(umis), pooled);
            assert_matches_fgbio_oracle(&actual, expected);
        }

        /// [`UmiAssigner::canonicalize`] on the paired assigner: case folded, then the
        /// lexically smaller half first.
        #[rstest]
        #[case::already_canonical("AAAA-CCCC", "AAAA-CCCC")]
        #[case::reversed("CCCC-AAAA", "AAAA-CCCC")]
        #[case::reversed_t("TTTT-AAAA", "AAAA-TTTT")]
        // Regression: mixed case was once reversed before being uppercased.
        #[case::lower("aaaa-cccc", "AAAA-CCCC")]
        #[case::lower_reversed("cccc-aaaa", "AAAA-CCCC")]
        #[case::title_case("Tttt-Aaaa", "AAAA-TTTT")]
        #[case::mixed_halves_lower_first("aaaa-CCCC", "AAAA-CCCC")]
        #[case::mixed_halves_lower_second("AAAA-cccc", "AAAA-CCCC")]
        fn test_paired_trait_canonicalize(
            #[case] umi: &str,
            #[case] expected: &str,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            assert_eq!(assigner(path, Strategy::Paired, 1).canonicalize(umi), expected);
        }

        /// The orientation prefixes `group` builds for the paired assigner are
        /// `max_mismatches + 1` characters, with or without a pool.
        #[rstest]
        #[case::edits_0(0, "a", "b")]
        #[case::edits_1(1, "aa", "bb")]
        #[case::edits_3(3, "aaaa", "bbbb")]
        fn test_paired_prefixes(#[case] k: u32, #[case] lower: &str, #[case] higher: &str) {
            for assigner in [
                PairedUmiAssigner::new(k),
                PairedUmiAssigner::new(k).with_pool(AssignerPool::new(2)),
            ] {
                assert_eq!(assigner.lower_read_umi_prefix(), lower);
                assert_eq!(assigner.higher_read_umi_prefix(), higher);
            }
        }

        /// `orientation_key` prefixes the halves by which read is genomically earlier.
        #[rstest]
        #[case::r1_earlier_k1(1, true, "aa:ACG-bb:TTA")]
        #[case::r2_earlier_k1(1, false, "bb:ACG-aa:TTA")]
        #[case::r1_earlier_k0(0, true, "a:ACG-b:TTA")]
        fn test_paired_orientation_key(
            #[case] k: u32,
            #[case] r1_earlier: bool,
            #[case] expected: &str,
        ) {
            assert_eq!(
                PairedUmiAssigner::new(k).orientation_key("ACG", "TTA", r1_earlier),
                expected
            );
        }

        /// `reset()` returns a reused pooled assigner to its initial numbering: the chain
        /// group/dedup loops reuse one assigner across position groups and rely on each group
        /// emitting local ids `0..k`.
        #[rstest]
        #[case::identity(Strategy::Identity, 0, &["AAAA", "AAAA", "CCCC"], 0)]
        #[case::edit(Strategy::Edit, 1, &["AAAA", "AAAT", "CCCC"], 0)]
        #[case::adjacency(Strategy::Adjacency, 1, &["AAAA", "AAAT", "CCCC"], 1)]
        #[case::paired(Strategy::Paired, 1, &["ACT-ACT", "ACT-ACT", "TGA-TGA"], 1)]
        fn test_pooled_reset_restores_initial_molecule_numbering(
            #[case] strategy: Strategy,
            #[case] k: u32,
            #[case] umis: &[&str],
            #[case] pooled: usize,
            #[values(Path::Pooled, Path::Auto)] path: Path,
        ) {
            let assigner = assigner(path, strategy, k);
            let umis = umi_vec(umis);
            let (first, runs) = assign_counting(assigner.as_ref(), &umis);
            let first = first.expect("assign should succeed");
            if path == Path::Pooled {
                assert_eq!(runs, pooled, "pooled discoveries");
            }
            let _ = assigner.assign(&umis).expect("assign should succeed");
            let reused = assigner.assign(&umis).expect("assign should succeed");
            assert_ne!(reused, first, "a reused assign without reset must advance ids");
            assigner.reset();
            assert_eq!(assigner.assign(&umis).expect("assign should succeed"), first);
        }

        /// Differing UMI lengths are an error on every path, as in fgbio (GRP-01).
        #[rstest]
        #[case::edit(
            Strategy::Edit,
            &["AAAA", "AAA"],
            "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
        )]
        #[case::adjacency(
            Strategy::Adjacency,
            &["AAAA", "AAA"],
            "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
        )]
        #[case::paired(Strategy::Paired, &["ACT-ACT", "ACT-AC"], "Multiple UMI lengths: 5, 6")]
        fn test_pooled_rejects_differing_umi_lengths(
            #[case] strategy: Strategy,
            #[case] umis: &[&str],
            #[case] expected: &str,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let (result, runs) =
                assign_counting(assigner(path, strategy, 1).as_ref(), &umi_vec(umis));
            let err = result.expect_err("differing UMI lengths must be an error");
            assert_eq!(err.to_string(), expected);
            assert_eq!(runs, 0, "the length guard runs before any discovery");
        }

        /// A non-encodable UMI whose length differs from the valid UMIs does not trip the
        /// length guard: the valid UMIs group and the invalid one gets its own molecule
        /// (fgumi's chosen divergence from fgbio, which rejects the whole family).
        #[rstest]
        #[case::edit(Strategy::Edit, &["AAAA", "AAAA", "NNN"], 0)]
        #[case::paired(Strategy::Paired, &["ACT-ACT", "ACT-ACT", "NN-NN"], 0)]
        fn test_pooled_excludes_invalid_umis_from_length_guard(
            #[case] strategy: Strategy,
            #[case] umis: &[&str],
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let ids = pooled_ids(path, strategy, 1, &umi_vec(umis), pooled);
            assert_eq!(index_partition(&ids), vec![vec![0, 1], vec![2]], "{ids:?}");
            assert_ne!(ids[2], MoleculeId::None);
        }

        /// fgbio `GroupReadsByUmiTest.scala:189` ("fail if supplied non-paired UMIs"): an error,
        /// not a panic, on every path.
        #[rstest]
        fn test_pooled_paired_rejects_non_paired_umis(
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let umis = umi_vec(&["AAAAAAAA", "GGGGGGGG"]);
            let (result, runs) =
                assign_counting(assigner(path, Strategy::Paired, 1).as_ref(), &umis);
            let err = result.expect_err("non-paired UMIs must be an error");
            assert_eq!(err.to_string(), "UMI AAAAAAAA is not a paired UMI");
            assert_eq!(runs, 0, "the UMIs are rejected before any discovery");
        }

        /// Successive `assign()` calls on one assigner hand out disjoint molecule ids: `group`
        /// reuses one assigner across a position's pair-orientation subgroups and offsets MI
        /// tags by `max(id) + 1`, so reused ids would merge unrelated templates.
        #[rstest]
        #[case::identity(Strategy::Identity, 0, &["AAAA", "CCCC"], &["GGGG", "TTTT"], 0)]
        #[case::edit(Strategy::Edit, 1, &["AAAA", "CCCC"], &["GGGG", "TTTT"], 0)]
        #[case::adjacency(Strategy::Adjacency, 1, &["AAAA", "CCCC"], &["GGGG", "TTTT"], 1)]
        #[case::paired(Strategy::Paired, 1, &["AAAA-CCCC", "CCCC-AAAA"], &["GGGG-TTTT", "TTTT-GGGG"], 0)]
        fn test_pooled_successive_assign_calls_use_disjoint_molecule_ids(
            #[case] strategy: Strategy,
            #[case] k: u32,
            #[case] first_umis: &[&str],
            #[case] second_umis: &[&str],
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let assigner = assigner(path, strategy, k);
            let (first, first_runs) = assign_counting(assigner.as_ref(), &umi_vec(first_umis));
            let (second, second_runs) = assign_counting(assigner.as_ref(), &umi_vec(second_umis));
            let (first, second) = (first.expect("assign"), second.expect("assign"));
            if path == Path::Pooled {
                assert_eq!((first_runs, second_runs), (pooled, pooled), "pooled discoveries");
            }
            let first_ids: HashSet<u64> = first.iter().filter_map(MoleculeId::id).collect();
            let second_ids: HashSet<u64> = second.iter().filter_map(MoleculeId::id).collect();
            assert!(!first_ids.is_empty() && !second_ids.is_empty(), "{first:?} {second:?}");
            assert!(first_ids.is_disjoint(&second_ids), "{first:?} {second:?}");
        }

        /// #1034: a pool mixing dash layouts is assigned one layout at a time, but molecules are
        /// still numbered densely: a fresh assigner's first call uses exactly `0..4`, the next
        /// `4..8`, and after `reset` numbering restarts at 0. The four molecules are
        /// `{AC-GT, AC-GA}`, `{ACG-T}`, `{ACGT}` and the non-encodable `{ACGN}`.
        #[rstest]
        #[case::edit(Strategy::Edit, 0)]
        #[case::adjacency(Strategy::Adjacency, 1)]
        fn test_pooled_mixed_layout_ids_are_dense_and_disjoint_issue_1034(
            #[case] strategy: Strategy,
            #[case] pooled: usize,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let umis = umi_vec(&["AC-GT", "ACG-T", "AC-GA", "ACGN", "ACGT"]);
            let ids_of = |ids: &[MoleculeId]| -> BTreeSet<u64> {
                ids.iter().filter_map(MoleculeId::id).collect()
            };
            let assigner = assigner(path, strategy, 1);
            let (first, runs) = assign_counting(assigner.as_ref(), &umis);
            let first = first.expect("assign should succeed");
            if path == Path::Pooled {
                assert_eq!(runs, pooled, "pooled discoveries");
            }
            assert_eq!(ids_of(&first), (0..4).collect::<BTreeSet<u64>>(), "{first:?}");
            assert_eq!(first[0], first[2], "AC-GT and AC-GA are one edit apart in one layout");
            let second = assigner.assign(&umis).expect("assign should succeed");
            assert_eq!(ids_of(&second), (4..8).collect::<BTreeSet<u64>>(), "{second:?}");
            assigner.reset();
            let after_reset = assigner.assign(&umis).expect("assign should succeed");
            assert_eq!(ids_of(&after_reset), (0..4).collect::<BTreeSet<u64>>(), "{after_reset:?}");
        }

        /// A paired key with halves of `left` and `right` bases (distinct, deterministic bases),
        /// with `group`'s orientation prefixes (`aa:`/`bb:`) when `prefixed`. `mutate` changes the
        /// first base of the left half, for a one-mismatch neighbour.
        fn long_paired_umi(left: usize, right: usize, prefixed: bool, mutate: bool) -> Umi {
            let mut l: String = "ACGT".chars().cycle().take(left).collect();
            let r: String = "TTGCA".chars().cycle().take(right).collect();
            if mutate {
                l.replace_range(0..1, "G");
            }
            if prefixed { format!("aa:{l}-bb:{r}") } else { format!("{l}-{r}") }
        }

        /// #1033: paired UMIs whose halves each fit in 32 bases but whose total does not are
        /// length-checked per pair on every path, so the mixed-length error does not depend on
        /// the pool.
        #[rstest]
        #[case::halves_17_17_vs_17_16(&[(17, 17), (17, 16)], "Multiple UMI lengths: 33, 34")]
        #[case::halves_16_16_vs_17_16(&[(16, 16), (17, 16)], "Multiple UMI lengths: 32, 33")]
        #[case::halves_18_18_vs_16_16(&[(18, 18), (16, 16)], "Multiple UMI lengths: 32, 36")]
        #[case::halves_32_32_vs_32_31(&[(32, 32), (32, 31)], "Multiple UMI lengths: 63, 64")]
        fn test_paired_long_umis_mixed_lengths_issue_1033(
            #[case] halves: &[(usize, usize)],
            #[case] expected: &str,
            #[values(false, true)] prefixed: bool,
            #[values(Path::Scan, Path::Pooled, Path::Auto)] path: Path,
        ) {
            let umis: Vec<Umi> =
                halves.iter().map(|&(l, r)| long_paired_umi(l, r, prefixed, false)).collect();
            let (result, runs) =
                assign_counting(assigner(path, Strategy::Paired, 1).as_ref(), &umis);
            let err = result.expect_err("mixed lengths");
            assert_eq!(err.to_string(), expected);
            assert_eq!(runs, 0, "the length guard runs before any discovery");
        }

        /// #1033: same-length paired UMIs over 32 bases in total (each half at most 32) are
        /// grouped with strands: a one-mismatch neighbour joins the molecule and the swapped
        /// spelling is its other strand. A half over 32 bases cannot be encoded,
        /// so each distinct such UMI is its own molecule. The pooled paths give the scan's ids;
        /// pools over 32 bases never take neighbour-hash, so on [`Path::Pooled`] the
        /// reverse-aware scan runs on the pool once (column 1). A pool whose halves cannot be
        /// encoded has one valid form at most, and never reaches the scan (column 0).
        #[rstest]
        #[case::halves_17_17(17, 17, 1, [
            MoleculeId::PairedA(0), MoleculeId::PairedA(0), MoleculeId::PairedA(0),
            MoleculeId::PairedA(0), MoleculeId::PairedB(0),
        ])]
        #[case::halves_18_18(18, 18, 1, [
            MoleculeId::PairedA(0), MoleculeId::PairedA(0), MoleculeId::PairedA(0),
            MoleculeId::PairedA(0), MoleculeId::PairedB(0),
        ])]
        #[case::halves_32_32(32, 32, 1, [
            MoleculeId::PairedA(0), MoleculeId::PairedA(0), MoleculeId::PairedA(0),
            MoleculeId::PairedA(0), MoleculeId::PairedB(0),
        ])]
        #[case::asymmetric_20_13(20, 13, 1, [
            MoleculeId::PairedA(0), MoleculeId::PairedA(0), MoleculeId::PairedA(0),
            MoleculeId::PairedA(0), MoleculeId::PairedB(0),
        ])]
        #[case::half_over_32(33, 8, 0, [
            MoleculeId::Single(0), MoleculeId::Single(0), MoleculeId::Single(0),
            MoleculeId::Single(1), MoleculeId::Single(2),
        ])]
        fn test_paired_long_umis_group_issue_1033(
            #[case] left: usize,
            #[case] right: usize,
            #[case] pooled: usize,
            #[case] expected: [MoleculeId; 5],
            #[values(false, true)] prefixed: bool,
            #[values(Path::Pooled, Path::Auto)] path: Path,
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
            let scan = ids(Path::Scan, Strategy::Paired, 1, &umis);
            assert_eq!(scan, expected, "exact scan IDs and strands");
            assert_eq!(pooled_ids(path, Strategy::Paired, 1, &umis, pooled), expected, "{path:?}");
        }
    }

    // ==================== Dashed UMIs: grouping within dash layouts (#1034) ====================
    //
    // Edit and adjacency compare a non-paired UMI only with UMIs that have the same dash layout:
    // the same dash-delimited segment lengths, empty segments counted (fgbio #1185's rule, its
    // `split("-", -1)`). Bases are never compared across a segment boundary. The encodable UMIs
    // at one position must all have the same number of bases, or assignment fails (`Multiple
    // UMI lengths`). The oracle below splits a pool by segment lengths and runs a naive port of fgbio's
    // edit or adjacency assigner on each part; every edit/adjacency assigner, with or without a
    // pool, must agree with it.
    mod dash_parity {
        use super::*;
        use proptest::collection::vec;
        use proptest::option;
        use proptest::prelude::*;
        use proptest::sample::{Index, select};
        use proptest::strategy::Strategy as PropStrategy;
        use std::collections::{BTreeMap, BTreeSet};

        use crate::assigner::Strategy as UmiStrategy;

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
        fn dashed_pool() -> impl PropStrategy<Value = (Vec<String>, u32)> {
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
                    format!("{err:#}") == format!("{message} {MIN_UMI_LENGTH_HINT}")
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

        /// The edit or adjacency assigner with `edits`, neighbour-hash forced onto a 4-thread pool
        /// that every discovery is sent to.
        fn pooled_assigner(strategy: UmiStrategy, edits: u32) -> Box<dyn UmiAssigner> {
            let pool = AssignerPool::new(4);
            match strategy {
                UmiStrategy::Edit => Box::new(
                    SimpleErrorUmiAssigner::new(edits)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool),
                ),
                UmiStrategy::Adjacency => Box::new(
                    AdjacencyUmiAssigner::new(edits, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool),
                ),
                UmiStrategy::Identity | UmiStrategy::Paired => {
                    unreachable!("edit and adjacency only")
                }
            }
        }

        /// `pooled_assigner(strategy, edits).assign(umis)`, asserting how many discoveries ran
        /// on the pool: on success, one per dash layout that reaches discovery (adjacency: two
        /// or more distinct UMIs, at least one of which the count gate could admit as a child;
        /// edit: over [`MERGE_DEFER_POINT`] distinct UMIs, so these small edit pools stay
        /// sequential and record 0); on error, none.
        fn pooled_assign(
            strategy: UmiStrategy,
            edits: u32,
            umis: &[Umi],
        ) -> anyhow::Result<Vec<MoleculeId>> {
            parallel_probe::take();
            let got = pooled_assigner(strategy, edits).assign(umis);
            let runs = parallel_probe::take();
            let reaches_discovery = |counts: &HashMap<String, usize>| match strategy {
                UmiStrategy::Edit => counts.len() > MERGE_DEFER_POINT,
                _ => counts.len() > 1 && adjacency_can_have_child(counts),
            };
            let expected = if got.is_ok() {
                adjacency_layout_counts(umis).values().filter(|c| reaches_discovery(c)).count()
            } else {
                0
            };
            assert_eq!(runs, expected, "pooled discoveries {strategy:?} umis={umis:?}");
            got
        }

        /// The edit or adjacency assigner with `edits` as production builds it
        /// ([`UmiStrategy::new_assigner_with_pool`], every policy at its default).
        fn auto_assigner(strategy: UmiStrategy, edits: u32) -> Box<dyn UmiAssigner> {
            strategy.new_assigner_with_pool(edits, DEFAULT_INDEX_THRESHOLD, AssignerPool::new(4))
        }

        /// The edit or adjacency assigner with `edits` and no neighbour-hash: the scan or
        /// index the pooled paths must reproduce id for id.
        fn scan_assigner(strategy: UmiStrategy, edits: u32) -> Box<dyn UmiAssigner> {
            match strategy {
                UmiStrategy::Edit => Box::new(
                    SimpleErrorUmiAssigner::new(edits).with_neighbour_hash(NeighbourHash::Never),
                ),
                UmiStrategy::Adjacency => Box::new(
                    AdjacencyUmiAssigner::new(edits, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(NeighbourHash::Never),
                ),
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
        fn test_pooled_groups_within_dash_layouts_issue_1034(
            #[case] umis: &[&str],
            #[case] edits: u32,
            #[case] expected: Expected,
            #[values(UmiStrategy::Edit, UmiStrategy::Adjacency)] strategy: UmiStrategy,
        ) {
            let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
            assert_groups(pooled_assign(strategy, edits, &umis), expected.clone());
            assert_groups(auto_assigner(strategy, edits).assign(&umis), expected);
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
        fn test_pooled_adjacency_count_gate_within_dash_layouts_issue_1034(
            #[case] umis: &[&str],
            #[case] edits: u32,
            #[case] expected: Expected,
        ) {
            let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
            assert_groups(pooled_assign(UmiStrategy::Adjacency, edits, &umis), expected.clone());
            assert_groups(auto_assigner(UmiStrategy::Adjacency, edits).assign(&umis), expected);
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(500))]
            #[test]
            fn prop_assigners_group_within_dash_layouts_issue_1034((umis, k) in dashed_pool()) {
                let edit = expected_edit(&umis, k);
                let got = SimpleErrorUmiAssigner::new(k).assign(&umis);
                prop_assert!(agrees(got, &edit), "sequential edit k={k} umis={umis:?} expected={edit:?}");
                let adjacency = expected_adjacency(&umis, k);
                for threshold in [IndexThreshold::Never, IndexThreshold::Always] {
                    let got = AdjacencyUmiAssigner::new(k, threshold).assign(&umis);
                    prop_assert!(
                        agrees(got, &adjacency),
                        "sequential adjacency {threshold:?} k={k} umis={umis:?} expected={adjacency:?}"
                    );
                }
                // Pooled (neighbour-hash forced onto the pool) and production assigners, each run
                // twice: the oracle's grouping, and exactly the no-neighbour-hash ids.
                for strategy in [UmiStrategy::Edit, UmiStrategy::Adjacency] {
                    let oracle = if strategy == UmiStrategy::Edit { &edit } else { &adjacency };
                    let scan = scan_assigner(strategy, k).assign(&umis).ok();
                    for run in 0..2 {
                        for label in ["pooled", "auto"] {
                            let got = if label == "pooled" {
                                pooled_assign(strategy, k, &umis)
                            } else {
                                auto_assigner(strategy, k).assign(&umis)
                            };
                            prop_assert_eq!(
                                got.as_ref().ok(),
                                scan.as_ref(),
                                "{} {:?} run={} k={} umis={:?}",
                                label,
                                strategy,
                                run,
                                k,
                                &umis
                            );
                            prop_assert!(
                                agrees(got, oracle),
                                "{label} {strategy:?} run={run} k={k} umis={umis:?} expected={oracle:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// Group `umis` into components by brute force, independent of the
    /// assigner: every pair within `max_mismatches` joins, transitively.
    ///
    /// This is the programmatic **fgbio baseline** for the Edit strategy, not
    /// merely an internal-consistency check. It reproduces fgbio's
    /// `GroupReadsByUmi.SimpleErrorUmiAssigner.assign` (fgbio
    /// `src/main/scala/com/fulcrumgenomics/umi/GroupReadsByUmi.scala`) directly:
    /// fgbio joins a UMI to any set already holding a member within
    /// `maxMismatches` mismatches and merges sets that a single UMI links,
    /// i.e. it forms the transitive closure (connected components) of the
    /// `countMismatches <= maxMismatches` relation and emits one molecule per
    /// component. fgumi's Edit strategy matches fgbio here — there is no
    /// intentional divergence — so a partition this oracle rejects is a real
    /// divergence from fgbio, not just from a sibling code path. (This perf
    /// change only indexes the neighbour search; it does not alter the
    /// partition, which is exactly what pinning it against the fgbio definition
    /// guarantees.)
    ///
    /// The assigner has three internal regimes -- merge only, merge-then-resume,
    /// and merge-then-index -- and its own two paths check each other, so this
    /// implementation-independent fgbio reference is what pins that *all* of them
    /// compute fgbio's answer rather than the same wrong one. Molecule-id values
    /// themselves (fgbio hands them out per component in first-seen order) are
    /// pinned separately by `test_edit_ids_are_dense_and_ordered_by_group_minimum`;
    /// this oracle compares only the partition. Returns the partition as a sorted
    /// list of sorted UMI groups.
    fn brute_force_components(umis: &[Umi], max_mismatches: u32) -> Vec<Vec<Umi>> {
        fn root(parent: &mut [usize], mut x: usize) -> usize {
            while parent[x] != x {
                x = parent[x];
            }
            x
        }

        let mut distinct: Vec<&Umi> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for umi in umis {
            if seen.insert(umi.as_str()) {
                distinct.push(umi);
            }
        }

        let n = distinct.len();
        let mut parent: Vec<usize> = (0..n).collect();
        for i in 0..n {
            for j in (i + 1)..n {
                // Hamming computed inline rather than via
                // `matches_within_threshold`, so a bug in that predicate cannot
                // pass both the implementation and its oracle.
                let within = distinct[i].len() == distinct[j].len()
                    && distinct[i].bytes().zip(distinct[j].bytes()).filter(|(a, b)| a != b).count()
                        <= max_mismatches as usize;
                if within {
                    let (ri, rj) = (root(&mut parent, i), root(&mut parent, j));
                    parent[ri] = rj;
                }
            }
        }

        let mut groups: std::collections::HashMap<usize, Vec<Umi>> =
            std::collections::HashMap::new();
        for (i, umi) in distinct.iter().enumerate() {
            let r = root(&mut parent, i);
            groups.entry(r).or_default().push((*umi).clone());
        }
        let mut out: Vec<Vec<Umi>> = groups
            .into_values()
            .map(|mut g| {
                g.sort();
                g
            })
            .collect();
        out.sort();
        out
    }

    /// The partition the assigner produces, in the same shape as the oracle.
    fn partition_from_ids(umis: &[Umi], ids: &[MoleculeId]) -> Vec<Vec<Umi>> {
        let mut groups: std::collections::HashMap<String, Vec<Umi>> =
            std::collections::HashMap::new();
        let mut already_counted = std::collections::HashSet::new();
        for (umi, id) in umis.iter().zip(ids) {
            if already_counted.insert(umi.as_str()) {
                groups.entry(format!("{id:?}")).or_default().push(umi.clone());
            }
        }
        let mut out: Vec<Vec<Umi>> = groups
            .into_values()
            .map(|mut g| {
                g.sort();
                g
            })
            .collect();
        out.sort();
        out
    }

    /// A xorshift64 generator seeded with `seed | 1` (xorshift never leaves zero), for
    /// deterministic test pools.
    fn xorshift(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed | 1;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        }
    }

    /// Deterministic UMIs with a controllable number of distinct sequences, so a
    /// test can land in a chosen regime.
    fn umis_with_distinct(target_distinct: usize, umi_len: usize, seed: u64) -> Vec<Umi> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut next = xorshift(seed);
        let mut out: Vec<Umi> = Vec::new();
        let mut generated = std::collections::HashSet::new();
        while generated.len() < target_distinct {
            let umi: String =
                (0..umi_len).map(|_| bases[(next() % 4) as usize] as char).collect::<String>();
            if generated.insert(umi.clone()) {
                // Two copies each, so dedup and copy handling are exercised.
                out.push(umi.clone());
                out.push(umi);
            }
        }
        out
    }

    /// Every internal regime must agree with the fgbio baseline oracle
    /// (`brute_force_components`, which reproduces fgbio's
    /// `SimpleErrorUmiAssigner` partition definition).
    ///
    /// The counts straddle both internal boundaries: `MERGE_DEFER_POINT` (64,
    /// where merging pauses) and `EDIT_INDEX_THRESHOLD` (200, where the index is
    /// chosen). 63/64/65 pin the pause boundary, 199/200/201 the decision
    /// boundary, and the two together pin the resume path in between -- the one
    /// that must reproduce work it deliberately postponed.
    ///
    /// Both edit distances are swept because they take different paths: the index gates
    /// on `indexes_at_edit_distance`, so one mismatch reaches the index above the
    /// threshold while two never does. Every [`NeighbourHash`] policy is swept too:
    /// `Always` takes neighbour-hash past the defer point, `Auto` above its cost gate, and
    /// `Never` is the index-or-merge behaviour from before neighbour-hash (at two
    /// mismatches, the pure set-merge). Unlike the index/scan parity test, this one is
    /// non-vacuous either way -- the oracle is independent of every path.
    #[rstest]
    #[case::below_defer_point(10)]
    #[case::just_below_defer(63)]
    #[case::at_defer_point(64)]
    #[case::just_above_defer(65)]
    #[case::between_defer_and_index(120)]
    #[case::just_below_index(199)]
    #[case::at_index_threshold(200)]
    #[case::just_above_index(201)]
    #[case::well_above_index(600)]
    fn test_edit_matches_brute_force_across_regimes(
        #[case] target_distinct: usize,
        #[values(1, 2)] edits: u32,
        #[values(NeighbourHash::Auto, NeighbourHash::Always, NeighbourHash::Never)]
        policy: NeighbourHash,
    ) {
        let umis = umis_with_distinct(target_distinct, 8, 0x51ED ^ target_distinct as u64);
        let ids = SimpleErrorUmiAssigner::new(edits)
            .with_neighbour_hash(policy)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(
            partition_from_ids(&umis, &ids),
            brute_force_components(&umis, edits),
            "regime mismatch at {target_distinct} distinct, edits={edits}, {policy:?}"
        );
    }

    /// A rebuilt group (neighbour-hash or the index, past `MERGE_DEFER_POINT`) numbers its
    /// components by index into the distinct UMIs; the ids, and the order they are handed out
    /// in, must equal the string-keyed set-merge's, including the ids minted afterwards for
    /// invalid UMIs. The reference never defers: `IndexThreshold::Never` with
    /// `NeighbourHash::Never` merges every UMI (at one mismatch it pauses and resumes).
    #[rstest]
    #[case::neighbour_hash_k1(1, IndexThreshold::Never, NeighbourHash::Always, false, (1, 0))]
    #[case::neighbour_hash_k2(2, IndexThreshold::Never, NeighbourHash::Always, false, (1, 0))]
    #[case::index_k1(1, IndexThreshold::Always, NeighbourHash::Never, false, (0, 1))]
    #[case::neighbour_hash_k2_invalid_mixed_case(
        2,
        IndexThreshold::Never,
        NeighbourHash::Always,
        true,
        (1, 0)
    )]
    #[case::index_k1_invalid_mixed_case(
        1,
        IndexThreshold::Always,
        NeighbourHash::Never,
        true,
        (0, 1)
    )]
    fn test_edit_rebuilt_ids_match_merge_path(
        #[case] edits: u32,
        #[case] index_threshold: IndexThreshold,
        #[case] policy: NeighbourHash,
        #[case] invalid_and_mixed_case: bool,
        #[case] expected_probes: (usize, usize),
    ) {
        let mut umis = umis_with_distinct(MERGE_DEFER_POINT * 5, 8, 0x1D5 ^ u64::from(edits));
        if invalid_and_mixed_case {
            // Lower-case every third UMI (its upper-case copy stays), then make every seventh
            // non-encodable, in either case, so invalid strings collapse case-insensitively.
            for umi in umis.iter_mut().step_by(3) {
                umi.make_ascii_lowercase();
            }
            for (i, umi) in umis.iter_mut().enumerate().step_by(7) {
                umi.replace_range(0..1, if i % 2 == 0 { "N" } else { "n" });
            }
        }

        let reference =
            SimpleErrorUmiAssigner::new_with_index_threshold(edits, IndexThreshold::Never)
                .with_neighbour_hash(NeighbourHash::Never)
                .assign(&umis)
                .expect("assign should succeed");

        neighbour_hash_probe::take();
        index_probe::take();
        let rebuilt = SimpleErrorUmiAssigner::new_with_index_threshold(edits, index_threshold)
            .with_neighbour_hash(policy)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(
            (neighbour_hash_probe::take(), index_probe::take()),
            expected_probes,
            "the case must reach its rebuild path"
        );
        assert_eq!(rebuilt, reference);
    }

    /// The neighbour-hash gate written out for the parity tests' expected probe counts,
    /// with literal constants, independently of [`NeighbourHash::chooses`]:
    ///
    /// - k=1: the index would run (`index_in_use`) and `N * 4^(L/2) < 16 * U`;
    /// - k>=2: the cost term, `N * den < num * U` for `Edit { num, den }` or `5 * N * U < P`
    ///   for `ScanPairs(P)`, and the density guard `N^2 < 3 * p` and
    ///   `N^2 * (p + 32 * U) < 3 * p^2` (`p = 4^L`, written unshifted here),
    ///
    /// where `N = neighbour_count(len, k)` and `U = distinct`. Only for the small `len` the
    /// parity pools use, so nothing here overflows.
    fn parity_gate_expects_nh(
        len: usize,
        k: u32,
        distinct: usize,
        index_in_use: bool,
        multi_mismatch_cost: MultiMismatchCost,
    ) -> bool {
        let n = u128::from(neighbour_count(len, k));
        let u = distinct as u128;
        let p = 4_u128.pow(u32::try_from(len).expect("small len"));
        if k == 1 {
            let half = 4_u128.pow(u32::try_from(len / 2).expect("small len"));
            index_in_use && n * half < 16 * u
        } else {
            let cost_term = match multi_mismatch_cost {
                MultiMismatchCost::Edit { num, den } => n * den < num * u,
                MultiMismatchCost::ScanPairs(pairs) => 5 * n * u < pairs,
            };
            cost_term && n * n < 3 * p && n * n * (p + 32 * u) < 3 * p * p
        }
    }

    /// How [`test_edit_neighbour_hash_matches_existing_paths`] builds its pool.
    #[derive(Clone, Copy, Debug)]
    enum NeighbourHashPool {
        /// `umis_with_distinct(distinct, len, ..)`: exactly `distinct` plain UMIs.
        Plain,
        /// `dashed_pool(distinct, &[len], ..)`: 8 bases with a dash at `len`, one layout.
        Dashed,
        /// Half `dashed_pool` with a dash at `len`, half at `len - 1`: two layouts.
        MixedLayout,
        /// Plain, with every third UMI lower-cased and an upper-case copy of each of those.
        MixedCase,
        /// Plain, with every tenth UMI given an `N` (non-encodable).
        InvalidMixed,
    }

    fn neighbour_hash_pool(
        pool: NeighbourHashPool,
        len: usize,
        distinct: usize,
        seed: u64,
    ) -> Vec<Umi> {
        match pool {
            NeighbourHashPool::Plain => umis_with_distinct(distinct, len, seed),
            NeighbourHashPool::Dashed => dashed_pool(distinct, &[len], seed),
            NeighbourHashPool::MixedLayout => dashed_pool(distinct / 2, &[len], seed)
                .into_iter()
                .chain(dashed_pool(distinct / 2, &[len - 1], seed ^ 0xFF))
                .collect(),
            NeighbourHashPool::MixedCase => {
                let mut umis = umis_with_distinct(distinct, len, seed);
                let mut copies = Vec::new();
                for umi in umis.iter_mut().step_by(3) {
                    copies.push(umi.clone());
                    umi.make_ascii_lowercase();
                }
                umis.extend(copies);
                umis
            }
            NeighbourHashPool::InvalidMixed => {
                let mut umis = umis_with_distinct(distinct, len, seed);
                for umi in umis.iter_mut().step_by(10) {
                    umi.replace_range(0..1, "N");
                }
                umis
            }
        }
    }

    /// The distinct encodable UMIs of `umis`, upper-cased, bucketed by dash layout (the
    /// dash positions): the pools the assigners group separately.
    fn layout_buckets(umis: &[Umi]) -> HashMap<Vec<usize>, HashSet<String>> {
        let mut per_layout: HashMap<Vec<usize>, HashSet<String>> = HashMap::new();
        for umi in umis.iter().map(|umi| umi.to_uppercase()) {
            if encode_single_umi(&umi).is_some() {
                let dashes = umi.match_indices('-').map(|(at, _)| at).collect();
                per_layout.entry(dashes).or_default().insert(umi);
            }
        }
        per_layout
    }

    /// The partition `ids` gives the encodable UMIs, compared case-insensitively: the
    /// shape of [`brute_force_components`] over the same UMIs.
    fn encodable_partition(umis: &[Umi], ids: &[MoleculeId]) -> (Vec<Umi>, Vec<Vec<Umi>>) {
        let (valid, valid_ids): (Vec<Umi>, Vec<MoleculeId>) = umis
            .iter()
            .map(|umi| umi.to_uppercase())
            .zip(ids.iter().copied())
            .filter(|(umi, _)| encode_single_umi(umi).is_some())
            .unzip();
        let partition = partition_from_ids(&valid, &valid_ids);
        (valid, partition)
    }

    /// Neighbour-hash and the existing paths give identical ids (not just partitions), and
    /// both give fgbio's partition (the independent `brute_force_components` oracle).
    ///
    /// `neighbour_hash_probe` tells a neighbour-hash discovery from the index or the merge,
    /// which yield the same ids: under `Always` it must fire whenever merging was deferred
    /// (more than [`MERGE_DEFER_POINT`] distinct UMIs, per layout), and never otherwise or
    /// under `Never`. Under `Auto` it must fire for exactly the deferred buckets that pass
    /// the cost gate, and the ids must still equal `Never`'s.
    #[rstest]
    // 300 distinct L8 k=1: the index runs (300 >= 200) but the cost term does not pass
    // (6,144 >= 16 * 300 = 4,800), so `Auto` keeps the index.
    #[case::l8_k1(8, 1, 300, NeighbourHashPool::Plain)]
    #[case::l12_k1(12, 1, 300, NeighbourHashPool::Plain)]
    #[case::l8_k2(8, 2, 300, NeighbourHashPool::Plain)]
    #[case::l12_k3(12, 3, 120, NeighbourHashPool::Plain)]
    #[case::defer_boundary_64(8, 1, 64, NeighbourHashPool::Plain)]
    #[case::defer_boundary_65(8, 1, 65, NeighbourHashPool::Plain)]
    // Pool from `dashed_pool(300, &[4], seed)`: 597 distinct of 8 bases, one layout
    // (6,144 < 16 * 597 = 9,552, so `Auto` takes neighbour-hash).
    #[case::dashed(4, 1, 300, NeighbourHashPool::Dashed)]
    // 408 distinct 9-character UMIs of 8 bases, past edit's index floor (200): between the
    // gate on the base count (24 * 4^4 = 6,144 < 16 * U from U = 385) and the gate on the
    // string length (27 * 4^4 = 6,912 < 16 * U from U = 433), so `Auto` takes neighbour-hash
    // only if the gate counts bases.
    #[case::dashed_near_gate(4, 1, 204, NeighbourHashPool::Dashed)]
    // Half dashed at 4, half at 3: `assign_per_layout` splits (994 and 995 distinct, both
    // past 385).
    #[case::mixed_layout(4, 1, 1000, NeighbourHashPool::MixedLayout)]
    // Every third UMI lower-cased, plus exact case-duplicates (500 distinct, past 385).
    #[case::mixed_case(8, 1, 500, NeighbourHashPool::MixedCase)]
    // Every tenth UMI with an N (500 distinct encodable, past 385).
    #[case::invalid_mixed(8, 1, 500, NeighbourHashPool::InvalidMixed)]
    // Large enough that `Auto` takes neighbour-hash at two mismatches (2 * 276 < 1,500, and
    // within the L8 k=2 guard, U <= 3,237).
    #[case::l8_k2_above_gate(8, 2, 1500, NeighbourHashPool::Plain)]
    // Past the k=2 cost term (2 * 276 < 3,500) but past the L8 k=2 guard edge (3,237): the
    // edge term of the density guard keeps `Auto` on the set-merge.
    #[case::l8_k2_past_guard(8, 2, 3500, NeighbourHashPool::Plain)]
    // Past the k>=3 cost term (1,788 < 3,700) but dense (1,788^2 >= 3 * 4^8): the
    // density guard keeps `Auto` on the set-merge.
    #[case::l8_k3_dense(8, 3, 3700, NeighbourHashPool::Plain)]
    fn test_edit_neighbour_hash_matches_existing_paths(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] pool: NeighbourHashPool,
    ) {
        let umis = neighbour_hash_pool(pool, len, distinct, 0x4E48 ^ distinct as u64);

        // Distinct encodable UMIs in the smallest dash-layout bucket: merging defers, and so
        // neighbour-hash can fire, only once a bucket exceeds `MERGE_DEFER_POINT`.
        let per_layout = layout_buckets(&umis);
        let smallest = per_layout.values().map(HashSet::len).min().expect("valid UMIs");
        let buckets = per_layout.len();
        // Buckets where `Auto` reaches its decision and the cost gate admits neighbour-hash,
        // computed here from the gate's formula rather than through `uses_neighbour_hash`, so
        // a bug in that predicate cannot pass both the assigner and this expectation. Edit's
        // index runs at one mismatch from `EDIT_INDEX_THRESHOLD` (200) distinct UMIs.
        let auto_buckets = per_layout
            .values()
            .filter(|bucket| {
                let bases = bucket
                    .iter()
                    .next()
                    .and_then(|umi| encode_single_umi(umi))
                    .expect("bucket holds encodable UMIs")
                    .len();
                let index_in_use = k == 1 && bucket.len() >= 200;
                bucket.len() > MERGE_DEFER_POINT
                    && parity_gate_expects_nh(
                        bases,
                        k,
                        bucket.len(),
                        index_in_use,
                        if k == 2 {
                            MultiMismatchCost::Edit { num: 1, den: 2 }
                        } else {
                            MultiMismatchCost::Edit { num: 1, den: 1 }
                        },
                    )
            })
            .count();

        neighbour_hash_probe::take();
        let hashed = SimpleErrorUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Always)
            .assign(&umis)
            .expect("assign should succeed");
        let probes = neighbour_hash_probe::take();
        if smallest > MERGE_DEFER_POINT {
            assert_eq!(probes, buckets, "Always must take neighbour-hash once deferred");
        } else {
            assert_eq!(probes, 0, "no deferral, so no neighbour-hash");
        }

        let existing = SimpleErrorUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), 0, "Never must not take neighbour-hash");

        let auto = SimpleErrorUmiAssigner::new(k)
            .with_neighbour_hash(NeighbourHash::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), auto_buckets, "Auto must follow its cost gate");

        assert_eq!(hashed, existing, "neighbour-hash must not change molecule ids");
        assert_eq!(auto, existing, "Auto must not change molecule ids");
        let (valid, partition) = encodable_partition(&umis, &hashed);
        assert_eq!(partition, brute_force_components(&valid, k));
    }

    /// The edit strategy's neighbour-hash gate under `Auto`. Every expectation is hand
    /// computed from `N = neighbour_count(L, k)` (L6 k1: 18, L8 k1: 24, L12 k1: 36, L6 k2: 153,
    /// L7 k2: 210, L8 k2: 276, L12 k2: 630, L32 k2: 4,560, L8 k3: 1,788, L10 k3: 3,675, L12 k3:
    /// 6,570, L12 k4: 46,665) and `p = 4^L`, not through the gate:
    ///
    /// - k=1: `uses_index(U)` and `N * 4^(L/2) < 8 * 2 * U`.
    /// - k>=2: `2 * N < U` at k=2, `N < U` at k>=3, and the density guard
    ///   `N^2 * (p + 32 * U) < 3 * p^2` (which needs `N^2 < 3 * p`).
    #[rstest]
    // k=1, index threshold lowered to 100 so only the cost term decides:
    // 24 * 4^4 = 6,144 < 16 * U  <=>  U > 384 (16 * 384 = 6,144; 16 * 385 = 6,160).
    #[case::l8_k1_cost_at_boundary(8, 1, 100, 384, false)]
    #[case::l8_k1_cost_above_boundary(8, 1, 100, 385, true)]
    // At edit's floor (200) the L8 cost term is what binds, not the floor: 6,144 >= 3,200.
    #[case::l8_k1_at_edit_floor(8, 1, 200, 200, false)]
    // 18 * 4^3 = 1,152 < 16 * U  <=>  U > 72, so for L6 only the index floor (200) decides.
    #[case::l6_k1_below_index(6, 1, 200, 199, false)]
    #[case::l6_k1_at_index(6, 1, 200, 200, true)]
    // 36 * 4^6 = 147,456 < 16 * U  <=>  U > 9,216 (16 * 9,216 = 147,456; 16 * 9,217 = 147,472).
    #[case::l12_k1_at_boundary(12, 1, 200, 9_216, false)]
    #[case::l12_k1_above_boundary(12, 1, 200, 9_217, true)]
    // A higher numeric threshold keeps the index (and so NH) off: 9,217 < 10,000.
    #[case::l12_k1_below_raised_threshold(12, 1, 10_000, 9_217, false)]
    // k=2, L12: 2 * 630 = 1,260 < U  <=>  U > 1,260. Guard at 1,261: N^2 = 396,900 < 3p =
    // 50,331,648, and 32 * 1,261 * 396,900 = 16,015,708,800 >> 24 = 954 < 3p - N^2 =
    // 49,934,748.
    #[case::l12_k2_at_boundary(12, 2, 200, 1_260, false)]
    #[case::l12_k2_above_boundary(12, 2, 200, 1_261, true)]
    // k>=2 never needs the index: below the index threshold it still decides on cost.
    #[case::l12_k2_ignores_index_threshold(12, 2, 1_000_000, 1_261, true)]
    // Guard edge, L12 k=2: 32 * U * 396,900 < 49,934,748 * 4^12 = 837,766,053,101,568
    // <=> U <= 65,961,675 (32 * 65,961,675 * 396,900 = 837,766,041,840,000; at 65,961,676
    // it is 837,766,054,540,800). Effectively unbounded.
    #[case::l12_k2_guard_at_edge(12, 2, 200, 65_961_675, true)]
    #[case::l12_k2_guard_past_edge(12, 2, 200, 65_961_676, false)]
    // k=3, L12: 6,570 < U  <=>  U > 6,570. Guard: 43,164,900 < 50,331,648.
    #[case::l12_k3_at_boundary(12, 3, 200, 6_570, false)]
    #[case::l12_k3_above_boundary(12, 3, 200, 6_571, true)]
    // Guard edge, L12 k=3: 32 * U * 43,164,900 < (50,331,648 - 43,164,900) * 4^12 =
    // 7,166,748 * 16,777,216 = 120,238,079,213,568 <=> U <= 87,048 (32 * 87,048 * 43,164,900
    // = 120,237,382,886,400; at 87,049 it is 120,238,764,163,200).
    #[case::l12_k3_guard_at_edge(12, 3, 200, 87_048, true)]
    #[case::l12_k3_guard_past_edge(12, 3, 200, 87_049, false)]
    // k=2, L8: 2 * 276 = 552 < U  <=>  U > 552.
    #[case::l8_k2_at_boundary(8, 2, 200, 552, false)]
    #[case::l8_k2_above_boundary(8, 2, 200, 553, true)]
    // Guard edge, L8 k=2: N^2 = 76,176 < 196,608; 32 * U * 76,176 < (196,608 - 76,176) * 4^8
    // = 120,432 * 65,536 = 7,892,631,552 <=> U <= 3,237 (32 * 3,237 * 76,176 =
    // 7,890,614,784; at 3,238 it is 7,893,052,416).
    #[case::l8_k2_guard_at_edge(8, 2, 200, 3_237, true)]
    #[case::l8_k2_guard_past_edge(8, 2, 200, 3_238, false)]
    // Never: N^2 >= 3 * 4^L. L8 k3: 1,788^2 = 3,196,944 >= 196,608 (cost passes from
    // U = 1,789). L10 k3: 3,675^2 = 13,505,625 >= 3,145,728. L6 k2: 153^2 = 23,409 >= 12,288.
    // L12 k4: 46,665^2 = 2,177,622,225 >= 50,331,648.
    #[case::l8_k3_dense_just_past_cost(8, 3, 200, 1_789, false)]
    #[case::l8_k3_dense_large(8, 3, 200, 1_000_000, false)]
    #[case::l10_k3_dense(10, 3, 200, 1_000_000, false)]
    #[case::l6_k2_dense(6, 2, 200, 1_000_000, false)]
    #[case::l12_k4_dense(12, 4, 200, 100_000_000, false)]
    // Never, L7 k2: 210^2 = 44,100 < 3 * 4^7 = 49,152, but the guard needs 32 * U * 44,100 <
    // 5,052 * 16,384 = 82,771,968, i.e. U <= 58, while the cost needs U > 420.
    #[case::l7_k2_guard_below_cost(7, 2, 200, 421, false)]
    #[case::l7_k2_cost_below_guard(7, 2, 200, 58, false)]
    // L32 k2: 3 * 4^64 would overflow u128; the shifted guard does not. 2 * 4,560 < 10^6, and
    // 32 * 10^6 * 4,560^2 >> 64 = 0 < 3 * 4^32 - 4,560^2.
    #[case::l32_k2_no_overflow(32, 2, 200, 1_000_000, true)]
    // Saturation: `neighbour_count(1000, 1000)` saturates at `u64::MAX`, and 4^(1000/2)
    // overflows even `u128`; neither may read as cheap.
    #[case::saturated_count(1_000, 1_000, 200, usize::MAX, false)]
    #[case::overflowing_power(1_000, 1, 0, usize::MAX, false)]
    fn test_edit_uses_neighbour_hash_gate(
        #[case] len: usize,
        #[case] k: u32,
        #[case] index_threshold: usize,
        #[case] distinct: usize,
        #[case] expected: bool,
    ) {
        let assigner = |policy| {
            SimpleErrorUmiAssigner::new_with_index_threshold(
                k,
                IndexThreshold::MinUmis(index_threshold),
            )
            .with_neighbour_hash(policy)
        };
        assert_eq!(assigner(NeighbourHash::Auto).uses_neighbour_hash(distinct, len), expected);
        assert!(assigner(NeighbourHash::Always).uses_neighbour_hash(distinct, len), "Always");
        assert!(!assigner(NeighbourHash::Never).uses_neighbour_hash(distinct, len), "Never");
    }

    /// At one mismatch, a position the sequential k=1 cost term leaves on the N-gram index
    /// takes neighbour-hash once its discovery would run on the pool: `U * 3L >= 2^18`
    /// (`PAR_MIN_PROBES`) with a pool of two or more threads, under `Auto` only. The 24-base
    /// cases need 3,641 distinct UMIs for the pool (72 neighbours each); the sequential term
    /// alone would not pick neighbour-hash there below 75,497,473. The k=1 override reaches
    /// none of a one-thread pool, a detached pool, `Never`, or a size below the index threshold
    /// (k>=2 has its own, `test_edit_pooled_multi_prefers_neighbour_hash`).
    #[rstest]
    #[case::l24_large_pooled(24, 1, 1_454_142, Some(8), NeighbourHash::Auto, true)]
    #[case::l24_at_pool_floor(24, 1, 3_641, Some(8), NeighbourHash::Auto, true)]
    #[case::l24_below_pool_floor(24, 1, 3_640, Some(8), NeighbourHash::Auto, false)]
    #[case::l24_one_thread_pool(24, 1, 1_454_142, Some(1), NeighbourHash::Auto, false)]
    #[case::l24_no_pool(24, 1, 1_454_142, None, NeighbourHash::Auto, false)]
    #[case::l24_never(24, 1, 1_454_142, Some(8), NeighbourHash::Never, false)]
    #[case::l16_pooled(16, 1, 5_462, Some(8), NeighbourHash::Auto, true)]
    #[case::l16_below_pool_floor(16, 1, 5_461, Some(8), NeighbourHash::Auto, false)]
    fn test_pooled_k1_prefers_neighbour_hash(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] threads: Option<usize>,
        #[case] policy: NeighbourHash,
        #[case] expected: bool,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
    ) {
        let pool = threads.map(AssignerPool::new);
        let got = pooled_k1_uses_neighbour_hash(strategy, k, None, policy, pool, distinct, len);
        assert_eq!(got, expected);
    }

    /// An explicit `--index-threshold always` asks for the N-gram index, so the pooled k=1
    /// override leaves it there even at sizes and pools where a numeric threshold routes to
    /// neighbour-hash (the `true` rows of [`test_pooled_k1_prefers_neighbour_hash`]).
    #[rstest]
    #[case::l24_large_pooled(24, 1_454_142, IndexThreshold::MinUmis(100), true)]
    #[case::l24_large_always(24, 1_454_142, IndexThreshold::Always, false)]
    #[case::l24_at_pool_floor_always(24, 3_641, IndexThreshold::Always, false)]
    #[case::l16_pooled_always(16, 5_462, IndexThreshold::Always, false)]
    fn test_pooled_k1_override_keeps_explicit_index(
        #[case] len: usize,
        #[case] distinct: usize,
        #[case] index_threshold: IndexThreshold,
        #[case] expected: bool,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
    ) {
        let pool = Some(AssignerPool::new(8));
        let got = pooled_k1_uses_neighbour_hash(
            strategy,
            1,
            Some(index_threshold),
            NeighbourHash::Auto,
            pool,
            distinct,
            len,
        );
        assert_eq!(got, expected);
    }

    /// Actual assignment honors an explicit index request even at the pooled-only k=1 floor.
    /// Every distinct UMI differs in at least three bases, so its two copies have a literal
    /// singleton-component ID in lexical order regardless of which discovery path runs.
    #[rstest]
    #[case::explicit_index(IndexThreshold::Always, (1, 0, 0, false))]
    #[case::numeric_control(IndexThreshold::MinUmis(100), (0, 1, 1, true))]
    fn test_pooled_k1_assign_keeps_explicit_index(
        #[case] threshold: IndexThreshold,
        #[case] expected: (usize, usize, usize, bool),
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
    ) {
        let umis: Vec<Umi> = (0..3_641)
            .flat_map(|i| {
                let bases: String = (0..6)
                    .rev()
                    .flat_map(|digit| {
                        std::iter::repeat_n(['A', 'C', 'G', 'T'][(i >> (2 * digit)) & 3], 3)
                    })
                    .chain("AAAAAA".chars())
                    .collect();
                [bases.clone(), bases]
            })
            .collect();
        let pool = AssignerPool::new(2);
        let assigner: Box<dyn UmiAssigner> = match strategy {
            super::Strategy::Edit => Box::new(
                SimpleErrorUmiAssigner::new_with_index_threshold(1, threshold)
                    .with_pool(Some(pool.clone())),
            ),
            super::Strategy::Adjacency => {
                Box::new(AdjacencyUmiAssigner::new(1, threshold).with_pool(Some(pool.clone())))
            }
            _ => unreachable!("edit and adjacency only"),
        };
        index_probe::take();
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = assigner.assign(&umis).expect("assignment should succeed");
        assert_eq!(
            (
                index_probe::take(),
                neighbour_hash_probe::take(),
                parallel_probe::take(),
                pool.is_built()
            ),
            expected,
            "(N-gram builds, neighbour-hash runs, pooled runs, pool built)"
        );
        let expected_ids: Vec<_> =
            (0..3_641).flat_map(|i| [MoleculeId::Single(i), MoleculeId::Single(i)]).collect();
        assert_eq!(ids, expected_ids, "both copies of each isolated UMI share its exact ID");
    }

    /// Whether the edit or adjacency assigner built with these settings picks neighbour-hash.
    /// `None` keeps each strategy's default index threshold.
    fn pooled_k1_uses_neighbour_hash(
        strategy: crate::assigner::Strategy,
        k: u32,
        index_threshold: Option<IndexThreshold>,
        policy: NeighbourHash,
        pool: Option<AssignerPool>,
        distinct: usize,
        len: usize,
    ) -> bool {
        match strategy {
            crate::assigner::Strategy::Edit => SimpleErrorUmiAssigner::new_with_index_threshold(
                k,
                index_threshold.unwrap_or(EDIT_INDEX_THRESHOLD.into()),
            )
            .with_neighbour_hash(policy)
            .with_pool(pool)
            .uses_neighbour_hash(distinct, len),
            crate::assigner::Strategy::Adjacency => AdjacencyUmiAssigner::new(
                k,
                index_threshold.unwrap_or(DEFAULT_INDEX_THRESHOLD.into()),
            )
            .with_neighbour_hash(policy)
            .with_pool(pool)
            .uses_neighbour_hash(distinct, len, 0, || true),
            crate::assigner::Strategy::Identity | crate::assigner::Strategy::Paired => {
                unreachable!("edit and adjacency")
            }
        }
    }

    /// At two or more mismatches, a position the sequential gate keeps on the set-merge takes
    /// neighbour-hash once its discovery runs on a pool of `T` threads and the gate's terms hold
    /// with neighbour-hash's side divided by `min(T, C, 16) / 2` ([`NhSpeedup::pooled`]),
    /// where `C` is the number of UMIs per discovery chunk, and
    /// `U * N >= 2^18` ([`PAR_MIN_PROBES`]). Every boundary is hand computed (`N`: L8 k2 276,
    /// L12 k2 630, L8 k3 1,788, L10 k3 3,675; `p = 4^L`); the sequential gate alone picks
    /// neighbour-hash at none of these sizes except `l12_k2_sequential_gate` and
    /// `l30_k4_preserves_sequential_gate`.
    #[rstest]
    // L12 k2 cost, T=4 (speedup 2): 2 * 630 * 2 < 4 * U <=> U > 630. Probes 630 * 630 =
    // 396,900 >= 2^18. Sequential needs U > 1,260.
    #[case::l12_k2_t4_at_cost(12, 2, 630, Some(4), NeighbourHash::Auto, false)]
    #[case::l12_k2_t4_above_cost(12, 2, 631, Some(4), NeighbourHash::Auto, true)]
    // L12 k2, T=8 (speedup 4): the cost holds from U > 315, so the probe floor binds:
    // 416 * 630 = 262,080 < 2^18 = 262,144 <= 417 * 630 = 262,710.
    #[case::l12_k2_t8_below_pool_floor(12, 2, 416, Some(8), NeighbourHash::Auto, false)]
    #[case::l12_k2_t8_at_pool_floor(12, 2, 417, Some(8), NeighbourHash::Auto, true)]
    // T=3 (speedup 3/2, exact): 2 * 630 * 2 < 3 * U <=> U > 840; an integer T / 2 would
    // round it to 1, the sequential gate.
    #[case::l12_k2_t3_at_cost(12, 2, 840, Some(3), NeighbourHash::Auto, false)]
    #[case::l12_k2_t3_above_cost(12, 2, 841, Some(3), NeighbourHash::Auto, true)]
    // A two-thread pool's speedup is 1: the sequential gate's answer (U > 1,260).
    #[case::l12_k2_t2_is_sequential(12, 2, 1_000, Some(2), NeighbourHash::Auto, false)]
    #[case::l12_k2_sequential_gate(12, 2, 1_261, Some(2), NeighbourHash::Auto, true)]
    #[case::l12_k2_one_thread_pool(12, 2, 1_000, Some(1), NeighbourHash::Auto, false)]
    #[case::l12_k2_no_pool(12, 2, 1_000, None, NeighbourHash::Auto, false)]
    #[case::l12_k2_never(12, 2, 1_000, Some(8), NeighbourHash::Never, false)]
    // L8 k2 guard edge at T=8 (speedup 4): 76,176 * (65,536 + 32 * U) < 4 * 3 * 65,536^2
    // holds through U = 19,095 (sequential: 3,237).
    #[case::l8_k2_t8_guard_at_edge(8, 2, 19_095, Some(8), NeighbourHash::Auto, true)]
    #[case::l8_k2_t8_guard_past_edge(8, 2, 19_096, Some(8), NeighbourHash::Auto, false)]
    // T=16 (speedup 8): through U = 40,238; a 32-thread pool is modelled as 16.
    #[case::l8_k2_t16_guard_at_edge(8, 2, 40_238, Some(16), NeighbourHash::Auto, true)]
    #[case::l8_k2_t16_guard_past_edge(8, 2, 40_239, Some(16), NeighbourHash::Auto, false)]
    #[case::l8_k2_t32_capped_at_16(8, 2, 40_239, Some(32), NeighbourHash::Auto, false)]
    // L10 k3: 3,675^2 = 13,505,625 >= 4 * 3 * 4^10 = 12,582,912, so never at T=8; at T=16
    // (8 * 3 * 4^10 = 25,165,824) the cost (U > 459) and guard (U <= 28,290) hold.
    #[case::l10_k3_t8_dense(10, 3, 3_609, Some(8), NeighbourHash::Auto, false)]
    #[case::l10_k3_t16(10, 3, 3_609, Some(16), NeighbourHash::Auto, true)]
    // L8 k3: 1,788^2 = 3,196,944 >= 8 * 3 * 4^8 = 1,572,864, so never, even at T=16 (the
    // 2-5x losing rows).
    #[case::l8_k3_t16_dense(8, 3, 3_493, Some(16), NeighbourHash::Auto, false)]
    // k4 neighbour counts at L24/25/29/30 are 917,910/1,089,525/2,026,230/2,333,430:
    // the 2^21-probe chunks contain 2/1/1/0 UMIs (zero is clamped to one). At U=750,000
    // the uncapped pooled cost passes, but width two credits only the sequential speed.
    #[case::l24_k4_two_umi_chunks(24, 4, 750_000, Some(8), NeighbourHash::Auto, false)]
    #[case::l25_k4_one_umi_chunks(25, 4, 750_000, Some(8), NeighbourHash::Auto, false)]
    #[case::l29_k4_one_umi_chunks(29, 4, 750_000, Some(8), NeighbourHash::Auto, false)]
    #[case::l30_k4_zero_chunk_clamped_to_one(30, 4, 750_000, Some(8), NeighbourHash::Auto, false)]
    #[case::l30_k4_preserves_sequential_gate(30, 4, 2_333_431, Some(8), NeighbourHash::Auto, true)]
    fn test_edit_pooled_multi_prefers_neighbour_hash(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] threads: Option<usize>,
        #[case] policy: NeighbourHash,
        #[case] expected: bool,
    ) {
        let assigner = SimpleErrorUmiAssigner::new(k)
            .with_neighbour_hash(policy)
            .with_pool(threads.map(AssignerPool::new));
        assert_eq!(assigner.uses_neighbour_hash(distinct, len), expected);
    }

    /// The pooled k>=2 override needs a pool that builds and a policy that routes to it: a
    /// failed build or [`ParallelDiscovery::Never`] leaves the sequential gate's answer (L12 k2,
    /// 1,000 distinct, which an 8-thread pool routes; see
    /// `test_edit_pooled_multi_prefers_neighbour_hash`).
    #[rstest]
    #[case::routes(AssignerPool::new(8), ParallelDiscovery::Auto, true)]
    #[case::failed_build(AssignerPool::failing(8), ParallelDiscovery::Auto, false)]
    #[case::never(AssignerPool::new(8), ParallelDiscovery::Never, false)]
    fn test_pooled_multi_needs_a_routing_pool(
        #[case] pool: AssignerPool,
        #[case] policy: ParallelDiscovery,
        #[case] expected: bool,
    ) {
        let edit = SimpleErrorUmiAssigner::new(2)
            .with_parallel_discovery(policy)
            .with_pool(Some(pool.clone()));
        assert_eq!(edit.uses_neighbour_hash(1_000, 12), expected, "edit");
        let adjacency = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_parallel_discovery(policy)
            .with_pool(Some(pool));
        assert_eq!(
            adjacency.uses_neighbour_hash(1_000, 12, 1_000_000, || true),
            expected,
            "adjacency"
        );
    }

    /// An explicit `--index-threshold always` or `never` states the method, so the pooled k>=2
    /// override steps aside for it as the sequential gate does (L12 k2, 1,000 distinct, T=8,
    /// which the numeric threshold sends to pooled neighbour-hash).
    #[rstest]
    #[case::min_umis(IndexThreshold::MinUmis(EDIT_INDEX_THRESHOLD), true)]
    #[case::always(IndexThreshold::Always, false)]
    #[case::never(IndexThreshold::Never, false)]
    fn test_pooled_multi_respects_explicit_index_threshold(
        #[case] threshold: IndexThreshold,
        #[case] expected: bool,
    ) {
        let edit = SimpleErrorUmiAssigner::new_with_index_threshold(2, threshold)
            .with_pool(AssignerPool::new(8));
        assert_eq!(edit.uses_neighbour_hash(1_000, 12), expected, "edit");
        let adjacency = AdjacencyUmiAssigner::new(2, threshold).with_pool(AssignerPool::new(8));
        assert_eq!(
            adjacency.uses_neighbour_hash(1_000, 12, 1_000_000, || true),
            expected,
            "adjacency"
        );
    }

    /// A multi-edit override cannot replace the serial scan until retention and a usable
    /// pool are both available. The 1,024 forms have 105 neighbours each (107,520 entries),
    /// and their 1,048,576 scan pairs pass only the eight-thread cost gate, not the serial one.
    #[rstest]
    #[case::over_cap(50_000, false, false, (false, 0, 0))]
    #[case::below_cap(200_000, false, false, (true, 1, 1))]
    #[case::pool_failure(200_000, true, false, (true, 0, 0))]
    #[case::busy_admission(200_000, false, true, (false, 0, 0))]
    fn test_adjacency_pooled_multi_override_checks_retention_first(
        #[case] cap: usize,
        #[case] failing: bool,
        #[case] busy: bool,
        #[case] expected: (bool, usize, usize),
    ) {
        let umis: Vec<Umi> = (0..1_024_usize)
            .flat_map(|i| {
                let digits: String =
                    (0..5).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
                std::iter::repeat_n(format!("{digits}{}", "A".repeat(7)), 2)
            })
            .collect();
        let pool = if failing { AssignerPool::failing(8) } else { AssignerPool::new(8) };
        let _held = busy.then(|| pool.try_retain_neighbours().unwrap());
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_retained_neighbour_cap(cap)
            .with_pool(pool.clone());
        parallel_probe::take();
        neighbour_hash_probe::take();
        index_build_probe::take();
        let ids = assigner.assign(&umis).unwrap();
        assert_eq!(
            (pool.is_built(), parallel_probe::take(), neighbour_hash_probe::take()),
            expected,
            "(pool attempted, pooled discovery, neighbour-hash)"
        );
        assert_eq!(index_build_probe::take(), 1, "reuse the prediction's index for discovery");
        assert!(ids.iter().all(|id| *id == MoleculeId::Single(0)));
    }

    /// The adjacency k>=2 pooled override: `5 * N * U * 2 < min(T, 16) * P`
    /// ([`ADJ_NH_PAIR_COST`], [`NhSpeedup::pooled`]), with `U * N >= 2^18`. L12 k2, 1,000
    /// distinct (630,000 probes): T=8 needs `P > 787,500`, T=4 `P > 1,575,000`, and the
    /// sequential gate `P > 3,150,000`.
    #[rstest]
    #[case::t8_at_cost(787_500, Some(8), false)]
    #[case::t8_above_cost(787_501, Some(8), true)]
    #[case::t4_at_cost(1_575_000, Some(4), false)]
    #[case::t4_above_cost(1_575_001, Some(4), true)]
    #[case::t2_is_sequential(3_150_000, Some(2), false)]
    #[case::sequential_gate(3_150_001, None, true)]
    #[case::no_pool(3_150_000, None, false)]
    fn test_adjacency_pooled_multi_prefers_neighbour_hash(
        #[case] pairs: u128,
        #[case] threads: Option<usize>,
        #[case] expected: bool,
    ) {
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_pool(threads.map(AssignerPool::new));
        assert_eq!(assigner.uses_neighbour_hash(1_000, 12, pairs, || true), expected);
    }

    /// At k4, L24/25/29/30 yield chunks of 2/1/1/0 UMIs (zero is clamped to one).
    /// With U=4,000,000 and P=U^2, every shape passes only the uncapped pooled cost, not the
    /// sequential one. Width two credits only sequential speed; narrower chunks cannot use
    /// multiple workers. All decline before retention. These metadata-only cases allocate no
    /// UMIs or neighbour lists.
    #[rstest]
    #[case::two_umi_chunks(24, (false, false))]
    #[case::one_umi_chunks_lower_boundary(25, (false, false))]
    #[case::one_umi_chunks_upper_boundary(29, (false, false))]
    #[case::zero_chunk_clamped_to_one(30, (false, false))]
    fn test_adjacency_pooled_multi_requires_parallel_chunks(
        #[case] len: usize,
        #[case] expected: (bool, bool),
    ) {
        let assigner =
            AdjacencyUmiAssigner::new(4, DEFAULT_INDEX_THRESHOLD).with_pool(AssignerPool::new(8));
        let mut checked_retention = false;
        let uses_neighbour_hash =
            assigner.uses_neighbour_hash(4_000_000, len, 16_000_000_000_000, || {
                checked_retention = true;
                true
            });
        assert_eq!((uses_neighbour_hash, checked_retention), expected);
    }

    /// Chunk width limits the workers credited by the pooled-only override. At k4, L22/L18
    /// have N=636,240/271,323 and width 3/7. Edit needs U > 2*N/W; adjacency with P=U^2
    /// needs U > 10*N/W, where W=min(threads, width, 16). These metadata-only boundaries catch
    /// both uncapped credit and rounding an odd worker count's speedup to an integer.
    #[rstest]
    #[case::edit_width3_at_cost(crate::assigner::Strategy::Edit, 22, 8, 424_160, false)]
    #[case::edit_width3_above_cost(crate::assigner::Strategy::Edit, 22, 8, 424_161, true)]
    #[case::adjacency_width3_at_cost(crate::assigner::Strategy::Adjacency, 22, 8, 2_120_800, false)]
    #[case::adjacency_width3_above_cost(
        crate::assigner::Strategy::Adjacency,
        22,
        8,
        2_120_801,
        true
    )]
    #[case::edit_width7_below_cost(crate::assigner::Strategy::Edit, 18, 8, 77_520, false)]
    #[case::edit_width7_above_cost(crate::assigner::Strategy::Edit, 18, 8, 77_521, true)]
    #[case::adjacency_width7_below_cost(
        crate::assigner::Strategy::Adjacency,
        18,
        8,
        387_604,
        false
    )]
    #[case::adjacency_width7_above_cost(crate::assigner::Strategy::Adjacency, 18, 8, 387_605, true)]
    #[case::edit_pool_narrower_at_cost(crate::assigner::Strategy::Edit, 18, 4, 135_661, false)]
    #[case::edit_pool_narrower_above_cost(crate::assigner::Strategy::Edit, 18, 4, 135_662, true)]
    #[case::adjacency_pool_narrower_below_cost(
        crate::assigner::Strategy::Adjacency,
        18,
        4,
        678_307,
        false
    )]
    #[case::adjacency_pool_narrower_above_cost(
        crate::assigner::Strategy::Adjacency,
        18,
        4,
        678_308,
        true
    )]
    fn test_pooled_multi_caps_speedup_at_chunk_width(
        #[case] strategy: crate::assigner::Strategy,
        #[case] len: usize,
        #[case] threads: usize,
        #[case] distinct: usize,
        #[case] expected: bool,
    ) {
        let pool = AssignerPool::new(threads);
        let mut checked_retention = false;
        let uses_neighbour_hash = match strategy {
            crate::assigner::Strategy::Edit => SimpleErrorUmiAssigner::new(4)
                .with_pool(pool.clone())
                .uses_neighbour_hash(distinct, len),
            crate::assigner::Strategy::Adjacency => {
                AdjacencyUmiAssigner::new(4, DEFAULT_INDEX_THRESHOLD)
                    .with_pool(pool.clone())
                    .uses_neighbour_hash(distinct, len, (distinct as u128).pow(2), || {
                        checked_retention = true;
                        true
                    })
            }
            crate::assigner::Strategy::Identity | crate::assigner::Strategy::Paired => {
                unreachable!("edit and adjacency")
            }
        };
        assert_eq!(uses_neighbour_hash, expected);
        assert_eq!(pool.is_built(), expected, "declined overrides must not build the pool");
        assert_eq!(
            checked_retention,
            expected && strategy == crate::assigner::Strategy::Adjacency,
            "declined overrides must not check retention"
        );
    }

    /// End to end on both sides of the pooled k>=2 boundary: under the default policies with a
    /// `T`-thread pool, the edit and adjacency assigners take pooled neighbour-hash exactly when
    /// [`DiscoveryRouting::pooled_multi_prefers_neighbour_hash`] says so (`neighbour_hash_probe`,
    /// `parallel_probe`), and the ids equal the sequential set-merge's or scan's either way.
    ///
    /// Edit, L12 k2, T=4: `U > 630` (see `test_edit_pooled_multi_prefers_neighbour_hash`).
    /// Adjacency, L12 k2: every UMI is seen twice, so each parent scans all `U` nodes and
    /// `P = U^2`; at T=4 `5 * 630 * U * 2 < 4 * U^2` <=> `U > 1,575` (sequential: `U > 3,150`).
    #[rstest]
    #[case::edit_at_boundary(crate::assigner::Strategy::Edit, 630, 4, false)]
    #[case::edit_above_boundary(crate::assigner::Strategy::Edit, 631, 4, true)]
    #[case::edit_t2_sequential(crate::assigner::Strategy::Edit, 631, 2, false)]
    #[case::adjacency_at_boundary(crate::assigner::Strategy::Adjacency, 1_575, 4, false)]
    #[case::adjacency_above_boundary(crate::assigner::Strategy::Adjacency, 1_576, 4, true)]
    #[case::adjacency_t2_sequential(crate::assigner::Strategy::Adjacency, 1_576, 2, false)]
    fn test_pooled_multi_routing_matches_sequential_ids(
        #[case] strategy: crate::assigner::Strategy,
        #[case] distinct: usize,
        #[case] threads: usize,
        #[case] pooled_nh: bool,
    ) {
        let umis = umis_with_distinct(distinct, 12, 0x9A2 ^ distinct as u64);
        let build = |nh: NeighbourHash, pool: Option<AssignerPool>| -> Box<dyn UmiAssigner> {
            match strategy {
                crate::assigner::Strategy::Edit => {
                    Box::new(SimpleErrorUmiAssigner::new(2).with_neighbour_hash(nh).with_pool(pool))
                }
                crate::assigner::Strategy::Adjacency => Box::new(
                    AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(nh)
                        .with_pool(pool),
                ),
                crate::assigner::Strategy::Identity | crate::assigner::Strategy::Paired => {
                    unreachable!("edit and adjacency")
                }
            }
        };
        let expected =
            build(NeighbourHash::Never, None).assign(&umis).expect("assign should succeed");
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = build(NeighbourHash::Auto, Some(AssignerPool::new(threads)))
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), usize::from(pooled_nh), "neighbour-hash runs");
        assert_eq!(parallel_probe::take(), usize::from(pooled_nh), "pooled discoveries");
        assert_eq!(ids, expected, "routing must not change molecule ids");
    }

    /// `Auto` is the default policy, and `Auto` declines a zero-length UMI and zero edits.
    /// `new` floors the index threshold at [`EDIT_INDEX_THRESHOLD`] (200), so at one mismatch
    /// on 6 bases (where the cost term already holds from 73: 18 * 4^3 = 1,152 < 16 * U)
    /// neighbour-hash starts at 200.
    #[rstest]
    #[case::default_is_auto(8, 1, 1_000_000, true)]
    #[case::default_floor_below(6, 1, 199, false)]
    #[case::default_floor_at(6, 1, 200, true)]
    #[case::zero_len(0, 1, 1_000_000, false)]
    #[case::zero_edits(8, 0, 1_000_000, false)]
    fn test_edit_neighbour_hash_auto_edge_cases(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] expected: bool,
    ) {
        assert_eq!(NeighbourHash::default(), NeighbourHash::Auto);
        assert_eq!(SimpleErrorUmiAssigner::new(k).uses_neighbour_hash(distinct, len), expected);
    }

    /// The CLI factory floors the shared `--index-threshold` (default 100) at
    /// [`EDIT_INDEX_THRESHOLD`] (200), so an edit assigner it builds takes neighbour-hash at one
    /// mismatch on 6 bases from 200 distinct UMIs, not from 73 where the cost term starts
    /// (18 * 4^3 = 1,152 < 16 * U).
    #[rstest]
    #[case::below_floor(199, 0)]
    #[case::at_floor(200, 1)]
    fn test_edit_factory_neighbour_hash_respects_index_floor(
        #[case] distinct: usize,
        #[case] expected_neighbour_hash: usize,
    ) {
        let umis = umis_with_distinct(distinct, 6, 0xF100 ^ distinct as u64);
        neighbour_hash_probe::take();
        super::Strategy::Edit
            .new_assigner_full(1, DEFAULT_INDEX_THRESHOLD)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_neighbour_hash);
    }

    /// Under [`NeighbourHash::Auto`], an explicit [`IndexThreshold::Always`] or
    /// [`IndexThreshold::Never`] turns neighbour-hash off: `Always` takes the index and
    /// `Never` the set-merge, on a pool whose cost gate admits neighbour-hash
    /// (500 >= 200 and 24 * 4^4 = 6,144 < 16 * 500 = 8,000), which a numeric threshold takes.
    /// The ids are the same either way.
    #[rstest]
    #[case::min_umis(IndexThreshold::MinUmis(EDIT_INDEX_THRESHOLD), 1, 0)]
    #[case::always(IndexThreshold::Always, 0, 1)]
    #[case::never(IndexThreshold::Never, 0, 0)]
    fn test_edit_explicit_index_threshold_disables_auto_neighbour_hash(
        #[case] threshold: IndexThreshold,
        #[case] expected_neighbour_hash: usize,
        #[case] expected_index: usize,
    ) {
        let umis = umis_with_distinct(500, 8, 0xD1);
        let expected = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        neighbour_hash_probe::take();
        index_probe::take();
        let ids = SimpleErrorUmiAssigner::new_with_index_threshold(1, threshold)
            .with_neighbour_hash(NeighbourHash::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_neighbour_hash, "neighbour-hash runs");
        assert_eq!(index_probe::take(), expected_index, "index builds");
        assert_eq!(ids, expected, "the path must not change molecule ids");
    }

    /// UMIs of 4 to 12 bases for the neighbour-hash parity proptests: every one of
    /// `min_centres` to 149 distinct centres once as-is, then up to `max_reads` reads drawn
    /// from the centres (so counts vary), some with one base changed (so there are neighbours
    /// to find), some lower-cased and some with an `N`.
    fn umi_pool(
        min_centres: usize,
        max_reads: usize,
    ) -> impl proptest::strategy::Strategy<Value = Vec<Umi>> {
        use proptest::collection::{hash_set, vec};
        use proptest::option;
        use proptest::prelude::any;
        use proptest::sample::Index;
        use proptest::strategy::Strategy as PropStrategy;

        (4usize..=12)
            .prop_flat_map(move |bases| {
                (
                    hash_set(vec(0usize..4, bases), min_centres..150)
                        .prop_map(|centres| centres.into_iter().collect::<Vec<_>>()),
                    vec(
                        (any::<Index>(), option::of((any::<Index>(), 0usize..4)), 0u8..20),
                        1..max_reads,
                    ),
                )
            })
            .prop_map(|(centres, reads)| {
                let exact = centres
                    .iter()
                    .map(|centre| centre.iter().map(|&base| char::from(b"ACGT"[base])).collect());
                let drawn = reads.into_iter().map(|(centre, edit, flavour)| {
                    let mut umi: Vec<u8> = centres[centre.index(centres.len())]
                        .iter()
                        .map(|&base| b"ACGT"[base])
                        .collect();
                    if let Some((at, base)) = edit {
                        let at = at.index(umi.len());
                        umi[at] = b"ACGT"[base];
                    }
                    match flavour {
                        0 => umi.make_ascii_lowercase(),
                        1 => umi[0] = b'N',
                        _ => {}
                    }
                    String::from_utf8(umi).expect("ASCII")
                });
                exact.chain(drawn).collect()
            })
    }

    mod edit_neighbour_hash_parity {
        use super::{
            MERGE_DEFER_POINT, NeighbourHash, SimpleErrorUmiAssigner, UmiAssigner,
            neighbour_hash_probe, umi_pool,
        };
        use proptest::prelude::{ProptestConfig, prop_assert, prop_assert_eq, proptest};

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            #[test]
            // Over `MERGE_DEFER_POINT` distinct centres, so merging always defers.
            fn prop_edit_neighbour_hash_ids_match(
                umis in umi_pool(MERGE_DEFER_POINT + 1, 400),
                k in 1u32..=3,
            ) {
                neighbour_hash_probe::take();
                let hashed = SimpleErrorUmiAssigner::new(k)
                    .with_neighbour_hash(NeighbourHash::Always)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Non-vacuous: the pool always defers, so `Always` takes neighbour-hash.
                prop_assert!(neighbour_hash_probe::take() >= 1, "neighbour-hash did not run");
                let existing = SimpleErrorUmiAssigner::new(k)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                prop_assert_eq!(&hashed, &existing, "k={} umis={:?}", k, umis);
            }
        }
    }

    /// `umis` plus a one-base neighbour of each distinct string (its first base changed,
    /// case kept), so every pool has within-one edges for the adjacency count gate to judge.
    fn with_one_base_neighbours(umis: &[Umi]) -> Vec<Umi> {
        let mut seen = HashSet::new();
        let mut out: Vec<Umi> = Vec::new();
        let mut neighbours: Vec<Umi> = Vec::new();
        for umi in umis {
            if !seen.insert(umi.as_str()) {
                continue;
            }
            out.push(umi.clone());
            let mut bytes = umi.clone().into_bytes();
            if let Some(at) = bytes.iter().position(|b| b"ACGTacgt".contains(b)) {
                let swapped = if bytes[at].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
                bytes[at] = if bytes[at].is_ascii_lowercase() {
                    swapped.to_ascii_lowercase()
                } else {
                    swapped
                };
                neighbours.push(String::from_utf8(bytes).expect("ASCII"));
            }
        }
        out.extend(neighbours);
        out
    }

    /// Each distinct string of `umis` repeated a geometric number of times (1 to 11, halving
    /// in frequency per step), so the adjacency count gate both admits and rejects edges.
    fn with_geometric_counts(umis: &[Umi], seed: u64) -> Vec<Umi> {
        let mut next = xorshift(seed);
        let mut first_seen = HashSet::new();
        let mut out = Vec::new();
        for umi in umis {
            if first_seen.insert(umi.as_str()) {
                let count = (next() & 0x3FF).trailing_ones() as usize + 1;
                out.extend(std::iter::repeat_n(umi.clone(), count));
            }
        }
        out
    }

    /// The encodable UMIs of `umis`, case-folded with their counts summed, per dash layout:
    /// the counts adjacency builds each layout's graph from.
    fn adjacency_layout_counts(umis: &[Umi]) -> HashMap<Vec<usize>, HashMap<String, usize>> {
        let mut per_layout: HashMap<Vec<usize>, HashMap<String, usize>> = HashMap::new();
        for umi in umis.iter().map(|umi| umi.to_uppercase()) {
            if encode_single_umi(&umi).is_some() {
                let dashes = umi.match_indices('-').map(|(at, _)| at).collect();
                *per_layout.entry(dashes).or_default().entry(umi).or_default() += 1;
            }
        }
        per_layout
    }

    /// Whether any UMI of one layout's `counts` can be an adjacency child: the smallest count
    /// is at most the largest count's cap (`max / 2 + 1`). When none can, adjacency makes every
    /// UMI its own root without building neighbour lists, an index or a scan.
    fn adjacency_can_have_child(counts: &HashMap<String, usize>) -> bool {
        let largest = counts.values().copied().max().unwrap_or(0);
        let smallest = counts.values().copied().min().unwrap_or(0);
        smallest <= largest / 2 + 1
    }

    /// Whether the adjacency count gate (`child <= parent / 2 + 1`) admits at least one
    /// within-`k` edge of `umis`, and whether it rejects at least one. Edges join distinct
    /// encodable UMIs (case-folded, counts summed) of the same dash layout; Hamming distance
    /// is computed inline rather than through the assigner's own predicates.
    fn adjacency_gate_census(umis: &[Umi], k: u32) -> (bool, bool) {
        let mut counts: HashMap<String, usize> = HashMap::new();
        for umi in umis.iter().map(|umi| umi.to_uppercase()) {
            if encode_single_umi(&umi).is_some() {
                *counts.entry(umi).or_default() += 1;
            }
        }
        let mut per_layout: HashMap<Vec<usize>, Vec<(String, usize)>> = HashMap::new();
        for (umi, count) in counts {
            let dashes = umi.match_indices('-').map(|(at, _)| at).collect();
            per_layout.entry(dashes).or_default().push((umi, count));
        }
        let (mut admits, mut rejects) = (false, false);
        for bucket in per_layout.values() {
            for (i, (a, a_count)) in bucket.iter().enumerate() {
                for (b, b_count) in &bucket[i + 1..] {
                    let within = a.len() == b.len()
                        && a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count() <= k as usize;
                    if !within {
                        continue;
                    }
                    let (parent, child) = (*a_count.max(b_count), *a_count.min(b_count));
                    if child <= parent / 2 + 1 {
                        admits = true;
                    } else {
                        rejects = true;
                    }
                    if admits && rejects {
                        return (true, true);
                    }
                }
            }
        }
        (admits, rejects)
    }

    /// Adjacency's neighbour-hash discovery and its existing paths (the N-gram index and the
    /// sequential scan) give identical molecule ids, on the pools of
    /// [`test_edit_neighbour_hash_matches_existing_paths`] with a one-base neighbour added for
    /// every distinct UMI and geometric counts, so the count gate both admits and rejects edges.
    ///
    /// `neighbour_hash_probe` tells a neighbour-hash discovery from the others: adjacency has
    /// no deferral, so under `Always` it fires once per dash-layout bucket that builds a graph
    /// (two or more distinct encodable UMIs), never under `Never`, and under `Auto` for exactly
    /// the buckets that pass the cost gate. A neighbour-hash run must not build the N-gram index.
    #[rstest]
    // 599 distinct with the neighbours: `Auto` takes neighbour-hash (6,144 < 16 * 599).
    #[case::l8_k1(8, 1, 300, NeighbourHashPool::Plain)]
    #[case::l12_k1(12, 1, 300, NeighbourHashPool::Plain)]
    #[case::l8_k2(8, 2, 300, NeighbourHashPool::Plain)]
    #[case::l12_k3(12, 3, 120, NeighbourHashPool::Plain)]
    #[case::defer_boundary_64(8, 1, 64, NeighbourHashPool::Plain)]
    #[case::defer_boundary_65(8, 1, 65, NeighbourHashPool::Plain)]
    // Pool from `dashed_pool(300, &[4], seed)`: 8 bases, one layout.
    #[case::dashed(4, 1, 300, NeighbourHashPool::Dashed)]
    // Half dashed at 4, half at 3: `assign_per_layout` splits. 365 and 370 distinct with the
    // neighbours, both at or below 384, so `Auto` keeps the index (k=1 old path).
    #[case::mixed_layout(4, 1, 300, NeighbourHashPool::MixedLayout)]
    // Every third UMI lower-cased, plus exact case-duplicates.
    #[case::mixed_case(8, 1, 300, NeighbourHashPool::MixedCase)]
    // Every tenth UMI with an N.
    #[case::invalid_mixed(8, 1, 300, NeighbourHashPool::InvalidMixed)]
    // About 3,000 distinct with the neighbours: `Auto` takes neighbour-hash
    // (24 * 4^4 = 6,144 < 16 * 3,000).
    #[case::l8_k1_above_gate(8, 1, 1500, NeighbourHashPool::Plain)]
    // About 5,700 distinct with the neighbours at two mismatches: the expectation comes from
    // the pair gate, whose density guard keeps L8 k=2 on the scan above 3,237 distinct (gate
    // v2 took neighbour-hash here).
    #[case::l8_k2_large(8, 2, 3000, NeighbourHashPool::Plain)]
    // 396 distinct 9-character UMIs of 8 bases with the neighbours: between the gate on
    // the base count (24 * 4^4 = 6,144 < 16 * U from U = 385) and the gate on the string
    // length (27 * 4^4 = 6,912 < 16 * U from U = 433), so `Auto` takes neighbour-hash only if
    // the gate counts bases.
    #[case::dashed_near_gate(4, 1, 160, NeighbourHashPool::Dashed)]
    fn test_adjacency_neighbour_hash_matches_existing_paths(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] pool: NeighbourHashPool,
    ) {
        let seed = 0xAD1A ^ distinct as u64;
        let base = neighbour_hash_pool(pool, len, distinct, seed);
        let umis = with_geometric_counts(&with_one_base_neighbours(&base), seed);
        let (admits, rejects) = adjacency_gate_census(&umis, k);
        assert!(admits, "the count gate must admit at least one within-{k} edge");
        assert!(rejects, "the count gate must reject at least one within-{k} edge");

        let per_layout = layout_buckets(&umis);
        let layout_counts = adjacency_layout_counts(&umis);
        // Buckets that build a graph: a single distinct UMI takes the one-molecule fast path,
        // and a bucket where no UMI can be a child returns every UMI as a root.
        let builds_graph = |dashes: &Vec<usize>, bucket: &HashSet<String>| {
            bucket.len() > 1 && adjacency_can_have_child(&layout_counts[dashes])
        };
        let graph_buckets =
            per_layout.iter().filter(|(dashes, bucket)| builds_graph(dashes, bucket)).count();
        // Buckets where the cost gate admits neighbour-hash, computed here from the gate's
        // formula rather than through `uses_neighbour_hash`, so a bug in that predicate cannot
        // pass both the assigner and this expectation.
        // Adjacency's index runs at one mismatch from `DEFAULT_INDEX_THRESHOLD` (100).
        let auto_buckets = per_layout
            .iter()
            .filter(|(dashes, bucket)| {
                let bases = bucket
                    .iter()
                    .next()
                    .and_then(|umi| encode_single_umi(umi))
                    .expect("bucket holds encodable UMIs")
                    .len();
                let index_in_use = k == 1 && bucket.len() >= 100;
                let pairs =
                    MultiMismatchCost::ScanPairs(literal_scan_pairs(&bucket_counts(&umis, bucket)));
                builds_graph(dashes, bucket)
                    && parity_gate_expects_nh(bases, k, bucket.len(), index_in_use, pairs)
            })
            .count();

        neighbour_hash_probe::take();
        index_probe::take();
        let hashed = AdjacencyUmiAssigner::new(k, IndexThreshold::Always)
            .with_neighbour_hash(NeighbourHash::Always)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), graph_buckets, "Always must take neighbour-hash");
        assert_eq!(index_probe::take(), 0, "neighbour-hash must not build the index");

        let baselines = [IndexThreshold::Always, IndexThreshold::Never];
        let mut existing = Vec::new();
        for threshold in baselines {
            existing.push(
                AdjacencyUmiAssigner::new(k, threshold)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed"),
            );
            assert_eq!(neighbour_hash_probe::take(), 0, "Never must not take neighbour-hash");
        }

        let auto = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(NeighbourHash::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), auto_buckets, "Auto must follow its cost gate");

        for (i, other) in existing.iter().enumerate() {
            assert_eq!(&hashed, other, "neighbour-hash must not change molecule ids (path {i})");
        }
        assert_eq!(auto, hashed, "Auto must not change molecule ids");
    }

    /// A group in which no UMI can be a child (every count above the largest count's child cap,
    /// `max / 2 + 1`) runs no neighbour discovery, index or scan: every UMI is its own molecule,
    /// in index order, exactly as the discovery paths would number them. A group with one
    /// eligible child (a count-2 UMI beside count-3 ones) still runs neighbour-hash.
    #[rstest]
    #[case::uniform_count_three(3, None, 0)]
    #[case::uniform_count_two(2, None, 1)]
    #[case::one_eligible_child(3, Some(2), 1)]
    fn test_adjacency_skips_discovery_when_no_child_can_pass_the_count_cap(
        #[case] count: usize,
        #[case] last_count: Option<usize>,
        #[case] expected_neighbour_hash: usize,
    ) {
        let mut distinct: Vec<Umi> =
            umis_with_distinct(1000, 8, 0xCA9).into_iter().step_by(2).collect();
        distinct.sort();
        let mut umis: Vec<Umi> = Vec::new();
        for (i, umi) in distinct.iter().enumerate() {
            let copies = if i + 1 == distinct.len() { last_count.unwrap_or(count) } else { count };
            umis.extend(std::iter::repeat_n(umi.clone(), copies));
        }

        neighbour_hash_probe::take();
        index_probe::take();
        let hashed = AdjacencyUmiAssigner::new(1, IndexThreshold::Always)
            .with_neighbour_hash(NeighbourHash::Always)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_neighbour_hash);
        assert_eq!(index_probe::take(), 0, "neither path may build the index");

        let scanned = AdjacencyUmiAssigner::new(1, IndexThreshold::Never)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(hashed, scanned, "the shortcut must not change molecule ids");
        if expected_neighbour_hash == 0 {
            let ids: std::collections::HashSet<_> = hashed.iter().collect();
            assert_eq!(ids.len(), distinct.len(), "every UMI must be its own molecule");
        }
    }

    /// [`parallel_discovery_pays`] at the edges of [`PAR_MIN_PROBES`] (262,144), hand computed
    /// from `N = neighbour_count(L, k)` (L12 k1: 36, L8 k2: 276, L12 k2: 630, L12 k3: 6,570,
    /// L18 k2: 1,431): it routes from `U * N >= PAR_MIN_PROBES`, and never at zero mismatches.
    #[rstest]
    // 416 * 630 = 262,080; 417 * 630 = 262,710.
    #[case::l12_k2_below(2, 416, 12, false)]
    #[case::l12_k2_at(2, 417, 12, true)]
    // 39 * 6,570 = 256,230; 40 * 6,570 = 262,800.
    #[case::l12_k3_below(3, 39, 12, false)]
    #[case::l12_k3_at(3, 40, 12, true)]
    // 949 * 276 = 261,924; 950 * 276 = 262,200.
    #[case::l8_k2_below(2, 949, 8, false)]
    #[case::l8_k2_at(2, 950, 8, true)]
    // 184 * 1,431 = 263,304.
    #[case::l18_k2_at(2, 184, 18, true)]
    // 7,281 * 36 = 262,116; 7,282 * 36 = 262,152.
    #[case::l12_k1_below(1, 7_281, 12, false)]
    #[case::l12_k1_at(1, 7_282, 12, true)]
    #[case::k0_never(0, 1_000_000, 12, false)]
    // `neighbour_count(1000, 1000)` saturates at `u64::MAX`, so `2 * N` overflows: still large.
    #[case::saturated(1000, 2, 1000, true)]
    // `usize::MAX * neighbour_count(32, 2)` overflows `u64`: still large.
    #[case::overflow(2, usize::MAX, 32, true)]
    fn test_parallel_discovery_pays(
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] len: usize,
        #[case] expected: bool,
    ) {
        assert_eq!(parallel_discovery_pays(k, distinct, len), expected);
    }

    /// An edit or adjacency assigner forced onto neighbour-hash, with `policy` for parallel
    /// discovery and `pool` attached when given.
    fn pooled_assigner(
        strategy: super::Strategy,
        k: u32,
        pool: Option<AssignerPool>,
        policy: ParallelDiscovery,
    ) -> Box<dyn UmiAssigner> {
        match strategy {
            super::Strategy::Edit => {
                let assigner = SimpleErrorUmiAssigner::new(k)
                    .with_neighbour_hash(NeighbourHash::Always)
                    .with_parallel_discovery(policy);
                Box::new(assigner.with_pool(pool))
            }
            super::Strategy::Adjacency => {
                let assigner = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                    .with_neighbour_hash(NeighbourHash::Always)
                    .with_parallel_discovery(policy);
                Box::new(assigner.with_pool(pool))
            }
            other => panic!("{other:?} has no neighbour-hash discovery"),
        }
    }

    /// The no-pool, no-neighbour-hash ids of `umis`: today's sequential output.
    fn sequential_ids(strategy: super::Strategy, k: u32, umis: &[Umi]) -> Vec<MoleculeId> {
        let assigner: Box<dyn UmiAssigner> = match strategy {
            super::Strategy::Edit => {
                Box::new(SimpleErrorUmiAssigner::new(k).with_neighbour_hash(NeighbourHash::Never))
            }
            super::Strategy::Adjacency => Box::new(
                AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                    .with_neighbour_hash(NeighbourHash::Never),
            ),
            other => panic!("{other:?} has no neighbour-hash discovery"),
        };
        assigner.assign(umis).expect("assign should succeed")
    }

    /// Discovery on a shared pool gives the sequential ids, on the cases of both
    /// [`test_edit_neighbour_hash_matches_existing_paths`] and
    /// [`test_adjacency_neighbour_hash_matches_existing_paths`] (a case in only one table is
    /// prefixed `edit_` or `adj_`), each run under both strategies with the pool built as that
    /// strategy's parity test builds it.
    /// `NeighbourHash::Always` forces discovery onto these small pools, so
    /// `ParallelDiscovery::Always` with a pool sends every discovery to it.
    ///
    /// `parallel_probe` must fire once per neighbour-hash bucket (for edit, every dash layout
    /// past [`MERGE_DEFER_POINT`]; for adjacency, every layout with two or more distinct UMIs,
    /// at least one of which the count gate could admit as a child)
    /// when a 4-thread pool is attached under `Always`, and never with no pool or under `Never`.
    #[rstest]
    #[case::l8_k1(8, 1, 300, NeighbourHashPool::Plain)]
    #[case::l12_k1(12, 1, 300, NeighbourHashPool::Plain)]
    #[case::l8_k2(8, 2, 300, NeighbourHashPool::Plain)]
    #[case::l12_k3(12, 3, 120, NeighbourHashPool::Plain)]
    #[case::defer_boundary_64(8, 1, 64, NeighbourHashPool::Plain)]
    #[case::defer_boundary_65(8, 1, 65, NeighbourHashPool::Plain)]
    #[case::dashed(4, 1, 300, NeighbourHashPool::Dashed)]
    #[case::edit_dashed_near_gate(4, 1, 204, NeighbourHashPool::Dashed)]
    #[case::edit_mixed_layout(4, 1, 1000, NeighbourHashPool::MixedLayout)]
    #[case::edit_mixed_case(8, 1, 500, NeighbourHashPool::MixedCase)]
    #[case::edit_invalid_mixed(8, 1, 500, NeighbourHashPool::InvalidMixed)]
    #[case::edit_l8_k2_above_gate(8, 2, 1500, NeighbourHashPool::Plain)]
    #[case::edit_l8_k2_past_guard(8, 2, 3500, NeighbourHashPool::Plain)]
    #[case::edit_l8_k3_dense(8, 3, 3700, NeighbourHashPool::Plain)]
    #[case::adj_mixed_layout(4, 1, 300, NeighbourHashPool::MixedLayout)]
    #[case::adj_mixed_case(8, 1, 300, NeighbourHashPool::MixedCase)]
    #[case::adj_invalid_mixed(8, 1, 300, NeighbourHashPool::InvalidMixed)]
    #[case::adj_l8_k1_above_gate(8, 1, 1500, NeighbourHashPool::Plain)]
    #[case::adj_l8_k2_large(8, 2, 3000, NeighbourHashPool::Plain)]
    #[case::adj_dashed_near_gate(4, 1, 160, NeighbourHashPool::Dashed)]
    fn test_pooled_discovery_matches_sequential(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] pool_shape: NeighbourHashPool,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: super::Strategy,
        #[values(None, Some(4))] threads: Option<usize>,
        #[values(ParallelDiscovery::Always, ParallelDiscovery::Never)] policy: ParallelDiscovery,
    ) {
        let (umis, min_bucket) = if strategy == super::Strategy::Edit {
            (
                neighbour_hash_pool(pool_shape, len, distinct, 0x4E48 ^ distinct as u64),
                MERGE_DEFER_POINT + 1,
            )
        } else {
            let seed = 0xAD1A ^ distinct as u64;
            let base = neighbour_hash_pool(pool_shape, len, distinct, seed);
            (with_geometric_counts(&with_one_base_neighbours(&base), seed), 2)
        };
        // Edit's `defer_boundary_64` never defers, so it runs no discovery: the pool must stay
        // unused.
        let nh_buckets =
            layout_buckets(&umis).values().filter(|bucket| bucket.len() >= min_bucket).count();

        let expected = sequential_ids(strategy, k, &umis);

        let pool = threads.map(AssignerPool::new);
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = pooled_assigner(strategy, k, pool.clone(), policy)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), nh_buckets, "neighbour-hash runs");
        let routed = pool.is_some() && policy == ParallelDiscovery::Always;
        assert_eq!(
            parallel_probe::take(),
            if routed { nh_buckets } else { 0 },
            "parallel discoveries"
        );
        assert_eq!(
            pool.is_some_and(|pool| pool.is_built()),
            routed && nh_buckets > 0,
            "the pool is built only when a discovery is sent to it"
        );

        assert_eq!(ids, expected, "the pool must not change molecule ids");
        if strategy == super::Strategy::Edit {
            let (valid, partition) = encodable_partition(&umis, &ids);
            assert_eq!(partition, brute_force_components(&valid, k));
        }
    }

    /// Runs jobs together, retaining every result until all workers have finished.
    fn concurrent_test_workers<I, F, T>(jobs: I) -> Vec<T>
    where
        I: IntoIterator<Item = F>,
        F: FnOnce() -> T + Send,
        T: Send,
    {
        std::thread::scope(|scope| {
            // These senders must drop inside the scope on a spawn panic, before it joins workers.
            let mut starts = Vec::new();
            let handles: Vec<_> = jobs
                .into_iter()
                .map(|job| {
                    let (start, started) = std::sync::mpsc::channel();
                    starts.push(start);
                    scope.spawn(move || started.recv().ok().map(|()| job()))
                })
                .collect();
            for start in starts {
                start.send(()).expect("worker should wait for the start gate");
            }
            // Completed threads own their results; collecting keeps them live through every join.
            handles
                .into_iter()
                .map(|handle| {
                    handle
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
                        .expect("all workers were started")
                })
                .collect()
        })
    }

    /// Launch and discovery panics must fail rather than strand a sibling worker.
    #[rstest]
    #[case::launch_second_worker(Some(1), None, 0)]
    #[case::first_discovery(None, Some(0), 1)]
    #[case::second_discovery(None, Some(1), 1)]
    fn test_concurrent_test_workers_panics_do_not_hang(
        adjacency_retention_counts: Vec<(BitEnc, usize, usize)>,
        #[case] launch_panic: Option<usize>,
        #[case] discovery_panic: Option<usize>,
        #[case] expected_discoveries: usize,
    ) {
        let (finished, completion) = std::sync::mpsc::channel();
        // Do not scope this watchdog thread: a regression must fail on timeout, not join a hang.
        let worker = std::thread::spawn(move || {
            let completed = std::sync::atomic::AtomicUsize::new(0);
            let pool = AssignerPool::new(2);
            let counts = &adjacency_retention_counts;
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                concurrent_test_workers((0..2).map(|i| {
                    // Unwind between successful spawns, just as a failing Scope::spawn does.
                    assert_ne!(launch_panic, Some(i), "injected launch panic");
                    let completed = &completed;
                    let pool = pool.clone();
                    move || {
                        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
                            .with_parallel_discovery(ParallelDiscovery::Always)
                            .with_pool(pool);
                        assert_ne!(discovery_panic, Some(i), "injected discovery panic");
                        let neighbours = assigner.neighbours(counts, None, None);
                        completed.fetch_add(1, Ordering::Relaxed);
                        neighbours
                    }
                }))
            }));
            finished.send((result.is_err(), completed.load(Ordering::Relaxed))).unwrap();
        });
        let outcome = completion
            .recv_timeout(std::time::Duration::from_secs(5))
            .expect("a launch or discovery panic stranded a worker");
        worker.join().unwrap();
        assert_eq!(outcome, (true, expected_discoveries));
    }

    /// One pool shared by four threads assigning concurrently, each with its own assigner and
    /// its own pool of UMIs: every result equals that pool's sequential result. A start gate
    /// releases the threads together. Adjacency may use on-demand lookup under retention
    /// contention; at least one discovery is pooled, and edit pools all four.
    #[rstest]
    #[case::edit(crate::assigner::Strategy::Edit, 4..=4)]
    #[case::adjacency(crate::assigner::Strategy::Adjacency, 1..=4)]
    fn test_shared_pool_concurrent_assign(
        #[case] strategy: super::Strategy,
        #[case] expected_parallel: std::ops::RangeInclusive<usize>,
    ) {
        const THREADS: usize = 4;
        let pool = AssignerPool::new(4);
        let inputs: Vec<Vec<Umi>> =
            (0..THREADS as u64).map(|i| umis_with_distinct(500, 12, 0x5EED ^ (i << 8))).collect();
        let results = concurrent_test_workers(inputs.iter().map(|umis| {
            let pool = pool.clone();
            move || {
                let assigner = pooled_assigner(strategy, 2, Some(pool), ParallelDiscovery::Always);
                parallel_probe::take();
                let ids = assigner.assign(umis).expect("assign should succeed");
                (ids, parallel_probe::take())
            }
        }));
        assert!(pool.is_built());
        let parallel_runs = results.iter().map(|(_, parallel)| parallel).sum();
        assert!(expected_parallel.contains(&parallel_runs), "pooled discoveries: {parallel_runs}");
        for (umis, (ids, parallel)) in inputs.iter().zip(results) {
            assert!(parallel <= 1, "each position runs at most one parallel discovery");
            assert_eq!(ids, sequential_ids(strategy, 2, umis));
        }
    }

    /// [`ParallelDiscovery::Auto`] routes a neighbour-hash discovery to the pool exactly when
    /// its probes reach [`PAR_MIN_PROBES`] (2^18 = 262,144), with neighbour-hash forced so the
    /// routing gate is reached at every size: L8 k=2 (`N` = 276) routes at 950 distinct
    /// (262,200 probes) but not at 949 (261,924); L12 k=2 (`N` = 630) at 417 (262,710) but not
    /// at 416 (262,080). Below the boundary the pool is never built.
    #[rstest]
    #[case::l8_k2_below(8, 2, 949, false)]
    #[case::l8_k2_at(8, 2, 950, true)]
    #[case::l12_k2_below(12, 2, 416, false)]
    #[case::l12_k2_at(12, 2, 417, true)]
    fn test_auto_routes_at_par_min_probes(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] routed: bool,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: super::Strategy,
    ) {
        let umis = umis_with_distinct(distinct, len, 0xB0B ^ distinct as u64);
        let pool = AssignerPool::new(4);
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = pooled_assigner(strategy, k, Some(pool.clone()), ParallelDiscovery::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), 1, "neighbour-hash runs");
        assert_eq!(parallel_probe::take(), usize::from(routed), "parallel discoveries");
        assert_eq!(pool.is_built(), routed, "the pool is built only when a discovery is sent");
        assert_eq!(ids, sequential_ids(strategy, k, &umis));
    }

    /// [`ParallelDiscovery::Auto`] routes a one-mismatch neighbour-hash discovery to a 2-thread
    /// pool once its probes reach [`PAR_MIN_PROBES`]: L12 k=1 (`N` = 36) routes at 7,282
    /// distinct (262,152 probes) but not at 7,281 (262,116), with neighbour-hash forced and the
    /// sequential ids either way.
    #[rstest]
    #[case::l12_k1_below(7_281, false)]
    #[case::l12_k1_at(7_282, true)]
    fn test_auto_routes_k1_at_par_min_probes(
        #[case] distinct: usize,
        #[case] routed: bool,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: super::Strategy,
    ) {
        let umis = umis_with_distinct(distinct, 12, 0xC1 ^ distinct as u64);
        let pool = AssignerPool::new(2);
        let expected = pooled_assigner(strategy, 1, None, ParallelDiscovery::Never)
            .assign(&umis)
            .expect("assign should succeed");
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = pooled_assigner(strategy, 1, Some(pool.clone()), ParallelDiscovery::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), 1, "neighbour-hash runs");
        assert_eq!(parallel_probe::take(), usize::from(routed), "parallel discoveries");
        assert_eq!(pool.is_built(), routed, "the pool is built only when a discovery is sent");
        assert_eq!(ids, expected);
        assert_eq!(ids, sequential_ids(strategy, 1, &umis));
    }

    /// The pool's thread count decides whether a size [`ParallelDiscovery::Auto`] routes runs
    /// in parallel: L12 k=1 at 7,282 distinct (262,152 probes, at or above [`PAR_MIN_PROBES`])
    /// through [`super::Strategy::new_assigner_with_pool`] with every policy at its default
    /// (`NeighbourHash::Auto`, `ParallelDiscovery::Auto`). The sequential k=1 term alone keeps
    /// the N-gram index (it needs `36 * 4^6 = 147,456 < 16 * U`, i.e. `U > 9,216`, and
    /// `16 * 7,282 = 116,512`), and the pooled k=1 override needs a pool of two or more threads.
    /// So on one thread no neighbour-hash runs, nothing runs in parallel and the pool is never
    /// built; on two the override takes neighbour-hash and runs it on the built pool. The ids
    /// are the sequential ones either way.
    #[rstest]
    // Expected: (neighbour-hash runs, parallel discoveries, pool built).
    #[case::one_thread(12, 1, 7_282, 1, (0, 0, false))]
    #[case::two_threads(12, 1, 7_282, 2, (1, 1, true))]
    fn test_pool_thread_count_gates_parallel_discovery(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] threads: usize,
        #[case] expected: (usize, usize, bool),
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: super::Strategy,
    ) {
        let (expected_neighbour_hash, expected_parallel, expected_built) = expected;
        assert!(parallel_discovery_pays(k, distinct, len), "the size is routed");
        let umis = umis_with_distinct(distinct, len, 0x17 ^ distinct as u64);
        let pool = AssignerPool::new(threads);
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = strategy
            .new_assigner_with_pool(k, IndexThreshold::default(), pool.clone())
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_neighbour_hash, "neighbour-hash runs");
        assert_eq!(parallel_probe::take(), expected_parallel, "parallel discoveries");
        assert_eq!(pool.is_built(), expected_built, "pool built");
        assert_eq!(ids, sequential_ids(strategy, k, &umis));
    }

    /// The production path, [`super::Strategy::new_assigner_with_pool`] with every policy at
    /// its default and a 4-thread pool: a position the sequential gate sends to neighbour-hash
    /// is routed to the pool once its probes reach [`PAR_MIN_PROBES`], with the sequential ids.
    /// Each UMI has two reads, so adjacency's scan pairs are `P = U^2`.
    ///
    /// - Edit L8 k=2 (`N` = 276): the gate needs `2 * 276 < U` and the density guard
    ///   `U <= 3,237`. At 1,000 distinct that is 276,000 probes, routed; at 949, 261,924
    ///   probes, run on the calling thread.
    /// - Adjacency L8 k=2: the gate needs `5 * 276 * U < U^2`, i.e. `U > 1,380`, and the same
    ///   guard. At 2,000 distinct that is 552,000 probes, routed.
    #[rstest]
    #[case::edit_l8_k2_routed(crate::assigner::Strategy::Edit, 1_000, true)]
    #[case::edit_l8_k2_below(crate::assigner::Strategy::Edit, 949, false)]
    #[case::adjacency_l8_k2_routed(crate::assigner::Strategy::Adjacency, 2_000, true)]
    fn test_auto_routes_above_par_min_probes(
        #[case] strategy: super::Strategy,
        #[case] distinct: usize,
        #[case] routed: bool,
    ) {
        let umis = umis_with_distinct(distinct, 8, 0xA070 ^ distinct as u64);
        let pool = AssignerPool::new(4);
        neighbour_hash_probe::take();
        parallel_probe::take();
        let ids = strategy
            .new_assigner_with_pool(2, IndexThreshold::default(), pool.clone())
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), 1, "the sequential gate picks neighbour-hash");
        assert_eq!(parallel_probe::take(), usize::from(routed), "parallel discoveries");
        assert_eq!(pool.is_built(), routed, "the pool is built only when a discovery is sent");
        assert_eq!(ids, sequential_ids(strategy, 2, &umis));
    }

    /// A clustered adjacency pool at k=2: 4,096 distinct 12-base UMIs that vary at only six
    /// bases (every 6-base combination), with counts from 1 to 9 so the count rule prunes
    /// edges. Saturated, so every UMI has 117 neighbours, and with skewed counts many
    /// molecules span several UMIs. Raw UMIs, one per read, in a shuffled order.
    fn clustered_adjacency_pool() -> Vec<Umi> {
        let bases = ['A', 'C', 'G', 'T'];
        let mut umis = Vec::new();
        for n in 0..4096usize {
            let varying: String = (0..6).map(|d| bases[(n >> (2 * d)) & 3]).collect();
            let umi = format!("ACG{varying}TCA");
            for _ in 0..=((n * 7919) % 9) {
                umis.push(umi.clone());
            }
        }
        let mut state = 0x5EED_u64;
        for i in (1..umis.len()).rev() {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let bound = u64::try_from(i + 1).expect("fits");
            umis.swap(i, usize::try_from(state % bound).expect("below i + 1"));
        }
        umis
    }

    /// [`sampled_entries_exceed`] scales the sampled entries to all `distinct` nodes and
    /// compares against `cap`: uniform pools hand-computed, an empty pool never exceeds, and a
    /// pool under 64 nodes samples one node.
    #[rstest]
    #[case::uniform_under(6_400, 10, 64_000, false)]
    #[case::uniform_over(6_400, 10, 63_999, true)]
    #[case::large_pool_samples_1024(1_000_000, 3, 2_999_999, true)]
    #[case::large_pool_at_cap(1_000_000, 3, 3_000_000, false)]
    #[case::max_distinct_at_cap(usize::MAX, 1, usize::MAX, false)]
    #[case::max_distinct_over_cap(usize::MAX, 1, usize::MAX - 1, true)]
    #[case::tiny_pool_one_node(10, 5, 49, true)]
    #[case::empty(0, 5, 0, false)]
    fn test_sampled_entries_exceed(
        #[case] distinct: usize,
        #[case] per_node: usize,
        #[case] cap: usize,
        #[case] expected: bool,
    ) {
        let mut calls = 0;
        let got = sampled_entries_exceed(distinct, cap, |_| {
            calls += 1;
            per_node
        });
        assert_eq!(got, expected);
        assert_eq!(calls, (distinct / 64).clamp(1, RETAINED_SAMPLE_NODES).min(distinct));
    }

    /// Sampling stays evenly spaced and in bounds even when the index multiplication would
    /// overflow `usize`. Expected indices use whole steps plus the distributed remainder,
    /// without widening the product as production does. Only the sample needs allocation.
    #[rstest]
    #[case::empty(0, vec![])]
    #[case::single_node(1, vec![0])]
    #[case::two_samples(128, vec![0, 64])]
    #[case::full_sample(65_536, (0..1_024).map(|k| k * 64).collect())]
    #[case::overflows_u32_product(
        4_300_000,
        (0..1_024).map(|k| k * 4_199 + k * 224 / 1_024).collect()
    )]
    #[case::overflows_usize_product(
        usize::MAX,
        (0..1_024).map(|k| k * (usize::MAX / 1_024) + k * 1_023 / 1_024).collect()
    )]
    fn test_sampled_entries_indices(#[case] distinct: usize, #[case] expected_indices: Vec<usize>) {
        let mut indices = Vec::new();
        assert!(!sampled_entries_exceed(distinct, distinct, |i| {
            indices.push(i);
            1
        }));
        assert_eq!(indices, expected_indices);
    }

    /// A one-edit pooled override must predict retention before building the pool. If it
    /// cannot retain, or the pool fails, the sequential cost gate's N-gram route stays active.
    /// A sample that keeps discovery shares its index with the retained-list discovery.
    #[rstest]
    #[case::over_cap(0, false, false, NeighbourHash::Auto, (false, 0, 1), 1)]
    #[case::sampled_below_cap(10_000, false, false, NeighbourHash::Auto, (true, 1, 0), 1)]
    #[case::pool_failure(10_000, true, false, NeighbourHash::Auto, (true, 0, 1), 1)]
    #[case::busy_admission(10_000, false, true, NeighbourHash::Auto, (false, 0, 1), 1)]
    #[case::bound_below_cap(usize::MAX, false, false, NeighbourHash::Auto, (true, 1, 0), 0)]
    #[case::ordinary_sampled_below_cap(10_000, false, false, NeighbourHash::Always, (true, 1, 0), 1)]
    #[case::ordinary_over_cap(0, false, false, NeighbourHash::Always, (false, 0, 0), 1)]
    fn test_adjacency_pooled_override_checks_retention_first(
        #[case] cap: usize,
        #[case] failing: bool,
        #[case] busy: bool,
        #[case] neighbour_hash: NeighbourHash,
        #[case] expected: (bool, usize, usize),
        #[case] samples: usize,
    ) {
        let umis: Vec<Umi> = (0..256_usize)
            .flat_map(|i| {
                let digits: String =
                    (0..4).map(|d| ['A', 'C', 'G', 'T'][(i >> (2 * d)) & 3]).collect();
                std::iter::repeat_n(format!("{digits}{}", "A".repeat(20)), 2)
            })
            .collect();
        let pool = if failing { AssignerPool::failing(2) } else { AssignerPool::new(2) };
        let _held = busy.then(|| pool.try_retain_neighbours().unwrap());
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(neighbour_hash)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_retained_neighbour_cap(cap)
            .with_pool(pool.clone());
        parallel_probe::take();
        index_probe::take();
        index_build_probe::take();
        retention_probe::take_samples();
        let ids = assigner.assign(&umis).unwrap();
        assert_eq!(retention_probe::take_samples(), samples, "sample each position at most once");
        assert_eq!(
            (pool.is_built(), parallel_probe::take(), index_probe::take()),
            expected,
            "(pool attempted, pooled discovery, N-gram index)"
        );
        assert_eq!(index_build_probe::take(), 1, "prediction and discovery reuse the index");
        assert!(ids.iter().all(|id| *id == MoleculeId::Single(0)));
        if !busy {
            assert!(pool.try_retain_neighbours().is_some(), "return admission after every route");
        }
    }

    /// Adjacency neighbour-hash gives the scan's ids on every form: on-demand lookup on the
    /// calling thread (no pool, or a one-thread pool), retained lists on the pool, the pool's
    /// fallback to on-demand lookup when the retained entries reach the cap (at the first
    /// entry, part way through discovery, or never), and the skip straight to on-demand lookup
    /// when a sample predicts the cap would trip. `expected` is `(lists, probes, pooled
    /// discoveries, index builds)` from `neighbour_form_probe`, `parallel_probe` and
    /// `index_build_probe`: a predicted trip runs no pooled discovery and leaves the pool
    /// unbuilt, a real one runs it and drops it. Every form builds the position's index once:
    /// the sample, the pooled discovery and the on-demand lookup share it.
    #[rstest]
    #[case::no_pool(None, usize::MAX, true, (0, 1, 0, 1))]
    #[case::one_thread(Some(1), usize::MAX, true, (0, 1, 0, 1))]
    #[case::pooled_uncapped(Some(4), usize::MAX, true, (1, 0, 1, 1))]
    // The pool's 313,344 edges leave 226,575 admissible entries, so 50,000 trips part way, and
    // the sample predicts it.
    #[case::pooled_cap_mid_predicted(Some(4), 50_000, true, (0, 1, 0, 1))]
    #[case::pooled_cap_mid_discovery(Some(4), 50_000, false, (0, 1, 1, 1))]
    #[case::pooled_cap_zero_predicted(Some(4), 0, true, (0, 1, 0, 1))]
    #[case::pooled_cap_zero(Some(4), 0, false, (0, 1, 1, 1))]
    // 4,096 * 630 = 2,580,480 possible entries pass a 1,000,000 cap, so the sample runs, but the
    // 226,575 admissible ones do not: the lists are kept, discovered over the sampled index.
    #[case::pooled_sampled_kept(Some(4), 1_000_000, true, (1, 0, 1, 1))]
    // 4,096 UMIs of 12 bases at k=2 have at most 4,096 * 630 = 2,580,480 entries, under the
    // default cap: no sample, the lists are kept.
    #[case::pooled_default_cap(Some(4), NH_MAX_RETAINED_NEIGHBOURS, true, (1, 0, 1, 1))]
    fn test_adjacency_neighbour_forms_match_the_scan(
        #[case] threads: Option<usize>,
        #[case] cap: usize,
        #[case] predict: bool,
        #[case] expected: (usize, usize, usize, usize),
    ) {
        let umis = clustered_adjacency_pool();
        let scan = sequential_ids(super::Strategy::Adjacency, 2, &umis);
        neighbour_form_probe::take();
        parallel_probe::take();
        index_build_probe::take();
        let pool = threads.map(AssignerPool::new);
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(NeighbourHash::Always)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_retained_neighbour_cap(cap)
            .with_pool(pool.clone());
        let assigner = if predict { assigner } else { assigner.without_retained_prediction() };
        let ids = assigner.assign(&umis).expect("assign should succeed");
        let (lists, probes) = neighbour_form_probe::take();
        assert_eq!(
            (lists, probes, parallel_probe::take(), index_build_probe::take()),
            expected,
            "(lists, probes, pooled, index builds)"
        );
        assert_eq!(
            pool.is_some_and(|pool| pool.is_built()),
            expected.2 > 0,
            "the pool is built only when a pooled discovery runs"
        );
        let molecules: HashSet<_> = ids.iter().collect();
        assert!(molecules.len() < 4096 / 2, "molecules span several UMIs, got {}", molecules.len());
        assert_eq!(ids, scan, "every form must give the scan's ids");
    }

    /// Three linked UMIs and one separate root, used to compare retention and on-demand lookup.
    #[rstest::fixture]
    fn adjacency_retention_counts() -> Vec<(BitEnc, usize, usize)> {
        ["AAAA", "AAAC", "AACC", "GGGG"]
            .iter()
            .enumerate()
            .map(|(i, umi)| (BitEnc::from_umi_str(umi).unwrap(), 1, i))
            .collect()
    }

    /// Concurrent positions sharing a pool keep only one live set of retained adjacency lists.
    /// The lease must outlive discovery and be released when the BFS's neighbour data is dropped.
    #[rstest]
    #[case::two_threads(2)]
    #[case::four_threads(4)]
    fn test_adjacency_shared_pool_limits_live_retention(
        adjacency_retention_counts: Vec<(BitEnc, usize, usize)>,
        #[case] threads: usize,
    ) {
        let pool = AssignerPool::new(threads);
        let counts = adjacency_retention_counts;
        let neighbours = concurrent_test_workers((0..2).map(|_| {
            let pool = pool.clone();
            let counts = &counts;
            move || {
                let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
                    .with_parallel_discovery(ParallelDiscovery::Always)
                    .with_pool(pool);
                assigner.neighbours(counts, None, None)
            }
        }));
        let retained = neighbours
            .iter()
            .filter(|neighbours| matches!(neighbours, AdjacencyNeighbours::Lists { .. }))
            .count();
        assert_eq!(retained, 1, "only one live position may retain adjacency lists");
        drop(neighbours);
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool);
        assert!(matches!(
            assigner.neighbours(&counts, None, None),
            AdjacencyNeighbours::Lists { .. }
        ));
    }

    /// A competing position uses complete on-demand candidates, and a discarded discovery
    /// releases its admission so a subsequent position can retain its lists.
    #[rstest]
    #[case::live_lists(usize::MAX, true, (0, 1))]
    #[case::discarded_lists(0, false, (1, 0))]
    fn test_adjacency_retention_admission_preserves_ids(
        adjacency_retention_counts: Vec<(BitEnc, usize, usize)>,
        #[case] cap: usize,
        #[case] holds_retention: bool,
        #[case] expected_form: (usize, usize),
    ) {
        let pool = AssignerPool::new(2);
        let counts = adjacency_retention_counts;
        let holder = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_retained_neighbour_cap(cap)
            .without_retained_prediction()
            .with_pool(pool.clone());
        let neighbours = holder.neighbours(&counts, None, None);
        assert_eq!(matches!(neighbours, AdjacencyNeighbours::Lists { .. }), holds_retention);
        neighbour_form_probe::take();
        let umis: Vec<_> = ["AAAA", "AAAC", "AACC", "GGGG"].map(String::from).into();
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(NeighbourHash::Always)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool.clone());
        let ids = assigner.assign(&umis).unwrap();
        assert_eq!(ids, sequential_ids(super::Strategy::Adjacency, 2, &umis));
        assert_eq!(neighbour_form_probe::take(), expected_form);
        drop(neighbours);
        let assigner = AdjacencyUmiAssigner::new(2, DEFAULT_INDEX_THRESHOLD)
            .with_parallel_discovery(ParallelDiscovery::Always)
            .with_pool(pool);
        assert!(matches!(
            assigner.neighbours(&counts, None, None),
            AdjacencyNeighbours::Lists { .. }
        ));
    }

    /// A pool whose build fails falls back to sequential discovery: same ids, no parallel run.
    /// The retained handle shows the assigner did try to build the pool, and the neighbour-hash
    /// probe that discovery still ran by neighbour-hash.
    #[rstest]
    fn test_failed_pool_build_falls_back(
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: super::Strategy,
    ) {
        let umis = umis_with_distinct(300, 12, 0xFA11);
        let pool = AssignerPool::failing(4);
        parallel_probe::take();
        neighbour_hash_probe::take();
        let ids = pooled_assigner(strategy, 2, Some(pool.clone()), ParallelDiscovery::Always)
            .assign(&umis)
            .expect("assign should succeed");
        assert!(pool.is_built(), "the assigner must attempt to build the pool");
        assert_eq!(neighbour_hash_probe::take(), 1, "discovery runs by neighbour-hash");
        assert_eq!(parallel_probe::take(), 0, "a failed build must not run in parallel");
        assert_eq!(ids, sequential_ids(strategy, 2, &umis));
        assert!(pool.try_retain_neighbours().is_some(), "a failed build must return admission");
    }

    /// The adjacency strategy's neighbour-hash gate under `Auto`, at the default index
    /// threshold (100) unless stated, for `pairs` scan pairs. Expectations are hand computed
    /// from `N = neighbour_count(L, k)`, not through the gate:
    ///
    /// - k=1: `uses_index(U)` and `N * 4^(L/2) < 8 * 2 * U`; `pairs` is not read.
    /// - k>=2: `5 * N * U < pairs` ([`ADJ_NH_PAIR_COST`]), then the density guard. With zero
    ///   pairs it is never taken.
    #[rstest]
    // 24 * 4^4 = 6,144 < 16 * U  <=>  U > 384 (16 * 384 = 6,144; 16 * 385 = 6,160).
    #[case::l8_k1_at_boundary(8, 1, 100, 384, 0, false)]
    #[case::l8_k1_above_boundary(8, 1, 100, 385, 0, true)]
    // 18 * 4^3 = 1,152 < 16 * U  <=>  U > 72, so for L6 only `uses_index` (100) decides.
    #[case::l6_k1_below_index(6, 1, 100, 99, 0, false)]
    #[case::l6_k1_at_index(6, 1, 100, 100, 0, true)]
    // 36 * 4^6 = 147,456 < 16 * U  <=>  U > 9,216 (16 * 9,216 = 147,456; 16 * 9,217 = 147,472).
    #[case::l12_k1_at_boundary(12, 1, 100, 9_216, 0, false)]
    #[case::l12_k1_above_boundary(12, 1, 100, 9_217, 0, true)]
    #[case::l12_k1_below_raised_threshold(12, 1, 10_000, 9_217, 0, false)]
    // k=1 ignores even the largest pair count.
    #[case::l12_k1_ignores_pairs(12, 1, 100, 9_216, u128::MAX, false)]
    // k>=2 with zero pairs is never neighbour-hash, at any U: below and past what were the v2
    // edges (L12 k2 12,600, L8 k2 5,520, L12 k3 131,400) and the edit edges.
    #[case::l12_k2_small(12, 2, 100, 1_261, 0, false)]
    #[case::l12_k2_large(12, 2, 100, 1_000_000, 0, false)]
    #[case::l12_k2_ignores_index_threshold(12, 2, 1_000_000, 1_000_000, 0, false)]
    #[case::l8_k2_large(8, 2, 100, 5_521, 0, false)]
    #[case::l8_k3_dense(8, 3, 100, 1_000_000, 0, false)]
    #[case::l12_k3_large(12, 3, 100, 131_401, 0, false)]
    #[case::l12_k3_huge(12, 3, 100, usize::MAX, 0, false)]
    // The pair term at L12 k=2 (N = 630), U = 1,000: 5 * 630 * 1,000 = 3,150,000. The guard
    // holds (630^2 * (4^12 + 32,000) < 3 * 4^24).
    #[case::l12_k2_pairs_at_bound(12, 2, 100, 1_000, 3_150_000, false)]
    #[case::l12_k2_pairs_above_bound(12, 2, 100, 1_000, 3_150_001, true)]
    // The pair term holds by far, but the density guard rejects: L8 k=2 (N = 276) at 3,300
    // distinct (276^2 * (4^8 + 32 * 3,300) > 3 * 4^16), and L8 k=3 (N = 1,788) at any U
    // (1,788^2 >= 3 * 4^8).
    #[case::l8_k2_density_guard(8, 2, 100, 3_300, u128::MAX, false)]
    #[case::l8_k3_density_guard(8, 3, 100, 1_000, u128::MAX, false)]
    // Saturation and overflow never read as cheap.
    #[case::saturated_count(1_000, 1_000, 100, usize::MAX, u128::MAX, false)]
    #[case::overflowing_power(1_000, 1, 0, usize::MAX, 0, false)]
    #[case::zero_len(0, 1, 100, 1_000_000, 0, false)]
    #[case::zero_edits(8, 0, 100, 1_000_000, 0, false)]
    fn test_adjacency_uses_neighbour_hash_gate(
        #[case] len: usize,
        #[case] k: u32,
        #[case] index_threshold: usize,
        #[case] distinct: usize,
        #[case] pairs: u128,
        #[case] expected: bool,
    ) {
        let assigner = |policy| {
            AdjacencyUmiAssigner::new(k, IndexThreshold::MinUmis(index_threshold))
                .with_neighbour_hash(policy)
        };
        assert_eq!(
            assigner(NeighbourHash::Auto).uses_neighbour_hash(distinct, len, pairs, || true),
            expected
        );
        assert!(
            assigner(NeighbourHash::Always).uses_neighbour_hash(distinct, len, pairs, || true),
            "Always"
        );
        assert!(
            !assigner(NeighbourHash::Never).uses_neighbour_hash(distinct, len, pairs, || true),
            "Never"
        );
    }

    /// The reads per distinct upper-cased UMI of `bucket` in `umis`, sorted descending: the
    /// counts the adjacency assigner orders that bucket's nodes by.
    fn bucket_counts(umis: &[Umi], bucket: &HashSet<String>) -> Vec<usize> {
        let mut counts: HashMap<String, usize> = HashMap::new();
        for umi in umis.iter().map(|umi| umi.to_uppercase()) {
            if bucket.contains(&umi) {
                *counts.entry(umi).or_default() += 1;
            }
        }
        let mut counts: Vec<usize> = counts.into_values().collect();
        counts.sort_unstable_by(|a, b| b.cmp(a));
        counts
    }

    /// The pairs the count-gated scan visits, by a literal walk: for each node, the scan starts
    /// at the first node whose count is at most `count / 2 + 1` and runs to the end.
    fn literal_scan_pairs(counts_desc: &[usize]) -> u128 {
        let len = counts_desc.len();
        let mut pairs = 0_u128;
        for &count in counts_desc {
            let bound = count / 2 + 1;
            let start = (0..len).find(|&j| counts_desc[j] <= bound).unwrap_or(len);
            pairs += (len - start) as u128;
        }
        pairs
    }

    /// [`scan_pairs`] on hand-computed count vectors (bound `count / 2 + 1`; each node adds
    /// `U` minus the first index whose count is at most its bound).
    #[rstest]
    // Bound 1, start 0: 4 each.
    #[case::all_singletons(&[1, 1, 1, 1], 16)]
    // Bounds 5, 1, 1; starts 1, 1, 1: 2 + 2 + 2.
    #[case::one_high(&[8, 1, 1], 6)]
    // Bounds 3, 3, 2, 2; start 2 each: 2 x 4.
    #[case::two_tiers(&[4, 4, 2, 2], 8)]
    // Bounds 5, 3, 2, 1; starts 1, 2, 3, 3: 3 + 2 + 1 + 1.
    #[case::descending_unique(&[9, 5, 3, 1], 7)]
    #[case::empty(&[], 0)]
    fn test_scan_pairs(#[case] counts: &[usize], #[case] expected: u128) {
        assert_eq!(scan_pairs(counts), expected);
    }

    proptest! {
        /// [`scan_pairs`] equals a literal per-node walk of the scan's ranges.
        #[test]
        fn test_scan_pairs_matches_simulated_scan(
            mut counts in proptest::collection::vec(1_usize..40, 0..=64)
        ) {
            counts.sort_unstable_by(|a, b| b.cmp(a));
            prop_assert_eq!(scan_pairs(&counts), literal_scan_pairs(&counts));
        }
    }

    /// The adjacency k=2 pair gate at its boundary, through `assign`: a pool of `distinct`
    /// L-base UMIs with two reads each, so every scan range is the whole pool and `P = U^2`,
    /// and `Auto` takes neighbour-hash iff `U > 5 * N` and the density guard holds. At L8 k=2
    /// (`N` = 276) that is `1,380 < U <= 3,237`; the guard alone rejects 3,300
    /// (`276^2 * (4^8 + 32 * 3,300) > 3 * 4^16` while `5 * 276 * 3,300 < 3,300^2`). The ids
    /// equal [`NeighbourHash::Never`]'s.
    #[rstest]
    #[case::l8_k2_at_bound(8, 2, 1_380, false)]
    #[case::l8_k2_above_bound(8, 2, 1_381, true)]
    #[case::l8_k2_density_guard(8, 2, 3_300, false)]
    fn test_adjacency_pair_gate_boundary(
        #[case] len: usize,
        #[case] k: u32,
        #[case] distinct: usize,
        #[case] expected: bool,
    ) {
        let umis = umis_with_distinct(distinct, len, 0xBA1D ^ distinct as u64);
        let expected_ids = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        neighbour_hash_probe::take();
        let ids = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
            .with_neighbour_hash(NeighbourHash::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), usize::from(expected), "Auto's discovery path");
        assert_eq!(ids, expected_ids, "the path must not change molecule ids");
    }

    /// At one mismatch the k>=2 cost term is not read: the largest possible pair count gives
    /// the same answer as zero pairs and as edit's cost, on both sides of the k=1 threshold
    /// (L8 384, L12 9,216 distinct).
    #[rstest]
    #[case::l8_at_k1_threshold(8, 384)]
    #[case::l8_above_k1_threshold(8, 385)]
    #[case::l12_at_k1_threshold(12, 9_216)]
    #[case::l12_above_k1_threshold(12, 9_217)]
    fn test_neighbour_hash_k1_ignores_scan_pairs(#[case] len: usize, #[case] distinct: usize) {
        let at = |cost| neighbour_hash_is_cheaper(1, distinct, len, cost, NhSpeedup::SEQUENTIAL);
        let max_pairs = at(MultiMismatchCost::ScanPairs(u128::MAX));
        assert_eq!(max_pairs, at(MultiMismatchCost::ScanPairs(0)));
        assert_eq!(max_pairs, at(MultiMismatchCost::edit(EDIT_NH_K2_COST)));
    }

    /// Under [`NeighbourHash::Auto`], an explicit [`IndexThreshold::Always`] or
    /// [`IndexThreshold::Never`] turns neighbour-hash off: `Always` takes the index and
    /// `Never` the scan, on a pool whose cost gate admits neighbour-hash
    /// (2,500 >= 100 and 24 * 4^4 = 6,144 < 16 * 2,500), which a numeric threshold takes.
    /// The ids are the same either way.
    #[rstest]
    #[case::min_umis(IndexThreshold::MinUmis(DEFAULT_INDEX_THRESHOLD), 1, 0)]
    #[case::always(IndexThreshold::Always, 0, 1)]
    #[case::never(IndexThreshold::Never, 0, 0)]
    fn test_adjacency_explicit_index_threshold_disables_auto_neighbour_hash(
        #[case] threshold: IndexThreshold,
        #[case] expected_neighbour_hash: usize,
        #[case] expected_index: usize,
    ) {
        let umis = umis_with_distinct(2_500, 8, 0xD1);
        let expected = AdjacencyUmiAssigner::new(1, IndexThreshold::Never)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        neighbour_hash_probe::take();
        index_probe::take();
        let ids = AdjacencyUmiAssigner::new(1, threshold)
            .with_neighbour_hash(NeighbourHash::Auto)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(neighbour_hash_probe::take(), expected_neighbour_hash, "neighbour-hash runs");
        assert_eq!(index_probe::take(), expected_index, "index builds");
        assert_eq!(ids, expected, "the path must not change molecule ids");
    }

    mod adjacency_neighbour_hash_parity {
        use super::{
            AdjacencyUmiAssigner, DEFAULT_INDEX_THRESHOLD, NeighbourHash, UmiAssigner,
            adjacency_can_have_child, adjacency_layout_counts, neighbour_hash_probe, umi_pool,
        };
        use proptest::prelude::{ProptestConfig, prop_assert, prop_assert_eq, proptest};

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            #[test]
            // At least two distinct centres, so a graph is built unless no UMI can be a child.
            fn prop_adjacency_neighbour_hash_ids_match(
                umis in umi_pool(2, 600),
                k in 0u32..=3,
            ) {
                neighbour_hash_probe::take();
                let hashed = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                    .with_neighbour_hash(NeighbourHash::Always)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Two distinct centres build a graph, so `Always` runs neighbour-hash, unless every
                // count is above the largest count's child cap: then every UMI is a root and
                // nothing is searched. The pool has no dashes, so it is one layout.
                let any_child = adjacency_layout_counts(&umis).values().all(adjacency_can_have_child);
                let runs = neighbour_hash_probe::take();
                prop_assert!((runs >= 1) == any_child, "runs={} any_child={}", runs, any_child);
                let existing = AdjacencyUmiAssigner::new(k, DEFAULT_INDEX_THRESHOLD)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                prop_assert_eq!(&hashed, &existing, "k={} umis={:?}", k, umis);
            }
        }
    }

    /// Molecule ids must be dense and ordered by each group's smallest UMI --
    /// the property that makes the index and scan paths interchangeable.
    #[test]
    fn test_edit_ids_are_dense_and_ordered_by_group_minimum() {
        let umis = umis_with_distinct(300, 8, 0xA11CE);
        let ids = SimpleErrorUmiAssigner::new(1).assign(&umis).expect("assign should succeed");

        let mut first_id_by_group_min: Vec<(Umi, String)> = Vec::new();
        let mut distinct_ids = std::collections::HashSet::new();
        let partition = partition_from_ids(&umis, &ids);
        for group in &partition {
            let id = umis
                .iter()
                .zip(&ids)
                .find(|(u, _)| *u == &group[0])
                .map(|(_, id)| format!("{id:?}"))
                .expect("group member must have an id");
            assert!(distinct_ids.insert(id.clone()), "two groups share an id");
            first_id_by_group_min.push((group[0].clone(), id));
        }

        // Sorting by group minimum must sort by id, i.e. ids were handed out in
        // ascending order of each group's smallest UMI.
        let mut by_min = first_id_by_group_min.clone();
        by_min.sort_by(|a, b| a.0.cmp(&b.0));
        let numeric = |s: &str| -> u64 {
            let digits: String = s.chars().filter(char::is_ascii_digit).collect();
            // Not `unwrap_or(0)`: if `MoleculeId`'s Debug form ever stops
            // carrying a number, every id would collapse to 0 and the ordering
            // assertion below would pass vacuously.
            digits.parse().expect("MoleculeId Debug form must contain its numeric id")
        };
        let ids_in_min_order: Vec<u64> = by_min.iter().map(|(_, id)| numeric(id)).collect();
        let mut sorted = ids_in_min_order.clone();
        sorted.sort_unstable();
        assert_eq!(ids_in_min_order, sorted, "ids are not ordered by group minimum");

        // Dense: one id per component, numbered 0..n with no gaps.
        assert_eq!(sorted, (0..sorted.len() as u64).collect::<Vec<_>>(), "ids are not dense");
    }

    /// The index must be a pure discovery optimisation: forcing it on
    /// (`--index-threshold always`) and off (`never`) must produce identical
    /// molecule ids for the same input.
    ///
    /// Each case is padded past [`MERGE_DEFER_POINT`] with filler UMIs, because
    /// the index is unreachable below it *whatever* the threshold -- merging
    /// only pauses once a position exceeds that many distinct UMIs. An earlier
    /// version of this test used 3-5 UMIs per case and silently compared the
    /// scan against itself; `assert!(distinct > MERGE_DEFER_POINT)` below keeps
    /// that from recurring.
    ///
    /// Only one mismatch is swept: the index gates on `indexes_at_edit_distance`, so at
    /// any other distance the threshold is never consulted and both sides run the
    /// identical set-merge -- the comparison would be vacuous in exactly the way the
    /// padding above exists to prevent. Both sides pin [`NeighbourHash::Never`] for the
    /// same reason: otherwise neighbour-hash would pre-empt the index. The set-merge itself
    /// is checked against an independent oracle by
    /// `test_edit_matches_brute_force_across_regimes`, and the index's recall at other
    /// distances by `test_ngram_index_matches_brute_force`.
    #[rstest]
    #[case::pure_acgt(&["AAAAAAAA", "AAAAAAAC", "AAAAAACC", "TTTTTTTT", "TTTTTTTG"])]
    #[case::all_singletons(&["AAAAAAAA", "CCCCCCCC", "GGGGGGGG", "TTTTTTTT"])]
    #[case::one_component(&["AAAAAAAA", "AAAAAAAC", "AAAAAAAG", "AAAAAAAT"])]
    #[case::duplicates(&["AAAAAAAA", "AAAAAAAA", "AAAAAAAC", "AAAAAAAC", "TTTTTTTT"])]
    // N-containing UMIs are not BitEnc-encodable and are excluded from matching
    // (`assign_with_invalid_fallback`); each gets its own id.
    #[case::n_containing(&["AAAAAAAA", "AAAAAAAN", "AAAAAAAC", "NNNNNNNN"])]
    fn test_edit_index_matches_scan(#[case] interesting: &[&str]) {
        let max_mismatches = 1;
        // Filler shares the UMI length so `check_uniform_umi_length` is happy,
        // and is far from the interesting UMIs so it forms its own components.
        let mut umis: Vec<Umi> = interesting.iter().map(|u| (*u).to_string()).collect();
        umis.extend(umis_with_distinct(MERGE_DEFER_POINT * 2, 8, 0xF11E7));

        let distinct: std::collections::HashSet<&str> =
            umis.iter().map(std::string::String::as_str).collect();
        assert!(
            distinct.len() > MERGE_DEFER_POINT,
            "case must exceed MERGE_DEFER_POINT or the index is never reached"
        );

        // `Always` and `Never` name the two sides directly, so the test cannot
        // silently compare the scan against itself the way a pair of numbers can.
        index_probe::take();
        let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(
            max_mismatches,
            IndexThreshold::Always,
        )
        .with_neighbour_hash(NeighbourHash::Never)
        .assign(&umis)
        .expect("assign should succeed");
        assert_eq!(index_probe::take(), 1, "the Always side must reach the index");
        let scanned =
            SimpleErrorUmiAssigner::new_with_index_threshold(max_mismatches, IndexThreshold::Never)
                .with_neighbour_hash(NeighbourHash::Never)
                .assign(&umis)
                .expect("assign should succeed");
        assert_eq!(indexed, scanned, "index/scan divergence at {max_mismatches} mismatch(es)");
    }

    /// A pool mixing a dashed and a plain dash layout, each past [`MERGE_DEFER_POINT`], is
    /// assigned one layout at a time, and each layout is indexed on its bases (`index_probe`
    /// records two builds). The partition must still be fgbio's.
    ///
    /// Checked against `brute_force_components`, an oracle independent of both the index and
    /// the scan, rather than only against the [`IndexThreshold::Never`] scan.
    #[test]
    fn test_edit_dashed_and_plain_layouts_indexed_match_oracle() {
        let halves = umis_with_distinct(MERGE_DEFER_POINT * 2, 4, 0xDA54);
        let dashed: Vec<Umi> = halves.iter().map(|h| format!("{h}-{h}")).collect();
        // Dashed and plain together: both have 8 bases, so the length guard is
        // satisfied, and they are two dash layouts, so each is assigned on its own.
        let plain: Vec<Umi> = umis_with_distinct(MERGE_DEFER_POINT * 2, 8, 0xBEEF);
        let umis: Vec<Umi> = dashed.into_iter().chain(plain).collect();

        index_probe::take();
        let ids = SimpleErrorUmiAssigner::new_with_index_threshold(1, 0)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(index_probe::take(), 2, "each layout must be indexed");
        assert_eq!(partition_from_ids(&umis, &ids), brute_force_components(&umis, 1));
    }

    /// A pool of dashed UMIs in one dash layout past [`EDIT_INDEX_THRESHOLD`] is indexed on its
    /// bases at the *default* threshold, so the index decision is made naturally and the paused
    /// merge it replaces is non-empty. Both the partition (against the fgbio oracle) and the
    /// molecule ids (against the [`IndexThreshold::Never`] scan) must be unchanged by indexing.
    #[test]
    fn test_edit_dashed_pool_is_indexed_at_default_threshold() {
        // Comfortably past `EDIT_INDEX_THRESHOLD` so the index is reached at the
        // default threshold, with 1-mismatch neighbours so there is real merging
        // to find.
        let umis = dashed_pool(EDIT_INDEX_THRESHOLD + 50, &[4], 0x5D45);

        let distinct: std::collections::HashSet<&str> =
            umis.iter().map(std::string::String::as_str).collect();
        assert!(
            distinct.len() >= EDIT_INDEX_THRESHOLD,
            "case must reach EDIT_INDEX_THRESHOLD or the index is never attempted"
        );

        index_probe::take();
        let ids = SimpleErrorUmiAssigner::new(1)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(index_probe::take(), 1, "the default threshold must index this pool");
        assert_eq!(partition_from_ids(&umis, &ids), brute_force_components(&umis, 1));
        let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(ids, scanned, "indexing must not change molecule ids");
    }

    /// A one-mismatch `strategy` assigner at `threshold` that discovers edges through the
    /// index or the scan only: neighbour-hash is pinned off, or it could pre-empt the index
    /// these tests are probing.
    fn index_only_assigner(
        strategy: crate::assigner::Strategy,
        threshold: IndexThreshold,
    ) -> Box<dyn UmiAssigner> {
        match strategy {
            crate::assigner::Strategy::Edit => Box::new(
                SimpleErrorUmiAssigner::new_with_index_threshold(1, threshold)
                    .with_neighbour_hash(NeighbourHash::Never),
            ),
            crate::assigner::Strategy::Adjacency => Box::new(
                AdjacencyUmiAssigner::new(1, threshold).with_neighbour_hash(NeighbourHash::Never),
            ),
            _ => strategy.new_assigner_full(1, threshold),
        }
    }

    /// A pool of `distinct` 8-base UMIs (two copies each) plus a one-base neighbour of each, so
    /// there is real merging for an index to find, with a dash inserted at each position in
    /// `dashes` (indices into the dashed string, increasing).
    fn dashed_pool(distinct: usize, dashes: &[usize], seed: u64) -> Vec<Umi> {
        let plain = umis_with_distinct(distinct, 8, seed);
        let neighbours: Vec<Umi> = plain
            .iter()
            .map(|umi| {
                let mut bytes = umi.clone().into_bytes();
                bytes[0] = if bytes[0] == b'A' { b'C' } else { b'A' };
                String::from_utf8(bytes).expect("ASCII")
            })
            .collect();
        plain
            .iter()
            .chain(&neighbours)
            .map(|umi| {
                let mut with_dashes = umi.clone();
                for &at in dashes {
                    with_dashes.insert(at, '-');
                }
                with_dashes
            })
            .collect()
    }

    /// A pool with one dash layout is indexed on its bases, exactly as a dash-free pool is:
    /// the dashes sit at the same positions in every UMI, so they cannot change a distance.
    /// The pool is past [`MERGE_DEFER_POINT`] so the edit assigner reaches its index, and
    /// [`IndexThreshold::Always`] admits it for both strategies. `index_probe` tells an index
    /// build from a fallback to the scan, which yields the same ids.
    #[rstest]
    #[case::no_dash(&[])]
    #[case::middle_dash(&[4])]
    #[case::leading_dash(&[0])]
    #[case::trailing_dash(&[8])]
    #[case::two_dashes(&[2, 7])]
    #[case::adjacent_dashes(&[4, 5])]
    fn test_single_dash_layout_pool_is_indexed(
        #[case] dashes: &[usize],
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
    ) {
        let umis = dashed_pool(MERGE_DEFER_POINT * 2, dashes, 0x1DE7);
        let assigner = index_only_assigner(strategy, IndexThreshold::Always);
        index_probe::take();
        assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 1, "{strategy:?} dashes={dashes:?}");
    }

    /// A pool that mixes dash layouts is assigned one layout at a time, and each layout's
    /// bucket is indexed on its own.
    ///
    /// The two layouts have the same length and base count (dash at 4 vs dash at 3), which
    /// `BitEnc` cannot tell apart, so the ids must also equal the [`IndexThreshold::Never`]
    /// scan's. For edit the partition must also be fgbio's: with the dash shifted by one, any
    /// cross-layout pair is at least 2 apart in string Hamming distance, so the k=1 string
    /// oracle keeps the layouts apart. (Adjacency is directional and count-gated, so its
    /// partition is not the oracle's connected components; the scan parity covers it.)
    #[rstest]
    fn test_each_dash_layout_bucket_is_indexed(
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
    ) {
        let umis: Vec<Umi> = dashed_pool(MERGE_DEFER_POINT * 2, &[4], 0xB0C1)
            .into_iter()
            .chain(dashed_pool(MERGE_DEFER_POINT * 2, &[3], 0xB0C2))
            .collect();
        let assigner = index_only_assigner(strategy, IndexThreshold::Always);
        index_probe::take();
        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 2, "{strategy:?}");
        let scanned = index_only_assigner(strategy, IndexThreshold::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(ids, scanned, "{strategy:?}: indexing must not change molecule ids");
        if strategy == crate::assigner::Strategy::Edit {
            assert_eq!(partition_from_ids(&umis, &ids), brute_force_components(&umis, 1));
        }
    }

    /// Indexing a single-layout dashed pool must be invisible in the output: the
    /// [`IndexThreshold::Always`] run (which indexes on bases) and the
    /// [`IndexThreshold::Never`] run (which scans) must return identical molecule ids, not
    /// just the same partition, for both edit and adjacency.
    mod dashed_index_parity {
        use super::{
            AdjacencyUmiAssigner, IndexThreshold, MERGE_DEFER_POINT, NeighbourHash,
            SimpleErrorUmiAssigner, Umi, UmiAssigner, encode_single_umi, index_probe,
        };
        use proptest::collection::vec;
        use proptest::option;
        use proptest::prelude::{ProptestConfig, any, prop_assert, prop_assert_eq, proptest};
        use proptest::sample::Index;
        use proptest::strategy::Strategy as PropStrategy;
        use std::collections::{HashMap, HashSet};

        /// A pool with one dash layout: UMIs of 2 to 12 bases drawn from up to 150 centres,
        /// some with one base changed (so there are neighbours to find), some lower-cased,
        /// some with an `N` (non-encodable), and the same one to three dashes (possibly
        /// adjacent, leading or trailing) inserted into every UMI.
        fn single_layout_dashed_pool() -> impl proptest::strategy::Strategy<Value = Vec<Umi>> {
            (2usize..=12)
                .prop_flat_map(|bases| {
                    (
                        vec(0..=bases, 1..=3),
                        vec(vec(0usize..4, bases), 1..150),
                        vec(
                            (any::<Index>(), option::of((any::<Index>(), 0usize..4)), 0u8..20),
                            1..400,
                        ),
                    )
                })
                .prop_map(|(mut cuts, centres, reads)| {
                    cuts.sort_unstable();
                    reads
                        .into_iter()
                        .map(|(centre, edit, flavour)| {
                            let mut umi: Vec<u8> = centres[centre.index(centres.len())]
                                .iter()
                                .map(|&base| b"ACGT"[base])
                                .collect();
                            if let Some((at, base)) = edit {
                                let at = at.index(umi.len());
                                umi[at] = b"ACGT"[base];
                            }
                            match flavour {
                                0 => umi.make_ascii_lowercase(),
                                1 => umi[0] = b'N',
                                _ => {}
                            }
                            // `cuts` are positions among the bases; inserting from the last
                            // keeps the earlier ones valid.
                            for &cut in cuts.iter().rev() {
                                umi.insert(cut, b'-');
                            }
                            String::from_utf8(umi).expect("ASCII")
                        })
                        .collect()
                })
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(300))]
            #[test]
            fn prop_dashed_index_matches_scan(umis in single_layout_dashed_pool()) {
                // Encodable UMIs counted as adjacency counts them: case-folded, one layout.
                let mut counts: HashMap<String, usize> = HashMap::new();
                for umi in umis.iter().filter(|umi| encode_single_umi(umi).is_some()) {
                    *counts.entry(umi.to_uppercase()).or_default() += 1;
                }
                let distinct: HashSet<&String> = counts.keys().collect();

                index_probe::take();
                let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Always)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Edit reaches its index only past `MERGE_DEFER_POINT` distinct UMIs.
                prop_assert_eq!(index_probe::take(), usize::from(distinct.len() > MERGE_DEFER_POINT));
                let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                prop_assert_eq!(&indexed, &scanned, "edit umis={:?}", umis);

                let indexed = AdjacencyUmiAssigner::new(1, IndexThreshold::Always)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Adjacency builds the graph, and so the index, for two or more distinct UMIs,
                // unless no UMI can be a child: a child's count must be at most its parent's
                // `count / 2 + 1`, so when the smallest count exceeds the largest count's cap,
                // every UMI is its own root and nothing is searched.
                let largest = counts.values().copied().max().unwrap_or(0);
                let smallest = counts.values().copied().min().unwrap_or(0);
                let any_child = smallest <= largest / 2 + 1;
                let builds = index_probe::take();
                prop_assert!(
                    builds == usize::from(distinct.len() > 1 && any_child),
                    "builds={builds}"
                );
                let scanned = AdjacencyUmiAssigner::new(1, IndexThreshold::Never)
                    .with_neighbour_hash(NeighbourHash::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                prop_assert_eq!(&indexed, &scanned, "adjacency umis={:?}", umis);
            }
        }
    }

    /// A UMI of four bases and 61 dashes: 65 bytes, too long for a [`DashLayout`], so every
    /// edit/adjacency assigner treats it as non-encodable (its own molecule, not length-checked).
    const LONG_DASHED: &str = "ACGT-------------------------------------------------------------";

    /// `LONG_DASHED` with its last base changed: one base from it, in the same dash layout.
    const LONG_DASHED_ONE_OFF: &str =
        "ACGA-------------------------------------------------------------";

    /// Expected grouping (groups of input indices), or the expected error-message prefix.
    type Expected = std::result::Result<Vec<Vec<usize>>, &'static str>;

    /// Groups of input indices that share a molecule, each sorted, groups sorted.
    fn index_partition(ids: &[MoleculeId]) -> Vec<Vec<usize>> {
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

    /// Asserts that `got` groups the input indices as `expected` says, or fails with an error
    /// whose message starts with the expected prefix.
    fn assert_groups(got: Result<Vec<MoleculeId>>, expected: Expected) {
        match expected {
            Ok(groups) => assert_eq!(index_partition(&got.expect("assign")), groups),
            Err(prefix) => {
                let message = format!("{:#}", got.expect_err("mixed lengths must error"));
                assert!(message.starts_with(prefix), "got: {message}");
            }
        }
    }

    /// The sequential edit or adjacency assigner with `edits` and `threshold`.
    fn dash_assigner(
        strategy: crate::assigner::Strategy,
        edits: u32,
        threshold: IndexThreshold,
    ) -> Box<dyn UmiAssigner> {
        match strategy {
            crate::assigner::Strategy::Edit => {
                Box::new(SimpleErrorUmiAssigner::new_with_index_threshold(edits, threshold))
            }
            crate::assigner::Strategy::Adjacency => {
                Box::new(AdjacencyUmiAssigner::new(edits, threshold))
            }
            crate::assigner::Strategy::Identity | crate::assigner::Strategy::Paired => {
                unreachable!("edit and adjacency only")
            }
        }
    }

    /// The edit and adjacency assigners compare a UMI only with UMIs of the same dash layout:
    /// the same dash-delimited segment lengths, empty segments counted (fgbio#1185). Encodable
    /// UMIs with more than one base count are an error (`Multiple UMI lengths`). Every UMI here
    /// appears once, except in `mixed_case`, whose case-folded counts (2 and 1) still pass the
    /// adjacency count gate (1 <= 2/2 + 1), so both strategies give the same grouping. Both
    /// index thresholds are run.
    #[rstest]
    #[case::dash_swap_k1(&["ACGT-ACGT", "ACGTA-CGT"], 1, Ok(vec![vec![0], vec![1]]))]
    #[case::three_layouts_k1(&["AC-GA", "AC-GT", "ACG-T"], 1, Ok(vec![vec![0, 1], vec![2]]))]
    #[case::bases_close_string_far(&["A-AAAA", "AA-AAC"], 1, Ok(vec![vec![0], vec![1]]))]
    #[case::string_close_across_layouts_k2(&["A-ACAA", "ACAC-A"], 2, Ok(vec![vec![0], vec![1]]))]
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
    // Case is folded before comparing: `acgt-a` and `ACGT-A` are one UMI, `ACGT-C` is one base
    // from it in the same layout (the gate admits a count of 1 under a count of 2), and
    // `acgta-` is in another layout.
    #[case::mixed_case(
        &["acgt-a", "ACGT-A", "ACGT-C", "acgta-"],
        1,
        Ok(vec![vec![0, 1, 2], vec![3]])
    )]
    #[case::over_64_bytes_is_own_molecule(&[LONG_DASHED, "ACGT"], 1, Ok(vec![vec![0], vec![1]]))]
    // Over 64 characters, two UMIs one base apart in one layout are still not corrected.
    #[case::over_64_bytes_not_corrected(
        &[LONG_DASHED, LONG_DASHED_ONE_OFF],
        1,
        Ok(vec![vec![0], vec![1]])
    )]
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
    fn test_groups_within_dash_layouts(
        #[case] umis: &[&str],
        #[case] edits: u32,
        #[case] expected: Expected,
        #[values(crate::assigner::Strategy::Edit, crate::assigner::Strategy::Adjacency)]
        strategy: crate::assigner::Strategy,
        #[values(IndexThreshold::Never, IndexThreshold::Always)] threshold: IndexThreshold,
    ) {
        assert_eq!(LONG_DASHED.len(), 65);
        assert_eq!(LONG_DASHED_ONE_OFF.len(), 65);
        let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
        assert_groups(dash_assigner(strategy, edits, threshold).assign(&umis), expected);
    }

    /// The adjacency count gate applies within a dash layout: a child joins when its count is at
    /// most its parent's count / 2 + 1, and never across layouts.
    #[rstest]
    // 2 <= 2 / 2 + 1: the gate admits.
    #[case::gate_admits_within_layout(&["ACGT-A", "ACGT-A", "ACGT-C"], 1, Ok(vec![vec![0, 1, 2]]))]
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
    fn test_adjacency_count_gate_within_dash_layouts(
        #[case] umis: &[&str],
        #[case] edits: u32,
        #[case] expected: Expected,
        #[values(IndexThreshold::Never, IndexThreshold::Always)] threshold: IndexThreshold,
    ) {
        let umis: Vec<Umi> = umis.iter().map(|umi| (*umi).to_string()).collect();
        assert_groups(AdjacencyUmiAssigner::new(edits, threshold).assign(&umis), expected);
    }

    // ==================== assign_per_layout ====================

    fn umi_vec(umis: &[&str]) -> Vec<Umi> {
        umis.iter().map(|umi| (*umi).to_string()).collect()
    }

    /// The buckets `assign_per_layout` hands its callback, in order, and the ids each input
    /// receives. Bucket order is the derived `Ord` of [`DashLayout`] (dash mask, then length;
    /// bit `i` of the mask is set when byte `i` is `-`), then the unencodable UMIs last.
    #[rstest]
    #[case::two_layouts(&["AC-GT", "ACG-T", "AC-GA"], vec![vec!["AC-GT", "AC-GA"], vec!["ACG-T"]])]
    #[case::plain_and_dashed(
        &["ACGT", "AC-GT", "ACGA"],
        vec![vec!["ACGT", "ACGA"], vec!["AC-GT"]]
    )]
    #[case::unencodable_last(
        &["ACGN", "ACG-T", "AC-GT"],
        vec![vec!["AC-GT"], vec!["ACG-T"], vec!["ACGN"]]
    )]
    #[case::case_insensitive(&["ac-gt", "AC-GA"], vec![vec!["ac-gt", "AC-GA"]])]
    #[case::empty_segments(&["ACGT-", "-ACGT"], vec![vec!["-ACGT"], vec!["ACGT-"]])]
    fn test_assign_per_layout_buckets(
        #[case] umis: &[&str],
        #[case] expected_buckets: Vec<Vec<&str>>,
    ) {
        let umis = umi_vec(umis);
        let mut buckets: Vec<Vec<Umi>> = Vec::new();
        let mut next_id = 0u64;
        let ids = assign_per_layout(&umis, |bucket| {
            buckets.push(bucket.to_vec());
            // One fresh id per bucket, so each input's id names the bucket it was in.
            let id = MoleculeId::Single(next_id);
            next_id += 1;
            Ok(vec![id; bucket.len()])
        })
        .expect("assign");
        let expected: Vec<Vec<Umi>> =
            expected_buckets.iter().map(|bucket| umi_vec(bucket)).collect();
        assert_eq!(buckets, expected);
        for (umi, id) in umis.iter().zip(&ids) {
            let bucket = buckets.iter().position(|b| b.contains(umi)).expect("in a bucket");
            assert_eq!(*id, MoleculeId::Single(bucket as u64), "{umi}");
        }
    }

    /// Encodable UMIs with more than one base count are the `Multiple UMI lengths` error, raised
    /// before any bucket is assigned; a non-encodable UMI is not checked.
    #[rstest]
    #[case::dash_vs_base(
        &["ACGT-A", "ACGTAA"],
        "Multiple UMI lengths: 5, 6 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    #[case::invalid_not_checked(
        &["AAAA", "AAA", "ACGN"],
        "Multiple UMI lengths: 3, 4 (use --min-umi-length to truncate UMIs to a common length)"
    )]
    fn test_assign_per_layout_rejects_mixed_base_counts(
        #[case] umis: &[&str],
        #[case] message: &str,
    ) {
        let mut calls = 0;
        let err = assign_per_layout(&umi_vec(umis), |bucket| {
            calls += 1;
            Ok(vec![MoleculeId::Single(0); bucket.len()])
        })
        .expect_err("mixed base counts must error");
        assert_eq!(format!("{err:#}"), message);
        assert_eq!(calls, 0);
    }

    /// An error from the callback is returned as is.
    #[test]
    fn test_assign_per_layout_propagates_callback_error() {
        let mut calls = 0;
        let err = assign_per_layout(&umi_vec(&["AC-GT", "ACG-T"]), |bucket| {
            calls += 1;
            if calls == 2 {
                anyhow::bail!("second bucket failed");
            }
            Ok(vec![MoleculeId::Single(0); bucket.len()])
        })
        .expect_err("the callback's error is returned");
        assert_eq!(format!("{err:#}"), "second bucket failed");
    }

    /// A callback that breaks the contract (the wrong number of ids for a bucket, or an id
    /// reused across buckets) is an error, not a silently wrong assignment.
    #[rstest]
    #[case::too_few_ids(
        |bucket: &[Umi]| Ok(vec![MoleculeId::Single(0); bucket.len() - 1]),
        "assign_per_layout: got 1 molecule ids for a bucket of 2 UMIs"
    )]
    #[case::too_many_ids(
        |bucket: &[Umi]| Ok(vec![MoleculeId::Single(0); bucket.len() + 1]),
        "assign_per_layout: got 3 molecule ids for a bucket of 2 UMIs"
    )]
    #[case::id_reused_across_buckets(
        |bucket: &[Umi]| Ok(vec![MoleculeId::Single(0); bucket.len()]),
        "assign_per_layout: a molecule id was returned for two dash layouts"
    )]
    fn test_assign_per_layout_rejects_a_broken_callback(
        #[case] callback: fn(&[Umi]) -> Result<Vec<MoleculeId>>,
        #[case] message: &str,
    ) {
        // The first bucket has two UMIs, so a short or long id list is caught there.
        let err = assign_per_layout(&umi_vec(&["AC-GT", "AC-GA", "ACG-T"]), callback)
            .expect_err("a broken callback must error");
        assert_eq!(format!("{err:#}"), message);
    }

    /// Same equivalence above the real threshold, on a group large enough that
    /// the index actually engages, and with genuine components to merge.
    #[test]
    fn test_edit_index_matches_scan_above_threshold() {
        // 1,000 distinct 10-mers plus a 1-mismatch neighbour for each, so the
        // relation has real edges rather than being all-singletons.
        let mut umis: Vec<Umi> = Vec::new();
        let bases = [b'A', b'C', b'G', b'T'];
        let mut rnd = xorshift(0x2545_F491_4F6C_DD1D);
        for _ in 0..1000 {
            let umi: String =
                (0..10).map(|_| bases[(rnd() % 4) as usize] as char).collect::<String>();
            let mut neighbour = umi.clone().into_bytes();
            let pos = (rnd() % 10) as usize;
            neighbour[pos] = if neighbour[pos] == b'A' { b'C' } else { b'A' };
            umis.push(umi);
            umis.push(String::from_utf8(neighbour).expect("ASCII"));
        }

        // Neighbour-hash pinned off on both sides, or it would pre-empt both the index and
        // the scan at this size.
        index_probe::take();
        let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(1, 0)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(index_probe::take(), 1, "the indexed side must build the index");
        let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, usize::MAX)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(index_probe::take(), 0, "the scanned side must not build the index");
        assert_eq!(indexed, scanned);
        // Sanity: the input really does form non-trivial components.
        let distinct_ids: std::collections::HashSet<_> = indexed.iter().collect();
        assert!(distinct_ids.len() < umis.len(), "expected merging, got all singletons");
    }

    // SimpleErrorUmiAssigner Tests
    // ========================================================================

    #[test]
    fn test_simple_error_assigner_basic() {
        let assigner = SimpleErrorUmiAssigner::new(1);
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAATT".to_string(),
            "AAAATA".to_string(),
            "TGCACC".to_string(),
            "TGCACG".to_string(),
            "GGCGGC".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Should create 3 groups
        let unique_ids: HashSet<_> = assignments.iter().collect();
        assert_eq!(unique_ids.len(), 3);
    }

    #[test]
    #[expect(clippy::similar_names, reason = "umi variable names intentionally similar")]
    fn test_simple_error_assigner_groups_by_mismatches() {
        let assigner = SimpleErrorUmiAssigner::new(1);
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAATT".to_string(),
            "AAAATA".to_string(),
            "TGCACC".to_string(),
            "TGCACG".to_string(),
            "GGCGGC".to_string(),
            "GGCGGC".to_string(),
            "GGCGGC".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);

        // Should create 3 groups
        assert_eq!(groups.len(), 3);

        // Verify the specific groupings
        let group1: HashSet<String> =
            vec!["AAAAAA".to_string(), "AAAATT".to_string(), "AAAATA".to_string()]
                .into_iter()
                .collect();
        let group2: HashSet<String> = vec!["GGCGGC".to_string()].into_iter().collect();
        let group3: HashSet<String> =
            vec!["TGCACC".to_string(), "TGCACG".to_string()].into_iter().collect();

        assert!(groups.iter().any(|g| g == &group1));
        assert!(groups.iter().any(|g| g == &group2));
        assert!(groups.iter().any(|g| g == &group3));
    }

    #[test]
    fn test_simple_error_assigner_groups_everything_with_high_edits() {
        let assigner = SimpleErrorUmiAssigner::new(6);
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAATT".to_string(),
            "AAAATA".to_string(),
            "TGCACC".to_string(),
            "TGCACG".to_string(),
            "GGCGGC".to_string(),
            "GGCGGC".to_string(),
            "GGCGGC".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);

        // With edits=6, everything should be in one group
        assert_eq!(groups.len(), 1);
    }

    #[test]
    fn test_simple_error_with_zero_edits() {
        let assigner = SimpleErrorUmiAssigner::new(0);
        let umis = vec!["AAAAAA".to_string(), "AAAAAA".to_string(), "AAAAAT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);

        // With 0 edits, should behave like identity
        assert_eq!(groups.len(), 2);
    }

    #[test]
    fn test_adjacency_with_zero_edits() {
        let assigner = AdjacencyUmiAssigner::new(0, DEFAULT_INDEX_THRESHOLD);
        let umis = vec!["AAAAAA".to_string(), "AAAAAA".to_string(), "AAAAAT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);

        // With 0 edits, only exact matches group together
        assert_eq!(groups.len(), 2);
    }

    /// The documented count rule, `child_count <= parent_count / 2 + 1` (fgbio's), at its
    /// boundary. The even-parent cases (2/2, 4/3) are the ones UMI-tools'
    /// `parent >= 2 * child - 1` would keep apart.
    #[rstest]
    #[case::two_and_two_merge(2, 2, true)]
    #[case::four_and_three_merge(4, 3, true)]
    #[case::three_and_two_merge(3, 2, true)]
    #[case::three_and_three_stay_apart(3, 3, false)]
    #[case::four_and_four_stay_apart(4, 4, false)]
    #[case::fifty_and_twenty_six_merge(50, 26, true)]
    #[case::fifty_and_twenty_seven_stay_apart(50, 27, false)]
    fn test_adjacency_count_rule_boundary(
        #[case] parent_count: usize,
        #[case] child_count: usize,
        #[case] merged: bool,
    ) {
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD);
        let mut umis = vec!["AAAAAA".to_string(); parent_count];
        umis.extend(std::iter::repeat_n("AAAAAT".to_string(), child_count));
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, false);
        assert_eq!(groups.len(), if merged { 1 } else { 2 });
    }

    /// Test for the backward capture bug fix.
    ///
    /// This tests a scenario where during BFS traversal, a child node should be able
    /// to capture an unassigned node at an earlier index. The bug was that
    /// `start_idx = search_from.max(idx + 1)` prevented searching earlier indices.
    ///
    /// Scenario with edits=1:
    /// - Node 0: count=100, UMI="AAAA"
    /// - Node 1: count=2,   UMI="CCAA" (2 edits from AAAA, 1 edit from ACAA)
    /// - Node 2: count=2,   UMI="GGGG" (4 edits from everything)
    /// - Node 3: count=2,   UMI="ACAA" (1 edit from AAAA, 1 edit from CCAA)
    ///
    /// Expected behavior:
    /// - AAAA captures ACAA (1 edit)
    /// - ACAA captures CCAA (1 edit) via backward search
    /// - Result: AAAA, ACAA, CCAA in same group; GGGG separate
    #[test]
    fn test_adjacency_backward_capture() {
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD);

        // Construct input with counts: AAAA(100), CCAA(1), GGGG(2), ACAA(2)
        // Note: CCAA count=1 so it satisfies count constraint: 1 <= ACAA_count/2+1 = 2
        let mut umis = Vec::new();
        umis.extend(std::iter::repeat_n("AAAA".to_string(), 100));
        umis.extend(std::iter::repeat_n("CCAA".to_string(), 1));
        umis.extend(std::iter::repeat_n("GGGG".to_string(), 2));
        umis.extend(std::iter::repeat_n("ACAA".to_string(), 2));

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        // AAAA, CCAA, ACAA should all have same ID
        // AAAA captures ACAA (1 edit), ACAA captures CCAA (1 edit via backward search)
        assert_eq!(
            map.get("AAAA"),
            map.get("CCAA"),
            "CCAA should be captured via ACAA intermediate"
        );
        assert_eq!(map.get("AAAA"), map.get("ACAA"), "ACAA should be captured by AAAA");

        // GGGG should be separate (4 edits from everything)
        assert_ne!(map.get("AAAA"), map.get("GGGG"), "GGGG should be separate");
    }

    // ========================================================================
    // PairedUmiAssigner Tests
    // ========================================================================

    #[test]
    fn test_paired_assigner_basic() {
        let assigner = PairedUmiAssigner::new(1);
        let umis = vec!["AAAA-CCCC".to_string(), "CCCC-AAAA".to_string()];

        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // Should have different suffixes but same base ID
        let ids: Vec<_> = assignments.iter().collect();
        assert_eq!(ids.len(), 2);

        // Extract base IDs (before the slash)
        let base_ids: HashSet<_> = ids.iter().map(|id| id.base_id_string()).collect();
        assert_eq!(base_ids.len(), 1);
    }

    #[test]
    fn test_paired_assigns_ab_and_ba_with_different_suffix() {
        let umis = vec!["AAAA-CCCC".to_string(), "CCCC-AAAA".to_string()];
        let assigner = PairedUmiAssigner::new(1);
        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // With strip_suffix=false, should be different groups
        let groups_no_strip = group_assignments(&umis, &assignments, false);
        assert_eq!(groups_no_strip.len(), 2);

        // With strip_suffix=true, should be same base group
        let groups_strip = group_assignments(&umis, &assignments, true);
        assert_eq!(groups_strip.len(), 1);
    }

    #[test]
    fn test_paired_assigns_ab_and_ba_with_errors() {
        // Original UMIs have count=3, error variants have count=1
        // Count constraint: child <= parent/2+1 means 1 <= 3/2+1=2 ✓
        let mut umis = Vec::new();
        umis.extend(std::iter::repeat_n("AAAA-CCCC".to_string(), 3));
        umis.extend(std::iter::repeat_n("CCCC-CAAA".to_string(), 1));
        umis.extend(std::iter::repeat_n("AAAA-GGGG".to_string(), 3));
        umis.extend(std::iter::repeat_n("GGGG-AAGA".to_string(), 1));

        let assigner = PairedUmiAssigner::new(1);
        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // With strip_suffix=false, should be 4 groups (each UMI string is distinct)
        let groups_no_strip = group_assignments(&umis, &assignments, false);
        assert_eq!(groups_no_strip.len(), 4);

        // With strip_suffix=true, should be 2 base groups
        // Group 1: AAAA-CCCC and CCCC-CAAA (canonically CAAA-CCCC, 1 edit from AAAA-CCCC)
        // Group 2: AAAA-GGGG and GGGG-AAGA (canonically AAGA-GGGG, 1 edit from AAAA-GGGG)
        let groups_strip = group_assignments(&umis, &assignments, true);
        assert_eq!(groups_strip.len(), 2);
    }

    #[test]
    fn test_paired_handles_errors_in_first_base_changing_lexical_ordering() {
        let mut umis = Vec::new();
        umis.extend(repeat_n("GTGT-ACAC".to_string(), 500));
        umis.extend(repeat_n("ACAC-GTGT".to_string(), 460));
        umis.extend(repeat_n("GTGT-TCAC".to_string(), 6));
        umis.extend(repeat_n("TCAC-GTGT".to_string(), 6));
        umis.extend(repeat_n("GTGT-TGAC".to_string(), 1));

        let assigner = PairedUmiAssigner::new(1);
        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // With strip_suffix=false
        let groups_no_strip = group_assignments(&umis, &assignments, false);
        assert_eq!(groups_no_strip.len(), 2);

        // Verify specific groupings
        let group1: HashSet<String> =
            vec!["GTGT-ACAC".to_string(), "GTGT-TCAC".to_string(), "GTGT-TGAC".to_string()]
                .into_iter()
                .collect();
        let group2: HashSet<String> =
            vec!["TCAC-GTGT".to_string(), "ACAC-GTGT".to_string()].into_iter().collect();

        assert!(groups_no_strip.contains(&group1));
        assert!(groups_no_strip.contains(&group2));

        // With strip_suffix=true, should all be in one base group
        let groups_strip = group_assignments(&umis, &assignments, true);
        assert_eq!(groups_strip.len(), 1);
    }

    #[test]
    fn test_paired_counts_ab_and_ba_together_when_constructing_graph() {
        // Since the graph only creates nodes where count(child) <= count(parent) / 2 + 1,
        // it should group everything together in the first set, but not in the second set.
        let mut umis1 = Vec::new();
        umis1.extend(repeat_n("AAAA-CCCC".to_string(), 256));
        umis1.extend(repeat_n("AAAA-CCCG".to_string(), 64));
        umis1.extend(repeat_n("CCCG-AAAA".to_string(), 64));

        let mut umis2 = Vec::new();
        umis2.extend(repeat_n("AAAA-CCCC".to_string(), 256));
        umis2.extend(repeat_n("AAAA-CCCG".to_string(), 128));
        umis2.extend(repeat_n("CCCG-AAAA".to_string(), 128));

        let assigner = PairedUmiAssigner::new(1);
        let assignments1 = assigner.assign(&umis1).expect("assign should succeed");
        let assignments2 = assigner.assign(&umis2).expect("assign should succeed");

        let groups1_strip = group_assignments(&umis1, &assignments1, true);
        let groups2_strip = group_assignments(&umis2, &assignments2, true);

        // umis1: combined count of AAAA-CCCG/CCCG-AAAA is 128, which is <= 256/2 + 1, so should merge
        assert_eq!(groups1_strip.len(), 1);

        // umis2: combined count of AAAA-CCCG/CCCG-AAAA is 256, which is > 256/2 + 1, so should NOT merge
        assert_eq!(groups2_strip.len(), 2);
    }

    /// The paired assigner's graph applies the same count rule,
    /// `child_count <= parent_count / 2 + 1` (fgbio's), to a child's combined A/B
    /// and B/A count, at the even-parent boundary where UMI-tools' rule differs.
    #[rstest]
    #[case::two_and_two_merge(2, 2, 0, true)]
    #[case::four_and_three_merge(4, 3, 0, true)]
    #[case::four_and_three_split_across_orientations_merge(4, 2, 1, true)]
    #[case::three_and_three_stay_apart(3, 3, 0, false)]
    #[case::four_and_four_stay_apart(4, 4, 0, false)]
    #[case::four_and_four_split_across_orientations_stay_apart(4, 2, 2, false)]
    fn test_paired_adjacency_count_rule_boundary(
        #[case] parent_count: usize,
        #[case] child_ab_count: usize,
        #[case] child_ba_count: usize,
        #[case] merged: bool,
    ) {
        let mut umis = vec!["AAAA-CCCC".to_string(); parent_count];
        umis.extend(repeat_n("AAAA-CCCG".to_string(), child_ab_count));
        umis.extend(repeat_n("CCCG-AAAA".to_string(), child_ba_count));
        let assigner = PairedUmiAssigner::new(1);
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let groups = group_assignments(&umis, &assignments, true);
        assert_eq!(groups.len(), if merged { 1 } else { 2 });
    }

    /// Port of fgbio `GroupReadsByUmiTest.scala:189` ("fail if supplied non-paired UMIs").
    /// fgbio only asserts that an `IllegalStateException` is thrown; fgumi returns an error
    /// naming the first offending UMI, pinned exactly here.
    #[test]
    fn test_paired_fails_if_supplied_non_paired_umis() {
        let umis = vec!["AAAAAAAA".to_string(), "GGGGGGGG".to_string()];
        let assigner = PairedUmiAssigner::new(1);
        let err = assigner.assign(&umis).expect_err("non-paired UMIs must be an error");
        assert_eq!(err.to_string(), "UMI AAAAAAAA is not a paired UMI");
    }

    // ========================================================================
    // PairedUmiAssigner Helper Function Tests
    // ========================================================================
    #[rstest]
    #[case("ACGT-TGCA", true, Some(("ACGT", "TGCA")), "normal paired UMI")]
    #[case("ACT-", true, Some(("ACT", "")), "empty second part")]
    #[case("-ACT", true, Some(("", "ACT")), "empty first part")]
    #[case("ACTACT", false, None, "no delimiter")]
    #[case("A-B-C", false, None, "multiple delimiters")]
    fn test_paired_split(
        #[case] umi: &str,
        #[case] should_succeed: bool,
        #[case] expected: Option<(&str, &str)>,
        #[case] description: &str,
    ) {
        let result = PairedUmiAssigner::split(umi);
        if should_succeed {
            assert!(result.is_ok(), "Failed for: {description}");
            assert_eq!(
                result.expect("split should succeed"),
                expected.expect("expected value should be Some"),
                "Failed for: {description}"
            );
        } else {
            assert!(result.is_err(), "Should have failed for: {description}");
        }
    }

    #[rstest]
    #[case("ACGT-TGCA", "TGCA-ACGT", "normal paired UMI")]
    #[case("ACT-", "-ACT", "empty second part")]
    #[case("-ACT", "ACT-", "empty first part")]
    #[case("AAAA-TTTT", "TTTT-AAAA", "symmetric UMI")]
    fn test_paired_reverse(#[case] input: &str, #[case] expected: &str, #[case] description: &str) {
        let result = PairedUmiAssigner::reverse(input);
        assert!(result.is_ok(), "Failed for: {description}");
        assert_eq!(
            result.expect("operation should succeed"),
            expected,
            "Failed for: {description}"
        );
    }

    #[rstest]
    #[case("ACGT-TGCA", "ACGT-TGCA", "already canonical")]
    #[case("TGCA-ACGT", "ACGT-TGCA", "needs reversal")]
    #[case("ACT-", "-ACT", "empty second canonicalizes to empty first")]
    #[case("-ACT", "-ACT", "empty first is canonical")]
    #[case("AAAA-TTTT", "AAAA-TTTT", "symmetric but first is lexically lower")]
    fn test_paired_canonicalize(
        #[case] input: &str,
        #[case] expected: &str,
        #[case] description: &str,
    ) {
        let result = PairedUmiAssigner::canonicalize_paired(input);
        assert!(result.is_ok(), "Failed for: {description}");
        assert_eq!(
            result.expect("operation should succeed"),
            expected,
            "Failed for: {description}"
        );
    }

    #[test]
    fn test_paired_count() {
        let umis = vec![
            "ACGT-TGCA".to_string(),
            "TGCA-ACGT".to_string(),
            "AAAA-TTTT".to_string(),
            "ACGT-TGCA".to_string(),
        ];

        let underlying: Vec<Option<usize>> =
            umis.iter().map(|umi| PairedUmiAssigner::underlying_umi_len(umi)).collect();
        assert_eq!(underlying, vec![Some(8), Some(8), Some(8), Some(8)]);

        let counts = PairedUmiAssigner::count_paired(&umis, &underlying);

        // ACGT-TGCA and TGCA-ACGT should be counted together (canonicalized to ACGT-TGCA)
        // So we should have ACGT-TGCA: 3, AAAA-TTTT: 1
        assert_eq!(counts.len(), 2);

        let mut count_map: HashMap<String, usize> = HashMap::new();
        for (umi, count, underlying_len) in counts {
            // The carried length must survive canonicalization: `TGCA-ACGT` folds into
            // `ACGT-TGCA`, and both spell the same 8 bases.
            assert_eq!(underlying_len, Some(8), "underlying length not carried for {umi}");
            count_map.insert(umi, count);
        }

        assert_eq!(count_map.get("ACGT-TGCA"), Some(&3));
        assert_eq!(count_map.get("AAAA-TTTT"), Some(&1));
    }

    /// A non-`BitEnc`-encodable UMI must carry `None` through counting, since that is what the
    /// encodability filter and the differing-length guard in `assign()` now read instead of
    /// recomputing `underlying_umi_len`.
    #[test]
    fn test_paired_count_carries_invalid_underlying_length() {
        let umis = vec![
            "ACGT-TGCA".to_string(),
            "ACGN-TGCA".to_string(), // N is not BitEnc-encodable
            "TGCA-ACGN".to_string(), // reverse of the above: same bases, still invalid
        ];
        let underlying: Vec<Option<usize>> =
            umis.iter().map(|umi| PairedUmiAssigner::underlying_umi_len(umi)).collect();
        assert_eq!(underlying, vec![Some(8), None, None]);

        let counts = PairedUmiAssigner::count_paired(&umis, &underlying);

        let by_umi: HashMap<String, Option<usize>> =
            counts.into_iter().map(|(umi, _, len)| (umi, len)).collect();
        assert_eq!(by_umi.get("ACGT-TGCA"), Some(&Some(8)));
        // The two invalid spellings canonicalize together and stay invalid.
        assert_eq!(by_umi.get("ACGN-TGCA"), Some(&None));
    }

    /// Pins the `assign()` partition for the same mixed valid/invalid input as
    /// `test_paired_count_carries_invalid_underlying_length`: the carried-length checks only
    /// exercise `count_paired`, so this asserts the intended invalid-UMI divergence end-to-end
    /// once the `None`-underlying entries are filtered out of `umi_counts`. The one encodable
    /// UMI takes the single-molecule fast path and gets a paired strand; each invalid UMI is
    /// routed to its own `Single` by `assign_with_invalid_fallback`. Crucially, the two invalid
    /// spellings that `count_paired` folds together (`ACGN-TGCA` / `TGCA-ACGN`) do *not* share a
    /// molecule here: the fallback keys on the raw (case-folded) string, not the canonical form,
    /// so distinct spellings stay isolated, as they are for the edit and adjacency assigners.
    #[test]
    fn test_paired_assign_isolates_invalid_umis_after_none_filtering() {
        let assigner = PairedUmiAssigner::new(1);
        let umis = vec![
            "ACGT-TGCA".to_string(),
            "ACGN-TGCA".to_string(), // N is not BitEnc-encodable
            "TGCA-ACGN".to_string(), // reverse of the above: same bases, still invalid
        ];

        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(ids.len(), umis.len());

        // The lone encodable UMI keeps its paired strand.
        assert!(
            matches!(ids[0], MoleculeId::PairedA(_) | MoleculeId::PairedB(_)),
            "encodable UMI must keep its paired strand; got {ids:?}"
        );
        // Each invalid UMI is isolated as its own Single.
        assert!(
            matches!(ids[1], MoleculeId::Single(_)),
            "invalid UMI must be isolated as a Single; got {ids:?}"
        );
        assert!(
            matches!(ids[2], MoleculeId::Single(_)),
            "invalid UMI must be isolated as a Single; got {ids:?}"
        );
        // No invalid UMI joins the valid molecule, and the two invalid spellings -- folded
        // together by `count_paired` but keyed by raw string in the fallback -- stay distinct.
        assert_ne!(ids[0], ids[1], "invalid UMI must not join the valid molecule");
        assert_ne!(ids[0], ids[2], "invalid UMI must not join the valid molecule");
        assert_ne!(
            ids[1], ids[2],
            "distinct invalid spellings must not share a molecule despite canonicalizing together"
        );
    }

    /// `underlying_umi_len` must stay bug-for-bug equivalent to summing
    /// `BitEnc::from_umi_str(half).len()` over the prefix-stripped halves — the definition
    /// #510's GRP-01 parity depends on — now that it scans bytes directly instead of encoding.
    /// Covers: clean and prefixed keys, both cases, non-ACGT rejection, the 32-base-per-half
    /// limit `from_umi_str` enforces, and empty halves.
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
    fn test_underlying_umi_len_matches_bitenc(#[case] key: &str, #[case] expected: Option<usize>) {
        // Reference: the pre-optimization definition, summing BitEnc encode lengths per half.
        let reference: Option<usize> = key
            .split('-')
            .map(|half| {
                let seq = half.rsplit(':').next().unwrap_or(half);
                BitEnc::from_umi_str(seq).map(|enc| enc.len())
            })
            .try_fold(0usize, |acc, len| len.map(|l| acc + l));
        assert_eq!(reference, expected, "reference disagrees with expectation for {key:?}");
        assert_eq!(
            PairedUmiAssigner::underlying_umi_len(key),
            expected,
            "underlying_umi_len diverged from BitEnc semantics for {key:?}"
        );
    }

    /// `orientation_is_ab` must equal the allocation-based `umi < reverse(umi)` it replaces, for
    /// clean UMIs, prefixed production keys, and ties. This is what selects the `PairedA` vs
    /// `PairedB` strand in the single-molecule fast path.
    #[rstest]
    #[case::clean_ab("ACGT-TGCA")]
    #[case::clean_ba("TGCA-ACGT")]
    #[case::clean_tie("ACGT-ACGT")]
    #[case::prefixed_ab("aa:ACGT-bb:TGCA")]
    #[case::prefixed_ba("bb:ACGT-aa:TGCA")]
    #[case::uneven_prefix_first_shorter("aa:ACG-bb:TGCAA")]
    #[case::first_prefix_of_second("aa:AC-bb:ACGT")]
    // A half that is a strict prefix of the other, where the extra byte (`!`, 0x21) sorts below
    // the `-` separator: the direct half comparison `first < second` diverges from
    // `umi < reverse(umi)` here. Reachable because `split`/`assign` do not reject non-ACGTN bytes.
    #[case::sub_dash_byte_in_second_half("A-A!:")]
    fn test_orientation_is_ab_matches_reverse_compare(#[case] umi: &str) {
        let reversed = PairedUmiAssigner::reverse(umi).expect("valid paired");
        let expected = umi < reversed.as_str();
        assert_eq!(
            PairedUmiAssigner::orientation_is_ab(umi),
            expected,
            "orientation_is_ab({umi:?}) diverged from `umi < reverse(umi)`"
        );
    }

    /// `reversed_matches_within` must equal `matches_within_threshold(&reverse(lhs), rhs, k)` — the
    /// allocating form it replaces in `matches_paired` — across match/mismatch, both orientations,
    /// prefixed keys, differing lengths, and threshold boundaries.
    #[rstest]
    #[case::exact_reverse("ACGT-TGCA", "TGCA-ACGT", 1)]
    #[case::one_mismatch_reverse("ACGT-TGCA", "TGCA-ACGA", 1)]
    #[case::two_mismatch_over_threshold("ACGT-TGCA", "TGCA-AGGA", 1)]
    #[case::no_match("ACGT-TGCA", "GGGG-CCCC", 1)]
    #[case::forward_not_reverse("ACGT-TGCA", "ACGT-TGCA", 1)]
    #[case::differing_length("ACGT-TGCA", "TGCA-ACG", 1)]
    #[case::prefixed("aa:ACGT-bb:TGCA", "bb:TGCA-aa:ACGT", 1)]
    #[case::threshold_zero("ACGT-TGCA", "TGCA-ACGA", 0)]
    fn test_reversed_matches_within_matches_alloc(
        #[case] lhs: &str,
        #[case] rhs: &str,
        #[case] k: usize,
    ) {
        let expected = match PairedUmiAssigner::reverse(lhs) {
            Ok(rev) => matches_within_threshold(&rev, rhs, k),
            Err(_) => false,
        };
        assert_eq!(
            PairedUmiAssigner::reversed_matches_within(lhs, rhs, k),
            expected,
            "reversed_matches_within({lhs:?},{rhs:?},{k}) diverged from reverse-then-compare"
        );
    }

    #[test]
    fn test_paired_is_same_umi() {
        let assigner = PairedUmiAssigner::new(1);

        // Same UMI
        assert!(assigner.is_same_umi("ACGT-TGCA", "ACGT-TGCA"));

        // Reversed UMI
        assert!(assigner.is_same_umi("ACGT-TGCA", "TGCA-ACGT"));

        // Different UMI
        assert!(!assigner.is_same_umi("ACGT-TGCA", "AAAA-TTTT"));
    }

    #[test]
    fn test_paired_helpers_are_case_insensitive() {
        // `assign()` folds case (see `upper_umis`); the trait helpers that make up the
        // rest of the paired assigner's public, case-insensitive contract must agree, so
        // that mixed-case callers reaching these helpers directly cannot disagree with
        // `assign()`.
        //
        // fgbio baseline: case-insensitive matching/canonicalization is what fgbio's
        // user-facing paired path does, since its `GroupReadsByUmi` CLI uppercases every UMI
        // before assignment, so lower/upper and forward/reversed spellings of one molecule
        // collapse to the same canonical form. Folding case in these helpers converges with
        // that fgbio behavior rather than diverging from it. (Confirmed by driving fgbio's
        // actual `PairedUmiAssigner` on the uppercased mixed-case inputs used below.)
        let assigner = PairedUmiAssigner::new(1);

        // is_same_umi: lower vs upper spelling of the same orientation.
        assert!(assigner.is_same_umi("acgt-tgca", "ACGT-TGCA"));
        // is_same_umi: lower vs upper spelling of the reversed orientation.
        assert!(assigner.is_same_umi("acgt-tgca", "TGCA-ACGT"));
        // is_same_umi: still distinguishes genuinely different UMIs regardless of case.
        assert!(!assigner.is_same_umi("acgt-tgca", "aaaa-tttt"));

        // canonicalize: case spelling does not change the canonical form, and reversed
        // spellings canonicalize to the same uppercase string.
        assert_eq!(assigner.canonicalize("acgt-tgca"), "ACGT-TGCA");
        assert_eq!(assigner.canonicalize("tgca-ACGT"), assigner.canonicalize("ACGT-TGCA"));
    }

    #[test]
    fn test_paired_matches() {
        let assigner = PairedUmiAssigner::new(1);

        // Exact match
        assert!(assigner.matches_paired("ACGT-TGCA", "ACGT-TGCA"));

        // Reversed match
        assert!(assigner.matches_paired("ACGT-TGCA", "TGCA-ACGT"));

        // Within 1 mismatch
        assert!(assigner.matches_paired("ACGT-TGCA", "ACTT-TGCA"));

        // Within 1 mismatch (reversed)
        assert!(assigner.matches_paired("ACGT-TGCA", "TGCA-ACTT"));

        // Too many mismatches
        assert!(!assigner.matches_paired("ACGT-TGCA", "AAAA-TTTT"));
    }

    /// Test for the backward capture bug fix in `PairedUmiAssigner`.
    ///
    /// This tests the same scenario as `test_adjacency_backward_capture` but with
    /// paired UMIs. During BFS traversal, a child node should be able to capture
    /// an unassigned node at an earlier index.
    ///
    /// Scenario with edits=1:
    /// - Root: "AAAA-XXXX" (count=100)
    /// - Target: "CCAA-XXXX" (count=1) - 2 edits from root, won't be captured by root
    /// - Intermediate: "ACAA-XXXX" (count=2) - 1 edit from root, 1 edit from target
    ///
    /// Note: Target count=1 satisfies count constraint: `1 <= intermediate_count/2+1 = 2`
    /// Expected: Root captures intermediate, intermediate captures target via backward search
    #[test]
    fn test_paired_backward_capture() {
        let assigner = PairedUmiAssigner::new(1);

        // Construct paired UMIs with the triangle inequality scenario. The second half is a
        // common, encodable sequence ("TTTT") shared by all three so the triangle inequality
        // plays out on the first half; a non-ACGT filler would (correctly) be isolated as
        // non-encodable rather than grouped (GRP-01), which is not what this test exercises.
        let mut umis = Vec::new();

        // High count root: "AAAA-TTTT"
        umis.extend(std::iter::repeat_n("AAAA-TTTT".to_string(), 100));

        // Low count target: "CCAA-TTTT" (count=1) - 2 edits from root, won't be captured by root
        umis.extend(std::iter::repeat_n("CCAA-TTTT".to_string(), 1));

        // Low count intermediate: "ACAA-TTTT" - 1 edit from root AND 1 edit from target
        umis.extend(std::iter::repeat_n("ACAA-TTTT".to_string(), 2));

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        // Helper to extract base ID (before /A or /B suffix)
        let get_base_id = |umi: &str| -> String {
            map.get(umi).expect("UMI should have an assignment").base_id_string()
        };

        // All three should have the same base ID
        // Root captures intermediate (1 edit), intermediate captures target (1 edit via backward search)
        assert_eq!(
            get_base_id("AAAA-TTTT"),
            get_base_id("CCAA-TTTT"),
            "CCAA-TTTT should be captured via ACAA-TTTT intermediate"
        );
        assert_eq!(
            get_base_id("AAAA-TTTT"),
            get_base_id("ACAA-TTTT"),
            "ACAA-TTTT should be captured by AAAA-TTTT"
        );
    }

    // The group command tags each half of a paired UMI with an orientation prefix
    // (`aa:`/`bb:` for `--edits 1`, `lower_read_umi_prefix`/`higher_read_umi_prefix`) before
    // calling `assign`, so production keys look like `"aa:ACGT-bb:TTTT"`. A UMI whose underlying
    // sequence is non-encodable (e.g. a lowercase-n / IUPAC base that bypassed the upstream
    // uppercase-N filter, here spelled with an uppercase `N`) must be isolated into its own
    // molecule -- matching the edit/adjacency policy -- not
    // string-matched into a valid neighbour. Regression for the paired-path gap in GRP-01: the
    // prefixed key is never `BitEnc`-encodable as a whole, so the isolation check must strip the
    // prefix (see `underlying_umi_len`).
    #[test]
    fn test_paired_prefixed_invalid_umi_is_isolated() {
        let assigner = PairedUmiAssigner::new(1); // prefixes "aa" / "bb"
        let umis: Vec<Umi> =
            ["aa:ACGT-bb:TTTT", "aa:ACGN-bb:TTTT"].iter().map(|s| (*s).to_string()).collect();

        let ids = assigner.assign(&umis).expect("assign should succeed");

        assert!(
            matches!(ids[0], MoleculeId::PairedA(_) | MoleculeId::PairedB(_)),
            "valid prefixed UMI keeps its paired strand; got {ids:?}"
        );
        assert!(
            matches!(ids[1], MoleculeId::Single(_)),
            "non-encodable prefixed UMI must be isolated as its own Single; got {ids:?}"
        );
        assert_ne!(
            ids[0].base_id_string(),
            ids[1].base_id_string(),
            "isolated invalid UMI must not share the valid molecule; got {ids:?}"
        );
    }

    // ========================================================================
    // Edge Case Tests
    // ========================================================================

    #[test]
    fn test_empty_umi_list() {
        let assigner = IdentityUmiAssigner::new();
        let umis: Vec<String> = vec![];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(assignments.len(), 0);
    }

    #[test]
    fn test_single_umi() {
        let assigner = IdentityUmiAssigner::new();
        let umis = vec!["ACGTACGT".to_string()];
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(assignments.len(), 1);
        // Every UMI gets an assignment (by index), verify it's not None
        assert_ne!(assignments[0], MoleculeId::None);
    }

    #[test]
    fn test_all_identical_umis() {
        let assigner = IdentityUmiAssigner::new();
        let umis = repeat_n("ACGTACGT".to_string(), 100);
        let assignments = assigner.assign(&umis).expect("assign should succeed");

        let unique_ids: HashSet<_> = assignments.iter().collect();
        assert_eq!(unique_ids.len(), 1);
    }

    #[test]
    fn test_umis_with_empty_parts_in_paired() {
        let umis = vec!["ACT-".to_string(), "-ACT".to_string(), "ACT-".to_string()];
        let assigner = PairedUmiAssigner::new(1);
        let assignments = assigner.assign(&umis).expect("assign should succeed");

        // ACT- and -ACT are reverses of each other
        let groups_strip = group_assignments(&umis, &assignments, true);
        assert_eq!(groups_strip.len(), 1);
    }

    // ========================================================================
    // Property-Based Tests
    // ========================================================================

    use proptest::prelude::*;
    use proptest::strategy::Strategy as PropStrategy;

    /// Generate a random UMI sequence of length 4-12
    fn umi_strategy() -> impl PropStrategy<Value = String> {
        "[ACGT]{4,12}".prop_map(|s| s.clone())
    }

    /// Generate a paired UMI (A-B format)
    fn paired_umi_strategy() -> impl PropStrategy<Value = String> {
        ("[ACGT]{4,8}", "[ACGT]{4,8}").prop_map(|(a, b)| format!("{a}-{b}"))
    }

    proptest! {
        /// Property: count_mismatches is symmetric
        #[test]
        fn prop_count_mismatches_symmetric(a in umi_strategy(), b in umi_strategy()) {
            assert_eq!(count_mismatches(&a, &b), count_mismatches(&b, &a));
        }

        /// Property: count_mismatches with self is always 0
        #[test]
        fn prop_count_mismatches_self_is_zero(umi in umi_strategy()) {
            assert_eq!(count_mismatches(&umi, &umi), 0);
        }

        /// Property: Identity assigner assigns same ID to duplicate UMIs
        #[test]
        fn prop_identity_assigns_duplicates_to_same_id(umi in umi_strategy()) {
            let assigner = IdentityUmiAssigner::new();
            let umis = vec![umi.clone(), umi.clone(), umi.clone()];
            let assignments = assigner.assign(&umis).expect("assign should succeed");

            // All three should have the same ID
            let ids: HashSet<_> = assignments.iter().collect();
            assert_eq!(ids.len(), 1, "Duplicate UMIs should have same ID");
        }

        /// Property: Every input UMI gets an assignment
        #[test]
        fn prop_every_umi_gets_assignment(umis in prop::collection::vec(umi_strategy(), 1..20)) {
            let assigner = IdentityUmiAssigner::new();
            let assignments = assigner.assign(&umis).expect("assign should succeed");

            // Every UMI should be in the assignments (assignments Vec has same length as input)
            assert_eq!(assignments.len(), umis.len(), "Assignments Vec should match input length");
            // Every assignment should be valid (not None)
            for (i, assignment) in assignments.iter().enumerate() {
                assert_ne!(*assignment, MoleculeId::None, "UMI at index {i} should have valid assignment");
            }
        }

        /// Property: Paired UMI reverse is reversible
        #[test]
        fn prop_paired_reverse_is_reversible(umi in paired_umi_strategy()) {
            let reversed = PairedUmiAssigner::reverse(&umi).expect("reversing paired UMI should succeed");
            let double_reversed = PairedUmiAssigner::reverse(&reversed).expect("reversing reversed UMI should succeed");
            assert_eq!(umi, double_reversed, "Reversing twice should return original");
        }

        /// Property: Paired UMI canonicalize is idempotent
        #[test]
        fn prop_paired_canonicalize_is_idempotent(umi in paired_umi_strategy()) {
            let canonical1 = PairedUmiAssigner::canonicalize_paired(&umi).expect("canonicalizing UMI should succeed");
            let canonical2 = PairedUmiAssigner::canonicalize_paired(&canonical1).expect("re-canonicalizing UMI should be idempotent");
            assert_eq!(canonical1, canonical2, "Canonicalizing twice should give same result");
        }

        /// Property: Paired UMI and its reverse have same canonical form
        #[test]
        fn prop_paired_canonicalize_matches_reverse(umi in paired_umi_strategy()) {
            let reversed = PairedUmiAssigner::reverse(&umi).expect("reversing paired UMI should succeed");
            let canonical_forward = PairedUmiAssigner::canonicalize_paired(&umi).expect("canonicalizing forward UMI should succeed");
            let canonical_reverse = PairedUmiAssigner::canonicalize_paired(&reversed).expect("canonicalizing reversed UMI should succeed");
            assert_eq!(
                canonical_forward,
                canonical_reverse,
                "UMI and its reverse should have same canonical form"
            );
        }

        /// Property: Adjacency assigner with 0 edits behaves like identity (fixed-length UMIs)
        #[test]
        fn prop_adjacency_zero_edits_like_identity(umis in prop::collection::vec("[ACGT]{8}", 1..10)) {
            let identity_assigner = IdentityUmiAssigner::new();
            let adjacency_assigner = AdjacencyUmiAssigner::new(0, DEFAULT_INDEX_THRESHOLD);

            let identity_assignments = identity_assigner.assign(&umis).expect("assign should succeed");
            let adjacency_assignments = adjacency_assigner.assign(&umis).expect("assign should succeed");

            // Should have same number of unique molecule IDs
            let identity_ids: HashSet<_> = identity_assignments.iter().collect();
            let adjacency_ids: HashSet<_> = adjacency_assignments.iter().collect();
            assert_eq!(
                identity_ids.len(),
                adjacency_ids.len(),
                "With 0 edits, adjacency should create same number of groups as identity"
            );
        }

        /// Property: matches_within_threshold is consistent with count_mismatches
        #[test]
        fn prop_matches_within_threshold_consistent(a in "[ACGT]{8}", b in "[ACGT]{8}", max in 0usize..5) {
            let mismatches = count_mismatches(&a, &b);
            let matches = matches_within_threshold(&a, &b, max);
            assert_eq!(matches, mismatches <= max, "matches_within_threshold should match count_mismatches <= threshold");
        }

        /// Property: matches_within_threshold is symmetric
        #[test]
        fn prop_matches_within_threshold_symmetric(a in "[ACGT]{8}", b in "[ACGT]{8}", max in 0usize..5) {
            assert_eq!(
                matches_within_threshold(&a, &b, max),
                matches_within_threshold(&b, &a, max),
                "matches_within_threshold should be symmetric"
            );
        }
    }

    // ========================================================================
    // matches_within_threshold Unit Tests
    // ========================================================================

    #[test]
    fn test_matches_within_threshold_exact_match() {
        assert!(matches_within_threshold("ACGT", "ACGT", 0));
        assert!(matches_within_threshold("ACGT", "ACGT", 1));
        assert!(matches_within_threshold("ACGT", "ACGT", 5));
    }

    #[test]
    fn test_matches_within_threshold_one_mismatch() {
        // One mismatch at position 3
        assert!(!matches_within_threshold("ACGT", "ACGC", 0));
        assert!(matches_within_threshold("ACGT", "ACGC", 1));
        assert!(matches_within_threshold("ACGT", "ACGC", 2));
    }

    #[test]
    fn test_matches_within_threshold_multiple_mismatches() {
        // Two mismatches
        assert!(!matches_within_threshold("ACGT", "AATT", 0));
        assert!(!matches_within_threshold("ACGT", "AATT", 1));
        assert!(matches_within_threshold("ACGT", "AATT", 2));
        assert!(matches_within_threshold("ACGT", "AATT", 3));
    }

    #[test]
    fn test_matches_within_threshold_different_lengths() {
        assert!(!matches_within_threshold("ACGT", "ACG", 5));
        assert!(!matches_within_threshold("ACG", "ACGT", 5));
        assert!(!matches_within_threshold("", "ACGT", 10));
    }

    #[test]
    fn test_matches_within_threshold_empty_strings() {
        assert!(matches_within_threshold("", "", 0));
        assert!(matches_within_threshold("", "", 5));
    }

    #[test]
    fn test_matches_within_threshold_all_mismatches() {
        // All four positions are mismatches
        assert!(!matches_within_threshold("AAAA", "TTTT", 3));
        assert!(matches_within_threshold("AAAA", "TTTT", 4));
        assert!(matches_within_threshold("AAAA", "TTTT", 5));
    }

    #[test]
    fn test_matches_within_threshold_early_exit_behavior() {
        // Test that early exit works correctly by using long strings
        // With max_mismatches=1, should return false quickly when finding 2nd mismatch
        let a = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let b = "TTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"; // 2 mismatches at start

        // Should return false without checking the whole string
        assert!(!matches_within_threshold(a, b, 1));

        // Should return true with threshold of 2
        assert!(matches_within_threshold(a, b, 2));
    }

    // ========================================================================
    // Determinism Tests
    // ========================================================================

    /// Helper to verify determinism by checking that the grouping pattern is consistent.
    /// Two assignments are structurally equal if the same UMIs get the same MI within each run.
    fn assignments_structurally_equal(
        umis_a: &[Umi],
        a: &[MoleculeId],
        umis_b: &[Umi],
        b: &[MoleculeId],
    ) -> bool {
        if a.len() != b.len() {
            return false;
        }
        let map_a = build_assignment_map(umis_a, a);
        let map_b = build_assignment_map(umis_b, b);
        if map_a.len() != map_b.len() {
            return false;
        }
        // For each pair of UMIs, check if they have the same MI in both assignments
        let keys: Vec<_> = map_a.keys().collect();
        for i in 0..keys.len() {
            for j in i + 1..keys.len() {
                let same_in_a = map_a.get(keys[i]) == map_a.get(keys[j]);
                let same_in_b = map_b.get(keys[i]) == map_b.get(keys[j]);
                if same_in_a != same_in_b {
                    return false;
                }
            }
        }
        true
    }

    #[test]
    fn test_identity_assigner_deterministic() {
        // Verify that identity assigner produces consistent groupings on repeated runs
        // (the exact MI values may differ due to internal counter, but the structure should match)
        let assigner = IdentityUmiAssigner::new();
        let umis = vec![
            "GGGGGG".to_string(),
            "AAAAAA".to_string(),
            "TTTTTT".to_string(),
            "CCCCCC".to_string(),
            "AAAAAA".to_string(),
            "GGGGGG".to_string(),
        ];

        // Run multiple times and ensure grouping patterns are identical
        let assignments1 = assigner.assign(&umis).expect("assign should succeed");
        let assignments2 = assigner.assign(&umis).expect("assign should succeed");
        let assignments3 = assigner.assign(&umis).expect("assign should succeed");

        assert!(
            assignments_structurally_equal(&umis, &assignments1, &umis, &assignments2),
            "Assignment grouping should be deterministic"
        );
        assert!(
            assignments_structurally_equal(&umis, &assignments2, &umis, &assignments3),
            "Assignment grouping should be deterministic"
        );

        // Also verify that duplicate UMIs get the same MI within each run
        let map1 = build_assignment_map(&umis, &assignments1);
        assert_eq!(map1.get("AAAAAA"), map1.get("AAAAAA"), "Same UMI should get same MI");
    }

    #[test]
    fn test_simple_error_assigner_deterministic() {
        // Verify that edit distance assigner produces consistent groupings on repeated runs
        let assigner = SimpleErrorUmiAssigner::new(1);
        let umis = vec![
            "GGGGGG".to_string(),
            "GGGGGC".to_string(), // 1 edit from GGGGGG
            "AAAAAA".to_string(),
            "AAAAAC".to_string(), // 1 edit from AAAAAA
            "TTTTTT".to_string(),
        ];

        let assignments1 = assigner.assign(&umis).expect("assign should succeed");
        let assignments2 = assigner.assign(&umis).expect("assign should succeed");
        let assignments3 = assigner.assign(&umis).expect("assign should succeed");

        assert!(
            assignments_structurally_equal(&umis, &assignments1, &umis, &assignments2),
            "Edit assigner grouping should be deterministic"
        );
        assert!(
            assignments_structurally_equal(&umis, &assignments2, &umis, &assignments3),
            "Edit assigner grouping should be deterministic"
        );

        // Verify UMIs within 1 edit get same MI
        let map1 = build_assignment_map(&umis, &assignments1);
        assert_eq!(
            map1.get("GGGGGG"),
            map1.get("GGGGGC"),
            "UMIs within edit distance should get same MI"
        );
        assert_eq!(
            map1.get("AAAAAA"),
            map1.get("AAAAAC"),
            "UMIs within edit distance should get same MI"
        );
    }

    #[test]
    fn test_adjacency_assigner_deterministic() {
        // Verify that adjacency assigner produces consistent groupings on repeated runs
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD);
        let umis = vec![
            "GGGGGG".to_string(),
            "GGGGGC".to_string(),
            "GGGGGG".to_string(),
            "AAAAAA".to_string(),
            "AAAAAC".to_string(),
            "TTTTTT".to_string(),
            "TTTTTT".to_string(),
            "TTTTTT".to_string(),
        ];

        let assignments1 = assigner.assign(&umis).expect("assign should succeed");
        let assignments2 = assigner.assign(&umis).expect("assign should succeed");
        let assignments3 = assigner.assign(&umis).expect("assign should succeed");

        assert!(
            assignments_structurally_equal(&umis, &assignments1, &umis, &assignments2),
            "Adjacency assigner grouping should be deterministic"
        );
        assert!(
            assignments_structurally_equal(&umis, &assignments2, &umis, &assignments3),
            "Adjacency assigner grouping should be deterministic"
        );
    }

    #[test]
    fn test_adjacency_equal_count_deterministic() {
        // Regression test for deterministic tie-breaking when UMIs have equal counts.
        // Without lexicographic tie-breaking in the sort, the order of equal-count UMIs
        // depends on HashMap iteration order, causing non-deterministic groupings.
        //
        // Setup: AAAAAA and AAAGAC both have count=2, AAAAAC has count=1
        // Both AAAAAA and AAAGAC are within 1 edit of AAAAAC (can capture it)
        // AAAGAC is 2 edits from AAAAAA (positions 3 and 5), so they won't be grouped together
        // With deterministic sorting, AAAAAA (lexicographically first) should capture AAAAAC
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD);
        let umis = vec![
            "AAAAAA".to_string(),
            "AAAAAA".to_string(),
            "AAAGAC".to_string(),
            "AAAGAC".to_string(),
            "AAAAAC".to_string(), // count=1, within 1 edit of both AAAAAA and AAAGAC
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        // AAAAAA should capture AAAAAC (both get same MI) because AAAAAA < AAAGAC lexicographically
        assert_eq!(
            map.get("AAAAAA"),
            map.get("AAAAAC"),
            "AAAAAA should capture AAAAAC (lexicographically first with equal count)"
        );

        // AAAGAC should be in its own group
        assert_ne!(map.get("AAAAAA"), map.get("AAAGAC"), "AAAGAC should be in a separate group");

        // Verify determinism across multiple runs
        let umis2 = vec![
            "AAAAAA".to_string(),
            "AAAAAA".to_string(),
            "AAAGAC".to_string(),
            "AAAGAC".to_string(),
            "AAAAAC".to_string(),
        ];
        let assignments2 = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD)
            .assign(&umis2)
            .expect("assign should succeed");
        assert!(
            assignments_structurally_equal(&umis, &assignments, &umis2, &assignments2),
            "Equal-count adjacency grouping should be deterministic across runs"
        );
    }

    #[test]
    fn test_adjacency_equal_count_tiebreak_is_case_insensitive() {
        // Same topology as `test_adjacency_equal_count_deterministic`, but the count-2 root
        // is spelled "AAAaAA". The equal-count tie-break must fold case: raw-byte ordering
        // sorts "AAAaAA" AFTER "AAAGAC" ('a' > 'G'), which would make AAAGAC the root and
        // capture AAAAAC; case-folded ordering sorts "AAAAAA" first, so it captures AAAAAC.
        //
        // fgbio baseline: this is an output-changing assignment path, so the grouping pinned
        // below is the one fgbio's `GroupReadsByUmi` CLI produces, not just a local choice.
        // fgbio uppercases every UMI before assignment (`canonicalize(rawTag.toUpperCase)`),
        // so it sees "AAAAAA" (not "AAAaAA") and its `sortBy((-count, umi))` tie-break makes
        // AAAAAA the root that captures AAAAAC, with AAAGAC in a separate molecule — exactly
        // the grouping asserted here. Folding case in the assigner converges with fgbio's
        // user-facing output; it does not diverge from it. (Captured by driving fgbio's actual
        // `AdjacencyUmiAssigner` on the uppercased input.)
        let assigner = AdjacencyUmiAssigner::new(1, DEFAULT_INDEX_THRESHOLD);
        let umis = vec![
            "AAAaAA".to_string(),
            "AAAaAA".to_string(),
            "AAAGAC".to_string(),
            "AAAGAC".to_string(),
            "AAAAAC".to_string(),
        ];

        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        assert_eq!(
            map.get("AAAaAA"),
            map.get("AAAAAC"),
            "case-folded tie-break: AAAaAA (== AAAAAA) should capture AAAAAC"
        );
        assert_ne!(map.get("AAAaAA"), map.get("AAAGAC"), "AAAGAC should be in a separate group");
    }

    // ==================== Index Threshold Tests ====================

    #[test]
    fn test_default_index_threshold_value() {
        // Verify the default threshold constant has the expected value
        assert_eq!(DEFAULT_INDEX_THRESHOLD, 100);
    }

    #[test]
    fn test_adjacency_index_vs_linear_produces_same_results() {
        // Generate enough UMIs to trigger index usage
        let mut umis = Vec::new();

        // Add 200 unique UMIs to exceed the default threshold
        for i in 0..200 {
            let umi = format!("{:0>8}", format!("{i:b}").replace('0', "A").replace('1', "C"));
            umis.push(umi.chars().take(8).collect::<String>());
        }

        // With index (threshold = 100, so 200 UMIs will trigger indexing)
        // Neighbour-hash pinned off on both sides, so it cannot pre-empt the index or the scan.
        let indexed_assignments = AdjacencyUmiAssigner::new(1, 100)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        // Without index (threshold = 1000, so 200 UMIs will use linear scan)
        let linear_assignments = AdjacencyUmiAssigner::new(1, 1000)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        // Both should produce structurally equivalent results
        assert!(
            assignments_structurally_equal(&umis, &indexed_assignments, &umis, &linear_assignments),
            "Index-based and linear scan should produce equivalent groupings"
        );
    }

    #[test]
    fn test_adjacency_threshold_zero_always_uses_linear() {
        // threshold=0 should never use the index (always linear scan)
        // Need enough duplicates for count gradient: child <= parent/2 + 1
        let mut umis = vec!["AAAAAAAA".to_string(); 10]; // Parent with 10 reads
        umis.push("AAAAAAAC".to_string()); // Child with 1 read (1 <= 10/2 + 1 = 6)
        umis.extend(vec!["TTTTTTTT".to_string(); 5]); // Distinct UMI

        let assignments =
            AdjacencyUmiAssigner::new(1, 0).assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        // Should still produce correct results
        assert_eq!(
            map.get("AAAAAAAA"),
            map.get("AAAAAAAC"),
            "1-mismatch UMIs should be grouped together due to count gradient"
        );
        assert_ne!(
            map.get("AAAAAAAA"),
            map.get("TTTTTTTT"),
            "Distinct UMIs should be in separate groups"
        );
    }

    #[test]
    fn test_strategy_new_assigner_full_passes_threshold() {
        // Verify that Strategy::new_assigner_full creates assigners with the correct threshold
        use crate::assigner::Strategy as UmiStrategy;

        // Need count gradient for adjacency merging: child <= parent/2 + 1
        let mut umis = vec!["AAAAAA".to_string(); 10]; // Parent with 10 reads
        umis.push("AAAAAC".to_string()); // Child with 1 read
        umis.extend(vec!["TTTTTT".to_string(); 5]); // Distinct UMI

        // Using Adjacency strategy with custom threshold
        let assigner = UmiStrategy::Adjacency.new_assigner_full(1, 100);
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let map = build_assignment_map(&umis, &assignments);

        // Verify correct grouping behavior
        assert_eq!(
            map.get("AAAAAA"),
            map.get("AAAAAC"),
            "1-mismatch UMIs should be grouped with Adjacency strategy"
        );
        assert_ne!(map.get("AAAAAA"), map.get("TTTTTT"), "Distinct UMIs should be separate");
    }

    #[test]
    fn test_strategy_new_assigner_uses_default_threshold() {
        // Verify that new_assigner uses DEFAULT_INDEX_THRESHOLD
        use crate::assigner::Strategy as UmiStrategy;

        // Use simple UMIs to verify structural equality between assigners
        let mut umis = vec!["AAAAAA".to_string(); 10];
        umis.push("AAAAAC".to_string());
        umis.extend(vec!["TTTTTT".to_string(); 5]);

        // new_assigner should use DEFAULT_INDEX_THRESHOLD
        let assigner1 = UmiStrategy::Adjacency.new_assigner(1);
        let assignments1 = assigner1.assign(&umis).expect("assign should succeed");

        // new_assigner_full with explicit DEFAULT_INDEX_THRESHOLD should produce same result
        let assigner2 = UmiStrategy::Adjacency.new_assigner_full(1, DEFAULT_INDEX_THRESHOLD);
        let assignments2 = assigner2.assign(&umis).expect("assign should succeed");

        assert!(
            assignments_structurally_equal(&umis, &assignments1, &umis, &assignments2),
            "new_assigner should use DEFAULT_INDEX_THRESHOLD"
        );
    }

    #[test]
    fn test_paired_assigner_respects_index_threshold() {
        // Verify PairedUmiAssigner passes threshold to underlying AdjacencyUmiAssigner
        // Need count gradient for adjacency merging
        let mut umis = vec!["AAAA-CCCC".to_string(); 10]; // Parent with 10 reads
        umis.push("AAAC-CCCC".to_string()); // Child with 1 read (1 mismatch in first half)
        umis.extend(vec!["TTTT-GGGG".to_string(); 5]); // Distinct UMI

        let assigner = PairedUmiAssigner::new_with_index_threshold(1, 100);
        let assignments = assigner.assign(&umis).expect("assign should succeed");
        let assignment_map = build_assignment_map(&umis, &assignments);

        // Should group the similar paired UMIs
        assert_eq!(
            assignment_map.get("AAAA-CCCC"),
            assignment_map.get("AAAC-CCCC"),
            "1-mismatch paired UMIs should be grouped due to count gradient"
        );
        assert_ne!(
            assignment_map.get("AAAA-CCCC"),
            assignment_map.get("TTTT-GGGG"),
            "Distinct paired UMIs should be separate"
        );
    }

    #[test]
    fn test_adjacency_large_dataset_with_indexing() {
        // Test with a dataset large enough to benefit from indexing
        let mut umis = Vec::new();

        // Create 150 unique UMIs - enough to trigger indexing at threshold=100
        for i in 0..150 {
            // Generate unique 8-character UMIs using base conversion
            let bases = ["A", "C", "G", "T"];
            let mut umi = String::new();
            let mut n = i;
            for _ in 0..8 {
                umi.push_str(bases[n % 4]);
                n /= 4;
            }
            umis.push(umi);
        }

        // Run with indexing (threshold=100, we have 150 UMIs)
        // Neighbour-hash pinned off on both sides, so it cannot pre-empt the index or the scan.
        let assignments_indexed = AdjacencyUmiAssigner::new(1, 100)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        // Run without indexing (threshold > 150)
        let assignments_linear = AdjacencyUmiAssigner::new(1, 200)
            .with_neighbour_hash(NeighbourHash::Never)
            .assign(&umis)
            .expect("assign should succeed");

        // Verify indexing produces same result as linear scan
        // (the actual number of groups depends on UMI edit distances)
        let groups_indexed: std::collections::HashSet<_> = assignments_indexed.iter().collect();
        let groups_linear: std::collections::HashSet<_> = assignments_linear.iter().collect();
        assert_eq!(
            groups_indexed.len(),
            groups_linear.len(),
            "Indexed and linear should produce same number of groups"
        );

        // Verify all UMIs got assigned
        assert_eq!(assignments_indexed.len(), 150, "All UMIs should be assigned");
    }

    // ==================== BkTree Unit Tests ====================

    #[test]
    fn test_bktree_new_empty() {
        let tree = BkTree::new();
        assert!(tree.is_empty());
        assert_eq!(tree.len(), 0);
    }

    #[test]
    fn test_bktree_from_umis_single() {
        let umis = vec![(0, "AAAAAAAA")];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");
        assert_eq!(tree.len(), 1);
        assert!(!tree.is_empty());
    }

    #[test]
    fn test_bktree_from_umis_multiple() {
        let umis = vec![(0, "AAAAAAAA"), (1, "CCCCCCCC"), (2, "GGGGGGGG"), (3, "TTTTTTTT")];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");
        assert_eq!(tree.len(), 4);
    }

    #[test]
    fn test_bktree_from_umis_invalid_base() {
        let umis = vec![(0, "AAAANAA")]; // N is not valid
        assert!(BkTree::from_umis(&umis).is_none());
    }

    #[test]
    fn test_bktree_find_exact_match() {
        let umis = vec![(0, "AAAAAAAA"), (1, "CCCCCCCC"), (2, "GGGGGGGG")];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");

        let results = tree.find_within("AAAAAAAA", 0);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0], (0, 0)); // index 0, distance 0
    }

    #[test]
    fn test_bktree_find_within_distance_1() {
        let umis = vec![
            (0, "AAAAAAAA"),
            (1, "AAAAAAAC"), // 1 mismatch from AAAAAAAA
            (2, "CCCCCCCC"), // 8 mismatches from AAAAAAAA
        ];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");

        let results = tree.find_within("AAAAAAAA", 1);
        assert_eq!(results.len(), 2);

        let indices: HashSet<_> = results.iter().map(|(i, _)| *i).collect();
        assert!(indices.contains(&0));
        assert!(indices.contains(&1));
        assert!(!indices.contains(&2));
    }

    #[test]
    fn test_bktree_find_no_match() {
        let umis = vec![(0, "AAAAAAAA"), (1, "CCCCCCCC")];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");

        // Query with very different UMI, distance 0
        let results = tree.find_within("TTTTTTTT", 0);
        assert!(results.is_empty());
    }

    #[test]
    fn test_bktree_find_invalid_query() {
        let umis = vec![(0, "AAAAAAAA")];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");

        // Query with invalid base returns empty
        let results = tree.find_within("AAANAAAA", 1);
        assert!(results.is_empty());
    }

    #[test]
    fn test_bktree_triangle_inequality() {
        // Test that BK-tree correctly uses triangle inequality for pruning
        let umis = vec![
            (0, "AAAAAAAA"), // root
            (1, "AAAAAAAC"), // dist 1 from root
            (2, "AAAAAACC"), // dist 2 from root
            (3, "AAAAAACG"), // dist 2 from root
            (4, "CCCCCCCC"), // dist 8 from root
        ];
        let tree = BkTree::from_umis(&umis).expect("Should build tree");

        // Find all within distance 1 of AAAAAAAC
        let results = tree.find_within("AAAAAAAC", 1);

        // Should find: AAAAAAAC (dist 0), AAAAAAAA (dist 1), AAAAAACC (dist 1)
        assert_eq!(results.len(), 3);

        let result_map: std::collections::HashMap<_, _> = results.into_iter().collect();
        assert_eq!(result_map.get(&0), Some(&1)); // AAAAAAAA, dist 1
        assert_eq!(result_map.get(&1), Some(&0)); // AAAAAAAC, dist 0
        assert_eq!(result_map.get(&2), Some(&1)); // AAAAAACC, dist 1
    }

    // ==================== NgramIndex Unit Tests ====================

    #[test]
    fn test_ngram_index_new_single() {
        let umis = vec![(0, "AAAAAAAA")];
        let index = NgramIndex::new(&umis, 1);
        assert!(index.is_some());
    }

    #[test]
    fn test_ngram_index_new_empty() {
        let umis: Vec<(usize, &str)> = vec![];
        let index = NgramIndex::new(&umis, 1);
        assert!(index.is_none());
    }

    #[test]
    fn test_ngram_index_new_invalid_base() {
        let umis = vec![(0, "AAAANAA")];
        let index = NgramIndex::new(&umis, 1);
        assert!(index.is_none());
    }

    #[test]
    fn test_ngram_index_inconsistent_lengths() {
        let umis = vec![
            (0, "AAAAAAAA"),
            (1, "CCCCCC"), // Different length
        ];
        let index = NgramIndex::new(&umis, 1);
        assert!(index.is_none());
    }

    #[test]
    fn test_ngram_index_partition_too_short() {
        // 3bp UMI with 3 mismatches = 4 partitions = 0bp each
        // partition_len = 3 / 4 = 0, which returns None
        let umis = vec![(0, "AAA")];
        let index = NgramIndex::new(&umis, 3);
        assert!(index.is_none()); // partition_len is 0
    }

    #[test]
    fn test_ngram_index_find_exact_match() {
        let umis = vec![(0, "AAAAAAAA"), (1, "CCCCCCCC"), (2, "GGGGGGGG")];
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        let results = index.find_within("AAAAAAAA", 0);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0], (0, 0));
    }

    #[test]
    fn test_ngram_index_find_within_distance_1() {
        let umis = vec![
            (0, "AAAAAAAA"),
            (1, "AAAAAAAC"), // 1 mismatch
            (2, "CCCCCCCC"), // 8 mismatches
        ];
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        let results = index.find_within("AAAAAAAA", 1);
        assert_eq!(results.len(), 2);

        let indices: HashSet<_> = results.iter().map(|(i, _)| *i).collect();
        assert!(indices.contains(&0));
        assert!(indices.contains(&1));
    }

    #[test]
    fn test_ngram_index_pigeonhole_principle() {
        // For k=1 mismatches, we have 2 partitions
        // If UMIs differ by 1, at least one partition must match
        let umis = vec![
            (0, "AAAACCCC"),
            (1, "AAAACCCG"), // 1 mismatch in second half
            (2, "GAAACCCC"), // 1 mismatch in first half
        ];
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        // Query AAAACCCC should find both 1-mismatch UMIs
        let results = index.find_within("AAAACCCC", 1);
        assert_eq!(results.len(), 3);

        let indices: HashSet<_> = results.iter().map(|(i, _)| *i).collect();
        assert!(indices.contains(&0)); // exact match
        assert!(indices.contains(&1)); // first partition matches (AAAA)
        assert!(indices.contains(&2)); // second partition matches (CCCC)
    }

    /// `NgramIndex` finds *exactly* the neighbour set, at every distance and UMI length
    /// it accepts -- no false negatives (pigeonhole) and no false positives
    /// (`find_within` re-verifies each candidate's Hamming distance).
    ///
    /// The lengths deliberately include ones that `max_mismatches + 1` does not divide.
    /// `partition_len` is a FLOOR, so the partitions leave a tail uncovered -- an 8-base
    /// UMI at k=2 covers bases 0..6 and ignores the last two. Recall survives it because
    /// pigeonhole needs only that the blocks be disjoint: `k` differences can dirty at
    /// most `k` of the `k + 1` blocks, and any difference landing in the uncovered tail
    /// simply leaves fewer to distribute.
    ///
    /// The edit strategy is gated to one mismatch on measured grounds (see
    /// `SimpleErrorUmiAssigner::indexes_at_edit_distance`), so this is the coverage that
    /// keeps that a benchmarking decision: the index is already known-correct wherever a
    /// future sweep might want to enable it.
    #[rstest]
    fn test_ngram_index_matches_brute_force(
        #[values(8, 9, 11, 12, 16)] umi_len: usize,
        #[values(0, 1, 2, 3)] max_mismatches: u32,
    ) {
        let mut distinct: Vec<Umi> = {
            let generated = umis_with_distinct(150, umi_len, 0x0FEE_D5EE);
            let mut seen = HashSet::new();
            generated.into_iter().filter(|umi| seen.insert(umi.clone())).collect()
        };

        // Plant neighbours at EXACTLY `max_mismatches` distance. Random UMIs alone leave
        // the relation empty at the longer lengths (no two random 16-mers are within 3),
        // which would make the recall half of the assertion vacuous while the test still
        // passed -- so the planted pairs are what make it load-bearing.
        let planted: Vec<Umi> = distinct
            .iter()
            .take(20)
            .map(|umi| {
                let mut bytes = umi.clone().into_bytes();
                // Every one of the first `max_mismatches` bases changes, whatever it was.
                for base in bytes.iter_mut().take(max_mismatches as usize) {
                    *base = if *base == b'A' { b'C' } else { b'A' };
                }
                String::from_utf8(bytes).expect("ASCII")
            })
            .collect();
        distinct.extend(planted);
        let distinct: Vec<&str> = {
            let mut seen = HashSet::new();
            distinct.iter().map(String::as_str).filter(|umi| seen.insert(*umi)).collect()
        };
        let indexed: Vec<(usize, &str)> = distinct.iter().copied().enumerate().collect();

        let index = NgramIndex::new(&indexed, max_mismatches)
            .expect("index must build for these lengths and distances");

        // Every unordered pair within `max_mismatches`, computed independently of the
        // index by comparing bases directly.
        let mut expected: HashSet<(usize, usize)> = HashSet::new();
        for (i, a) in distinct.iter().enumerate() {
            for (j, b) in distinct.iter().enumerate().skip(i + 1) {
                let dist = a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count();
                if dist <= max_mismatches as usize {
                    expected.insert((i, j));
                }
            }
        }

        let mut found: HashSet<(usize, usize)> = HashSet::new();
        for (i, umi) in distinct.iter().enumerate() {
            for (j, _dist) in index.find_within(umi, max_mismatches) {
                if i != j {
                    found.insert((i.min(j), i.max(j)));
                }
            }
        }

        // At zero mismatches the only neighbours would be identical strings, which a
        // distinct set cannot hold, so an empty relation there is correct -- the
        // assertion is pure precision. Everywhere else the planted pairs must show up,
        // or recall is being asserted against nothing.
        if max_mismatches > 0 {
            assert!(
                !expected.is_empty(),
                "planted neighbours vanished at len {umi_len}, {max_mismatches} mismatch(es): \
                 the recall half of this test would be vacuous"
            );
        }

        assert_eq!(
            found, expected,
            "index/brute-force disagreement at len {umi_len}, {max_mismatches} mismatch(es)"
        );
    }

    #[test]
    fn test_ngram_index_find_invalid_query() {
        let umis = vec![(0, "AAAAAAAA")];
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        // Query with invalid base returns empty
        let results = index.find_within("AAANAAAA", 1);
        assert!(results.is_empty());
    }

    #[test]
    fn test_ngram_index_find_wrong_length() {
        let umis = vec![(0, "AAAAAAAA")];
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        // Query with wrong length returns empty
        let results = index.find_within("AAAA", 1);
        assert!(results.is_empty());
    }

    #[test]
    fn test_bktree_vs_ngram_same_results() {
        // Both data structures should return the same results
        let umis = vec![
            (0, "AAAAAAAA"),
            (1, "AAAAAAAC"),
            (2, "AAAAAACT"),
            (3, "CCCCCCCC"),
            (4, "CCCCCCCT"),
            (5, "GGGGGGGG"),
        ];

        let tree = BkTree::from_umis(&umis).expect("Should build tree");
        let index = NgramIndex::new(&umis, 1).expect("Should build index");

        for (_, query) in &umis {
            let tree_results = tree.find_within(query, 1);
            let index_results = index.find_within(query, 1);

            let tree_set: HashSet<_> = tree_results.into_iter().collect();
            let index_set: HashSet<_> = index_results.into_iter().collect();

            assert_eq!(
                tree_set, index_set,
                "BkTree and NgramIndex should return same results for query {query}"
            );
        }
    }

    /// `assign_with_invalid_fallback` must mint an id only for UMIs `resolve`
    /// rejects, share one id between repeats of the same rejected UMI (case-folded),
    /// and leave resolved UMIs untouched — whatever the interleaving. The cases put
    /// rejected UMIs before, between and after resolved ones, and repeat a rejected
    /// UMI across a run of resolved ones, because that is where an eager mint (or a
    /// map built at the wrong time) shifts ids.
    ///
    /// **This asserts fgumi's intentional divergence from fgbio for invalid UMIs,
    /// not fgbio identity.** fgbio's `GroupReadsByUmi` discards every SAM record
    /// whose UMI contains an `N` *before* assignment (fgbio
    /// `GroupReadsByUmi.scala`, `filteredNsInUmi` / `discarded_ns_in_umi`), so a
    /// rejected UMI has no fgbio molecule id to be identical to. fgumi's `group`
    /// and `dedup` commands filter the same reads upstream
    /// (`src/lib/commands/group.rs`, `UmiValidation::ContainsN`), matching fgbio
    /// there; `assign_with_invalid_fallback` is the defensive backstop for a
    /// non-`BitEnc`-encodable UMI that reaches the assigner anyway. Its behavior —
    /// one `Single` molecule per distinct case-folded invalid string, never joined
    /// to a valid molecule — is a deliberate fgumi choice (it also keeps the scan
    /// and the encoded neighbour search in agreement), so this test pins that documented divergence rather than an
    /// fgbio baseline. The fgbio-identical path — valid ACGT UMIs handled by
    /// `resolve` — is covered by the per-strategy grouping tests
    /// (`test_simple_error_assigner_groups_by_mismatches`,
    /// `test_identity_assigner_groups_exact_matches`, the `test_adjacency_*` tests)
    /// and the scan-vs-pooled ports in `mod pooled` and `mod dash_parity`.
    #[rstest]
    #[case::all_resolved(&["AAAA", "CCCC"], &[] as &[&str], &[0, 1])]
    #[case::all_rejected(&["AAAN", "CCCN"], &["AAAN", "CCCN"], &[100, 101])]
    #[case::rejected_first(&["AAAN", "CCCC"], &["AAAN"], &[100, 0])]
    #[case::rejected_last(&["AAAA", "CCCN"], &["CCCN"], &[0, 100])]
    #[case::rejected_between_resolved(&["AAAA", "CCCN", "GGGG"], &["CCCN"], &[0, 100, 1])]
    #[case::repeat_rejected_after_resolved(
        &["AAAN", "CCCC", "GGGG", "AAAN"], &["AAAN"], &[100, 0, 1, 100]
    )]
    #[case::repeat_rejected_case_folded(&["aaan", "AAAN"], &["aaan", "AAAN"], &[100, 100])]
    // A repeat must not consume an id. If it did, the *next* distinct rejected UMI
    // would be minted 102 instead of 101 — the only interleaving in which a wasted
    // mint is observable, since a discarded id never appears in the output itself.
    #[case::repeat_rejected_then_new_rejected(
        &["AAAN", "AAAN", "CCCN"], &["AAAN", "CCCN"], &[100, 100, 101]
    )]
    fn test_assign_with_invalid_fallback_id_assignment(
        #[case] raw_umis: &[&str],
        #[case] rejected: &[&str],
        #[case] expected_ids: &[u64],
    ) {
        // `resolve` stands in for a real assigner: it rejects the listed UMIs and
        // hands every other one a distinct id in first-seen order, so a spurious
        // mint or a reordered mint is visible in the output vector.
        let mut resolved_ids: AHashMap<String, MoleculeId> = AHashMap::new();
        let mut next_resolved = 0u64;
        let resolve = |_: usize, umi: &str| {
            if rejected.iter().any(|r| r.eq_ignore_ascii_case(umi)) {
                return None;
            }
            Some(*resolved_ids.entry(umi.to_uppercase()).or_insert_with(|| {
                let id = MoleculeId::Single(next_resolved);
                next_resolved += 1;
                id
            }))
        };

        // Count how many times `mint` fired. `assign_with_invalid_fallback` must mint
        // exactly once per DISTINCT (case-folded) rejected UMI — never per rejected
        // occurrence — so a repeated rejection sharing its predecessor's id, and a
        // successful resolution after the final rejection, both leave the count
        // untouched. Tracked via a Cell so the counter is observable after the
        // `mint` closure is dropped at the end of the call.
        let mints = std::cell::Cell::new(0u64);
        let mint = || {
            let id = MoleculeId::Single(100 + mints.get());
            mints.set(mints.get() + 1);
            id
        };

        let umis: Vec<Umi> = raw_umis.iter().map(|u| (*u).to_string()).collect();
        let expected: Vec<MoleculeId> =
            expected_ids.iter().copied().map(MoleculeId::Single).collect();

        assert_eq!(assign_with_invalid_fallback(&umis, resolve, mint), expected);

        // Derive the expected mint count from the inputs, not from a literal: the
        // number of distinct case-folded rejected UMIs actually present in `raw_umis`.
        let expected_mints = raw_umis
            .iter()
            .filter(|u| rejected.iter().any(|r| r.eq_ignore_ascii_case(u)))
            .map(|u| u.to_uppercase())
            .collect::<std::collections::HashSet<_>>()
            .len() as u64;
        assert_eq!(
            mints.get(),
            expected_mints,
            "mint fired {} times; expected one per distinct rejected UMI ({expected_mints})",
            mints.get(),
        );
    }

    // ========================================================================
    // --index-threshold semantics
    // ========================================================================

    /// `Strategy::can_use_index` is what turns `--index-threshold always` into a
    /// command-line error, so it must name exactly the combinations that have an
    /// index code path. Identity has none; edit's and adjacency's are gated on one
    /// mismatch; paired's never runs, because its constructors decline the dash.
    #[rstest]
    #[case::identity(crate::assigner::Strategy::Identity, 0, false)]
    #[case::edit_zero_edits(crate::assigner::Strategy::Edit, 0, false)]
    #[case::edit_one_edit(crate::assigner::Strategy::Edit, 1, true)]
    #[case::edit_two_edits(crate::assigner::Strategy::Edit, 2, false)]
    #[case::adjacency_zero_edits(crate::assigner::Strategy::Adjacency, 0, false)]
    #[case::adjacency_one_edit(crate::assigner::Strategy::Adjacency, 1, true)]
    #[case::adjacency_two_edits(crate::assigner::Strategy::Adjacency, 2, false)]
    #[case::paired_one_edit(crate::assigner::Strategy::Paired, 1, false)]
    #[case::paired_two_edits(crate::assigner::Strategy::Paired, 2, false)]
    fn test_strategy_can_use_index(
        #[case] strategy: crate::assigner::Strategy,
        #[case] edits: u32,
        #[case] expected: bool,
    ) {
        assert_eq!(strategy.can_use_index(edits), expected);
    }

    /// The edit assigner indexes only at one mismatch, and no threshold overrides that:
    /// `uses_index` is the gate `assign` consults, so `Always` on a group far past
    /// `EDIT_INDEX_THRESHOLD` still yields `false` at every other distance.
    ///
    /// This is the pairing that matters, and the one whose absence let the gate and its
    /// advertisement disagree: `Strategy::can_use_index` is what the CLI validates
    /// `--index-threshold always` against, so it must equal what the assigner does at
    /// every distance, not merely at the default.
    #[rstest]
    fn test_edit_index_is_gated_to_one_mismatch(#[values(0, 1, 2, 3, 6)] max_mismatches: u32) {
        let expected = max_mismatches == 1;
        let assigner = SimpleErrorUmiAssigner::new_with_index_threshold(
            max_mismatches,
            IndexThreshold::Always,
        );

        assert_eq!(
            assigner.uses_index(EDIT_INDEX_THRESHOLD + 50),
            expected,
            "`always` must not resurrect the index at {max_mismatches} mismatch(es)"
        );
        assert_eq!(
            crate::assigner::Strategy::Edit.can_use_index(max_mismatches),
            expected,
            "`can_use_index` must report what the assigner does at {max_mismatches} \
             mismatch(es), or `--index-threshold always` validates against a fiction"
        );
    }

    /// The gate is a *measured* restriction, not a capability one -- `NgramIndex` itself
    /// serves any distance an 8-base UMI can be split into, because it partitions into
    /// `max_mismatches + 1` pieces and `find_within` re-verifies each candidate's
    /// Hamming distance. Pinned so that widening the gate stays a benchmarking question
    /// (`benches/umi_assigner_threshold.rs` sweeps one mismatch only) rather than
    /// looking like a correctness one.
    #[rstest]
    fn test_ngram_index_builds_at_every_edit_distance(#[values(0, 1, 2, 3)] max_mismatches: u32) {
        let umis = umis_with_distinct(EDIT_INDEX_THRESHOLD + 50, 8, 0xED17);
        let distinct: Vec<&Umi> = {
            let mut seen = std::collections::HashSet::new();
            umis.iter().filter(|umi| seen.insert(umi.as_str())).collect()
        };
        let indexed: Vec<(usize, &str)> =
            distinct.iter().enumerate().map(|(i, umi)| (i, umi.as_str())).collect();

        assert!(
            NgramIndex::new(&indexed, max_mismatches).is_some(),
            "the index must be buildable at {max_mismatches} mismatch(es), not declined"
        );
    }

    /// `never` reaches the edit assigner too, so no group size resurrects the index --
    /// at one mismatch, where it would otherwise have fired.
    #[test]
    fn test_edit_never_suppresses_the_index() {
        let assigner = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never);
        assert!(!assigner.uses_index(1_000_000));
    }

    /// Pins what `--index-threshold` actually does, so the CLI help can be checked
    /// against it. A bare integer is a MINIMUM group size, not a switch, so `0` turns
    /// the index fully on. `never` is the only way to turn it off.
    #[rstest]
    #[case::zero_always_indexes(IndexThreshold::MinUmis(0), 1, true)]
    #[case::zero_indexes_empty_group(IndexThreshold::MinUmis(0), 0, true)]
    #[case::below_threshold_scans(IndexThreshold::MinUmis(100), 99, false)]
    #[case::at_threshold_indexes(IndexThreshold::MinUmis(100), 100, true)]
    #[case::above_threshold_indexes(IndexThreshold::MinUmis(100), 101, true)]
    #[case::always_indexes_singleton(IndexThreshold::Always, 1, true)]
    #[case::never_skips_huge_group(IndexThreshold::Never, 1_000_000, false)]
    fn test_adjacency_index_threshold_is_a_minimum_not_a_switch(
        #[case] index_threshold: IndexThreshold,
        #[case] num_umis: usize,
        #[case] expected: bool,
    ) {
        let assigner = AdjacencyUmiAssigner::new(1, index_threshold);
        assert_eq!(assigner.uses_index(num_umis), expected);
    }

    /// `never` wins over every other consideration, including an edit distance that
    /// would otherwise index (paired) -- there is no combination that resurrects it.
    #[rstest]
    #[case::edits_one(1)]
    #[case::edits_two(2)]
    fn test_never_suppresses_the_index_at_every_edit_distance(#[case] max_mismatches: u32) {
        let adjacency = AdjacencyUmiAssigner::new(max_mismatches, IndexThreshold::Never);
        assert!(!adjacency.uses_index(1_000_000));

        let paired =
            PairedUmiAssigner::new_with_index_threshold(max_mismatches, IndexThreshold::Never);
        assert!(!paired.uses_index(1_000_000));
    }

    /// The adjacency assigner only indexes at `--edits 1`; every other value never
    /// indexes, regardless of `--index-threshold`.
    /// `build_adjacency_graph_bitenc` gates on `self.max_mismatches == 1`, and the
    /// BK-tree branch that would serve k>1 is only reachable from the generic
    /// `build_adjacency_graph` used by the paired strategy.
    #[rstest]
    #[case::edits_zero(0, false)]
    #[case::edits_one(1, true)]
    #[case::edits_two(2, false)]
    #[case::edits_three(3, false)]
    fn test_adjacency_index_requires_exactly_one_edit(
        #[case] max_mismatches: u32,
        #[case] expected: bool,
    ) {
        let assigner = AdjacencyUmiAssigner::new(max_mismatches, 100);
        assert_eq!(assigner.uses_index(1_000), expected);
    }

    /// The paired strategy is index-*eligible* at every `--edits` value (N-gram for k=1,
    /// BK-tree for k>1; only the `--index-threshold` minimum applies) — this pins that
    /// `uses_index` size gate. Eligibility is never actually realized for paired UMIs: the
    /// constructors the paired strategy uses, `NgramIndex::new` and `BkTree::from_umis`, decline
    /// their dash (see `test_paired_forms_are_never_indexed_because_of_the_dash` and
    /// `test_paired_assigner_never_builds_an_index`).
    #[rstest]
    #[case::edits_one_below_threshold(1, 99, false)]
    #[case::edits_one_at_threshold(1, 100, true)]
    #[case::edits_two_at_threshold(2, 100, true)]
    #[case::edits_three_at_threshold(3, 100, true)]
    fn test_paired_index_applies_at_every_edit_distance(
        #[case] max_mismatches: u32,
        #[case] num_umis: usize,
        #[case] expected: bool,
    ) {
        let assigner = PairedUmiAssigner::new_with_index_threshold(
            max_mismatches,
            IndexThreshold::MinUmis(100),
        );
        assert_eq!(assigner.uses_index(num_umis), expected);
    }
}

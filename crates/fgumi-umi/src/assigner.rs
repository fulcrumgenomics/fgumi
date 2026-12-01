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
//! k << u is the average number of candidates within count threshold. Multi-threaded
//! implementation available for better performance.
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
//! | Edit       | O(n * u * m)        | O(u)  | Small datasets, simple logic |
//! | Adjacency  | O(u^2 * m) worst    | O(u)  | High depth, conservative     |
//! |            | O(u log u) typical  |       | grouping                     |
//! | Paired     | O(u^2 * m) worst    | O(u)  | Duplex sequencing           |
//!
//! Where: n = total reads, u = unique UMIs, m = UMI length
//!
//! **Multi-threading**: Adjacency and Paired strategies support multi-threading via
//! `new_assigner_with_threads()`, which parallelizes the candidate matching step.
//!
//! ## Choosing a Strategy
//!
//! - **Use Identity** if: UMI quality is very high (Q35+), you want maximum speed, or
//!   you need to exactly match reference implementations.
//!
//! - **Use Edit** if: You have moderate error rates and transitive clustering is
//!   acceptable for your application. At one mismatch (`--edits 1`), once a
//!   position reaches `--index-threshold` distinct UMIs -- a numeric threshold
//!   being floored at [`EDIT_INDEX_THRESHOLD`], edit's own measured crossover --
//!   candidate neighbours come from an N-gram index rather than from the
//!   incremental set-merge, so large position groups no longer cost quadratic
//!   time. Every other `--edits` value always uses the set-merge, whatever the
//!   threshold: the crossover was measured at one mismatch, and past it the
//!   index's partitions get too short to be selective while single linkage
//!   collapses the group, which makes the scan cheaper rather than dearer.
//!
//! - **Use Adjacency** if: You have high sequencing depth (10-100x+ per molecule),
//!   need conservative error correction, or are doing variant calling where
//!   over-correction could introduce false negatives.
//!
//! - **Use Paired** if: You are processing duplex sequencing data where both strands
//!   are tagged with dual UMIs and you need strand-aware consensus calling.

use ahash::AHashMap;
use anyhow::{Result, bail, ensure};
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use std::any::Any;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::MoleculeId;
use crate::dash_layout::{DashLayout, encode_single_umi, has_uniform_dash_layout};
use fgumi_dna::BitEnc;

use crate::index_threshold::{DEFAULT_INDEX_THRESHOLD, IndexThreshold};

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
/// Deliberately far below [`EDIT_INDEX_THRESHOLD`]: the point of stopping early
/// is that whichever way the count lands, little work is in flight. Below the
/// crossover the merge resumes from here and nothing is repeated; above it, the
/// only cost is having merged this many UMIs the slow way -- a couple of
/// thousand comparisons against a job orders of magnitude larger.
///
/// Stopping *at* the crossover instead would be far worse: merging 200 UMIs is
/// most of the work for a position holding 213, so it would be paid twice.
const MERGE_DEFER_POINT: usize = 64;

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
    /// `edits == 1`; `Paired` indexes at every edit distance, N-gram for k=1 and BK-tree
    /// for k>1.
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
    #[must_use]
    pub fn can_use_index(&self, edits: u32) -> bool {
        match self {
            Strategy::Identity => false,
            Strategy::Edit => SimpleErrorUmiAssigner::indexes_at_edit_distance(edits),
            Strategy::Adjacency => AdjacencyUmiAssigner::indexes_at_edit_distance(edits),
            Strategy::Paired => true,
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
        self.new_assigner_full(edits, 1, IndexThreshold::default())
    }

    /// Create a new UMI assigner with thread count specified
    ///
    /// # Arguments
    ///
    /// * `edits` - Maximum number of mismatches allowed between UMIs
    /// * `threads` - Number of threads to use (only applies to Adjacency and Paired strategies)
    ///
    /// # Returns
    ///
    /// A boxed trait object implementing the `UmiAssigner` trait
    #[must_use]
    pub fn new_assigner_with_threads(&self, edits: u32, threads: usize) -> Box<dyn UmiAssigner> {
        self.new_assigner_full(edits, threads, IndexThreshold::default())
    }

    /// Create a new UMI assigner with all parameters specified
    ///
    /// # Arguments
    ///
    /// * `edits` - Maximum number of mismatches allowed between UMIs
    /// * `threads` - Number of threads to use (only applies to Adjacency and Paired strategies)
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
        threads: usize,
        index_threshold: T,
    ) -> Box<dyn UmiAssigner> {
        let index_threshold = index_threshold.into();
        match self {
            Strategy::Identity => {
                assert_eq!(edits, 0, "Edits should be zero when using the identity UMI assigner");
                Box::new(IdentityUmiAssigner::new())
            }
            // Edit's index crossover is further out than adjacency's, so the
            // shared `--index-threshold` is floored at `EDIT_INDEX_THRESHOLD`.
            // Asking edit for a lower value only buys a slower run; a higher one
            // is honoured.
            Strategy::Edit => Box::new(SimpleErrorUmiAssigner::new_with_index_threshold(
                edits,
                index_threshold.floored_at(EDIT_INDEX_THRESHOLD),
            )),
            Strategy::Adjacency => {
                Box::new(AdjacencyUmiAssigner::new(edits, threads, index_threshold))
            }
            Strategy::Paired => {
                Box::new(PairedUmiAssigner::new_with_threads(edits, threads, index_threshold))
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
pub fn assign_per_layout<F>(raw_umis: &[Umi], mut assign_bucket: F) -> Result<Vec<MoleculeId>>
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
/// molecule and identical strings collapse. This keeps the sequential and parallel assigners in
/// agreement on invalid UMIs (see the cross-assigner parity harness in the `parallel_assigner`
/// tests) and ensures an invalid UMI never joins a valid molecule.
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
/// UMI matching is case-insensitive: bases are folded to uppercase before comparison, so
/// this agrees with the parallel edit assigner on mixed-case input.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct SimpleErrorUmiAssigner {
    max_mismatches: u32,
    index_threshold: IndexThreshold,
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
    ///   [`IndexThreshold::Always`]. [`IndexThreshold::Never`] never indexes.
    #[must_use]
    pub fn new_with_index_threshold<T: Into<IndexThreshold>>(
        max_mismatches: u32,
        index_threshold: T,
    ) -> Self {
        Self { max_mismatches, index_threshold: index_threshold.into(), counter: AtomicU64::new(0) }
    }

    /// Whether the edit strategy consults its N-gram index at all, at `max_mismatches`.
    ///
    /// This is the single source of truth for edit's edit-distance gate: `assign` gates
    /// its defer/index branch on it, [`Self::uses_index`] folds it in, and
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
    /// position exceeds `MERGE_DEFER_POINT` distinct UMIs, and `NgramIndex::from_encoded`
    /// then declines UMIs too short to split into `max_mismatches + 1` pieces — after
    /// which the paused set-merge resumes. Dashed UMIs are indexed on their bases (see
    /// `components_via_index`); non-encodable UMIs never reach the index.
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
    fn components_via_index(&self, distinct: &[(&Umi, BitEnc)]) -> Option<Vec<BTreeSet<Umi>>> {
        debug_assert!(
            has_uniform_dash_layout(distinct.iter().map(|(umi, enc)| (umi.as_bytes(), enc.len()))),
            "the edit index compares bases only, so it must only see one dash layout"
        );
        let encoded: Vec<(usize, BitEnc)> =
            distinct.iter().enumerate().map(|(i, &(_, enc))| (i, enc)).collect();
        let index = NgramIndex::from_encoded(&encoded, self.max_mismatches)?;
        #[cfg(test)]
        index_probe::record();

        let mut components = UnionFind::new(distinct.len());
        for (i, (_, enc)) in distinct.iter().enumerate() {
            for (j, _dist) in index.find_within_encoded(enc, self.max_mismatches) {
                components.union(i, j);
            }
        }

        let mut by_root: AHashMap<usize, BTreeSet<Umi>> =
            AHashMap::with_hasher(crate::hashing::deterministic_state());
        for (i, (umi, _)) in distinct.iter().enumerate() {
            by_root.entry(components.find(i)).or_default().insert((*umi).clone());
        }
        Some(by_root.into_values().collect())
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

        // Match case-insensitively, consistent with the parallel edit assigner (which
        // uppercases before encoding). Folding case here keeps the two implementations in
        // agreement on mixed-case input; it is a no-op for the uppercase UMIs the CLI emits.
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
        // `distinct` is tracked only when indexing is possible at all, so
        // `max_mismatches != 1` pays nothing for any of this.
        //
        // `test_edit_matches_brute_force_across_regimes` checks all three
        // regimes against an independent oracle.
        //
        // The edit-distance gate is `indexes_at_edit_distance`, not a bare
        // `max_mismatches == 1` written out here, so that `Strategy::can_use_index`
        // (which the CLI validates `--index-threshold always` against) reports exactly
        // what this branch does.
        let can_index = Self::indexes_at_edit_distance(self.max_mismatches);
        let mut distinct: Vec<(&Umi, BitEnc)> = Vec::new();
        let mut seen: std::collections::HashSet<&str> =
            std::collections::HashSet::with_capacity(upper_umis.len());
        let mut umi_sets: Vec<BTreeSet<Umi>> = Vec::new();
        let mut deferred = false;

        for (idx, umi) in upper_umis.iter().enumerate() {
            // Skip invalid (non-encodable) UMIs: they cannot be reliably compared (BitEnc
            // can't represent them) and are left unassigned (MoleculeId::None), identical to
            // the parallel edit assigner. Without this, a same-length invalid UMI such as
            // "ACGN" would string-match a valid neighbour like "ACGT" within threshold and
            // silently group with it, diverging from the parallel path (which encodes with
            // BitEnc and cannot see "ACGN" at all). See the cross-assigner parity note in the
            // parallel_assigner tests module.
            let Some(encoding) = encodings[idx] else {
                continue;
            };

            // Skip duplicate UMIs - they're already in a set
            if !seen.insert(umi.as_str()) {
                continue;
            }

            if can_index {
                distinct.push((umi, encoding));

                if !deferred && distinct.len() > MERGE_DEFER_POINT {
                    // Enough diversity that this *might* end up indexed. Stop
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
            // Diverse enough for the index to pay for itself? The paused merge
            // covered at most `MERGE_DEFER_POINT` UMIs, so discarding it and
            // rebuilding every component from the index is cheap relative to the
            // position being grouped.
            let indexed = if self.uses_index(distinct.len()) {
                self.components_via_index(&distinct)
            } else {
                None
            };

            if let Some(components) = indexed {
                umi_sets = components;
            } else {
                // Below the crossover, or the index declined the input (UMIs too
                // short to partition, which in one dash layout cannot outnumber
                // `MERGE_DEFER_POINT`, so in practice never). Either way, resume the
                // merge for the UMIs set aside while counting. The set-merge is
                // incremental and order-independent, so this costs exactly what
                // it would have cost had it never paused -- no work is repeated,
                // and in particular the already-merged prefix is not rebuilt.
                for (umi, _) in &distinct[MERGE_DEFER_POINT..] {
                    Self::merge_umi_into_sets(umi, self.max_mismatches, &mut umi_sets);
                }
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
/// # Multi-threading
///
/// When threads > 1, the matching step is parallelized using rayon for better performance
/// with high UMI counts at the same genomic position.
///
/// # Thread Safety
///
/// Uses atomic counter for ID generation, making it safe to use across threads.
pub struct AdjacencyUmiAssigner {
    max_mismatches: u32,
    threads: usize,
    index_threshold: IndexThreshold,
    counter: AtomicU64,
}

impl AdjacencyUmiAssigner {
    /// Create a new adjacency UMI assigner
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed for UMIs to be adjacent
    /// * `threads` - Number of threads to use for matching (default: 1)
    /// * `index_threshold` - When a position group is matched through the N-gram index
    ///   rather than by a linear scan; see [`AdjacencyUmiAssigner::uses_index`]
    ///
    /// # Returns
    ///
    /// A new `AdjacencyUmiAssigner` instance
    #[must_use]
    pub fn new<T: Into<IndexThreshold>>(
        max_mismatches: u32,
        threads: usize,
        index_threshold: T,
    ) -> Self {
        Self {
            max_mismatches,
            threads,
            index_threshold: index_threshold.into(),
            counter: AtomicU64::new(0),
        }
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
    /// [`Self::indexes_at_edit_distance`]); every other edit distance falls back to the
    /// linear scan whatever the threshold. The edit strategy has the same condition
    /// ([`SimpleErrorUmiAssigner::uses_index`]); the paired strategy is the only one
    /// without it — see [`PairedUmiAssigner::uses_index`].
    ///
    /// Eligibility is necessary but not sufficient: `NgramIndex::from_encoded` declines
    /// UMIs too short to split into `max_mismatches + 1` pieces, and the caller then falls
    /// back to the linear scan. So `true` means "the threshold and edit-distance conditions
    /// permit indexing", not "an index was built". Dashed UMIs are indexed on their bases,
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
        let mut count_index: Vec<(usize, usize)> = Vec::new();
        let mut last_count = nodes[0].count;
        count_index.push((last_count, 0));

        for (idx, node) in nodes.iter().enumerate().skip(1) {
            if node.count != last_count {
                count_index.push((node.count, idx));
                last_count = node.count;
            }
        }

        let mut roots = Vec::new();
        let mut queue = VecDeque::new();

        // Create thread pool once for parallel matching (if threads > 1)
        let pool = if self.threads > 1 {
            Some(
                ThreadPoolBuilder::new()
                    .num_threads(self.threads)
                    .build()
                    .expect("Failed to create thread pool"),
            )
        } else {
            None
        };

        // Try to build index for fast candidate search (if enough UMIs)
        let ngram_index = self.ngram_index_bitenc(umi_counts);

        // For k>1, we could use BK-tree, but for now use linear scan with BitEnc
        // (BK-tree uses strings internally, so we'd need to refactor it too)

        // Build adjacency graph
        for root_idx in 0..nodes.len() {
            if nodes[root_idx].assigned {
                continue;
            }

            roots.push(root_idx);
            queue.push_back(root_idx);

            while let Some(idx) = queue.pop_front() {
                nodes[idx].assigned = true;

                let max_child_count = nodes[idx].count / 2 + 1;

                // Find where to start searching (for count constraint).
                // count_index is sorted by descending count; binary search for the
                // first entry with count <= max_child_count.
                let ci_pos = count_index.partition_point(|(count, _)| *count > max_child_count);
                let search_from =
                    if ci_pos < count_index.len() { count_index[ci_pos].1 } else { nodes.len() };

                if search_from < nodes.len() {
                    let parent_enc = &umi_counts[idx].0;

                    // Find matching children using index or linear scan
                    let matching_indices: Vec<usize> = if let Some(ref index) = ngram_index {
                        // N-gram accelerated search
                        let candidates = index.find_within_encoded(parent_enc, self.max_mismatches);
                        candidates
                            .into_iter()
                            .filter_map(|(child_idx, _dist)| {
                                if !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= max_child_count
                                {
                                    Some(child_idx)
                                } else {
                                    None
                                }
                            })
                            .collect()
                    } else if let Some(ref pool) = pool {
                        // Parallel linear search using BitEnc hamming distance
                        let start_idx = search_from;
                        let max_mm = self.max_mismatches;
                        pool.install(|| {
                            (start_idx..nodes.len())
                                .into_par_iter()
                                .filter(|&child_idx| {
                                    !nodes[child_idx].assigned
                                        && nodes[child_idx].count <= max_child_count
                                        && parent_enc.hamming_distance(&umi_counts[child_idx].0)
                                            <= max_mm
                                })
                                .collect()
                        })
                    } else {
                        // Sequential linear search using BitEnc hamming distance
                        let start_idx = search_from;
                        (start_idx..nodes.len())
                            .filter(|&child_idx| {
                                !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= max_child_count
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
    ///
    /// # Returns
    ///
    /// Tuple of (nodes, roots) where nodes is the built graph and roots are the root indices
    #[expect(clippy::too_many_lines, reason = "complex graph-building algorithm with profiling")]
    fn build_adjacency_graph<F>(
        &self,
        umi_counts: &[(Umi, usize, Option<usize>)],
        matcher: F,
    ) -> (Vec<Node>, Vec<usize>)
    where
        F: Fn(&str, &str) -> bool + Sync,
    {
        // Build nodes (UMI is not stored; use node index to look up from umi_counts)
        let mut nodes: Vec<Node> = umi_counts
            .iter()
            .map(|(_, count, _)| Node { count: *count, children: Vec::new(), assigned: false })
            .collect();

        // Build count index lookup for optimization
        let mut count_index: Vec<(usize, usize)> = Vec::new();
        let mut last_count = nodes[0].count;
        count_index.push((last_count, 0));

        for (idx, node) in nodes.iter().enumerate().skip(1) {
            if node.count != last_count {
                count_index.push((node.count, idx));
                last_count = node.count;
            }
        }

        let mut roots = Vec::new();
        let mut queue = VecDeque::new();

        // Create thread pool once for parallel matching (if threads > 1)
        let pool = if self.threads > 1 {
            Some(
                ThreadPoolBuilder::new()
                    .num_threads(self.threads)
                    .build()
                    .expect("Failed to create thread pool"),
            )
        } else {
            None
        };

        // Try to build index for fast candidate search (if enough UMIs).
        // Unlike `build_adjacency_graph_bitenc`, this path indexes at every edit
        // distance: N-gram for k=1 (most efficient), BK-tree for k>1. Only the
        // `index_threshold` minimum applies -- see `PairedUmiAssigner::uses_index`,
        // which reports this same `index_admits` gate.
        let (ngram_index, bktree) = if self.index_admits(nodes.len()) {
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

                let max_child_count = nodes[idx].count / 2 + 1;

                // Find where to start searching (for count constraint).
                // count_index is sorted by descending count; binary search for the
                // first entry with count <= max_child_count.
                let ci_pos = count_index.partition_point(|(count, _)| *count > max_child_count);
                let search_from =
                    if ci_pos < count_index.len() { count_index[ci_pos].1 } else { nodes.len() };

                if search_from < nodes.len() {
                    let parent_umi = &umi_counts[idx].0;

                    // Find matching children using index (N-gram or BK-tree) or linear scan
                    let matching_indices: Vec<usize> = if let Some(ref index) = ngram_index {
                        // N-gram accelerated search: candidates already verified by distance
                        // No need to call matcher() again - find_within() already checked Hamming distance
                        let candidates = index.find_within(parent_umi, self.max_mismatches);
                        candidates
                            .into_iter()
                            .filter_map(|(child_idx, _dist)| {
                                if !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= max_child_count
                                {
                                    Some(child_idx)
                                } else {
                                    None
                                }
                            })
                            .collect()
                    } else if let Some(ref tree) = bktree {
                        // BK-tree accelerated search: candidates already verified by distance
                        // No need to call matcher() again - find_within() already checked Hamming distance
                        let candidates = tree.find_within(parent_umi, self.max_mismatches);
                        candidates
                            .into_iter()
                            .filter_map(|(child_idx, _dist)| {
                                if !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= max_child_count
                                {
                                    Some(child_idx)
                                } else {
                                    None
                                }
                            })
                            .collect()
                    } else if let Some(ref pool) = pool {
                        // Parallel linear search using the custom pool
                        let start_idx = search_from;
                        pool.install(|| {
                            (start_idx..nodes.len())
                                .into_par_iter()
                                .filter(|&child_idx| {
                                    // Check cheap conditions first (assigned, count) before expensive matcher
                                    !nodes[child_idx].assigned
                                        && nodes[child_idx].count <= max_child_count
                                        && matcher(parent_umi, &umi_counts[child_idx].0)
                                })
                                .collect()
                        })
                    } else {
                        // Sequential linear search
                        let start_idx = search_from;
                        (start_idx..nodes.len())
                            .filter(|&child_idx| {
                                // Check cheap conditions first (assigned, count) before expensive matcher
                                !nodes[child_idx].assigned
                                    && nodes[child_idx].count <= max_child_count
                                    && matcher(parent_umi, &umi_counts[child_idx].0)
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
/// # Case sensitivity
///
/// UMI counting, matching, and strand assignment are all case-insensitive: bases are folded
/// to uppercase before processing, so this agrees with the parallel paired assigner on
/// mixed-case input.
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
        Self::new_with_threads(max_mismatches, 1, DEFAULT_INDEX_THRESHOLD)
    }

    /// Create a new paired UMI assigner with specified thread count
    ///
    /// # Arguments
    ///
    /// * `max_mismatches` - Maximum number of mismatches allowed for UMIs to be adjacent
    /// * `threads` - Number of threads to use for matching
    /// * `index_threshold` - When a position group is matched through an index rather
    ///   than by a linear scan; see [`PairedUmiAssigner::uses_index`]
    ///
    /// # Returns
    ///
    /// A new `PairedUmiAssigner` instance
    #[must_use]
    pub fn new_with_threads<T: Into<IndexThreshold>>(
        max_mismatches: u32,
        threads: usize,
        index_threshold: T,
    ) -> Self {
        let prefix_len = max_mismatches as usize + 1;
        Self {
            adjacency: AdjacencyUmiAssigner::new(max_mismatches, threads, index_threshold),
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
    /// this returns `true` above the size threshold, the paired strategy in practice **always**
    /// runs its reverse-aware linear scan — see the
    /// `test_paired_forms_are_never_indexed_because_of_the_dash` and
    /// `test_paired_assigner_never_builds_an_index` regression tests. (That linear scan is what
    /// keeps it reverse-aware: the indexed candidate search is forward-Hamming only.)
    #[must_use]
    pub fn uses_index(&self, num_umis: usize) -> bool {
        self.adjacency.index_admits(num_umis)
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

    /// Base length of the underlying (prefix-stripped) UMI, or `None` if it is not
    /// `BitEnc`-encodable (some base is not `A`/`C`/`G`/`T`).
    ///
    /// The group command tags each half of a paired UMI with an orientation prefix
    /// ([`lower_read_umi_prefix`](Self::lower_read_umi_prefix) /
    /// [`higher_read_umi_prefix`](Self::higher_read_umi_prefix), e.g. `aa:`/`bb:`) before
    /// calling [`assign`](UmiAssigner::assign), so a production key looks like
    /// `"aa:ACGT-bb:TTTT"`. DNA never contains `:`, so the sequence portion of each
    /// dash-delimited half is the text after the last `:` (and the whole half when no prefix
    /// was added, e.g. the clean UMIs the unit tests and the cross-assigner parity harness
    /// pass). Returns the summed base count of both halves (dashes excluded) when every base of
    /// both halves is `ACGT` and neither half exceeds 32 bases.
    ///
    /// The parallel paired assigner applies the same rule, so both assigners group and
    /// length-check the same UMIs. A pair over 32 bases in total passes it even though it has no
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
        // case-insensitive, matching the parallel paired assigner (which canonicalizes to
        // uppercase). The CLI already emits uppercase UMIs, so when no input UMI contains a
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
        // length guard, the `umi_counts.len() == 1` fast path, and adjacency grouping. The edit
        // and adjacency sequential assigners and the parallel paired assigner all group only
        // encodable UMIs and route each distinct invalid UMI to its own `Single` molecule via
        // `assign_with_invalid_fallback`; the paired sequential path must match so grouping does
        // not depend on `--threads` (GRP-01 parity). The check is prefix-aware
        // (`underlying_umi_len`) because production keys carry an orientation prefix
        // (`aa:ACGT-bb:TTTT`) that is never encodable as-is — a whole-key `BitEnc` check would
        // wrongly isolate every molecule. Without this filter an invalid canonical UMI would take
        // the fast path and get `PairedA`/`PairedB`, and a *same-length* invalid neighbour
        // (`ACGN-TTTT` beside `ACGT-TTTT`) would string-match into a valid molecule's adjacency
        // tree, while the parallel path isolates it.
        umi_counts.retain(|(_, _, underlying_len)| underlying_len.is_some());
        umi_counts.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        // All UMIs were invalid: give each distinct invalid string its own molecule, matching the
        // parallel paired assigner's `all_invalid_molecule_ids` and the other sequential
        // assigners' all-invalid branch.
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
        // at 32 bases, as in the parallel paired assigner. Because it strips the prefix, this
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
            // matching the parallel paired assigner. Strand is by the UMI's own orientation.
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

        // Build adjacency graph using the shared helper with our paired matcher
        let (nodes, roots) = self
            .adjacency
            .build_adjacency_graph(&umi_counts, |lhs, rhs| self.matches_paired(lhs, rhs));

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
        // gets its own molecule (see `assign_with_invalid_fallback`), matching the parallel
        // paired assigner. An unencodable UMI has no valid strand, so it is a plain `Single`.
        Ok(assign_with_invalid_fallback(
            upper_umis,
            |_, umi| umi_to_id.get(umi).copied(),
            || MoleculeId::Single(self.adjacency.next_id()),
        ))
    }

    fn is_same_umi(&self, a: &str, b: &str) -> bool {
        // Fold case so this helper matches `assign()` (which works on `upper_umis`) and the
        // parallel paired canonicalizer; mixed-case callers must not disagree.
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
        // uppercase canonical form, matching `assign()` and the parallel paired assigner.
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
        let assigner = strategy.new_assigner_full(1, 1, 100);
        let err = assigner.assign(&umis).expect_err("differing UMI lengths must be an error");
        assert_eq!(err.to_string(), expected);
    }

    /// GRP-01 parity: a non-`BitEnc`-encodable UMI (invalid bases) whose base length differs
    /// from the valid UMIs must NOT trip the differing-length guard. The sequential paths now
    /// exclude non-encodable UMIs from the length check the same way the parallel assigners do
    /// (they never see them), then give the invalid UMI its own molecule -- identical to the
    /// parallel assigner, and enforced by the cross-assigner parity harness
    /// `test_sequential_and_parallel_assigners_induce_same_partition`. Before this fix the
    /// sequential `Edit`/`Paired` paths panicked on `["AAAA", "NNN"]`-style input while the
    /// parallel paths continued on the valid subset. Differing-length *valid* UMIs are still an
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
        let assigner = strategy.new_assigner_full(1, 1, 100);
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
        let assigner = strategy.new_assigner_full(edits, 1, 100);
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
            PairedUmiAssigner::new_with_threads(max_mismatches, 1, IndexThreshold::Always);
        assert!(assigner.uses_index(umis.len()), "the pool must be index-eligible");
        index_probe::take();
        assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 0, "the paired assigner must not build an index");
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

    /// Deterministic UMIs with a controllable number of distinct sequences, so a
    /// test can land in a chosen regime.
    fn umis_with_distinct(target_distinct: usize, umi_len: usize, seed: u64) -> Vec<Umi> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut state = seed | 1;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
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
    /// Both edit distances are swept because they take different paths: `can_index` gates
    /// on `indexes_at_edit_distance`, so one mismatch reaches the index above the
    /// threshold while two is always the pure set-merge. Unlike the index/scan parity
    /// test, this one is non-vacuous either way -- the oracle is independent of both
    /// paths.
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
    ) {
        let umis = umis_with_distinct(target_distinct, 8, 0x51ED ^ target_distinct as u64);
        let ids = SimpleErrorUmiAssigner::new(edits).assign(&umis).expect("assign should succeed");
        assert_eq!(
            partition_from_ids(&umis, &ids),
            brute_force_components(&umis, edits),
            "regime mismatch at {target_distinct} distinct, edits={edits}"
        );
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
    /// Only one mismatch is swept: `can_index` gates on `indexes_at_edit_distance`, so at
    /// any other distance the threshold is never consulted and both sides run the
    /// identical set-merge -- the comparison would be vacuous in exactly the way the
    /// padding above exists to prevent. The set-merge itself is checked against an
    /// independent oracle by `test_edit_matches_brute_force_across_regimes`, and the
    /// index's recall at other distances by `test_ngram_index_matches_brute_force`.
    #[rstest]
    #[case::pure_acgt(&["AAAAAAAA", "AAAAAAAC", "AAAAAACC", "TTTTTTTT", "TTTTTTTG"])]
    #[case::all_singletons(&["AAAAAAAA", "CCCCCCCC", "GGGGGGGG", "TTTTTTTT"])]
    #[case::one_component(&["AAAAAAAA", "AAAAAAAC", "AAAAAAAG", "AAAAAAAT"])]
    #[case::duplicates(&["AAAAAAAA", "AAAAAAAA", "AAAAAAAC", "AAAAAAAC", "TTTTTTTT"])]
    // N-containing UMIs are not BitEnc-encodable and are excluded from matching
    // (deliberate parity with the parallel assigner); each gets its own id.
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
        let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(
            max_mismatches,
            IndexThreshold::Always,
        )
        .assign(&umis)
        .expect("assign should succeed");
        let scanned =
            SimpleErrorUmiAssigner::new_with_index_threshold(max_mismatches, IndexThreshold::Never)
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
        let ids = SimpleErrorUmiAssigner::new(1).assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 1, "the default threshold must index this pool");
        assert_eq!(partition_from_ids(&umis, &ids), brute_force_components(&umis, 1));
        let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never)
            .assign(&umis)
            .expect("assign should succeed");
        assert_eq!(ids, scanned, "indexing must not change molecule ids");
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
        let assigner = strategy.new_assigner_full(1, 1, IndexThreshold::Always);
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
        let assigner = strategy.new_assigner_full(1, 1, IndexThreshold::Always);
        index_probe::take();
        let ids = assigner.assign(&umis).expect("assign should succeed");
        assert_eq!(index_probe::take(), 2, "{strategy:?}");
        let scanned = strategy
            .new_assigner_full(1, 1, IndexThreshold::Never)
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
            AdjacencyUmiAssigner, IndexThreshold, MERGE_DEFER_POINT, SimpleErrorUmiAssigner, Umi,
            UmiAssigner, encode_single_umi, index_probe,
        };
        use proptest::collection::vec;
        use proptest::option;
        use proptest::prelude::{ProptestConfig, any, prop_assert, prop_assert_eq, proptest};
        use proptest::sample::Index;
        use proptest::strategy::Strategy as _;
        use std::collections::HashSet;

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
                let distinct: HashSet<String> = umis
                    .iter()
                    .map(|umi| umi.to_uppercase())
                    .filter(|umi| encode_single_umi(umi).is_some())
                    .collect();

                index_probe::take();
                let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Always)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Edit reaches its index only past `MERGE_DEFER_POINT` distinct UMIs.
                prop_assert_eq!(index_probe::take(), usize::from(distinct.len() > MERGE_DEFER_POINT));
                let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, IndexThreshold::Never)
                    .assign(&umis)
                    .expect("assign should succeed");
                prop_assert_eq!(&indexed, &scanned, "edit umis={:?}", umis);

                let indexed = AdjacencyUmiAssigner::new(1, 1, IndexThreshold::Always)
                    .assign(&umis)
                    .expect("assign should succeed");
                // Adjacency builds the graph, and so the index, for two or more distinct UMIs.
                let builds = index_probe::take();
                prop_assert!(builds == usize::from(distinct.len() > 1), "builds={builds}");
                for threads in [1, 4] {
                    let scanned = AdjacencyUmiAssigner::new(1, threads, IndexThreshold::Never)
                        .assign(&umis)
                        .expect("assign should succeed");
                    prop_assert_eq!(&indexed, &scanned, "adjacency threads={} umis={:?}", threads, umis);
                }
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
                Box::new(AdjacencyUmiAssigner::new(edits, 1, threshold))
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
        assert_groups(AdjacencyUmiAssigner::new(edits, 1, threshold).assign(&umis), expected);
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
        let mut state: u64 = 0x2545_F491_4F6C_DD1D;
        let mut rnd = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..1000 {
            let umi: String =
                (0..10).map(|_| bases[(rnd() % 4) as usize] as char).collect::<String>();
            let mut neighbour = umi.clone().into_bytes();
            let pos = (rnd() % 10) as usize;
            neighbour[pos] = if neighbour[pos] == b'A' { b'C' } else { b'A' };
            umis.push(umi);
            umis.push(String::from_utf8(neighbour).expect("ASCII"));
        }

        let indexed = SimpleErrorUmiAssigner::new_with_index_threshold(1, 0)
            .assign(&umis)
            .expect("assign should succeed");
        let scanned = SimpleErrorUmiAssigner::new_with_index_threshold(1, usize::MAX)
            .assign(&umis)
            .expect("assign should succeed");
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
        let assigner = AdjacencyUmiAssigner::new(0, 1, DEFAULT_INDEX_THRESHOLD);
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
        let assigner = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD);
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
        let assigner = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD);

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
    /// so distinct spellings stay isolated -- matching the parallel paired assigner and enforced
    /// by `test_sequential_and_parallel_assigners_induce_same_partition`.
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
        // that mixed-case callers reaching these helpers directly cannot disagree with the
        // parallel paired canonicalizer (which uppercases).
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
    // molecule -- matching the parallel paired assigner and the edit/adjacency policy -- not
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
            let adjacency_assigner = AdjacencyUmiAssigner::new(0, 1, DEFAULT_INDEX_THRESHOLD);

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
        let assigner = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD);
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
        let assigner = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD);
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
        let assignments2 = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD)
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
        let assigner = AdjacencyUmiAssigner::new(1, 1, DEFAULT_INDEX_THRESHOLD);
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
        let indexed_assignments =
            AdjacencyUmiAssigner::new(1, 1, 100).assign(&umis).expect("assign should succeed");

        // Without index (threshold = 1000, so 200 UMIs will use linear scan)
        let linear_assignments =
            AdjacencyUmiAssigner::new(1, 1, 1000).assign(&umis).expect("assign should succeed");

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
            AdjacencyUmiAssigner::new(1, 1, 0).assign(&umis).expect("assign should succeed");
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
        let assigner = UmiStrategy::Adjacency.new_assigner_full(1, 1, 100);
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
        // Verify that new_assigner and new_assigner_threaded use DEFAULT_INDEX_THRESHOLD
        use crate::assigner::Strategy as UmiStrategy;

        // Use simple UMIs to verify structural equality between assigners
        let mut umis = vec!["AAAAAA".to_string(); 10];
        umis.push("AAAAAC".to_string());
        umis.extend(vec!["TTTTTT".to_string(); 5]);

        // new_assigner should use DEFAULT_INDEX_THRESHOLD
        let assigner1 = UmiStrategy::Adjacency.new_assigner(1);
        let assignments1 = assigner1.assign(&umis).expect("assign should succeed");

        // new_assigner_full with explicit DEFAULT_INDEX_THRESHOLD should produce same result
        let assigner2 = UmiStrategy::Adjacency.new_assigner_full(1, 1, DEFAULT_INDEX_THRESHOLD);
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

        let assigner = PairedUmiAssigner::new_with_threads(1, 1, 100);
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
        let assignments_indexed =
            AdjacencyUmiAssigner::new(1, 1, 100).assign(&umis).expect("assign should succeed");

        // Run without indexing (threshold > 150)
        let assignments_linear =
            AdjacencyUmiAssigner::new(1, 1, 200).assign(&umis).expect("assign should succeed");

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
    /// to a valid molecule — is a deliberate fgumi choice (it also keeps the
    /// sequential and parallel assigners in lockstep, see the `parallel_assigner`
    /// parity harness), so this test pins that documented divergence rather than an
    /// fgbio baseline. The fgbio-identical path — valid ACGT UMIs handled by
    /// `resolve` — is covered by the per-strategy grouping tests
    /// (`test_simple_error_assigner_groups_by_mismatches`,
    /// `test_identity_assigner_groups_exact_matches`, the `test_adjacency_*` tests)
    /// and the sequential-vs-parallel parity harness in `parallel_assigner`.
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
    /// mismatch; paired's is not gated on the edit distance at all.
    #[rstest]
    #[case::identity(crate::assigner::Strategy::Identity, 0, false)]
    #[case::edit_zero_edits(crate::assigner::Strategy::Edit, 0, false)]
    #[case::edit_one_edit(crate::assigner::Strategy::Edit, 1, true)]
    #[case::edit_two_edits(crate::assigner::Strategy::Edit, 2, false)]
    #[case::adjacency_zero_edits(crate::assigner::Strategy::Adjacency, 0, false)]
    #[case::adjacency_one_edit(crate::assigner::Strategy::Adjacency, 1, true)]
    #[case::adjacency_two_edits(crate::assigner::Strategy::Adjacency, 2, false)]
    #[case::paired_one_edit(crate::assigner::Strategy::Paired, 1, true)]
    #[case::paired_two_edits(crate::assigner::Strategy::Paired, 2, true)]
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
        let assigner = AdjacencyUmiAssigner::new(1, 1, index_threshold);
        assert_eq!(assigner.uses_index(num_umis), expected);
    }

    /// `never` wins over every other consideration, including an edit distance that
    /// would otherwise index (paired) -- there is no combination that resurrects it.
    #[rstest]
    #[case::edits_one(1)]
    #[case::edits_two(2)]
    fn test_never_suppresses_the_index_at_every_edit_distance(#[case] max_mismatches: u32) {
        let adjacency = AdjacencyUmiAssigner::new(max_mismatches, 1, IndexThreshold::Never);
        assert!(!adjacency.uses_index(1_000_000));

        let paired = PairedUmiAssigner::new_with_threads(max_mismatches, 1, IndexThreshold::Never);
        assert!(!paired.uses_index(1_000_000));
    }

    /// The adjacency assigner only indexes at `--edits 1`; every other value falls
    /// back to a linear scan over all UMI pairs regardless of `--index-threshold`.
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
        let assigner = AdjacencyUmiAssigner::new(max_mismatches, 1, 100);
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
        let assigner =
            PairedUmiAssigner::new_with_threads(max_mismatches, 1, IndexThreshold::MinUmis(100));
        assert_eq!(assigner.uses_index(num_umis), expected);
    }
}

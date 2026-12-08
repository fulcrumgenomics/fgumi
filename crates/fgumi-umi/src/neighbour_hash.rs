//! Neighbour-hash edge discovery for UMI assigners.
//!
//! Instead of comparing every pair of UMIs, each UMI enumerates every sequence within
//! Hamming distance `k` and probes a hash map of the observed UMIs. This costs
//! `n * neighbour_count(len, k)` probes rather than `n^2` distance computations.

use std::borrow::Cow;

use ahash::AHashMap;
use fgumi_dna::BitEnc;
use rayon::prelude::*;

/// Number of sequences at Hamming distance `1..=max_mismatches` from a sequence of `len`
/// bases: `sum_{d=1..=min(k,len)} C(len,d) * 3^d`. Saturates at `u64::MAX`.
#[must_use]
pub(crate) fn neighbour_count(len: usize, max_mismatches: u32) -> u64 {
    let max_d = (max_mismatches as usize).min(len);
    let mut total: u64 = 0;
    // binom = C(len, d), pow3 = 3^d, built incrementally. Every term is a lower bound on the
    // total, so any step that overflows means the total does too. In practice the term
    // saturates `u64` first: the previous `binom` and `pow3` are each at most the previous
    // term, so their next multiplies fit `u128`. Those two checks are defensive.
    let mut binom: u128 = 1;
    let mut pow3: u128 = 1;
    for d in 1..=max_d {
        let Some(scaled) = binom.checked_mul((len - d + 1) as u128) else {
            return u64::MAX;
        };
        binom = scaled / d as u128;
        let Some(next_pow3) = pow3.checked_mul(3) else {
            return u64::MAX;
        };
        pow3 = next_pow3;
        let Some(term) = binom.checked_mul(pow3).and_then(|term| u64::try_from(term).ok()) else {
            return u64::MAX;
        };
        let Some(sum) = total.checked_add(term) else {
            return u64::MAX;
        };
        total = sum;
    }
    total
}

/// Call `f` once for every sequence at Hamming distance `1..=max_mismatches` from `umi`,
/// in a fixed order (depth-first over increasing mismatch positions; at each position the
/// three other bases in ascending code order). The UMI itself is never emitted.
pub(crate) fn for_each_neighbour(umi: &BitEnc, max_mismatches: u32, mut f: impl FnMut(BitEnc)) {
    emit_from_position(umi, umi, 0, max_mismatches, &mut f);
}

/// Emit every variant of `cur` that changes `1..=depth_left` bases at positions `>= start`
/// (relative to `orig`, whose bases are never re-chosen), depth-first: each single change is
/// emitted, then extended by changes at later positions.
fn emit_from_position(
    orig: &BitEnc,
    cur: &BitEnc,
    start: usize,
    depth_left: u32,
    f: &mut impl FnMut(BitEnc),
) {
    if depth_left == 0 {
        return;
    }
    for pos in start..orig.len() {
        let original = orig.base_at(pos);
        for base in 0..4u8 {
            if base == original {
                continue;
            }
            let next = cur.with_base_at(pos, base);
            f(next);
            emit_from_position(orig, &next, pos + 1, depth_left - 1, f);
        }
    }
}

/// Edges `(i, j)` with `j > i` from UMI `i` of `n`, sorted by `j`. The last UMI has no later
/// endpoint, so its neighbours are not enumerated (at a large `max_mismatches` they could be
/// astronomical, e.g. `4^32 - 1` for one 32-base UMI at 32 mismatches).
fn edges_for(
    i: usize,
    n: usize,
    umi: &BitEnc,
    index: &AHashMap<BitEnc, usize>,
    max_mismatches: u32,
) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    if i + 1 >= n {
        return out;
    }
    for_each_neighbour(umi, max_mismatches, |nb| {
        if let Some(&j) = index.get(&nb)
            && j > i
        {
            out.push((i, j));
        }
    });
    out.sort_unstable();
    out
}

/// Map each UMI to its index. `umis` must be distinct (checked in debug builds); with a
/// duplicate, the map keeps only its last index.
///
/// Sized for twice the UMIs, so the table's load stays at or below ~0.44 rather than
/// anywhere up to 0.875. Nearly every neighbour-hash lookup is a miss, and a miss ends only
/// at a probe group holding an empty slot, so at high load misses walk several groups: on the
/// EC2 c6a.8xlarge sweep (2026-11-30) the cost per probe roughly doubled between load 0.44
/// and 0.85. The map is only ever read with `get`, never iterated, so its capacity cannot
/// change any edge.
fn build_index(umis: &[BitEnc]) -> AHashMap<BitEnc, usize> {
    #[cfg(test)]
    index_build_probe::record();
    let mut index = AHashMap::with_capacity_and_hasher(
        umis.len().saturating_mul(2),
        crate::hashing::deterministic_state(),
    );
    for (i, u) in umis.iter().enumerate() {
        index.insert(*u, i);
    }
    debug_assert_eq!(index.len(), umis.len(), "neighbour-hash needs distinct UMIs");
    index
}

/// The observed UMIs, indexed for one UMI's neighbour lookup at a time: the on-demand form of
/// [`discover_edges`], for a caller that needs each UMI's neighbours once and should not hold
/// every edge at once.
pub(crate) struct NeighbourIndex {
    index: AHashMap<BitEnc, usize>,
    max_mismatches: u32,
}

impl NeighbourIndex {
    /// Index `umis`, which must be distinct and of one length (checked in debug builds), as for
    /// [`discover_edges`].
    pub(crate) fn new(umis: &[BitEnc], max_mismatches: u32) -> Self {
        debug_assert_one_length(umis);
        Self { index: build_index(umis), max_mismatches }
    }

    /// Replace `out` with the indices of every indexed UMI within `1..=max_mismatches` of `umi`,
    /// ascending. Distance 0 is never reported, so an indexed `umi` is not its own neighbour;
    /// each index appears once, because distinct sequences map to distinct indices.
    pub(crate) fn neighbours_of(&self, umi: &BitEnc, out: &mut Vec<usize>) {
        out.clear();
        self.push_neighbours_of(umi, out);
        out.sort_unstable();
    }

    /// Append to `out` the indices of every indexed UMI within `1..=max_mismatches` of `umi`, in
    /// enumeration order (not sorted). `umi` need not be indexed, but must have the indexed
    /// UMIs' length.
    pub(crate) fn push_neighbours_of(&self, umi: &BitEnc, out: &mut Vec<usize>) {
        for_each_neighbour(umi, self.max_mismatches, |nb| {
            if let Some(&j) = self.index.get(&nb) {
                out.push(j);
            }
        });
    }

    /// [`discover_edges_chunked`] over `umis`, the UMIs this index was built from, reusing the
    /// index rather than building a second one: the identical sequence.
    pub(crate) fn discover_edges_chunked<'a>(
        &'a self,
        pool: &'a rayon::ThreadPool,
        umis: &'a [BitEnc],
        chunk_umis: usize,
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        debug_assert_eq!(self.index.len(), umis.len(), "the index must be over `umis`");
        chunked_edges(pool, umis, Cow::Borrowed(&self.index), self.max_mismatches, chunk_umis)
    }

    /// [`discover_cross_edges_chunked`] with this index's UMIs as the targets, reusing the index
    /// rather than building a second one: the identical sequence. `targets` must be the UMIs
    /// this index was built from.
    pub(crate) fn discover_cross_edges_chunked<'a>(
        &'a self,
        pool: &'a rayon::ThreadPool,
        targets: &'a [BitEnc],
        queries: &'a [BitEnc],
        chunk_queries: usize,
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        debug_assert_eq!(self.index.len(), targets.len(), "the index must be over `targets`");
        chunked_cross_edges(
            pool,
            targets,
            queries,
            Cow::Borrowed(&self.index),
            self.max_mismatches,
            chunk_queries,
        )
    }
}

/// Counts [`build_index`] calls on the calling thread, so tests can check that a position
/// builds its index once. Compiled only for tests.
#[cfg(test)]
pub(crate) mod index_build_probe {
    use std::cell::Cell;

    thread_local! {
        static BUILDS: Cell<usize> = const { Cell::new(0) };
    }

    /// Record one index build on this thread.
    pub(crate) fn record() {
        BUILDS.with(|builds| builds.set(builds.get() + 1));
    }

    /// The index builds recorded on this thread since the last call, resetting the count.
    pub(crate) fn take() -> usize {
        BUILDS.with(|builds| builds.replace(0))
    }
}

/// Check, in debug builds, that every UMI has one length.
fn debug_assert_one_length(umis: &[BitEnc]) {
    debug_assert!(
        umis.windows(2).all(|pair| pair[0].len() == pair[1].len()),
        "neighbour-hash needs UMIs of one length"
    );
}

/// Every pair of `umis` within `max_mismatches`, as `(i, j)` with `i < j`, in `(i, j)` order.
///
/// The pairs are yielded lazily, one UMI's at a time, so a caller that consumes them as they
/// come (union-find, neighbour lists) never holds storage proportional to the edge count.
///
/// `umis` must be distinct and of one length; both are checked in debug builds only. In a
/// release build, a duplicated UMI keeps only its last index, so pairs involving its earlier
/// copies are missed; and enumeration never changes a UMI's length, so no pair of different
/// lengths is ever reported.
pub(crate) fn discover_edges(
    umis: &[BitEnc],
    max_mismatches: u32,
) -> impl Iterator<Item = (usize, usize)> + '_ {
    debug_assert_one_length(umis);
    let index = build_index(umis);
    umis.iter()
        .enumerate()
        .flat_map(move |(i, u)| edges_for(i, umis.len(), u, &index, max_mismatches))
}

/// [`discover_edges`] run on `pool` one chunk of `chunk_umis` UMIs at a time: every pair of
/// `umis` within `max_mismatches`, as `(i, j)` with `i < j`, in `(i, j)` order; the identical
/// sequence.
///
/// Each chunk is the UMIs `i` in `[start, start + chunk_umis)`; its edges (every pair whose
/// lower index lies in the chunk) are found in parallel on `pool` and collected in `i` order,
/// then yielded before the next chunk is discovered. Chunks run in ascending `start`, so the
/// concatenation is `discover_edges`' order. Only one chunk's edges are held at a time: at
/// most `chunk_umis * neighbour_count(L, k)` pairs, since each probe finds at most one. The
/// collect is unindexed, so while a chunk is assembled rayon holds its per-task `Vec`s beside
/// the reserved result, about twice the chunk's edges at the peak. The index over every UMI
/// is built once, on the calling thread; [`NeighbourIndex::discover_edges_chunked`] reuses an
/// existing one instead.
///
/// `umis` must be distinct and of one length, as for [`discover_edges`]. A `chunk_umis` of 0
/// is treated as 1.
pub(crate) fn discover_edges_chunked<'a>(
    pool: &'a rayon::ThreadPool,
    umis: &'a [BitEnc],
    max_mismatches: u32,
    chunk_umis: usize,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    debug_assert_one_length(umis);
    chunked_edges(pool, umis, Cow::Owned(build_index(umis)), max_mismatches, chunk_umis)
}

/// The body of [`discover_edges_chunked`] over `index`, the index of `umis`, owned or borrowed.
fn chunked_edges<'a>(
    pool: &'a rayon::ThreadPool,
    umis: &'a [BitEnc],
    index: Cow<'a, AHashMap<BitEnc, usize>>,
    max_mismatches: u32,
    chunk_umis: usize,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    let chunk_umis = chunk_umis.max(1);
    (0..umis.len()).step_by(chunk_umis).flat_map(move |start| {
        let chunk = &umis[start..umis.len().min(start + chunk_umis)];
        let index = index.as_ref();
        pool.install(|| {
            chunk
                .par_iter()
                .enumerate()
                .flat_map_iter(|(offset, u)| {
                    edges_for(start + offset, umis.len(), u, index, max_mismatches)
                })
                .collect::<Vec<_>>()
        })
    })
}

/// The targets within Hamming distance `1..=max_mismatches` of `query`, ascending.
fn cross_hits(query: &BitEnc, index: &AHashMap<BitEnc, usize>, max_mismatches: u32) -> Vec<usize> {
    let mut hits = Vec::new();
    for_each_neighbour(query, max_mismatches, |nb| {
        if let Some(&t) = index.get(&nb) {
            hits.push(t);
        }
    });
    hits.sort_unstable();
    hits
}

/// Asserts, in debug builds only, that every target and query has one length.
fn debug_assert_cross_one_length(targets: &[BitEnc], queries: &[BitEnc]) {
    debug_assert!(
        {
            let mut all = targets.iter().chain(queries);
            let first = all.next().map(BitEnc::len);
            all.all(|u| Some(u.len()) == first)
        },
        "neighbour-hash needs UMIs of one length"
    );
}

/// Every `(q, t)` where `targets[t]` is within Hamming distance `1..=max_mismatches` of
/// `queries[q]`, in `(q, t)` order. A query equal to a target (distance 0) is not reported
/// against it.
///
/// The pairs are yielded lazily, one query's at a time, as in [`discover_edges`].
///
/// `targets` must be distinct, and every target and query of one length; both are checked in
/// debug builds only. Queries need not be distinct. In a release build, a duplicated target
/// keeps only its last index, so its earlier copies are never reported; and enumeration never
/// changes a query's length, so no query is paired with a target of another length.
pub(crate) fn discover_cross_edges<'a>(
    targets: &'a [BitEnc],
    queries: &'a [BitEnc],
    max_mismatches: u32,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    debug_assert_cross_one_length(targets, queries);
    // Nothing can pair, and enumerating a query's neighbours could still be astronomical.
    let queries = if targets.is_empty() { &[][..] } else { queries };
    let index = build_index(targets);
    queries.iter().enumerate().flat_map(move |(q, query)| {
        cross_hits(query, &index, max_mismatches).into_iter().map(move |t| (q, t))
    })
}

/// [`discover_cross_edges`] run on `pool` one chunk of `chunk_queries` queries at a time: the
/// identical `(q, t)` sequence, under the same preconditions.
///
/// As in [`discover_edges_chunked`], each chunk's pairs are found in parallel and collected
/// in `q` order, then yielded before the next chunk is discovered, so only one chunk's pairs
/// are held at a time: at most `chunk_queries * neighbour_count(L, k)`. The index over the
/// targets is built once, on the calling thread; [`NeighbourIndex::discover_cross_edges_chunked`]
/// reuses an existing one instead. A `chunk_queries` of 0 is treated as 1.
pub(crate) fn discover_cross_edges_chunked<'a>(
    pool: &'a rayon::ThreadPool,
    targets: &'a [BitEnc],
    queries: &'a [BitEnc],
    max_mismatches: u32,
    chunk_queries: usize,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    debug_assert_cross_one_length(targets, queries);
    chunked_cross_edges(
        pool,
        targets,
        queries,
        Cow::Owned(build_index(targets)),
        max_mismatches,
        chunk_queries,
    )
}

/// The body of [`discover_cross_edges_chunked`] over `index`, the index of `targets`, owned or
/// borrowed.
fn chunked_cross_edges<'a>(
    pool: &'a rayon::ThreadPool,
    targets: &'a [BitEnc],
    queries: &'a [BitEnc],
    index: Cow<'a, AHashMap<BitEnc, usize>>,
    max_mismatches: u32,
    chunk_queries: usize,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    let queries = if targets.is_empty() { &[][..] } else { queries };
    let chunk_queries = chunk_queries.max(1);
    (0..queries.len()).step_by(chunk_queries).flat_map(move |start| {
        let chunk = &queries[start..queries.len().min(start + chunk_queries)];
        let index = index.as_ref();
        pool.install(|| {
            chunk
                .par_iter()
                .enumerate()
                .flat_map_iter(|(offset, query)| {
                    cross_hits(query, index, max_mismatches)
                        .into_iter()
                        .map(move |t| (start + offset, t))
                })
                .collect::<Vec<_>>()
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;
    use rstest::rstest;
    use std::collections::HashSet;

    fn from_index(len: usize, mut n: u64) -> BitEnc {
        let bytes: Vec<u8> = (0..len)
            .map(|_| {
                let b = b"ACGT"[(n & 3) as usize];
                n >>= 2;
                b
            })
            .collect();
        BitEnc::from_bytes(&bytes).unwrap()
    }

    #[rstest]
    #[case::l8_k1(8, 1, 24)]
    #[case::l12_k1(12, 1, 36)]
    #[case::l8_k2(8, 2, 276)]
    #[case::l12_k2(12, 2, 630)]
    #[case::l8_k3(8, 3, 1_788)]
    #[case::l12_k3(12, 3, 6_570)]
    #[case::l18_k3(18, 3, 23_463)]
    #[case::k_exceeds_len(2, 3, 15)]
    #[case::empty(0, 1, 0)]
    // The term saturates `u64` in all three, well before the defensive `u128` checks.
    #[case::term_exceeds_u64(40, 20, u64::MAX)]
    #[case::long_k_eq_len(130, 130, u64::MAX)]
    #[case::very_long(300, 150, u64::MAX)]
    fn test_neighbour_count(#[case] len: usize, #[case] k: u32, #[case] expected: u64) {
        assert_eq!(neighbour_count(len, k), expected);
    }

    /// The index holds every UMI and has room for twice as many, so the table sits at load
    /// at most ~0.44, where a lookup miss rarely walks past one probe group. 896 is the worst
    /// case of the old `with_capacity(U)`: exactly 1,024 buckets, load 0.875.
    #[rstest]
    #[case::one(1)]
    #[case::old_max_load(896)]
    #[case::just_past(898)]
    #[case::larger(5_000)]
    fn test_build_index_has_room_for_twice_the_umis(#[case] distinct: usize) {
        let umis: Vec<BitEnc> = (0..distinct as u64).map(|n| from_index(8, n)).collect();
        let index = build_index(&umis);
        assert_eq!(index.len(), distinct);
        assert!(
            index.capacity() >= 2 * distinct,
            "capacity {} for {distinct} UMIs",
            index.capacity()
        );
    }

    #[rstest]
    fn test_for_each_neighbour_matches_brute_force(
        #[values(1, 2, 5, 8)] len: usize,
        #[values(1, 2, 3)] k: u32,
        #[values("all_a", "all_t", "mixed")] kind: &str,
    ) {
        let umi = match kind {
            "all_a" => from_index(len, 0),
            "all_t" => from_index(len, (1u64 << (2 * len)) - 1),
            _ => from_index(len, 0x1b2d_u64 % (1u64 << (2 * len))),
        };
        let expected: HashSet<BitEnc> = (0..(1u64 << (2 * len)))
            .map(|n| from_index(len, n))
            .filter(|c| (1..=k).contains(&umi.hamming_distance(c)))
            .collect();
        let mut emitted = Vec::new();
        for_each_neighbour(&umi, k, |nb| emitted.push(nb));
        let set: HashSet<BitEnc> = emitted.iter().copied().collect();
        assert_eq!(set.len(), emitted.len(), "duplicates emitted");
        assert_eq!(set, expected);
        assert_eq!(emitted.len() as u64, neighbour_count(len, k));
    }

    #[rstest]
    #[case::k1(1, &["CC", "GC", "TC", "AA", "AG", "AT"])]
    #[case::k2(
        2,
        &[
            "CC", "CA", "CG", "CT", "GC", "GA", "GG", "GT", "TC", "TA", "TG", "TT",
            "AA", "AG", "AT",
        ]
    )]
    fn test_for_each_neighbour_order_is_fixed(#[case] k: u32, #[case] expected: &[&str]) {
        let umi = BitEnc::from_bytes(b"AC").unwrap();
        let mut got = Vec::new();
        for_each_neighbour(&umi, k, |nb| got.push(nb));
        let want: Vec<BitEnc> =
            expected.iter().map(|s| BitEnc::from_bytes(s.as_bytes()).unwrap()).collect();
        assert_eq!(got, want);
    }

    #[rstest]
    #[case::empty(&[], 2, &[])]
    #[case::single(&["ACGT"], 2, &[])]
    // 4^32 - 1 neighbours: returns only because the last UMI skips enumeration.
    #[case::single_skips_enumeration(&["ACGTACGTACGTACGTACGTACGTACGTACGT"], 32, &[])]
    #[case::k_exceeds_len(&["AA", "AC", "CG", "TT"], 3, &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])]
    fn test_discover_edges_edge_cases(
        #[case] umis: &[&str],
        #[case] k: u32,
        #[case] expected: &[(usize, usize)],
    ) {
        let umis: Vec<BitEnc> =
            umis.iter().map(|s| BitEnc::from_bytes(s.as_bytes()).unwrap()).collect();
        assert_eq!(discover_edges(&umis, k).collect::<Vec<_>>(), expected);
        for chunk_umis in [0, 1, 2, umis.len().max(1)] {
            let chunked: Vec<_> =
                discover_edges_chunked(test_pool(), &umis, k, chunk_umis).collect();
            assert_eq!(chunked, expected, "chunk_umis = {chunk_umis}");
        }
    }

    /// One 4-thread pool shared by the chunked discovery tests.
    fn test_pool() -> &'static rayon::ThreadPool {
        static POOL: std::sync::OnceLock<rayon::ThreadPool> = std::sync::OnceLock::new();
        POOL.get_or_init(|| {
            rayon::ThreadPoolBuilder::new().num_threads(4).build().expect("pool builds")
        })
    }

    #[rstest]
    #[case::empty_targets(&[], &["ACGT", "ACGA"], 2, &[])]
    #[case::empty_queries(&["ACGT"], &[], 2, &[])]
    // 4^32 - 1 neighbours: returns only because an empty input skips enumeration.
    #[case::empty_targets_skip_enumeration(&[], &["ACGTACGTACGTACGTACGTACGTACGTACGT"], 32, &[])]
    #[case::exact_match_not_reported(&["ACGT", "ACGA"], &["ACGT"], 1, &[(0, 1)])]
    fn test_discover_cross_edges_edge_cases(
        #[case] targets: &[&str],
        #[case] queries: &[&str],
        #[case] k: u32,
        #[case] expected: &[(usize, usize)],
    ) {
        let encode = |umis: &[&str]| -> Vec<BitEnc> {
            umis.iter().map(|s| BitEnc::from_bytes(s.as_bytes()).unwrap()).collect()
        };
        let (targets, queries) = (encode(targets), encode(queries));
        let seq: Vec<_> = discover_cross_edges(&targets, &queries, k).collect();
        assert_eq!(seq, expected, "sequential");
        let chunked: Vec<_> =
            discover_cross_edges_chunked(test_pool(), &targets, &queries, k, 1).collect();
        assert_eq!(chunked, expected, "chunked");
    }

    fn pool() -> impl Strategy<Value = (Vec<BitEnc>, u32)> {
        (4usize..=12, 1u32..=3).prop_flat_map(|(len, k)| {
            prop::collection::hash_set(0u64..(1u64 << (2 * len)), 1..200).prop_map(move |s| {
                let mut v: Vec<u64> = s.into_iter().collect();
                v.sort_unstable();
                (v.into_iter().map(|n| from_index(len, n)).collect(), k)
            })
        })
    }

    proptest! {
        /// [`NeighbourIndex::neighbours_of`] gives every UMI exactly the ascending neighbours
        /// [`discover_edges`] gives it, lower and higher.
        #[test]
        fn prop_neighbours_of_matches_discover_edges((umis, k) in pool()) {
            let mut expected = vec![Vec::new(); umis.len()];
            for (i, j) in discover_edges(&umis, k) {
                expected[i].push(j);
                expected[j].push(i);
            }
            for list in &mut expected {
                list.sort_unstable();
            }
            let index = NeighbourIndex::new(&umis, k);
            let mut got = vec![7];
            for (i, umi) in umis.iter().enumerate() {
                index.neighbours_of(umi, &mut got);
                prop_assert_eq!(&got, &expected[i]);
            }
        }
    }

    proptest! {
        #[test]
        fn prop_discover_edges_matches_pairwise((umis, k) in pool()) {
            let mut expected = Vec::new();
            for i in 0..umis.len() {
                for j in (i + 1)..umis.len() {
                    if umis[i].hamming_distance(&umis[j]) <= k {
                        expected.push((i, j));
                    }
                }
            }
            prop_assert_eq!(discover_edges(&umis, k).collect::<Vec<_>>(), expected);
        }

        /// Chunked pooled discovery yields `discover_edges`' exact sequence at any chunk size,
        /// including chunks of one UMI and chunks larger than the input.
        #[test]
        fn prop_chunked_matches_seq((umis, k) in pool(), chunk_umis in 0usize..250) {
            let chunked: Vec<_> =
                discover_edges_chunked(test_pool(), &umis, k, chunk_umis).collect();
            prop_assert_eq!(chunked, discover_edges(&umis, k).collect::<Vec<_>>());
        }

        #[test]
        fn prop_cross_edges_match_pairwise(
            (targets, k) in pool(),
            picks in prop::collection::vec(any::<prop::sample::Index>(), 0..60),
            seed in any::<usize>(),
            chunk_queries in 0usize..80,
        ) {
            // Queries: some targets themselves (distance 0, never reported), some one-base
            // variants of targets, and duplicates; queries need not be distinct.
            let len = targets[0].len();
            let queries: Vec<BitEnc> = picks
                .iter()
                .enumerate()
                .map(|(n, pick)| {
                    let target = targets[pick.index(targets.len())];
                    if n % 3 == 0 {
                        target
                    } else {
                        let at = seed.wrapping_add(n) % len;
                        target.with_base_at(at, (target.base_at(at) + 1) % 4)
                    }
                })
                .collect();
            let mut expected = Vec::new();
            for (q, query) in queries.iter().enumerate() {
                for (t, target) in targets.iter().enumerate() {
                    if (1..=k).contains(&query.hamming_distance(target)) {
                        expected.push((q, t));
                    }
                }
            }
            let seq: Vec<_> = discover_cross_edges(&targets, &queries, k).collect();
            prop_assert_eq!(&seq, &expected);
            let chunked: Vec<_> =
                discover_cross_edges_chunked(test_pool(), &targets, &queries, k, chunk_queries)
                    .collect();
            prop_assert_eq!(chunked, expected);
        }
    }
}

//! `btree_entry_bound` holds for std's `BTreeMap` as it is linked: the bytes a map allocates never
//! exceed the bound per entry plus the root allowance (3 KiB), for the entry sizes the half-mapped
//! join keeps, whatever the order of inserts and removals. Its own binary, because it installs a
//! counting global allocator (`dhat`, in testing mode).

use std::collections::BTreeMap;
use std::sync::Mutex;

use fgumi_lib::test_hooks::btree_entry_bound;
use rstest::rstest;

#[global_allocator]
static ALLOC: dhat::Alloc = dhat::Alloc;

/// One profiler may run at a time; cases run one after another.
static PROFILER: Mutex<()> = Mutex::new(());

/// The fixed allowance for a map's root (at most one leaf and one internal node).
const ROOT_ALLOWANCE: usize = 3 * 1024;

/// Entries inserted in each case.
const ENTRIES: u64 = 20_000;

/// The order of inserts and removals.
#[derive(Clone, Copy, Debug)]
enum Order {
    /// Inserts with ascending keys.
    Ascending,
    /// Inserts with descending keys.
    Descending,
    /// Inserts with ascending keys, each removing the key inserted `lag` inserts before.
    Fifo(u64),
    /// Inserts with scattered keys, each removing the key inserted `lag` inserts before.
    ScatteredFifo(u64),
    /// Inserts with scattered keys, then removes them all in another scattered order.
    FillThenDrain,
}

/// The entry shapes of the join's two maps of records.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// A `u64` key and a 112-byte value, as the held groups' map.
    HeldGroups,
    /// A key of three `u64`s and a 40-byte value, as the lone mates' map.
    LoneMates,
}

/// A bijection on `u64` that scatters consecutive counters over the key space.
fn scatter(i: u64) -> u64 {
    i.wrapping_mul(0x9E37_79B9_7F4A_7C15).rotate_left(17) ^ 0xD6E8_FEB8_6659_FD93
}

/// Runs `order` on a map of `K`, `V` and asserts, after every insert and removal, that the bytes
/// it holds are at most `btree_entry_bound` per entry plus the root allowance. Returns the
/// largest bytes per entry seen with at least 64 entries.
fn run<K: Ord, V>(order: Order, key: impl Fn(u64) -> K, value: impl Fn(u64) -> V) -> f64 {
    let bound = btree_entry_bound::<K, V>();
    let _one_at_a_time = PROFILER.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    let profiler = dhat::Profiler::builder().testing().build();
    let base = dhat::HeapStats::get().curr_bytes;
    let mut map: BTreeMap<K, V> = BTreeMap::new();
    let mut worst = 0.0_f64;
    let mut check = |map: &BTreeMap<K, V>| {
        let held = dhat::HeapStats::get().curr_bytes - base;
        let len = map.len();
        assert!(
            held <= len * bound + ROOT_ALLOWANCE,
            "{order:?}: {held} bytes for {len} entries, over {bound} per entry plus the root"
        );
        if len >= 64 {
            #[expect(clippy::cast_precision_loss, reason = "a ratio for the report")]
            let per_entry = held as f64 / len as f64;
            worst = worst.max(per_entry);
        }
    };
    let lag = match order {
        Order::Ascending | Order::Descending | Order::FillThenDrain => None,
        Order::Fifo(lag) | Order::ScatteredFifo(lag) => Some(lag),
    };
    let key_of = |i: u64| match order {
        Order::Ascending | Order::Fifo(_) => i,
        Order::Descending => ENTRIES - i,
        Order::ScatteredFifo(_) | Order::FillThenDrain => scatter(i),
    };
    for i in 0..ENTRIES {
        map.insert(key(key_of(i)), value(i));
        check(&map);
        if let Some(lag) = lag
            && i >= lag
        {
            assert!(map.remove(&key(key_of(i - lag))).is_some());
            check(&map);
        }
    }
    if let Order::FillThenDrain = order {
        for i in 0..ENTRIES {
            // A different scattered order: the counters visited by an odd stride.
            let j = i.wrapping_mul(7919) % ENTRIES;
            assert!(map.remove(&key(key_of(j))).is_some());
            check(&map);
        }
    }
    drop(map);
    drop(profiler);
    worst
}

#[rstest]
fn the_bound_covers_what_the_map_allocates(
    #[values(Shape::HeldGroups, Shape::LoneMates)] shape: Shape,
    #[values(
        Order::Ascending,
        Order::Descending,
        Order::Fifo(100),
        Order::Fifo(5_000),
        Order::ScatteredFifo(100),
        Order::ScatteredFifo(5_000),
        Order::FillThenDrain
    )]
    order: Order,
) {
    let worst = match shape {
        Shape::HeldGroups => run(order, |k| k, |v| [v; 14]),
        Shape::LoneMates => run(order, |k| (k >> 40, k, 0_u64), |v| (v, [v; 4])),
    };
    eprintln!("{shape:?} {order:?}: at most {worst:.1} bytes per entry from 64 entries on");
}

//! Library lookup tables built from SAM `@RG` headers.
//!
//! [`LibraryLookup`] maps read-group IDs to library-name strings;
//! [`LibraryIndex`] is the hash-based hot-path variant returning numeric
//! library indices (used by `grouping::compute_group_key_from_raw`).
//!
//! Relocated here from the main crate's `read_info` module so the grouping
//! domain types (which depend on `LibraryIndex`) can live in this crate
//! alongside [`fgumi_raw_bam::RawRecord`]-adjacent helpers and `MemoryEstimate`.

use std::collections::HashMap;
use std::sync::Arc;

use bstr::ByteSlice;
use noodles::sam::header::Header;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

/// A lookup table mapping read group IDs to library names.
///
/// This is built from the SAM header's `@RG` lines and used to resolve the library
/// name (`LB` field) from a record's `RG` tag. This matches fgbio's behavior where
/// grouping uses the library name, not the read group ID.
///
/// Uses `Arc<str>` for library names to avoid cloning strings for every read.
///
/// # Note: `LibraryLookup` vs `LibraryIndex`
///
/// Both `LibraryLookup` and [`LibraryIndex`] exist for different use cases:
/// - `LibraryLookup`: String-based lookup returning library names. Used where
///   the actual library-name string is needed (e.g. the main crate's
///   `ReadInfo::from`).
/// - [`LibraryIndex`]: Hash-based lookup returning numeric indices. Used by
///   [`compute_group_key_from_raw`](crate::compute_group_key_from_raw) in the
///   hot path where only equality comparison matters, avoiding string
///   allocations.
pub type LibraryLookup = Arc<HashMap<String, Arc<str>>>;

/// Shared "unknown" library string to avoid repeated allocations.
static UNKNOWN_LIBRARY: std::sync::LazyLock<Arc<str>> =
    std::sync::LazyLock::new(|| Arc::from("unknown"));

/// Returns the shared "unknown" library name (`Arc<str>` of `"unknown"`),
/// used as the fallback when a read group has no `LB` field.
#[must_use]
pub fn unknown_library() -> Arc<str> {
    Arc::clone(&UNKNOWN_LIBRARY)
}

/// The ids of the read groups whose `LB` is literally [`unknown_library`]'s name.
///
/// [`LibraryIndex`] files them with the read groups that have no `LB`; the template-coordinate
/// sort keeps the two apart.
pub fn named_unknown_read_groups(header: &Header) -> impl Iterator<Item = &[u8]> {
    header.read_groups().iter().filter_map(|(id, rg)| {
        let library = rg.other_fields().get(&rg_tag::LIBRARY)?;
        (*library == **UNKNOWN_LIBRARY).then_some(id.as_ref())
    })
}

/// Whether `header` has both read groups with no `LB` and read groups whose `LB` is literally
/// [`unknown_library`]'s name: one library to [`LibraryIndex`], two to the template-coordinate
/// sort (see [`named_unknown_read_groups`]).
#[must_use]
pub fn mixes_unknown_and_missing_library(header: &Header) -> bool {
    named_unknown_read_groups(header).next().is_some()
        && header.read_groups().values().any(|rg| !rg.other_fields().contains_key(&rg_tag::LIBRARY))
}

/// Builds a library lookup table from a SAM header.
///
/// Iterates through all `@RG` lines in the header and creates a mapping from
/// read group ID to library name. If a read group has no `LB` field, it maps
/// to "unknown" (matching fgbio's behavior).
///
/// # Arguments
///
/// * `header` - The SAM header containing `@RG` lines
///
/// # Returns
///
/// An `Arc<HashMap>` mapping read group IDs to library names
#[must_use]
pub fn build_library_lookup(header: &Header) -> LibraryLookup {
    let mut lookup = HashMap::new();

    for (id, rg) in header.read_groups() {
        // Get the LB field from the read group's other_fields
        let library: Arc<str> = rg
            .other_fields()
            .get(&rg_tag::LIBRARY)
            .map_or_else(|| Arc::clone(&UNKNOWN_LIBRARY), |s| Arc::from(s.to_string()));
        lookup.insert(id.to_string(), library);
    }

    Arc::new(lookup)
}

// ============================================================================
// LibraryIndex - Fast RG to library index mapping for GroupKey computation
// ============================================================================

/// Fast lookup from `RG` tag value to library index.
///
/// This provides `O(1)` library lookup during Decode using string hashing,
/// replacing the `O(n)` string comparison in the original `LibraryLookup`.
#[derive(Debug, Clone)]
pub struct LibraryIndex {
    /// Map from `RG` string hash to library index.
    lookup: ahash::AHashMap<u64, u16>,
    /// Library names for each index (for output/debugging).
    names: Vec<Arc<str>>,
    /// Unknown library index (always 0).
    unknown_idx: u16,
}

impl LibraryIndex {
    /// Build a library index from a SAM header.
    ///
    /// Each unique library name gets a sequential index starting from 0.
    /// Index 0 is reserved for "unknown" library.
    ///
    /// # Errors
    ///
    /// Returns an error if the header contains more than 65,535 distinct
    /// libraries, since the per-library index is a `u16`.
    pub fn from_header(header: &Header) -> anyhow::Result<Self> {
        use std::collections::hash_map::Entry;

        let mut lookup = ahash::AHashMap::new();
        let mut names = vec![Arc::clone(&UNKNOWN_LIBRARY)]; // Index 0 = unknown
        let mut library_to_idx: ahash::AHashMap<Arc<str>, u16> = ahash::AHashMap::new();
        library_to_idx.insert(Arc::clone(&UNKNOWN_LIBRARY), 0);

        for (id, rg) in header.read_groups() {
            // Get library name from LB field
            let library: Arc<str> = rg
                .other_fields()
                .get(&rg_tag::LIBRARY)
                .map_or_else(|| Arc::clone(&UNKNOWN_LIBRARY), |s| Arc::from(s.to_string()));

            // Get or create library index. A fresh library takes the next `u16`
            // slot; error rather than panic once the header exceeds the range.
            let lib_idx = match library_to_idx.entry(library.clone()) {
                Entry::Occupied(entry) => *entry.get(),
                Entry::Vacant(entry) => {
                    let idx: u16 = names.len().try_into().map_err(|_| {
                        anyhow::anyhow!(
                            "header has more than {} distinct libraries; \
                             the library index is limited to a u16",
                            u16::MAX
                        )
                    })?;
                    names.push(library);
                    *entry.insert(idx)
                }
            };

            // Hash the RG string and map to library index
            let rg_hash = Self::hash_rg(id.as_bytes());
            lookup.insert(rg_hash, lib_idx);
        }

        Ok(Self { lookup, names, unknown_idx: 0 })
    }

    /// Get the library index for a read group hash.
    ///
    /// Returns 0 (unknown) if the `RG` hash is not found.
    #[must_use]
    pub fn get(&self, rg_hash: u64) -> u16 {
        *self.lookup.get(&rg_hash).unwrap_or(&self.unknown_idx)
    }

    /// Get the library name for an index.
    #[must_use]
    pub fn library_name(&self, idx: u16) -> &Arc<str> {
        self.names.get(idx as usize).unwrap_or(&self.names[0])
    }

    /// Hash a byte slice using `AHash`. Returns 0 for `None`.
    ///
    /// This is the hashing implementation used by [`Self::hash_rg`] and [`Self::hash_name`].
    #[must_use]
    pub fn hash_bytes(bytes: Option<&[u8]>) -> u64 {
        use ahash::AHasher;
        use std::hash::{Hash, Hasher};
        match bytes {
            Some(b) => {
                let mut hasher = AHasher::default();
                b.hash(&mut hasher);
                hasher.finish()
            }
            None => 0,
        }
    }

    /// Hash an `RG` tag value for lookup.
    #[must_use]
    pub fn hash_rg(rg_bytes: &[u8]) -> u64 {
        Self::hash_bytes(Some(rg_bytes))
    }

    /// Hash a cell barcode for `GroupKey`. Returns 0 for `None`.
    ///
    /// This is the hash the template-coordinate sort orders cells by, so the position grouper
    /// can tell which cells the sort may have interleaved.
    #[must_use]
    pub fn hash_cell_barcode(cell_bytes: Option<&[u8]>) -> u64 {
        fgumi_dna::hash_cell_barcode(&fgumi_dna::deterministic_state(), cell_bytes)
    }

    /// Hash a read name for `GroupKey`.
    #[must_use]
    pub fn hash_name(name_bytes: Option<&[u8]>) -> u64 {
        Self::hash_bytes(name_bytes)
    }
}

impl Default for LibraryIndex {
    fn default() -> Self {
        Self {
            lookup: ahash::AHashMap::new(),
            names: vec![Arc::clone(&UNKNOWN_LIBRARY)],
            unknown_idx: 0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::ReadGroup;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

    /// Header with three read groups: two sharing a library, one with no `LB`.
    fn header_with_read_groups() -> Header {
        let mut header = Header::builder();
        // RG1 and RG3 deliberately share a library so the dedup path is exercised.
        for (id, library) in [("RG1", "libA"), ("RG2", "libB"), ("RG3", "libA")] {
            let rg = Map::<ReadGroup>::builder()
                .insert(rg_tag::LIBRARY, String::from(library))
                .build()
                .expect("read group builds");
            header = header.add_read_group(bstr::BString::from(id), rg);
        }
        // A fourth group with no LB at all, which must fall back to "unknown".
        header = header.add_read_group(
            bstr::BString::from("RG4"),
            Map::<ReadGroup>::builder().build().expect("read group builds"),
        );
        header.build()
    }

    /// Only a header with both kinds of read group mixes them.
    #[rstest::rstest]
    #[case::both(&[Some("unknown"), None], true)]
    #[case::both_and_another(&[Some("libA"), None, Some("unknown")], true)]
    #[case::only_named(&[Some("unknown"), Some("libA")], false)]
    #[case::only_missing(&[None, Some("libA")], false)]
    #[case::no_read_groups(&[], false)]
    fn mixes_unknown_and_missing_library_needs_both(
        #[case] libraries: &[Option<&str>],
        #[case] expected: bool,
    ) {
        let mut header = Header::default();
        for (i, library) in libraries.iter().enumerate() {
            let mut rg = Map::<ReadGroup>::default();
            if let Some(library) = library {
                rg.other_fields_mut().insert(rg_tag::LIBRARY, (*library).into());
            }
            header.read_groups_mut().insert(format!("RG{i}").into(), rg);
        }
        assert_eq!(mixes_unknown_and_missing_library(&header), expected);
    }

    /// `library_idx` is the field `GroupKey` equality depends on, so read groups
    /// sharing a library MUST collapse to one index and distinct libraries MUST
    /// NOT — the first would merge unrelated UMI groups, the second would split
    /// one group in half.
    #[test]
    fn from_header_assigns_one_index_per_distinct_library() {
        let index = LibraryIndex::from_header(&header_with_read_groups()).expect("builds");

        let idx1 = index.get(LibraryIndex::hash_rg(b"RG1"));
        let idx2 = index.get(LibraryIndex::hash_rg(b"RG2"));
        let idx3 = index.get(LibraryIndex::hash_rg(b"RG3"));

        assert_eq!(idx1, idx3, "read groups sharing a library share an index");
        assert_ne!(idx1, idx2, "distinct libraries get distinct indices");
        assert_ne!(idx1, 0, "a resolved library is never the unknown index");
        assert_ne!(idx2, 0, "a resolved library is never the unknown index");

        assert_eq!(index.library_name(idx1).as_ref(), "libA");
        assert_eq!(index.library_name(idx2).as_ref(), "libB");
    }

    /// A read group with no `LB` maps to the shared "unknown" library at index 0,
    /// which is also the miss value — so an absent `LB` and an absent read group
    /// group together rather than each forming a singleton.
    #[test]
    fn from_header_maps_missing_library_and_unknown_read_group_to_index_zero() {
        let index = LibraryIndex::from_header(&header_with_read_groups()).expect("builds");

        assert_eq!(index.get(LibraryIndex::hash_rg(b"RG4")), 0, "no LB field → unknown");
        assert_eq!(index.get(LibraryIndex::hash_rg(b"ABSENT")), 0, "unseen RG → unknown");
        assert_eq!(index.library_name(0).as_ref(), "unknown");
    }

    /// Out-of-range indices fall back to "unknown" rather than panicking.
    #[test]
    fn library_name_saturates_to_unknown_for_an_out_of_range_index() {
        let index = LibraryIndex::from_header(&header_with_read_groups()).expect("builds");
        assert_eq!(index.library_name(u16::MAX).as_ref(), "unknown");
    }

    /// The string-keyed lookup carries the same LB resolution as the hashed one,
    /// including the "unknown" fallback.
    #[test]
    fn build_library_lookup_maps_each_read_group_to_its_library() {
        let lookup = build_library_lookup(&header_with_read_groups());

        assert_eq!(lookup.len(), 4);
        assert_eq!(lookup.get("RG1").expect("RG1 present").as_ref(), "libA");
        assert_eq!(lookup.get("RG2").expect("RG2 present").as_ref(), "libB");
        assert_eq!(lookup.get("RG3").expect("RG3 present").as_ref(), "libA");
        assert_eq!(lookup.get("RG4").expect("RG4 present").as_ref(), "unknown");
    }

    /// An empty header yields an index that resolves everything to unknown.
    #[test]
    fn from_header_with_no_read_groups_resolves_everything_to_unknown() {
        let index = LibraryIndex::from_header(&Header::default()).expect("builds");
        assert_eq!(index.get(LibraryIndex::hash_rg(b"RG1")), 0);
        assert!(build_library_lookup(&Header::default()).is_empty());
    }

    /// The per-library index is a `u16`, so a header carrying more than 65,535
    /// distinct libraries cannot be represented. `from_header` must surface that
    /// as an error the caller can propagate, not panic (previously a
    /// `.try_into().expect(...)` crash).
    #[test]
    fn from_header_errors_when_distinct_libraries_exceed_u16() {
        // u16::MAX distinct libraries fit (indices 1..=65535); one more overflows.
        // Index 0 is reserved for "unknown", so the first over-range library is
        // the (u16::MAX + 1)-th distinct one.
        let distinct = usize::from(u16::MAX) + 1;
        let mut header = Header::builder();
        for i in 0..distinct {
            let rg = Map::<ReadGroup>::builder()
                .insert(rg_tag::LIBRARY, format!("lib{i}"))
                .build()
                .expect("read group builds");
            header = header.add_read_group(bstr::BString::from(format!("RG{i}")), rg);
        }

        let err = LibraryIndex::from_header(&header.build())
            .expect_err("more than u16::MAX distinct libraries must error");
        assert!(
            err.to_string().contains("distinct libraries"),
            "error should name the distinct-library overflow, got: {err}"
        );
    }

    /// Exactly `u16::MAX` distinct libraries is the boundary that still fits.
    #[test]
    fn from_header_accepts_u16_max_distinct_libraries() {
        let distinct = usize::from(u16::MAX);
        let mut header = Header::builder();
        for i in 0..distinct {
            let rg = Map::<ReadGroup>::builder()
                .insert(rg_tag::LIBRARY, format!("lib{i}"))
                .build()
                .expect("read group builds");
            header = header.add_read_group(bstr::BString::from(format!("RG{i}")), rg);
        }

        let index = LibraryIndex::from_header(&header.build())
            .expect("u16::MAX distinct libraries must fit");
        // The last read group added is the u16::MAX-th distinct library and must
        // resolve to the highest valid index — this is the boundary the test pins.
        assert_eq!(index.get(LibraryIndex::hash_rg(b"RG0")), 1, "first library gets index 1");
        assert_eq!(
            index.get(LibraryIndex::hash_rg(b"RG65534")),
            u16::MAX,
            "the u16::MAX-th distinct library resolves to the highest valid index"
        );
    }

    /// `hash_bytes(None)` is the documented zero sentinel, and the typed wrappers
    /// agree with it — `GroupKey`'s `cell_hash`/`name_hash` rely on that.
    #[test]
    fn hash_helpers_agree_and_treat_none_as_zero() {
        assert_eq!(LibraryIndex::hash_bytes(None), 0);
        assert_eq!(LibraryIndex::hash_cell_barcode(None), 0);
        assert_eq!(LibraryIndex::hash_name(None), 0);
        assert_eq!(
            LibraryIndex::hash_name(Some(b"read1")),
            LibraryIndex::hash_bytes(Some(b"read1"))
        );
        assert_ne!(LibraryIndex::hash_name(Some(b"read1")), 0);
    }
}

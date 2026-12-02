//! Oracles over the production UMI assigners, for tests that must check an input reaches
//! the assigner route they exercise rather than trust hand arithmetic.

/// Whether the production assigner for `strategy` at `edits` mismatches, with a 4-thread
/// shared pool, sends one position holding `families` (`(umi, templates)`, one UMI per
/// template) to the pool, and how many molecules it makes.
///
/// The thread-count identity tests size their input with this rather than by hand: it runs
/// the real neighbour-hash gate and the `PAR_MIN_PROBES` routing gate on the exact UMI list
/// `group` and `dedup` hand the assigner, so a shape that stops reaching the pool fails the
/// test's own assertion instead of passing vacuously. For `Strategy::Paired`, each `A-B` UMI
/// is handed over as the orientation-prefixed key `group` builds for a read whose R1 is
/// genomically earlier (or that has no mate): `<lower>:A-<higher>:B`.
pub fn pool_routing(
    strategy: fgumi_umi::assigner::Strategy,
    edits: u32,
    families: &[(String, usize)],
) -> (bool, usize) {
    let key = |umi: &String| -> String {
        if strategy != fgumi_umi::assigner::Strategy::Paired {
            return umi.clone();
        }
        let paired = fgumi_umi::PairedUmiAssigner::new(edits);
        let (first, second) = umi.split_once('-').expect("a paired UMI has two segments");
        format!(
            "{}:{first}-{}:{second}",
            paired.lower_read_umi_prefix(),
            paired.higher_read_umi_prefix()
        )
    };
    let umis: Vec<String> = families
        .iter()
        .flat_map(|(umi, templates)| std::iter::repeat_n(key(umi), *templates))
        .collect();
    let pool = fgumi_umi::AssignerPool::new(4);
    let ids = strategy
        .new_assigner_with_pool(edits, fgumi_umi::IndexThreshold::default(), pool.clone())
        .assign(&umis)
        .expect("assign should succeed");
    let molecules: std::collections::HashSet<_> = ids.into_iter().collect();
    (pool.is_built(), molecules.len())
}

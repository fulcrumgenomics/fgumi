//! The consensus-boundary stage tee (`TeeConsensus`, for
//! `runall --consensus::output`): a byte tee over the serialized consensus
//! blocks of a fused chain. The group-boundary tee (`TeeGroups`, for
//! `--group::output`) serializes the groups it copies, so it lives with the
//! group serializer:
//! [`build_tee_processed_groups_step`](crate::pipeline::steps::serialize_processed::build_tee_processed_groups_step).

use std::io;

use crate::pipeline::steps::process::{
    Process2Output, Process2WithWorkerState, process2_with_worker_state,
};
use crate::pipeline::steps::types::DecompressedBlock;

/// Construct `TeeConsensus`, a two-output pass-through for serialized
/// consensus blocks.
///
/// Branch A (`BranchIdx(0)`) is the input block, unchanged (the same
/// allocation), for the next stage. Branch B is a block with the same
/// `batch_serial` and a copy of the bytes, for a side writer: the stage's own
/// output, so the side file equals what the stage writes in terminal position.
/// Branch B's queue is declared outside the queue budget
/// ([`Process2WithWorkerState::with_fixed_limit_b`]); branch A is an ordinary
/// budgeted queue, so the tee adds one budgeted edge to the main path. The
/// step does not touch any progress counter: the stage upstream of it owns
/// record counting.
#[must_use]
#[allow(clippy::type_complexity)]
pub(crate) fn build_tee_consensus_step(
    per_step_byte_limit: u64,
) -> Process2WithWorkerState<
    DecompressedBlock,
    DecompressedBlock,
    DecompressedBlock,
    (),
    impl Fn() + Send + Sync + 'static,
    impl Fn(
        &mut (),
        DecompressedBlock,
    ) -> io::Result<Process2Output<DecompressedBlock, DecompressedBlock>>
    + Send
    + Sync
    + 'static,
> {
    process2_with_worker_state(
        "TeeConsensus",
        per_step_byte_limit,
        per_step_byte_limit,
        || (),
        |(): &mut (), block: DecompressedBlock| {
            let copy =
                DecompressedBlock { batch_serial: block.batch_serial, bytes: block.bytes.clone() };
            Ok(Process2Output::both(block, copy))
        },
    )
    .with_fixed_limit_b(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::core::queues::QueueSpec;
    use crate::pipeline::core::step::Step;
    use rstest::rstest;

    const LIMIT: u64 = 1 << 20;

    /// A block with `len` bytes and `spare` extra capacity.
    fn block(batch_serial: u64, len: usize, spare: usize) -> DecompressedBlock {
        let mut bytes = Vec::with_capacity(len + spare);
        bytes.extend((0..len).map(|i| u8::try_from(i % 251).unwrap()));
        DecompressedBlock { batch_serial, bytes }
    }

    /// Both branches carry the input's serial and bytes; branch A is the
    /// input's own allocation, branch B a copy.
    #[rstest]
    #[case::empty(0, 0)]
    #[case::one_record(64, 0)]
    #[case::large(200_000, 4096)]
    fn tee_consensus_duplicates_bytes_and_serial(#[case] len: usize, #[case] spare: usize) {
        let input = block(5, len, spare);
        let expected = input.bytes.clone();
        let input_ptr = input.bytes.as_ptr();
        let mut tee = build_tee_consensus_step(LIMIT);
        let out = tee.apply_one(input).expect("tee step");
        let main = out.a.expect("the main branch always carries the block");
        let side = out.b.expect("the side branch always carries the copy");
        assert_eq!(main.batch_serial, 5);
        assert_eq!(side.batch_serial, 5);
        assert_eq!(main.bytes, expected);
        assert_eq!(side.bytes, expected);
        assert_eq!(main.bytes.as_ptr(), input_ptr, "branch A passes the input block on");
        if len > 0 {
            assert_ne!(side.bytes.as_ptr(), input_ptr, "branch B is a copy");
        }
    }

    /// Blocks come out of each branch in the order they went in, with their
    /// serials.
    #[test]
    fn tee_consensus_preserves_order_across_blocks() {
        let mut tee = build_tee_consensus_step(LIMIT);
        let mut main = Vec::new();
        let mut side = Vec::new();
        for serial in 0..3 {
            let out = tee.apply_one(block(serial, 10, 0)).expect("tee step");
            main.push(out.a.expect("main").batch_serial);
            side.push(out.b.expect("side").batch_serial);
        }
        assert_eq!(main, vec![0, 1, 2]);
        assert_eq!(side, vec![0, 1, 2]);
    }

    /// The side queue is outside the queue budget; the main queue is
    /// budgeted. A clone (one per worker) declares the same.
    #[test]
    fn tee_consensus_declares_a_fixed_side_queue() {
        let tee = build_tee_consensus_step(LIMIT);
        let expected = vec![
            QueueSpec::ByteBounded { limit_bytes: LIMIT },
            QueueSpec::FixedByteBounded { limit_bytes: LIMIT },
        ];
        for step in [tee.clone(), tee] {
            let profile = step.profile();
            assert_eq!(profile.name, "TeeConsensus");
            assert_eq!(profile.output_queues, expected);
        }
    }
}

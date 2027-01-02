//! `build_serialize_processed_groups_step`: shared builder for the
//! `BatchedProcessedPositionGroups → DecompressedBlock` serialize step.
//!
//! Standalone `fgumi group` and the runall `--stop-after group` fused
//! chain (`execute_group_pipeline` in `commands::runall`) both end on
//! the same shape: take an MI-id-assigned batch of position groups,
//! rewrite the MI tag bytes into each record's body, frame each body
//! with the BAM `block_size` prefix, and concatenate into a single
//! `DecompressedBlock` ready for `BgzfCompress`.
//!
//! Doing MI-tag-injection + framing in ONE closure pass (rather than
//! the three-step `BatchedProcessedPositionGroups → BatchedMiGroups →
//! RecordBatch → DecompressedBlock` consensus-tap detour) eliminates
//! two cross-step queue handoffs and two intermediate batch allocations
//! per BAM block. Measured ~11–15 % wall-time recovery on `--stop-after
//! group` benchmarks vs. the consensus-tap detour the runall path was
//! using before this builder existed.
//!
//! `emit_templates_raw_with_mi` is this step's per-template writer. The fused
//! group → consensus bridge in the chain builder (`templates_to_mi_step`)
//! stamps `MI` and `rw` the same way inline, so the two must be kept in step.

use std::io;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use log::info;

use crate::pipeline::steps::group::position::BatchedProcessedPositionGroups;
use crate::pipeline::steps::process::{
    Process2Output, Process2WithWorkerState, ProcessWithWorkerState, process_with_worker_state,
    process2_with_worker_state,
};
use crate::pipeline::steps::types::DecompressedBlock;
use crate::realign::window_group::SegmentWindows;
use crate::template::Template;

/// Per-worker scratch state for the serialize step. `scratch` is the
/// record-aligned tag-update buffer; `mi_buf` is the formatted MI
/// string. Both are reused across batches for the same reason the
/// legacy `try_step_serialize` reused
/// `worker.core.{serialization_buffer, secondary_serialization_buffer}`.
///
/// Must be `pub` because [`build_serialize_processed_groups_step`]'s
/// return type names it via `ProcessWithWorkerState<…, SerializeState, …>` —
/// callers that bind the returned step to a `let` can't see a private
/// type in the public signature.
pub struct SerializeState {
    scratch: Vec<u8>,
    mi_buf: String,
}

impl crate::pipeline::core::item::HeapSize for SerializeState {}

/// Construct the `SerializeGroups` step: consumes
/// [`BatchedProcessedPositionGroups`], emits [`DecompressedBlock`].
///
/// The per-batch closure:
///   * walks every `ProcessedPositionGroup.templates`,
///   * calls `emit_templates_raw_with_mi` which writes the MI tag
///     bytes into the per-record `scratch` and appends framed bytes
///     into the batch's output `Vec<u8>`,
///   * updates `progress_counter` with the input record count and
///     logs a "Processed N records" line every million records.
///
/// The output `Vec<u8>` is sized at `total_records * 800` so a typical
/// BAM record (~256 B body + ~4 B framing + tag-update headroom) hits
/// zero `realloc`s mid-batch. Smaller starts (e.g. 64 KiB + grow)
/// landed in the medium → large mimalloc size class boundary and
/// regressed on CODEC 8M benches.
///
/// `assign_tag_bytes` is the 2-byte tag the MI string is written under
/// (`MI` by default; user-overridable via `--assign-tag`).
///
/// `progress_counter` is shared across all worker copies — bump
/// atomically with the batch's input record count.
pub fn build_serialize_processed_groups_step(
    per_step_byte_limit: u64,
    assign_tag_bytes: [u8; 2],
    progress_counter: Arc<AtomicU64>,
) -> ProcessWithWorkerState<
    BatchedProcessedPositionGroups,
    DecompressedBlock,
    impl Fn(&mut SerializeState, BatchedProcessedPositionGroups) -> io::Result<DecompressedBlock>
    + Send
    + Sync
    + 'static,
    SerializeState,
    impl Fn() -> SerializeState + Send + Sync + 'static,
> {
    process_with_worker_state::<
        BatchedProcessedPositionGroups,
        DecompressedBlock,
        _,
        SerializeState,
        _,
    >(
        "SerializeGroups",
        per_step_byte_limit,
        new_serialize_state,
        move |state: &mut SerializeState,
              item: BatchedProcessedPositionGroups|
              -> io::Result<DecompressedBlock> {
            let (output, total_input_records) =
                serialize_processed_groups(state, assign_tag_bytes, &item)?;

            let prev = progress_counter.fetch_add(total_input_records, Ordering::Relaxed);
            if (prev + total_input_records) / 1_000_000 > prev / 1_000_000 {
                info!("Processed {} records", prev + total_input_records);
            }

            Ok(DecompressedBlock { batch_serial: item.batch_serial, bytes: output })
        },
    )
}

/// Construct the `TeeGroups` step: the `--group::output` tee at the group
/// boundary of a fused chain.
///
/// Branch A (`BranchIdx(0)`) is the input batch, unchanged, for the next
/// stage. Branch B is a [`DecompressedBlock`] with the batch's serial and the
/// bytes `serialize_processed_groups` produces for it: exactly what the
/// terminal `SerializeGroups` step writes for the same batch, so the side
/// output equals `--stop-after group`'s output. Branch B's queue is declared
/// outside the queue budget ([`Process2WithWorkerState::with_fixed_limit_b`]),
/// as are the side writer's queues, so the side branch takes no share of the
/// budget. Branch A is an ordinary budgeted queue, though: the tee adds one
/// budgeted edge to the main path, so each main-path queue's share of
/// `queue_memory_total` is slightly smaller than without it. The step does not
/// touch the progress counter: "Processed N records" keeps counting the
/// records the run processes, once.
#[allow(clippy::type_complexity)]
pub fn build_tee_processed_groups_step(
    per_step_byte_limit: u64,
    assign_tag_bytes: [u8; 2],
) -> Process2WithWorkerState<
    BatchedProcessedPositionGroups,
    BatchedProcessedPositionGroups,
    DecompressedBlock,
    SerializeState,
    impl Fn() -> SerializeState + Send + Sync + 'static,
    impl Fn(
        &mut SerializeState,
        BatchedProcessedPositionGroups,
    ) -> io::Result<Process2Output<BatchedProcessedPositionGroups, DecompressedBlock>>
    + Send
    + Sync
    + 'static,
> {
    process2_with_worker_state(
        "TeeGroups",
        per_step_byte_limit,
        per_step_byte_limit,
        new_serialize_state,
        move |state: &mut SerializeState, item: BatchedProcessedPositionGroups| {
            let (bytes, _records) = serialize_processed_groups(state, assign_tag_bytes, &item)?;
            let block = DecompressedBlock { batch_serial: item.batch_serial, bytes };
            Ok(Process2Output::both(item, block))
        },
    )
    .with_fixed_limit_b(true)
}

/// A fresh [`SerializeState`], as each worker copy of a serialize step
/// builds on its first batch.
pub(crate) fn new_serialize_state() -> SerializeState {
    SerializeState { scratch: Vec::with_capacity(512), mi_buf: String::with_capacity(16) }
}

/// Serialize one batch exactly as `SerializeGroups` writes it. Returns the
/// framed record bytes and the batch's input record count. Does not touch
/// any progress counter.
///
/// A group's templates are already in `MI` order, which is template-coordinate
/// order unless its records have different sort keys. Such a group (one with
/// `order_keys`) is sorted here, keeping its molecules whole, together with all
/// the other groups gathered from the same position.
///
/// The one serialize loop for grouped reads: the terminal step
/// ([`build_serialize_processed_groups_step`]) and any stage tee of the same
/// boundary call it, so the two cannot drift apart.
///
/// The output `Vec<u8>` is sized at `total_records * 800` (see
/// [`build_serialize_processed_groups_step`]).
///
/// # Errors
///
/// Returns an error if a record is too large to frame, or if a group that
/// needs sorting cannot be keyed.
pub(crate) fn serialize_processed_groups(
    state: &mut SerializeState,
    assign_tag_bytes: [u8; 2],
    item: &BatchedProcessedPositionGroups,
) -> io::Result<(Vec<u8>, u64)> {
    let groups = &item.groups;
    // Size by record count, not template count: a paired-end template
    // holds ~2 records, so `templates.len()` under-sized the buffer ~2×
    // and forced reallocs. `input_record_count` is the per-group record
    // tally; summed once here for both the capacity hint and the
    // caller's progress counter.
    let total_input_records: u64 =
        groups.iter().fold(0u64, |acc, g| acc.saturating_add(g.input_record_count));
    // The `saturating_mul`/`unwrap_or(usize::MAX)` is purely overflow-
    // defensive and unreachable for realistic record counts (a count
    // approaching `usize::MAX / 800` is impossible for any BAM). It is a
    // theoretical guard only: if it ever did saturate to `usize::MAX`,
    // the `with_capacity(usize::MAX)` would itself abort — so the guard
    // protects against the multiply wrapping, not against a real
    // allocation of that size.
    let mut output = Vec::with_capacity(
        usize::try_from(total_input_records.saturating_mul(800)).unwrap_or(usize::MAX),
    );
    for position in groups.chunk_by(|_, next| next.gathered) {
        let start = output.len();
        for processed in position {
            emit_templates_raw_with_mi(
                &processed.templates,
                0, // already mi_assign'd upstream — base offset is 0
                processed.windows.as_ref(),
                assign_tag_bytes,
                &mut state.scratch,
                &mut state.mi_buf,
                |bytes| {
                    output.extend_from_slice(bytes);
                    Ok(())
                },
            )?;
        }
        if let Some(keys) = position.iter().find_map(|group| group.order_keys.as_ref()) {
            keys.sort_group(&mut output[start..])?;
        }
    }
    Ok((output, total_input_records))
}

/// Emit raw-byte primary reads for a batch of templates with MI tags injected.
///
/// For each template, if `has_mi` then the raw bytes are copied into `scratch`,
/// the MI tag is updated in place, and the result is emitted via `emit`; otherwise
/// the raw bytes are emitted unchanged. Each emitted record is prefixed with a
/// 4-byte little-endian `block_size`. `mi_buf` and `scratch` are reused across
/// templates to amortize allocations.
///
/// Called by the `SerializeGroups` step ([`build_serialize_processed_groups_step`]),
/// which every `fgumi group` run and `runall --stop-after group` write through.
/// The fused group → consensus bridge (`templates_to_mi_step` in the chain
/// builder) does not call it but stamps `MI` the same way (a change here must
/// be mirrored there) and `rw` through the same
/// [`SegmentWindows::stamp_rw`].
pub(crate) fn emit_templates_raw_with_mi(
    templates: &[Template],
    base_mi: u64,
    windows: Option<&SegmentWindows>,
    assign_tag_bytes: [u8; 2],
    scratch: &mut Vec<u8>,
    mi_buf: &mut String,
    mut emit: impl FnMut(&[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let mut rw_buf: Vec<u8> = Vec::new();
    for template in templates {
        let mi = template.mi;
        let has_mi = mi.is_assigned();
        if has_mi {
            // write_with_offset clears the buffer before writing.
            mi.write_with_offset(base_mi, mi_buf);
        }
        for raw in [template.r1(), template.r2()].into_iter().flatten() {
            if has_mi {
                scratch.clear();
                scratch.extend_from_slice(raw);
                fgumi_raw_bam::update_string_tag(scratch, assign_tag_bytes, mi_buf.as_bytes());
                // `windows` is keyed by the same `MoleculeId` value the template carries
                // here (`base_mi` is 0 on the chain path, so no offset skew).
                if let Some(windows) = windows {
                    windows.stamp_rw(mi, raw, scratch, &mut rw_buf);
                }
                let block_size = u32::try_from(scratch.len()).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("BAM record too large ({} bytes)", scratch.len()),
                    )
                })?;
                emit(&block_size.to_le_bytes())?;
                emit(scratch)?;
            } else {
                let block_size = u32::try_from(raw.len()).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("BAM record too large ({} bytes)", raw.len()),
                    )
                })?;
                emit(&block_size.to_le_bytes())?;
                emit(raw)?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grouper::ProcessedPositionGroup;
    use crate::realign::window_group::{ContigNames, compute_segment_windows};
    use fgumi_raw_bam::SamBuilder;
    use fgumi_raw_bam::flags::{FIRST_SEGMENT, LAST_SEGMENT, PAIRED, REVERSE};
    use fgumi_umi::MoleculeId;
    use noodles::sam::Header;
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    use rstest::rstest;
    use std::num::NonZeroUsize;

    const LIMIT: u64 = 1 << 20;

    /// The batch shapes the serialize tests run over.
    #[derive(Debug, Clone, Copy)]
    pub(crate) enum Shape {
        /// Two groups of MI-assigned paired templates, no realign windows.
        Plain,
        /// One group whose templates carry realign windows (`rw` is stamped).
        Windows,
        /// A batch holding no groups.
        Empty,
    }

    fn header() -> Header {
        Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZeroUsize::new(1_000_000).expect("non-zero")),
            )
            .build()
    }

    fn template(name: &str, mi: MoleculeId, pos: i32) -> Template {
        let record = |seg: u16, pos: i32| {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .flags(PAIRED | seg)
                .ref_id(0)
                .pos(pos)
                // (length << 4) | op, where op 0 is `M`.
                .cigar_ops(&[4 << 4])
                .sequence(b"ACGT")
                .qualities(&[30; 4]);
            b.build()
        };
        let mut t = Template::from_records(vec![
            record(FIRST_SEGMENT, pos),
            record(LAST_SEGMENT | REVERSE, pos + 100),
        ])
        .expect("template");
        t.mi = mi;
        t
    }

    fn group(prefix: &str, mis: &[MoleculeId], with_windows: bool) -> ProcessedPositionGroup {
        let templates: Vec<Template> = mis
            .iter()
            .enumerate()
            .map(|(i, &mi)| template(&format!("{prefix}{i}"), mi, 100 + i32::try_from(i).unwrap()))
            .collect();
        let windows = with_windows.then(|| {
            compute_segment_windows(&templates, &Arc::new(ContigNames::from_header(&header())))
                .expect("windows")
        });
        let input_record_count = templates.iter().map(|t| t.records.len() as u64).sum();
        ProcessedPositionGroup {
            templates,
            family_sizes: ahash::AHashMap::new(),
            filter_counts: fgumi_metrics::TemplateFilterCounts::default(),
            input_record_count,
            distinct_mi_count: 2,
            mi_base: None,
            windows,
            order_keys: None,
            gathered: false,
        }
    }

    /// A fresh batch of `shape` with serial `serial` (batches are not `Clone`,
    /// so each caller builds its own copy).
    pub(crate) fn batch(shape: Shape, serial: u64) -> BatchedProcessedPositionGroups {
        let (s0, s1) = (MoleculeId::Single(0), MoleculeId::Single(1));
        let groups = match shape {
            Shape::Plain => {
                vec![group("a", &[s0, s0, s1], false), group("b", &[s0, MoleculeId::None], false)]
            }
            Shape::Windows => vec![group("w", &[s0, s0, s1], true)],
            Shape::Empty => Vec::new(),
        };
        BatchedProcessedPositionGroups::new(serial, groups)
    }

    /// One serialized record, decoded: its read name, its `MI` value (`None`
    /// when absent) and whether it carries `rw`.
    type Decoded = (String, Option<String>, bool);

    /// Decode framed records (a 4-byte little-endian `block_size`, then the
    /// record) with the raw-record accessors, independently of the serializer.
    fn decode(mut bytes: &[u8]) -> Vec<Decoded> {
        use fgumi_raw_bam::fields::read_name;
        use fgumi_raw_bam::tags::find_string_tag_in_record;
        let text = |v: &[u8]| String::from_utf8(v.to_vec()).expect("UTF-8");
        let mut records = Vec::new();
        while !bytes.is_empty() {
            let (size, rest) = bytes.split_at(4);
            let size = usize::try_from(u32::from_le_bytes(size.try_into().expect("4 bytes")))
                .expect("fits usize");
            let (record, rest) = rest.split_at(size);
            records.push((
                text(read_name(record)),
                find_string_tag_in_record(record, crate::sam::SamTag::MI).map(text),
                find_string_tag_in_record(record, crate::sam::SamTag::RW).is_some(),
            ));
            bytes = rest;
        }
        records
    }

    /// `serialize_processed_groups` writes both records of every template, in
    /// batch order, with `MI` set from the template's molecule id (left off when
    /// it is unassigned) and `rw` only on a group with realign windows. The
    /// expected records are listed per template (`name`, `MI`, `rw`): each
    /// stands for its R1 and R2. The terminal step writes the same bytes and
    /// counts the batch's records once.
    #[rstest]
    #[case::plain(
        Shape::Plain,
        &[
            ("a0", Some("0"), false),
            ("a1", Some("0"), false),
            ("a2", Some("1"), false),
            ("b0", Some("0"), false),
            ("b1", None, false),
        ],
    )]
    #[case::with_windows(
        Shape::Windows,
        &[("w0", Some("0"), true), ("w1", Some("0"), true), ("w2", Some("1"), true)],
    )]
    #[case::zero_groups(Shape::Empty, &[])]
    fn serialize_processed_groups_writes_the_grouped_records(
        #[case] shape: Shape,
        #[case] templates: &[(&str, Option<&str>, bool)],
    ) {
        let expected: Vec<Decoded> = templates
            .iter()
            .flat_map(|&(name, mi, rw)| {
                let record = (name.to_string(), mi.map(str::to_string), rw);
                [record.clone(), record]
            })
            .collect();
        let expected_records = u64::try_from(expected.len()).expect("fits u64");

        let mut state = new_serialize_state();
        let (bytes, records) =
            serialize_processed_groups(&mut state, *crate::sam::SamTag::MI, &batch(shape, 7))
                .expect("serialize");
        assert_eq!(decode(&bytes), expected);
        assert_eq!(records, expected_records);

        let progress = Arc::new(AtomicU64::new(0));
        let mut terminal = build_serialize_processed_groups_step(
            LIMIT,
            *crate::sam::SamTag::MI,
            Arc::clone(&progress),
        );
        let terminal_block = terminal.apply_one(batch(shape, 7)).expect("terminal step");
        assert_eq!(terminal_block.bytes, bytes);
        assert_eq!(terminal_block.batch_serial, 7);
        assert_eq!(progress.load(Ordering::Relaxed), expected_records);
    }

    /// The tee step's side branch carries exactly the terminal step's bytes and
    /// serial; its main branch is the input batch, unchanged; and only the
    /// terminal step advances the progress counter.
    #[rstest]
    #[case::plain(Shape::Plain, 2)]
    #[case::with_windows(Shape::Windows, 1)]
    #[case::zero_groups(Shape::Empty, 0)]
    fn tee_step_matches_the_terminal_step(#[case] shape: Shape, #[case] expected_groups: usize) {
        let progress = Arc::new(AtomicU64::new(0));
        let mut terminal = build_serialize_processed_groups_step(
            LIMIT,
            *crate::sam::SamTag::MI,
            Arc::clone(&progress),
        );
        let expected = terminal.apply_one(batch(shape, 7)).expect("terminal step");
        let progress_after_terminal = progress.load(Ordering::Relaxed);

        let mut tee = build_tee_processed_groups_step(LIMIT, *crate::sam::SamTag::MI);
        let out = tee.apply_one(batch(shape, 7)).expect("tee step");
        let main = out.a.expect("the main branch always carries the batch");
        let side = out.b.expect("the side branch always carries the bytes");

        assert_eq!(side.batch_serial, expected.batch_serial);
        assert_eq!(side.bytes, expected.bytes);
        assert_eq!(main.batch_serial, 7);
        assert_eq!(main.groups.len(), expected_groups);
        assert_eq!(
            progress.load(Ordering::Relaxed),
            progress_after_terminal,
            "the tee step does not count records"
        );
    }

    /// The tee step's side queue is outside the queue budget; its main queue
    /// is budgeted, as the terminal step's is.
    #[test]
    fn tee_step_declares_a_fixed_side_queue() {
        use crate::pipeline::core::queues::QueueSpec;
        use crate::pipeline::core::step::Step;
        let tee = build_tee_processed_groups_step(LIMIT, *crate::sam::SamTag::MI);
        let profile = tee.profile();
        assert_eq!(profile.name, "TeeGroups");
        assert_eq!(
            profile.output_queues,
            vec![
                QueueSpec::ByteBounded { limit_bytes: LIMIT },
                QueueSpec::FixedByteBounded { limit_bytes: LIMIT },
            ]
        );
    }
}

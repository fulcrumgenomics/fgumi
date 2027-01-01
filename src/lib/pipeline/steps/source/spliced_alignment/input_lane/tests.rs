use std::collections::{HashMap, HashSet};

use fgumi_bam_io::header::reconcile::InputIdRenames;
use fgumi_pipeline_core::step::InputHandle;
use fgumi_pipeline_core::testing::{StepProbe, assert_admission_contract};
use fgumi_pipeline_io::SourcedBlock;
use fgumi_raw_bam::{SamBuilder, SamTag};
use rstest::rstest;

use super::*;

/// Every block the lane emits for a splice, running its steps' work in turn.
pub(in super::super) fn drain(lane: InputLane) -> io::Result<Vec<SourcedBlock>> {
    let InputLaneSteps { mut read, mut decode, mut cut, mut frame, mut emit } =
        lane.into_steps(1 << 20, 1 << 20, 1 << 20, None);
    let mut out = Vec::new();
    let mut serial = 0;
    while let Some(Chunk { source, end_of_input, payload }) =
        read.chunks.as_mut().unwrap().next_chunk()?
    {
        let lease = read.budget.try_acquire(1).expect("one item at a time");
        let item = LaneItem { serial, source, end_of_input, lease, payload };
        serial += 1;
        emit.accept(frame.work.run(cut.cut(decode.work.run(item)?)?)?)?;
        for block in emit.pending.drain(..) {
            assert_eq!(block.batch_serial, out.len() as u64, "dense serials");
            let block_source = block.source;
            let block = RawBgzfBlock { data: block.bytes.to_vec() };
            out.push(SourcedBlock { block, source: block_source });
        }
        emit.lease = None;
    }
    Ok(out)
}

/// What the lane's reader reads, piece by piece.
pub(in super::super) fn events(lane: InputLane) -> Vec<(u32, SplicedEvent)> {
    let mut blocks = reader(lane);
    std::iter::from_fn(|| blocks.next_event().unwrap()).collect()
}

/// The lane's reader.
pub(in super::super) fn reader(lane: InputLane) -> SplicedBlocks {
    lane.blocks
}

/// Two inputs; the second renames RG `A` to `A.1`.
fn context() -> Arc<LaneContext> {
    let declared_read_groups = HashSet::from(["A".into()]);
    Arc::new(LaneContext {
        labels: vec!["input 1 (a.bam)".into(), "input 2 (b.bam)".into()],
        header_lengths: vec![0, 0],
        renamed: vec![true, true],
        header: Header::default(),
        translation: TagTranslation::new(vec![
            InputIdRenames {
                declared_read_groups: declared_read_groups.clone(),
                ..InputIdRenames::default()
            },
            InputIdRenames {
                read_groups: HashMap::from([("A".into(), "A.1".into())]),
                declared_read_groups,
                ..InputIdRenames::default()
            },
        ]),
        verify_crc: true,
    })
}

fn record(name: &str, read_group: &str) -> Vec<u8> {
    SamBuilder::new()
        .read_name(name.as_bytes())
        .add_string_tag(SamTag::RG, read_group.as_bytes())
        .build()
        .into_inner()
}

fn framed(bodies: &[Vec<u8>]) -> Vec<u8> {
    let mut bytes = Vec::new();
    for body in bodies {
        fgumi_raw_bam::write_framed_record(&mut bytes, body).unwrap();
    }
    bytes
}

fn item<P>(serial: u64, source: u32, payload: P) -> LaneItem<P> {
    let lease = DecodeBudget::new(1).try_acquire(1).unwrap();
    LaneItem { serial, source, end_of_input: false, lease, payload }
}

/// `payload` as 60-byte records: a length that no chunk size below divides.
fn opaque_records(count: u8) -> Vec<Vec<u8>> {
    (0..count).map(|i| vec![i; 60]).collect()
}

/// The records come out whole and in order wherever the chunks are cut: inside
/// the header, a length prefix or a body, or several times inside one record.
#[rstest]
fn cutter_finds_whole_records_at_any_cut(#[values(1, 3, 7, 63, 64, 65, 200, 10_000)] chunk: usize) {
    let records = opaque_records(9);
    let header = [0xff; 21];
    let bytes = [&header[..], &framed(&records)].concat();
    let mut cutter = RecordCutter::new(header.len() as u64, 1 << 20);
    let mut found = Vec::new();
    for piece in bytes.chunks(chunk) {
        let span = cutter.cut(piece.to_vec()).unwrap();
        for records in [&span.lead[..], &span.bytes[span.records.clone()]] {
            walk_framed_records(records, |record| {
                found.push(record.to_vec());
                Ok(())
            })
            .unwrap();
        }
    }
    cutter.finish().unwrap();
    assert_eq!(found, records);
}

#[rstest]
#[case::inside_header(10, "inside its BAM header")]
#[case::inside_length_prefix(21 + 2, "truncated BAM")]
#[case::after_length_prefix(21 + 4, "truncated BAM")]
#[case::inside_body(21 + 64 + 30, "truncated BAM")]
fn cutter_rejects_an_input_that_ends_early(
    #[case] length: usize,
    #[case] message: &str,
    #[values(5, 1000)] chunk: usize,
) {
    let mut bytes = [&[0xff; 21][..], &framed(&opaque_records(2))].concat();
    bytes.truncate(length);
    let mut cutter = RecordCutter::new(21, 1 << 20);
    for piece in bytes.chunks(chunk) {
        cutter.cut(piece.to_vec()).unwrap();
    }
    let error = cutter.finish().unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
    assert!(error.to_string().contains(message), "{error}");
}

/// A bad length is refused from its prefix alone, before its bytes are gathered.
#[rstest]
#[case::shorter_than_a_record(31, "a record of 31 bytes is shorter than a BAM record")]
#[case::longer_than_the_budget(101, "a record of 101 bytes is longer than the 100 bytes")]
fn cutter_rejects_a_bad_length(
    #[case] length: u32,
    #[case] message: &str,
    #[values(2, 4)] prefix_cut: usize,
) {
    let mut cutter = RecordCutter::new(0, 100);
    let prefix = length.to_le_bytes();
    let error = [&prefix[..prefix_cut], &prefix[prefix_cut..]]
        .into_iter()
        .find_map(|piece| cutter.cut(piece.to_vec()).err())
        .expect("a bad length is an error");
    assert!(error.to_string().starts_with(message), "{error}");
}

/// Renamed records are framed as full stored blocks but for a span's last, with
/// the same bytes an in-place rewrite gives.
#[rstest]
#[case::empty(0, 0)]
#[case::one_block(10, 1)]
#[case::several_blocks(4000, 4)]
fn renamed_records_fill_stored_blocks(#[case] records: usize, #[case] blocks: usize) {
    let bodies: Vec<_> = (0..records).map(|i| record(&format!("read{i:05}"), "A")).collect();
    let expected: Vec<_> = (0..records).map(|i| record(&format!("read{i:05}"), "A.1")).collect();
    // The first record straddled into this span.
    let (lead, rest) = bodies.split_at(records.min(1));
    let bytes = framed(rest);
    let span = RecordSpan { lead: framed(lead), records: 0..bytes.len(), bytes };
    let out = FrameRecords::new(context()).frame(1, &span).unwrap();
    assert!(out.undeclared.firsts.is_empty());
    let sizes: Vec<_> = out.blocks.iter().map(RawBgzfBlock::uncompressed_size).collect();
    assert_eq!(sizes.len(), blocks, "{sizes:?}");
    if let Some((_, full)) = sizes.split_last() {
        assert!(full.iter().all(|&size| size == fgumi_bgzf::BGZF_MAX_BLOCK_SIZE), "{sizes:?}");
    }
    let bytes = DecodeInputs::new(context()).inflate(&out.blocks).unwrap();
    assert!(bytes == framed(&expected), "the records are renamed and nothing else changes");
}

fn corrupt_block() -> Encoded {
    let mut blocks = super::super::stored_blocks(b"body").unwrap();
    let crc = blocks[0].data.len() - 8;
    blocks[0].data[crc] ^= 1;
    Encoded::Blocks(blocks)
}

/// One line of SAM.
fn sam_lines(line: &str) -> Encoded {
    let line_offsets = vec![0, u32::try_from(line.len()).unwrap()];
    Encoded::Sam(SamChunk { batch_serial: 0, bytes: line.into(), line_offsets })
}

/// The lane's own errors name the input they are about.
#[rstest]
#[case::corrupt_block(Some(corrupt_block()))]
#[case::malformed_sam(Some(sam_lines("not a record\n")))]
#[case::empty_sam_line(Some(sam_lines("\n")))]
#[case::malformed_record(None)]
fn worker_errors_name_the_input(#[case] encoded: Option<Encoded>) {
    let error = if let Some(encoded) = encoded {
        DecodeInputs::new(context()).run(item(0, 1, Payload::Convert(encoded))).err()
    } else {
        let bytes = framed(&[vec![0xff; 40]]);
        let span = RecordSpan { lead: Vec::new(), records: 0..bytes.len(), bytes };
        FrameRecords::new(context()).run(item(0, 1, Payload::Convert(span))).err()
    };
    let error = error.expect("bad input is an error").to_string();
    assert!(error.starts_with("input 2 (b.bam): "), "{error}");
}

/// Warnings come once per kind and input, in record order, then the totals at
/// the input's end; the next input starts afresh.
#[test]
fn undeclared_tags_warn_once_per_input_then_total() {
    let mut warnings = UndeclaredWarnings::new(context());
    let mut work = FrameRecords::new(context());
    let mut next = |read_groups: &[&str], source: u32, end: bool| {
        let bodies: Vec<_> = read_groups.iter().map(|rg| record("r", rg)).collect();
        let bytes = framed(&bodies);
        let span = RecordSpan { lead: Vec::new(), records: 0..bytes.len(), bytes };
        let framed = work.frame(source as usize, &span).unwrap();
        warnings.next(source, &framed.undeclared, end)
    };
    let nothing: [String; 0] = [];
    assert_eq!(next(&["A"], 1, false), nothing);
    let first = next(&["B", "C", "A.1"], 1, false);
    assert_eq!(first.len(), 2, "{first:?}");
    assert!(first[0].contains("input 2 (b.bam): undeclared RG tag B left"));
    assert!(first[1].contains("freshly minted header ID A.1"), "{first:?}");
    assert_eq!(next(&["B", "A.1"], 1, false), nothing);
    let totals = next(&[], 1, true);
    assert_eq!(totals.len(), 1, "{totals:?}");
    assert!(totals[0].contains("5 read(s) had an undeclared RG tag"), "{totals:?}");
    assert_eq!(next(&["B"], 0, false).len(), 1, "another input warns again");
}

/// Both parallel steps take the sort's phase-1 cap as every ingest step does.
#[rstest]
#[case::inflate(true)]
#[case::rename(false)]
fn parallel_steps_honour_the_phase_cap(#[case] inflate: bool) {
    if inflate {
        assert_admission_contract(
            "lane",
            |cap| LaneMap::new(DecodeInputs::new(context()), 1 << 20, cap.as_ref()),
            item(0, 1, Payload::Convert(Encoded::Blocks(Vec::new()))),
        );
    } else {
        assert_admission_contract(
            "lane",
            |cap| LaneMap::new(FrameRecords::new(context()), 1 << 20, cap.as_ref()),
            item(0, 1, Payload::Convert(RecordSpan::default())),
        );
    }
}

#[rstest]
#[case::small(1024, false, 128)]
#[case::at_the_cap(512 << 20, false, 64 << 20)]
#[case::above_the_cap(8 << 30, false, 64 << 20)]
#[case::small_with_cram(1024, true, 128)]
#[case::cram_below_its_cap(2 << 30, true, 256 << 20)]
#[case::cram_above_its_cap(8 << 30, true, 512 << 20)]
fn lane_memory_is_an_eighth_up_to_a_cap(
    #[case] budget: usize,
    #[case] has_cram: bool,
    #[case] expected: usize,
) {
    assert_eq!(lane_memory(budget, has_cram), expected);
}

/// The lane of inputs of which some are CRAM.
#[cfg(feature = "cram")]
fn cram_lane(paths: &[std::path::PathBuf]) -> InputLane {
    use super::super::{InputSource, PreparedInputs, SplicedInput};
    let source = PreparedInputs::new(paths, true, 0).unwrap().into_source().unwrap();
    let InputSource::SplicedBam { blocks: SplicedInput::Lane(lane), .. } = source else {
        panic!("a CRAM needs the lane")
    };
    *lane
}

/// A CRAM slice is charged for its compressed bytes and for decoding it, and a
/// queue holds only the former.
#[cfg(feature = "cram")]
#[test]
fn cram_chunk_memory_counts_the_decode() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.cram");
    super::super::tests::write_cram(&path, 1_000);
    let sam = dir.path().join("b.sam");
    std::fs::write(&sam, "@SQ\tSN:chr1\tLN:100000\n").unwrap();
    let piece = events(cram_lane(&[path, sam])).into_iter().find_map(|(_, event)| match event {
        SplicedEvent::Piece(piece) => Some(piece),
        _ => None,
    });
    let Some(Encoded::Cram { job, decode_memory, .. }) = &piece else { panic!("no slice") };
    let (compressed, decode_memory) = (job.compressed_bytes(), *decode_memory);
    assert!(compressed > 0);
    assert_eq!(decode_memory, job.decoded_size_estimate().unwrap());
    let piece = piece.unwrap();
    assert_eq!(piece.heap_size() as u64, compressed);
    let chunk = Chunk { source: 0, end_of_input: false, payload: Payload::Convert(piece) };
    assert_eq!(chunk.memory(), compressed + decode_memory);
}

/// Once decoded, an item is charged only for its BAM bytes and their framed copy.
#[test]
fn decoding_returns_the_memory_no_longer_held() {
    let budget = DecodeBudget::new(1 << 30);
    let item = LaneItem {
        serial: 0,
        source: 1,
        end_of_input: false,
        lease: budget.try_acquire(1 << 29).unwrap(),
        payload: Payload::Convert(Encoded::Bam(vec![7; 5000])),
    };
    let item = DecodeInputs::new(context()).run(item).unwrap();
    assert_eq!(budget.used(), 2 * 5000);
    drop(item);
    assert_eq!(budget.used(), 0);
}

/// A chunk is charged for what was read and the copies made of it: none if it
/// passes through.
#[rstest]
#[case::passed_through(Payload::Ready, 0)]
#[case::renamed(|blocks| Payload::Convert(Encoded::Blocks(blocks)), 2 * 5000)]
#[case::bam(|_| Payload::Convert(Encoded::Bam(vec![7; 5000])), 5000)]
#[case::sam(
    |_| Payload::Convert(Encoded::Sam(SamChunk {
        batch_serial: 0,
        bytes: vec![7; 5000],
        line_offsets: vec![0, 5000],
    })),
    2 * 5000
)]
fn chunk_memory_counts_the_copies(
    #[case] payload: fn(Vec<RawBgzfBlock>) -> Payload<Encoded>,
    #[case] copies: u64,
) {
    let blocks = super::super::stored_blocks(&[7; 5000]).unwrap();
    let compressed: u64 = blocks.iter().map(|block| block.len() as u64).sum();
    let payload = payload(blocks);
    let read = if matches!(payload, Payload::Convert(Encoded::Bam(_) | Encoded::Sam(_))) {
        5000
    } else {
        compressed
    };
    let chunk = Chunk { source: 0, end_of_input: false, payload };
    assert_eq!(chunk.memory(), read + copies);
}

/// The reader stops while the allowance is taken, keeps the chunk it has read,
/// and goes on with it once the memory comes back.
#[test]
fn reader_waits_for_the_allowance() {
    let blocks = SplicedBlocks {
        inputs: VecDeque::new(),
        active: None,
        staged: super::super::stored_blocks(&vec![7; 3 * CHUNK_BLOCKS * 65_280])
            .unwrap()
            .into_iter()
            .map(SplicedEvent::Ready)
            .collect(),
        staged_source: 0,
        verify_crc: true,
        read_buffer: 0,
        async_reader: false,
        watch: None,
        last_cram: std::sync::Weak::new(),
        failed: false,
    };
    let context = Arc::into_inner(context()).unwrap();
    // Less than one chunk: each is admitted alone.
    let InputLaneSteps { mut read, .. } =
        InputLane::new(blocks, context).into_steps(1000, 1 << 20, 1 << 30, None);
    let mut probe = StepProbe::new(&read);
    let output = probe.take_output::<LaneItem<Payload<Encoded>>>(0);
    let mut serials = Vec::new();
    loop {
        let outcome = probe.try_run(&mut read).unwrap();
        if outcome == StepOutcome::Finished {
            break;
        }
        assert_eq!(outcome, StepOutcome::Progress);
        let item = output.pop().expect("a chunk");
        assert!(read.budget.used() > 1000, "one chunk, larger than the allowance");
        if item.serial < 2 {
            assert_eq!(probe.try_run(&mut read).unwrap(), StepOutcome::Contention);
            assert!(output.pop().is_none(), "nothing passes while the allowance is taken");
        }
        serials.push(item.serial);
    }
    assert_eq!(serials, [0, 1, 2]);
}

/// The reader stops at a second CRAM until the first one's slices are gone, though
/// the allowance has room, then goes on with it.
#[cfg(feature = "cram")]
#[test]
fn reader_waits_for_an_earlier_cram() {
    let dir = tempfile::tempdir().unwrap();
    let paths = ["a.cram", "b.cram"].map(|name| dir.path().join(name));
    for path in &paths {
        super::super::tests::write_cram(path, 10_001);
    }
    let InputLaneSteps { mut read, .. } =
        cram_lane(&paths).into_steps(1 << 30, 1 << 20, 1 << 30, None);
    let mut probe = StepProbe::new(&read);
    let output = probe.take_output::<LaneItem<Payload<Encoded>>>(0);
    let mut held = Vec::new();
    while probe.try_run(&mut read).unwrap() == StepOutcome::Progress {
        held.extend(output.pop());
    }
    assert!(held.iter().all(|item| item.source == 0), "the second CRAM waits");
    let is_slice =
        |item: &LaneItem<_>| matches!(item.payload, Payload::Convert(Encoded::Cram { .. }));
    assert_eq!(held.iter().filter(|item| is_slice(item)).count(), 2);
    assert_eq!(probe.try_run(&mut read).unwrap(), StepOutcome::Contention);
    held.clear();
    assert_eq!(probe.try_run(&mut read).unwrap(), StepOutcome::Progress);
    assert_eq!(output.pop().unwrap().source, 1);
}

/// A span's memory is given back only once its last block has been handed on.
#[test]
fn emit_holds_the_lease_until_its_blocks_are_handed_on() {
    let budget = DecodeBudget::new(10);
    let mut emit = EmitSplicedBlocks {
        warnings: UndeclaredWarnings::new(context()),
        next_serial: 0,
        pending: VecDeque::new(),
        lease: None,
        held: HeldSlot::new(),
        byte_limit: 1,
    };
    let mut probe = StepProbe::new(&emit);
    let output = probe.take_output::<BgzfBlock>(0);
    let mut span = item(0, 1, FramedBlocks::default());
    span.lease = budget.try_acquire(10).unwrap();
    // More blocks than an output queue of one byte admits at once.
    let block = super::super::stored_blocks(b"body").unwrap().remove(0);
    let count = 2000;
    span.payload.blocks = vec![block; count];
    probe.push_input(span);
    probe.close_input();
    let mut serials = Vec::new();
    loop {
        let outcome = probe.try_run(&mut emit).unwrap();
        if emit.held.is_held() || !emit.pending.is_empty() {
            assert_eq!(budget.used(), 10, "blocks are still to be handed on");
        }
        while let Some(block) = output.pop() {
            assert_eq!(block.source, 1);
            serials.push(block.batch_serial);
        }
        if outcome == StepOutcome::Finished {
            break;
        }
    }
    assert_eq!(serials, (0..count as u64).collect::<Vec<_>>());
    assert_eq!(budget.used(), 0);
}

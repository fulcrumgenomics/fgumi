use super::*;
use fgumi_raw_bam::{RawRecord, SamBuilder};
use input_lane::validate_record;
use rstest::rstest;
use std::io::{Cursor, Seek, SeekFrom, Write};
use std::sync::Arc;

fn header() -> Header {
    "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n".parse().unwrap()
}

fn record(name: &[u8]) -> RawRecord {
    SamBuilder::new()
        .read_name(name)
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .ref_id(0)
        .pos(4)
        .mapq(60)
        .cigar_ops(&[4 << 4])
        .build()
}

/// Two readers of one descriptor each start where it stands, and neither moves
/// it or the other.
#[test]
fn positional_readers_of_one_descriptor_are_independent() {
    let mut file = tempfile::tempfile().unwrap();
    file.write_all(b"skipped rest").unwrap();
    file.seek(SeekFrom::Start(8)).unwrap();
    let reader = || PositionalReader::from_current_position(file.try_clone().unwrap()).unwrap();
    let mut readers = [reader(), reader()];
    for reader in &mut readers {
        let mut rest = String::new();
        reader.read_to_string(&mut rest).unwrap();
        assert_eq!(rest, "rest");
    }
    assert_eq!(file.stream_position().unwrap(), 8);
}

/// Make explicit block boundaries, independent of the splice implementation.
fn write_bam(path: &Path, header: &Header, records: &[RawRecord], cuts: &[usize]) {
    let mut bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut bytes, header).unwrap();
    for rec in records {
        fgumi_raw_bam::write_raw_record(&mut bytes, rec).unwrap();
    }
    let mut file = File::create(path).unwrap();
    let mut start = 0;
    for end in cuts.iter().copied().chain(std::iter::once(bytes.len())) {
        assert!(end >= start && end <= bytes.len());
        file.write_all(&fgumi_bgzf::compress_to_vec(&bytes[start..end], 0).unwrap()).unwrap();
        start = end;
    }
    file.write_all(&fgumi_bgzf::BGZF_EOF).unwrap();
}

/// Every tagged block of a spliced source, in order.
fn blocks(source: InputSource) -> io::Result<Vec<SourcedBlock>> {
    let InputSource::SplicedBam { blocks, .. } = source else {
        panic!("a spliced source must be tagged BGZF blocks")
    };
    let mut blocks = match blocks {
        SplicedInput::Blocks(blocks) => blocks,
        SplicedInput::Lane(lane) => return input_lane::tests::drain(*lane),
    };
    let mut out = Vec::new();
    while let Some(block) = blocks.next_block()? {
        out.push(block);
    }
    Ok(out)
}

fn decode(source: InputSource) -> anyhow::Result<(Header, Vec<Vec<u8>>)> {
    let mut bytes: Vec<u8> = blocks(source)?.into_iter().flat_map(|b| b.block.data).collect();
    bytes.extend_from_slice(&fgumi_bgzf::BGZF_EOF);
    let (mut reader, header) = fgumi_bam_io::create_raw_bam_reader_from_stream_with_opts(
        Box::new(Cursor::new(bytes)),
        fgumi_bam_io::PipelineReaderOpts::default(),
    )?;
    let mut bodies = Vec::new();
    let mut record = RawRecord::new();
    while reader.read_record(&mut record)? != 0 {
        bodies.push(record.to_vec());
    }
    Ok((header, bodies))
}

fn canonical_line(line: &str) -> String {
    let fields: Vec<_> = line.split('\t').collect();
    assert!(fields.len() >= 11, "invalid SAM record: {line}");
    let mut tags = fields[11..].to_vec();
    tags.sort_unstable();
    fields[..11].iter().copied().chain(tags).collect::<Vec<_>>().join("\t")
}

/// Compare decoded content, not BAM bins, aux ordering or CRAM's documented normalizations.
fn semantic_lines(header: &Header, bodies: &[Vec<u8>], cram: bool) -> Vec<String> {
    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::alignment::record::data::field::Tag;

    let records = fgumi_raw_bam::raw_records_to_record_bufs_with_header(bodies, header).unwrap();
    let mut writer = noodles::sam::io::Writer::new(Vec::new());
    for mut record in records {
        if cram {
            // CRAM may regenerate MD/NM, and does not retain unmapped MAPQ/CIGAR.
            record.data_mut().remove(&Tag::MISMATCHED_POSITIONS);
            record.data_mut().remove(&Tag::EDIT_DISTANCE);
            if record.flags().is_unmapped() {
                *record.mapping_quality_mut() = None;
                record.cigar_mut().as_mut().clear();
            }
        }
        writer.write_alignment_record(header, &record).unwrap();
    }
    String::from_utf8(writer.into_inner()).unwrap().lines().map(canonical_line).collect()
}

#[rstest]
#[case::same_block(0)]
#[case::header_boundary(1)]
#[case::header_spans_blocks(2)]
#[case::record_spans_blocks(3)]
fn spliced_alignment_block_boundaries(#[case] layout: usize) {
    let dir = tempfile::tempdir().unwrap();
    let header = header();
    let mut header_bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut header_bytes, &header).unwrap();
    let len = header_bytes.len();
    let cuts = match layout {
        0 => vec![],
        1 => vec![len],
        2 => vec![5, len - 2],
        3 => vec![len + 9],
        _ => unreachable!(),
    };
    let first = dir.path().join("a.bam");
    let second = dir.path().join("b.bam");
    let records = [record(b"r2"), record(b"r1")];
    write_bam(&first, &header, &records[..1], &cuts);
    write_bam(&second, &header, &records[1..], &cuts);
    let prepared = PreparedInputs::new(&[first, second], true, 0).unwrap();
    let (_, observed) = decode(prepared.into_source().unwrap()).unwrap();
    assert_eq!(observed, records.iter().map(|r| r.to_vec()).collect::<Vec<_>>());
}

#[rstest]
#[case::first(0)]
#[case::middle(1)]
#[case::last(2)]
fn spliced_alignment_header_only(#[case] empty_at: usize) {
    let dir = tempfile::tempdir().unwrap();
    let records = [record(b"r1"), record(b"r2")];
    let mut remaining = records.iter();
    let paths: Vec<_> = (0..3)
        .map(|i| {
            let path = dir.path().join(format!("{i}.bam"));
            let body = if i == empty_at { vec![] } else { vec![remaining.next().unwrap().clone()] };
            write_bam(&path, &header(), &body, &[]);
            path
        })
        .collect();
    let (_, observed) =
        decode(PreparedInputs::new(&paths, true, 0).unwrap().into_source().unwrap()).unwrap();
    assert_eq!(observed, records.iter().map(|r| r.to_vec()).collect::<Vec<_>>());
}

#[rstest]
#[case::no_eof(28)]
#[case::partial_block(35)]
fn spliced_alignment_rejects_truncated_source(#[case] trim: u64) {
    let dir = tempfile::tempdir().unwrap();
    let good = dir.path().join("a.bam");
    let bad = dir.path().join("broken.bam");
    write_bam(&good, &header(), &[record(b"r1")], &[]);
    // Keep the header in its own block so preparation succeeds.
    let mut bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut bytes, &header()).unwrap();
    write_bam(&bad, &header(), &[record(b"r2")], &[bytes.len()]);
    let file = std::fs::OpenOptions::new().write(true).open(&bad).unwrap();
    file.set_len(file.metadata().unwrap().len() - trim).unwrap();
    let source = PreparedInputs::new(&[good, bad.clone()], true, 0).unwrap().into_source().unwrap();
    let error = decode(source).unwrap_err();
    assert!(format!("{error:#}").contains("broken.bam"), "{error:#}");
}

#[test]
fn spliced_alignment_rejects_replaced_input() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header(), &[record(b"a")], &[]);
    write_bam(&b, &header(), &[record(b"b")], &[]);
    let prepared = PreparedInputs::new(&[a, b.clone()], true, 0).unwrap();
    let replacement = dir.path().join("replacement.bam");
    write_bam(&replacement, &header(), &[record(b"replacement")], &[]);
    std::fs::rename(replacement, &b).unwrap();
    let error = decode(prepared.into_source().unwrap()).unwrap_err();
    assert!(format!("{error:#}").contains("changed"), "{error:#}");
}

#[cfg(unix)]
#[test]
fn spliced_alignment_shared_file_description_uses_independent_offsets() {
    use std::os::fd::AsRawFd;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("input.bam");
    let rec = record(b"same");
    write_bam(&path, &header(), std::slice::from_ref(&rec), &[]);
    let mut file = File::open(&path).unwrap();
    // Change the descriptor's cursor: positional inputs still start at byte zero.
    file.seek(SeekFrom::Start(7)).unwrap();
    let alias = PathBuf::from(format!("/dev/fd/{}", file.as_raw_fd()));
    let (_, observed) = decode(
        PreparedInputs::new(&[alias.clone(), alias], true, 0).unwrap().into_source().unwrap(),
    )
    .unwrap();
    assert_eq!(observed, vec![rec.to_vec(), rec.to_vec()]);
    assert_eq!(file.stream_position().unwrap(), 7);
}

#[rstest]
#[case::sam(false)]
#[case::gzip_sam(true)]
fn spliced_alignment_normalizes_text(#[case] gzip: bool) {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.bam");
    let b = dir.path().join("text.data");
    write_bam(&a, &header(), &[record(b"first")], &[]);
    let expected = [
        "first\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\t????",
        "second\t99\tchr1\t17\t37\t1S3M\t=\t51\t38\tTGCA\t?@AB\tRG:Z:rg\tPG:Z:pg\tNM:i:2\tXY:B:i,1,-2,3\tRX:Z:AC-GT\tZZ:Z:keep",
    ];
    let text = format!(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@PG\tID:pg\tPN:aligner\n@RG\tID:rg\tSM:sample\n{}\n",
        expected[1]
    );
    if gzip {
        let mut writer =
            flate2::write::GzEncoder::new(File::create(&b).unwrap(), flate2::Compression::fast());
        writer.write_all(text.as_bytes()).unwrap();
        writer.finish().unwrap();
    } else {
        std::fs::write(&b, text).unwrap();
    }
    let prepared = PreparedInputs::new(&[a, b], true, 0).unwrap();
    assert!(prepared.inputs[0].pass_through);
    assert!(!prepared.inputs[1].pass_through);
    let (header, records) = decode(prepared.into_source().unwrap()).unwrap();
    assert_eq!(
        semantic_lines(&header, &records, false),
        expected.iter().map(|line| canonical_line(line)).collect::<Vec<_>>()
    );
}

/// The reader hands on what an input holds, for the pool to convert: SAM as text
/// and unframed BAM as bytes, without its own header only where that is separate.
#[rstest]
#[case::sam(false, false, "sam")]
#[case::gzip_sam(false, true, "sam")]
#[case::gzip_unframed_bam(true, true, "bam")]
fn reader_leaves_conversion_to_the_pool(
    #[case] unframed_bam: bool,
    #[case] gzip: bool,
    #[case] expected: &str,
) {
    let dir = tempfile::tempdir().unwrap();
    let first = dir.path().join("a.bam");
    write_bam(&first, &header(), &[record(b"first")], &[]);
    let line = b"second\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\t????\n";
    let bytes = if unframed_bam {
        let mut bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut bytes, &header()).unwrap();
        fgumi_raw_bam::write_raw_record(&mut bytes, &record(b"second")).unwrap();
        bytes
    } else {
        [&fgumi_bam_io::sam_header_text(&header()).unwrap()[..], line].concat()
    };
    let path = dir.path().join("data");
    if gzip {
        let file = File::create(&path).unwrap();
        let mut writer = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
        writer.write_all(&bytes).unwrap();
        writer.finish().unwrap();
    } else {
        std::fs::write(&path, &bytes).unwrap();
    }
    let prepare = || PreparedInputs::new(&[first.clone(), path.clone()], true, 0).unwrap();
    let InputSource::SplicedBam { blocks: SplicedInput::Lane(lane), .. } =
        prepare().into_source().unwrap()
    else {
        panic!("an input that is not BGZF needs the lane")
    };
    let mut events =
        input_lane::tests::events(*lane).into_iter().filter(|(source, _)| *source == 1);
    match events.next().expect("a piece of the second input").1 {
        SplicedEvent::Piece(Encoded::Sam(lines)) => {
            assert_eq!((expected, &lines.bytes[..]), ("sam", &line[..]));
        }
        SplicedEvent::Piece(Encoded::Bam(found)) => assert_eq!((expected, found), ("bam", bytes)),
        _ => panic!("the reader converted the input"),
    }
    assert!(matches!(events.next(), Some((1, SplicedEvent::End))));
    let (_, mut records) = decode(prepare().into_source().unwrap()).unwrap();
    // SAM has no `bin`, so parsing it computes one; `record` leaves it 0.
    for record in &mut records {
        record[10..12].fill(0);
    }
    assert_eq!(records, [record(b"first").to_vec(), record(b"second").to_vec()]);
}

/// A BGZF BAM compressed again with gzip still has whole blocks to pass through,
/// so it does not cost the sort the lane's memory.
#[test]
fn gzip_around_bgzf_needs_no_lane() {
    let dir = tempfile::tempdir().unwrap();
    let plain = dir.path().join("a.bam");
    write_bam(&plain, &header(), &[record(b"twice")], &[]);
    let wrapped = dir.path().join("b.bam.gz");
    let mut writer =
        flate2::write::GzEncoder::new(File::create(&wrapped).unwrap(), flate2::Compression::fast());
    writer.write_all(&std::fs::read(&plain).unwrap()).unwrap();
    writer.finish().unwrap();
    let source = PreparedInputs::new(&[plain, wrapped], true, 0).unwrap().into_source().unwrap();
    assert!(matches!(&source, InputSource::SplicedBam { blocks: SplicedInput::Blocks(_), .. }));
    assert_eq!(decode(source).unwrap().1, vec![record(b"twice").to_vec(); 2]);
}

/// Write `count` reads named `r0`, `r1`, ... to `path` as a reference-free CRAM,
/// whose slices hold up to 10,000 records.
#[cfg(feature = "cram")]
pub(super) fn write_cram(path: &Path, count: usize) {
    let records = (0..count).map(|i| record(format!("r{i}").as_bytes()));
    write_cram_records(path, &header(), records);
}

#[cfg(feature = "cram")]
fn write_cram_records(path: &Path, header: &Header, records: impl Iterator<Item = RawRecord>) {
    let text = String::from_utf8(fgumi_bam_io::sam_header_text(header).unwrap()).unwrap();
    let options = fgumi_htslib::CramWriteOptions { no_ref: true, ..Default::default() };
    let mut writer = fgumi_htslib::CramWriter::create(path, &text, &options).unwrap();
    for record in records {
        writer.write_raw(record.as_ref()).unwrap();
        for job in writer.drain_jobs() {
            job.encode().unwrap().write().unwrap();
        }
    }
    let (jobs, finisher) = writer.seal().unwrap();
    for job in jobs {
        job.encode().unwrap().write().unwrap();
    }
    finisher.finish().unwrap();
}

/// The reader hands on a CRAM's slices undecoded, and their records come out
/// whole and in file order, whether the file is read directly, through a prefetch
/// thread or, for a stream, through a read buffer.
#[cfg(all(feature = "cram", unix))]
#[rstest]
#[case::direct(false, false)]
#[case::prefetched(false, true)]
#[case::read_buffer(true, false)]
fn reader_leaves_cram_slices_to_the_pool(#[case] stream: bool, #[case] async_reader: bool) {
    const RECORDS: usize = 20_001;
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("a.bam");
    write_bam(&bam, &header(), &[], &[]);
    let cram = dir.path().join("b.cram");
    write_cram(&cram, RECORDS);
    let source = || {
        let mut producer = None;
        let path = if stream {
            let fifo = dir.path().join("fifo");
            let _ = std::fs::remove_file(&fifo);
            assert!(std::process::Command::new("mkfifo").arg(&fifo).status().unwrap().success());
            let (from, to) = (cram.clone(), fifo.clone());
            producer = Some(std::thread::spawn(move || {
                std::fs::write(to, std::fs::read(from).unwrap()).unwrap();
            }));
            fifo
        } else {
            cram.clone()
        };
        let read_buffer = if stream { 1 << 20 } else { 0 };
        let prepared = PreparedInputs::new(&[bam.clone(), path], true, read_buffer).unwrap();
        (prepared.with_async_reader(async_reader).into_source().unwrap(), producer)
    };
    let join = |producer: Option<std::thread::JoinHandle<()>>| {
        if let Some(producer) = producer {
            producer.join().unwrap();
        }
    };

    let (
        InputSource::SplicedBam { blocks: SplicedInput::Lane(lane), has_cram: true, .. },
        producer,
    ) = source()
    else {
        panic!("a CRAM needs the lane")
    };
    let slices = input_lane::tests::events(*lane)
        .iter()
        .filter(|(source, event)| {
            assert!(*source == 0 || !matches!(event, SplicedEvent::Ready(_)));
            matches!(event, SplicedEvent::Piece(Encoded::Cram { .. }))
        })
        .count();
    assert_eq!(slices, 3);
    join(producer);

    let (source, producer) = source();
    let (_, records) = decode(source).unwrap();
    let names = records.iter().map(|body| fgumi_raw_bam::read_name(body).to_vec());
    assert!(names.eq((0..RECORDS).map(|i| format!("r{i}").into_bytes())));
    join(producer);
}

/// A CRAM is not read on until the slices of the CRAM before it are decoded, so
/// that only one file, and one copy of the reference, is in use at a time. Other
/// inputs do not wait.
#[cfg(feature = "cram")]
#[rstest]
#[case::cram("cram", true)]
#[case::bam("bam", false)]
fn a_cram_waits_for_the_one_before_it(#[case] second: &str, #[case] waits: bool) {
    let dir = tempfile::tempdir().unwrap();
    let paths = [dir.path().join("a.cram"), dir.path().join("b")];
    write_cram(&paths[0], 10_001);
    if second == "cram" {
        write_cram(&paths[1], 1);
    } else {
        write_bam(&paths[1], &header(), &[record(b"b")], &[]);
    }
    let source = PreparedInputs::new(&paths, true, 0).unwrap().into_source().unwrap();
    let InputSource::SplicedBam { blocks: SplicedInput::Lane(lane), .. } = source else {
        panic!("a CRAM needs the lane")
    };
    let mut blocks = input_lane::tests::reader(*lane);
    let mut slices = Vec::new();
    loop {
        assert!(!blocks.awaits_cram(), "nothing waits while the first CRAM is read");
        match blocks.next_event().unwrap().unwrap().1 {
            SplicedEvent::Piece(slice) => slices.push(slice),
            SplicedEvent::End => break,
            SplicedEvent::Ready(_) => {}
            SplicedEvent::Rename(_) => panic!("nothing is renamed"),
        }
    }
    assert_eq!(slices.len(), 2);
    assert_eq!(blocks.awaits_cram(), waits);
    slices.pop();
    assert_eq!(blocks.awaits_cram(), waits, "one slice is left");
    slices.pop();
    assert!(!blocks.awaits_cram());
    assert_eq!(blocks.next_event().unwrap().unwrap().0, 1);
}

/// A CRAM is read through the reader it is given when its turn comes, though its
/// header was read long before.
#[cfg(feature = "cram")]
#[test]
fn cram_is_read_through_a_late_wrapper() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.cram");
    // Hard to compress, so that far more follows than htslib buffers with the header.
    let mut state = 1_u32;
    let mut random = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        state >> 16
    };
    let records = (0..30_000).map(|_| {
        let sequence: Vec<_> = (0..100).map(|_| b"ACGT"[random() as usize % 4]).collect();
        let qualities: Vec<_> = (0..100).map(|_| (random() % 60) as u8).collect();
        SamBuilder::new().read_name(b"r").flags(4).sequence(&sequence).qualities(&qualities).build()
    });
    write_cram_records(&path, &header(), records);
    let length = std::fs::metadata(&path).unwrap().len();
    let body = CramBody::open(Box::new(File::open(&path).unwrap()), &path).unwrap();
    let taken = Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let count = Arc::clone(&taken);
    let mut slices = body
        .into_slices(|inner| Ok(Box::new(CountingReader { inner, taken: count }) as _))
        .unwrap();
    let mut records = 0;
    while let Some(job) = slices.next_slice().unwrap() {
        records += job.decode().unwrap().records;
    }
    assert_eq!(records, 30_000);
    let taken = taken.load(std::sync::atomic::Ordering::SeqCst) as u64;
    assert!(taken > length / 4 && taken < length, "{taken} of {length} bytes");
}

/// A build without CRAM support says so, naming the input.
#[cfg(not(feature = "cram"))]
#[test]
fn refuses_cram_without_the_feature() {
    let dir = tempfile::tempdir().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.cram")];
    write_bam(&paths[0], &header(), &[], &[]);
    let mut bytes = b"CRAM\x03\x00".to_vec();
    bytes.resize(1 << 10, 0);
    std::fs::write(&paths[1], bytes).unwrap();
    let error = format!("{:#}", PreparedInputs::new(&paths, true, 0).err().unwrap());
    let named = format!("input 2 ({})", paths[1].display());
    assert!(error.contains(&named) && error.contains("without CRAM support"), "{error}");
}

/// A reader that returns at most `limit` bytes a call, as a pipe may.
struct ShortReads(Cursor<Vec<u8>>, usize);

impl Read for ShortReads {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let limit = output.len().min(self.1);
        self.0.read(&mut output[..limit])
    }
}

/// Where SAM text is cut must not depend on how much each read returns, or the
/// sort's runs would differ between runs over the same piped input.
#[rstest]
fn sam_chunks_do_not_depend_on_read_sizes(#[values(999, 65_536, 100_001)] limit: usize) {
    let text: Vec<u8> =
        (0..60_000).flat_map(|i| format!("line{i}\tpayload\n").into_bytes()).collect();
    let chunks = |limit: usize| {
        let mut lines = sam_lines(ShortReads(Cursor::new(text.clone()), limit));
        std::iter::from_fn(|| lines.read_next_chunk(300_000).unwrap()).collect::<Vec<_>>()
    };
    let expected = chunks(usize::MAX);
    assert!(expected.len() > 2, "several chunks");
    assert!(chunks(limit) == expected, "cuts moved");
    assert!(expected.into_iter().flat_map(|(bytes, _)| bytes).eq(text.iter().copied()));
}

#[test]
fn spliced_alignment_does_not_retain_regular_file_handles() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("input.bam");
    write_bam(&path, &header(), &[record(b"repeated")], &[]);
    let prepared = PreparedInputs::new(&vec![path; 128], true, 0).unwrap();
    assert!(prepared.inputs.iter().all(|input| input.identity.is_some() && input.replay.is_none()));
    let (_, records) = decode(prepared.into_source().unwrap()).unwrap();
    assert_eq!(records.len(), 128);
}

#[rstest]
#[case::short_core(vec![0; 12])]
#[case::variable_fields_outside_body(vec![255; 32])]
fn spliced_alignment_rejects_bad_record_layout(#[case] bytes: Vec<u8>) {
    assert!(validate_record(&bytes).is_err());
}

#[rstest]
#[case::valid_z(b"ZZZterminated\0", true)]
#[case::valid_b_array(b"XYBi\x02\0\0\0\x01\0\0\0\xfe\xff\xff\xff", true)]
#[case::unterminated_z(b"ZZZunterminated", false)]
#[case::truncated_b_array(b"XYBi\x02\0\0\0\x01\0\0\0", false)]
#[case::invalid_trailing_aux(b"XY?", false)]
fn spliced_alignment_validates_aux_after_valid_core(#[case] aux: &[u8], #[case] valid: bool) {
    let mut body = record(b"valid-core").to_vec();
    // A valid prefix tag ensures the guard must check coverage beyond the first parsed field.
    body.extend_from_slice(b"RGZrg\0");
    assert!(validate_record(&body).is_ok());
    let aux_offset = fgumi_raw_bam::aux_data_offset_from_record(&body).unwrap();
    body.extend_from_slice(aux);
    assert!(fgumi_raw_bam::RawRecordView::try_new(&body).is_some());
    assert_eq!(fgumi_raw_bam::aux_data_offset_from_record(&body), Some(aux_offset));
    let result = validate_record(&body);
    assert_eq!(result.is_ok(), valid, "{result:?}");
    if !valid {
        let error = result.unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("auxiliary fields"), "{error}");
    }
}

#[test]
fn spliced_alignment_error_poisons_reader() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.bam");
    let b = dir.path().join("b.bam");
    write_bam(&a, &header(), &[record(b"first")], &[]);
    write_bam(&b, &header(), &[record(b"second")], &[]);
    let prepared = PreparedInputs::new(&[a, b.clone()], true, 0).unwrap();
    std::fs::write(&b, b"changed").unwrap();
    let InputSource::SplicedBam { blocks: SplicedInput::Blocks(mut blocks), .. } =
        prepared.into_source().unwrap()
    else {
        unreachable!()
    };
    let first = loop {
        match blocks.next_block() {
            Ok(Some(_)) => {}
            Ok(None) => panic!("a replaced input must fail"),
            Err(error) => break error,
        }
    };
    assert!(first.to_string().contains("b.bam"), "{first}");
    assert!(blocks.next_block().unwrap_err().to_string().contains("earlier read"));
}

/// Each input's blocks are tagged with its index, never hold bytes of another
/// input, and inflate to whole records (the first input's after the merged
/// header): the boundary scan relies on all three, on every route and layout.
#[rstest]
fn spliced_blocks_are_tagged_by_input(
    #[values(0, 1, 2, 3)] layout: usize,
    #[values("copy", "rewrite", "sam")] route: &str,
) {
    let dir = tempfile::tempdir().unwrap();
    let header_a = header();
    let header_b: Header = match route {
        "rewrite" => "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:rg\tSM:b\n",
        _ => "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n",
    }
    .parse()
    .unwrap();
    let header_a: Header = if route == "rewrite" {
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:rg\tSM:a\n".parse().unwrap()
    } else {
        header_a
    };
    let mut header_bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut header_bytes, &header_a).unwrap();
    let len = header_bytes.len();
    let cuts = match layout {
        0 => vec![],
        1 => vec![len],
        2 => vec![5, len - 2],
        3 => vec![len + 9],
        _ => unreachable!(),
    };
    let counts = [2_usize, 3, 1];
    let paths: Vec<PathBuf> = counts
        .iter()
        .enumerate()
        .map(|(i, &n)| {
            let records: Vec<_> = (0..n).map(|j| record(format!("r{i}_{j}").as_bytes())).collect();
            if i == 1 && route == "sam" {
                let path = dir.path().join("b.sam");
                let lines = semantic_lines(
                    &header_b,
                    &records.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
                    false,
                );
                std::fs::write(
                    &path,
                    format!(
                        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n{}\n",
                        lines.join("\n")
                    ),
                )
                .unwrap();
                path
            } else {
                let path = dir.path().join(format!("{i}.bam"));
                write_bam(&path, if i == 1 { &header_b } else { &header_a }, &records, &cuts);
                path
            }
        })
        .collect();
    let source = PreparedInputs::new(&paths, true, 0).unwrap().into_source().unwrap();
    let mut merged = Vec::new();
    fgumi_bam_io::write_bam_header(&mut merged, source.header()).unwrap();
    let mut inflated: Vec<(u32, Vec<u8>)> = Vec::new();
    for SourcedBlock { block, source } in blocks(source).unwrap() {
        assert!(!block.is_eof(), "no EOF marker is emitted");
        let mut bytes = Vec::new();
        fgumi_bgzf::decompress_block_into_opts(&block, &mut Decompressor::new(), &mut bytes, true)
            .unwrap();
        match inflated.last_mut() {
            Some((last, all)) if *last == source => all.extend_from_slice(&bytes),
            Some((last, _)) => {
                assert!(source > *last, "tags never decrease");
                inflated.push((source, bytes));
            }
            None => {
                assert_eq!(source, 0, "the merged header is tagged as the first input");
                inflated.push((source, bytes));
            }
        }
    }
    assert_eq!(inflated.iter().map(|(s, _)| *s).collect::<Vec<_>>(), vec![0, 1, 2]);
    for ((source, bytes), expected) in inflated.iter().zip(counts) {
        let mut at = if *source == 0 {
            assert!(bytes.starts_with(&merged), "input 1 begins with the merged header");
            merged.len()
        } else {
            0
        };
        let mut records = 0;
        while at < bytes.len() {
            let size = u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
            at += 4 + size;
            records += 1;
        }
        assert_eq!((at, records), (bytes.len(), expected), "input {}", source + 1);
    }
}

#[rstest]
#[case::regulars_only(4, 0, 0)]
#[case::single_stream_keeps_existing_policy(0, 1, 0)]
#[case::mixed(2, 3, 3)]
#[case::streams_only(0, 3, 3)]
fn spliced_alignment_reserves_only_retained_stream_handles(
    #[case] regulars: usize,
    #[case] streams: usize,
    #[case] expected: u64,
) {
    let dir = tempfile::tempdir().unwrap();
    let mut paths = Vec::new();
    for i in 0..regulars {
        let path = dir.path().join(format!("regular{i}"));
        File::create(&path).unwrap();
        paths.push(path);
    }
    for i in 0..streams {
        let path = dir.path().join(format!("stream{i}"));
        assert!(std::process::Command::new("mkfifo").arg(&path).status().unwrap().success());
        paths.push(path);
    }
    assert_eq!(stream_handle_reservation(&paths), expected);
}

#[cfg(feature = "cram")]
#[rstest]
#[case::cram_first(true, [1, 2, 3, 0])]
#[case::cram_last(false, [0, 1, 2, 3])]
fn spliced_alignment_cram_inputs(#[case] cram_first: bool, #[case] expected_order: [usize; 4]) {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("input.bam");
    let cram = dir.path().join("input.data");
    let header: Header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n@PG\tID:pg\tPN:aligner\n@RG\tID:rg\tSM:sample\n".parse().unwrap();
    let bam_record = SamBuilder::new()
        .read_name(b"bam")
        .ref_id(0)
        .pos(4)
        .mapq(60)
        .cigar_ops(&[4 << 4])
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .add_string_tag(fgumi_raw_bam::SamTag::RX, b"keep-bam")
        .build();
    write_bam(&bam, &header, &[bam_record], &[]);
    let cram_lines = [
        "pair\t99\tchr1\t11\t51\t4M\t=\t31\t24\tACGT\t?@AB\tRG:Z:rg\tPG:Z:pg\tRX:Z:AA-TT\tAS:i:-7\tXY:B:i,1,-2,3",
        "pair\t147\tchr1\t31\t42\t4M\t=\t11\t-24\tTGCA\tABCD\tRG:Z:rg\tPG:Z:pg\tRX:Z:AA-TT\tZF:f:1.5\tZZ:Z:keep-mate",
        "unmapped\t4\t*\t0\t42\t4M\t*\t0\t0\tNNNN\t!!!!\tRG:Z:rg\tPG:Z:pg\tRX:Z:unmapped\tZZ:Z:keep-unmapped",
    ];
    let mut sam_reader = noodles::sam::io::Reader::new(Cursor::new(cram_lines.join("\n") + "\n"));
    let cram_records = sam_reader
        .record_bufs(&header)
        .map(|record| fgumi_raw_bam::encode_record_buf_to_raw(&record.unwrap(), &header).unwrap());
    write_cram_records(&cram, &header, cram_records);
    let paths = if cram_first { vec![cram, bam] } else { vec![bam, cram] };
    let (header, records) =
        decode(PreparedInputs::new(&paths, true, 0).unwrap().into_source().unwrap()).unwrap();
    // Normalize only the CRAM segment; ordinary BAM content must remain unchanged.
    let split = if cram_first { 3 } else { 1 };
    let (first, second) = records.split_at(split);
    let actual =
        [semantic_lines(&header, first, cram_first), semantic_lines(&header, second, !cram_first)]
            .concat();
    let expected = [
        "bam\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\t????\tRX:Z:keep-bam",
        cram_lines[0],
        cram_lines[1],
        // Missing MAPQ is 255 in SAM; unmapped CIGAR is deliberately not retained by CRAM.
        "unmapped\t4\t*\t0\t255\t*\t*\t0\t0\tNNNN\t!!!!\tRG:Z:rg\tPG:Z:pg\tRX:Z:unmapped\tZZ:Z:keep-unmapped",
    ];
    assert_eq!(actual, expected_order.map(|i| canonical_line(expected[i])));
}

/// Counts the bytes taken from it, to show whether a reader reads ahead.
struct CountingReader<R> {
    inner: R,
    taken: Arc<std::sync::atomic::AtomicUsize>,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.inner.read(output)?;
        self.taken.fetch_add(count, std::sync::atomic::Ordering::SeqCst);
        Ok(count)
    }
}

/// An input's body is read ahead by a stream's read buffer or, without one, by
/// `--async-reader`'s prefetch; otherwise only as the consumer asks.
#[rstest]
#[case::file(false, 0, false, false)]
#[case::file_async(false, 0, true, true)]
#[case::file_ignores_read_buffer(false, 1 << 16, false, false)]
#[case::stream(true, 0, false, false)]
#[case::stream_async(true, 0, true, true)]
#[case::stream_read_buffer(true, 1 << 16, false, true)]
fn body_reader_reads_ahead_only_when_asked(
    #[case] stream: bool,
    #[case] read_buffer: usize,
    #[case] async_reader: bool,
    #[case] reads_ahead: bool,
) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let taken = Arc::new(AtomicUsize::new(0));
    let inner = CountingReader { inner: Cursor::new(vec![7; 1 << 20]), taken: Arc::clone(&taken) };
    let mut reader = body_reader(Box::new(inner), stream, read_buffer, async_reader).unwrap();
    reader.read_exact(&mut [0u8; 1]).unwrap();
    assert_eq!(taken.load(Ordering::SeqCst) > 1, reads_ahead);
}

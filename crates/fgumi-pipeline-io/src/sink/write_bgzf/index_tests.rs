//! Inline BAI tests: the sink's `.bai` checked against independent indexers
//! (noodles re-indexing the written BAM, a linear scan, and `samtools` when it
//! is on `PATH`), on every way a sink can be built.
//!
//! Test data is generated here: coordinate-sorted records over a header with a
//! chosen number of references, cut into the uncompressed blocks the pipeline's
//! compressor would be fed, and compressed with their `.bai` manifests.

use std::collections::VecDeque;
use std::ffi::OsString;
use std::fmt::Write as _;
use std::io;
use std::path::Path;
use std::process::Command;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use fgumi_bgzf::{BGZF_EOF, BGZF_MAX_BLOCK_SIZE};
use fgumi_pipeline_core::{
    PipelineError, Unpushed,
    builder::{Pipeline, PipelineConfig},
    held::HeldSlot,
    outputs::OrderedBytesSingle,
    queues::QueueSpec,
    reorder::BranchOrdering,
    step::{Step, StepCtx, StepKind, StepOutcome, StepProfile},
};
use fgumi_raw_bam::testutil::{encode_op, make_bam_bytes};
use noodles::core::{Position, Region};
use noodles::sam::Header;
use noodles::sam::alignment::RecordBuf;
use rstest::rstest;

use super::WriteBgzfFile;
use crate::output_compress::OutputCompressor;
use crate::sort::testing::{chance, fixture_rng};
use crate::types::{BgzfBlock, DecompressedBlock};

/// Length of every reference in [`header_with_refs`].
const REF_LEN: usize = 1_000_000;
/// Read pairs placed on each reference that holds records.
const PAIRS_PER_REF: usize = 400;
/// Records with no reference and no position, at the end of the stream.
const UNPLACED: usize = 40;
/// Records per uncompressed block, in order; the rest go in blocks of
/// [`TAIL_BLOCK_RECORDS`]. The `0` is an empty block, and the `1_000`-record
/// block is larger than one BGZF block.
const LEADING_BLOCK_RECORDS: [usize; 3] = [100, 0, 1_000];
const TAIL_BLOCK_RECORDS: usize = 300;

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const READ1: u16 = 0x40;
const READ2: u16 = 0x80;

/// The SAM text of a header with `refs` `@SQ` lines, with `SO:coordinate`
/// when `sorted`.
fn header_text(refs: usize, sorted: bool) -> String {
    let mut text =
        if sorted { "@HD\tVN:1.6\tSO:coordinate\n".to_string() } else { "@HD\tVN:1.6\n".into() };
    for i in 0..refs {
        writeln!(text, "@SQ\tSN:chr{i}\tLN:{REF_LEN}").expect("write to a String");
    }
    text
}

/// A header with `refs` `@SQ` lines and `SO:coordinate`. `refs = 3`
/// compresses to one BGZF block; `refs = 4_000` to several (asserted by the
/// caller).
pub(super) fn header_with_refs(refs: usize) -> Header {
    header_text(refs, true).parse().expect("valid SAM header")
}

/// The fixture's records over `refs` references, coordinate-sorted, as BAM
/// record bodies: read pairs on references `0`, `1` and `refs - 1`, some
/// with a placed-but-unmapped mate, then unplaced pairs.
fn sorted_records(refs: usize) -> Vec<Vec<u8>> {
    let mut rng = fixture_rng(0x5A);
    let cigar = [encode_op(0, 40)];
    let mut placed: Vec<(i32, i32, Vec<u8>)> = Vec::new();
    let mut n = 0usize;
    for tid in [0, 1, refs - 1] {
        let tid = i32::try_from(tid).expect("tid fits i32");
        for _ in 0..PAIRS_PER_REF {
            let pos: i32 = rand::RngExt::random_range(&mut rng, 0..999_000);
            let name = format!("r{n:06}").into_bytes();
            n += 1;
            if chance(&mut rng, 10) {
                let flags = PAIRED | READ1 | MATE_UNMAPPED;
                placed.push((
                    tid,
                    pos,
                    make_bam_bytes(tid, pos, flags, &name, &cigar, 40, tid, pos, &[]),
                ));
                let flags = PAIRED | READ2 | UNMAPPED;
                placed.push((
                    tid,
                    pos,
                    make_bam_bytes(tid, pos, flags, &name, &[], 40, tid, pos, &[]),
                ));
            } else {
                let mate = pos + 200;
                let flags = PAIRED | READ1 | MATE_REVERSE;
                placed.push((
                    tid,
                    pos,
                    make_bam_bytes(tid, pos, flags, &name, &cigar, 40, tid, mate, &[]),
                ));
                let flags = PAIRED | READ2 | REVERSE;
                placed.push((
                    tid,
                    mate,
                    make_bam_bytes(tid, mate, flags, &name, &cigar, 40, tid, pos, &[]),
                ));
            }
        }
    }
    placed.sort_by_key(|(tid, pos, _)| (*tid, *pos));
    let mut records: Vec<Vec<u8>> = placed.into_iter().map(|(_, _, r)| r).collect();
    for i in 0..UNPLACED {
        let name = format!("u{i:06}").into_bytes();
        let read = if i % 2 == 0 { READ1 } else { READ2 };
        let flags = PAIRED | UNMAPPED | MATE_UNMAPPED | read;
        records.push(make_bam_bytes(-1, -1, flags, &name, &[], 40, -1, -1, &[]));
    }
    records
}

/// The `u32` LE length prefix then the body, as records are framed on disk.
fn frame(record: &[u8]) -> Vec<u8> {
    let len = u32::try_from(record.len()).expect("record fits u32");
    [&len.to_le_bytes()[..], record].concat()
}

/// Coordinate-sorted records over `header`, framed as on disk (`u32` LE
/// length, then the body), cut into the uncompressed blocks the sink will be
/// fed. Asserts the shapes the index tests rely on.
pub(super) fn sorted_blocks(header: &Header) -> Vec<DecompressedBlock> {
    let refs = header.reference_sequences().len();
    let records = sorted_records(refs);

    // Shapes: three references hold records, placed-but-unmapped mates exist,
    // unplaced records come last.
    let tid = |r: &[u8]| i32::from_le_bytes(r[0..4].try_into().expect("4 bytes"));
    let flags = |r: &[u8]| u16::from_le_bytes(r[14..16].try_into().expect("2 bytes"));
    let mut tids: Vec<i32> = records.iter().map(|r| tid(r)).filter(|&t| t >= 0).collect();
    tids.dedup();
    assert!(tids.len() >= 3, "records on at least three references: {tids:?}");
    assert!(
        records.iter().any(|r| tid(r) >= 0 && flags(r) & UNMAPPED != 0),
        "a placed-but-unmapped mate"
    );
    let first_unplaced = records.iter().position(|r| tid(r) < 0).expect("unplaced records");
    assert!(records[first_unplaced..].iter().all(|r| tid(r) < 0), "unplaced records are last");

    let mut sizes: Vec<usize> = LEADING_BLOCK_RECORDS.to_vec();
    let mut left = records.len() - sizes.iter().sum::<usize>();
    while left > 0 {
        let n = left.min(TAIL_BLOCK_RECORDS);
        sizes.push(n);
        left -= n;
    }
    let mut records = records.iter();
    let blocks: Vec<DecompressedBlock> = sizes
        .iter()
        .enumerate()
        .map(|(i, &n)| DecompressedBlock {
            batch_serial: i as u64,
            bytes: records.by_ref().take(n).flat_map(|r| frame(r)).collect(),
        })
        .collect();

    assert!(blocks.iter().any(|b| b.bytes.is_empty()), "an empty block");
    let big = blocks
        .iter()
        .find(|b| b.bytes.len() > BGZF_MAX_BLOCK_SIZE)
        .expect("a block larger than one BGZF block");
    // A record straddles a physical block boundary: walk the big block's frames.
    let mut off = 0usize;
    let mut straddles = false;
    while off < big.bytes.len() {
        let len = 4 + u32::from_le_bytes(big.bytes[off..off + 4].try_into().unwrap()) as usize;
        straddles |= off / BGZF_MAX_BLOCK_SIZE != (off + len - 1) / BGZF_MAX_BLOCK_SIZE;
        off += len;
    }
    assert!(straddles, "a record straddles a physical BGZF block boundary");
    blocks
}

/// `blocks` compressed with their `.bai` manifests, as the pipeline's
/// compressor does: `OutputCompressor::new(level, true)`.
pub(super) fn indexed_blocks(blocks: &[DecompressedBlock], level: u32) -> Vec<BgzfBlock> {
    let mut compressor = OutputCompressor::new(level, true);
    blocks
        .iter()
        .map(|b| {
            compressor
                .compress(DecompressedBlock {
                    batch_serial: b.batch_serial,
                    bytes: b.bytes.clone(),
                })
                .expect("compress")
        })
        .collect()
}

/// The uncompressed bytes of every record in `blocks`, in order.
pub(super) fn record_bytes(blocks: &[DecompressedBlock]) -> Vec<u8> {
    blocks.iter().flat_map(|b| b.bytes.iter().copied()).collect()
}

/// Exclusive source pushing its blocks in order, one per `try_run`.
pub(super) struct BlockSource {
    blocks: VecDeque<BgzfBlock>,
    held: HeldSlot<Unpushed<BgzfBlock>>,
    /// Set once the first block was pushed.
    pushed_one: Option<Arc<AtomicBool>>,
    /// Fail the step with `SOURCE_FAILED` once this many blocks were pushed.
    fail_after: Option<usize>,
    pushed: usize,
}

/// The error a [`BlockSource`] built with `fail_after` returns.
pub(super) const SOURCE_FAILED: &str = "the test source failed";

impl BlockSource {
    pub(super) fn new(blocks: Vec<BgzfBlock>) -> Self {
        Self {
            blocks: blocks.into(),
            held: HeldSlot::new(),
            pushed_one: None,
            fail_after: None,
            pushed: 0,
        }
    }

    fn note_push(&mut self) {
        self.pushed += 1;
        if let Some(flag) = &self.pushed_one {
            flag.store(true, Ordering::Release);
        }
    }
}

impl Step for BlockSource {
    type Input = ();
    type Outputs = OrderedBytesSingle<BgzfBlock>;
    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "BlockSource",
            kind: StepKind::Exclusive,
            sticky: true,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 4 << 20 }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }
    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => self.note_push(),
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
            }
        }
        if self.fail_after == Some(self.pushed) {
            return Err(io::Error::other(SOURCE_FAILED));
        }
        let Some(block) = self.blocks.pop_front() else {
            return Ok(StepOutcome::Finished);
        };
        match ctx.outputs.push(block) {
            Ok(()) => self.note_push(),
            Err(unpushed) => self.held.put(unpushed),
        }
        Ok(StepOutcome::Progress)
    }
}

/// Runs `source -> sink` to completion on `threads` workers. A step's error
/// is returned as that step's `io::Error`.
pub(super) fn run_source(
    sink: WriteBgzfFile,
    source: BlockSource,
    threads: usize,
) -> io::Result<()> {
    let builder = Pipeline::builder();
    builder.chain(source).chain(sink).into_sink_marker();
    let pipeline = builder.build().map_err(|e| io::Error::other(e.to_string()))?;
    pipeline.run(PipelineConfig { threads, ..Default::default() }).map_err(|e| match e {
        PipelineError::Io { source, .. } => source,
        other => io::Error::other(other.to_string()),
    })
}

/// Runs `source -> sink` to completion on `threads` workers.
pub(super) fn run_sink(
    sink: WriteBgzfFile,
    blocks: Vec<BgzfBlock>,
    threads: usize,
) -> io::Result<()> {
    run_source(sink, BlockSource::new(blocks), threads)
}

/// Every region the index tests query, per reference of `header`: the whole
/// sequence and eight windows tiling it.
fn regions(header: &Header) -> Vec<Region> {
    let mut regions = Vec::new();
    for (name, reference) in header.reference_sequences() {
        let name = name.to_string();
        let len = usize::from(reference.length());
        regions.push(Region::new(name.clone(), ..));
        let step = len.div_ceil(8).max(1);
        for start in (1..=len).step_by(step) {
            let end = (start + step - 1).min(len);
            let interval = Position::new(start).unwrap()..=Position::new(end).unwrap();
            regions.push(Region::new(name.clone(), interval));
        }
    }
    regions
}

/// The records each region query returns through `bai`: per reference the
/// whole sequence and eight windows tiling it, then the unplaced records.
pub(super) fn query_results(bam: &Path, bai: &Path) -> Vec<(String, Vec<RecordBuf>)> {
    let index = noodles::bam::bai::fs::read(bai).unwrap();
    let mut reader = noodles::bam::io::indexed_reader::Builder::default()
        .set_index(index)
        .build_from_path(bam)
        .unwrap();
    let header = reader.read_header().unwrap();
    let records = |results: &mut dyn Iterator<Item = io::Result<noodles::bam::Record>>| {
        results
            .map(|r| RecordBuf::try_from_alignment_record(&header, &r.unwrap()).unwrap())
            .collect::<Vec<_>>()
    };
    let mut out = Vec::new();
    for region in regions(&header) {
        let mut query = reader.query(&header, &region).unwrap().records();
        out.push((region.to_string(), records(&mut query)));
    }
    // noodles' unmapped query starts at the last linear bin holding a record,
    // so it also returns placed-but-unmapped mates there; keep the unplaced.
    let unplaced: Vec<RecordBuf> = records(&mut reader.query_unmapped().unwrap())
        .into_iter()
        .filter(|r| r.reference_sequence_id().is_none())
        .collect();
    out.push(("unplaced".to_string(), unplaced));
    out
}

/// The same regions answered by a linear scan of `bam` (no index), with
/// noodles' own overlap rule, then the records with no reference.
pub(super) fn scan_results(bam: &Path) -> Vec<(String, Vec<RecordBuf>)> {
    use noodles::sam::alignment::Record as _;
    let mut reader = noodles::bam::io::reader::Builder.build_from_path(bam).unwrap();
    let header = reader.read_header().unwrap();
    let records: Vec<noodles::bam::Record> = reader.records().map(Result::unwrap).collect();
    let ref_id = |r: &noodles::bam::Record| r.reference_sequence_id().transpose().unwrap();
    let to_buf =
        |r: &noodles::bam::Record| RecordBuf::try_from_alignment_record(&header, r).unwrap();
    let mut by_ref: Vec<Vec<&noodles::bam::Record>> =
        vec![Vec::new(); header.reference_sequences().len()];
    for record in &records {
        if let Some(id) = ref_id(record) {
            by_ref[id].push(record);
        }
    }
    let mut out = Vec::new();
    for region in regions(&header) {
        let id = header.reference_sequences().get_index_of(region.name()).unwrap();
        let interval = region.interval();
        let unbounded = interval.start().is_none() && interval.end().is_none();
        let hits = by_ref[id]
            .iter()
            .copied()
            .filter(|r| {
                unbounded
                    || match (
                        r.alignment_start().transpose().unwrap(),
                        r.alignment_end().transpose().unwrap(),
                    ) {
                        (Some(start), Some(end)) => interval.intersects((start..=end).into()),
                        _ => false,
                    }
            })
            .map(to_buf)
            .collect();
        out.push((region.to_string(), hits));
    }
    let unplaced = records.iter().filter(|r| ref_id(r).is_none()).map(to_buf).collect();
    out.push(("unplaced".to_string(), unplaced));
    out
}

/// Asserts two sets of region results are equal, naming the first region
/// that differs and the records only one side returned.
pub(super) fn assert_same_results(
    left: &[(String, Vec<RecordBuf>)],
    right: &[(String, Vec<RecordBuf>)],
    context: &str,
) {
    assert_eq!(left.len(), right.len(), "{context}: region counts differ");
    for ((region, l), (other, r)) in left.iter().zip(right) {
        assert_eq!(region, other, "{context}: regions differ");
        if l != r {
            let names = |v: &[RecordBuf]| -> Vec<String> {
                v.iter().map(|x| format!("{:?}@{:?}", x.name(), x.alignment_start())).collect()
            };
            let (ln, rn) = (names(l), names(r));
            let only_left: Vec<_> = ln.iter().filter(|n| !rn.contains(n)).collect();
            let only_right: Vec<_> = rn.iter().filter(|n| !ln.contains(n)).collect();
            panic!(
                "{context}: {region} differs ({} vs {} records); only left: {only_left:?}; \
                 only right: {only_right:?}",
                l.len(),
                r.len()
            );
        }
    }
}

/// The uncompressed bytes of the BGZF file at `path`.
fn inflate(path: &Path) -> Vec<u8> {
    let mut reader = noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap());
    let mut out = Vec::new();
    io::Read::read_to_end(&mut reader, &mut out).unwrap();
    out
}

/// The BAM header bytes `header` serializes to.
fn header_bytes(header: &Header) -> Vec<u8> {
    let mut bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut bytes, header).unwrap();
    bytes
}

/// The number of BGZF blocks at the start of the file at `path` that hold
/// its first `uncompressed` bytes.
fn blocks_holding(path: &Path, uncompressed: usize) -> usize {
    let bytes = std::fs::read(path).unwrap();
    let (mut off, mut seen, mut n) = (0usize, 0usize, 0usize);
    while seen < uncompressed {
        let bsize = usize::from(u16::from_le_bytes([bytes[off + 16], bytes[off + 17]])) + 1;
        let isize = u32::from_le_bytes(bytes[off + bsize - 4..off + bsize].try_into().unwrap());
        seen += isize as usize;
        off += bsize;
        n += 1;
    }
    n
}

/// Whether `samtools` runs.
fn samtools_available() -> bool {
    Command::new("samtools").arg("--version").output().is_ok_and(|o| o.status.success())
}

/// Runs `samtools` with `args`, asserting it succeeded, and returns stdout.
fn samtools<I, S>(args: I) -> Vec<u8>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    let out = Command::new("samtools").args(&args).output().expect("samtools runs");
    assert!(
        out.status.success(),
        "samtools {args:?} failed:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

/// The `samtools` half of the oracle: `bam` with `bai` beside it agrees with
/// `bam` indexed by `samtools index`, on `idxstats` and on `samtools view`
/// of every region of [`query_results`] for the references holding records,
/// plus every reference at once through the multi-region iterator.
fn assert_samtools_agrees(bam: &Path, bai: &Path, work: &Path, test: &str) {
    if !samtools_available() {
        println!("SKIP samtools half of {test}");
        return;
    }
    let (ours, theirs) = (work.join("ours"), work.join("theirs"));
    std::fs::create_dir_all(&ours).unwrap();
    std::fs::create_dir_all(&theirs).unwrap();
    let (our_bam, their_bam) = (ours.join("x.bam"), theirs.join("x.bam"));
    std::fs::copy(bam, &our_bam).unwrap();
    std::fs::copy(bai, ours.join("x.bam.bai")).unwrap();
    std::fs::copy(bam, &their_bam).unwrap();
    samtools([OsString::from("quickcheck"), our_bam.clone().into()]);
    let samtools_bai = theirs.join("x.bam.bai");
    samtools([OsString::from("index"), "-o".into(), samtools_bai.into(), their_bam.clone().into()]);
    assert_eq!(
        samtools([OsString::from("idxstats"), our_bam.clone().into()]),
        samtools([OsString::from("idxstats"), their_bam.clone().into()]),
        "{test}: idxstats differ"
    );

    let header =
        noodles::bam::io::reader::Builder.build_from_path(bam).unwrap().read_header().unwrap();
    let populated: Vec<String> = scan_results(bam)
        .into_iter()
        .filter(|(region, records)| {
            !records.is_empty() && !region.contains(':') && region != "unplaced"
        })
        .map(|(region, _)| region)
        .collect();
    let view =
        |bam: &Path, region: &str| samtools([OsString::from("view"), bam.into(), region.into()]);
    for region in regions(&header).iter().map(ToString::to_string) {
        let name = region.split(':').next().unwrap();
        if populated.iter().any(|p| p == name) {
            assert_eq!(
                view(&our_bam, &region),
                view(&their_bam, &region),
                "{test}: {region} differs"
            );
        }
    }
    assert_eq!(view(&our_bam, "*"), view(&their_bam, "*"), "{test}: unplaced records differ");
    let bed = work.join("all.bed");
    let mut lines = String::new();
    for (name, reference) in header.reference_sequences() {
        writeln!(lines, "{name}\t0\t{}", usize::from(reference.length()))
            .expect("write to a String");
    }
    std::fs::write(&bed, lines).unwrap();
    let all = |bam: &Path| {
        samtools([OsString::from("view"), "-M".into(), "-L".into(), bed.clone().into(), bam.into()])
    };
    assert_eq!(all(&our_bam), all(&their_bam), "{test}: the all-references view differs");
}

/// The BAM at `bam` (indexed by `bai`) is the fixture: one EOF, the
/// fixture's records in order, a `.bai` that agrees with a scan, with
/// noodles' own index and with samtools, and holds `refs` references.
pub(super) fn assert_index_is_right(
    bam: &Path,
    bai: &Path,
    blocks: &[DecompressedBlock],
    refs: usize,
    test: &str,
) {
    let bytes = std::fs::read(bam).unwrap();
    assert_eq!(&bytes[bytes.len() - BGZF_EOF.len()..], &BGZF_EOF, "{test}: ends with EOF");
    let without = &bytes[..bytes.len() - BGZF_EOF.len()];
    assert!(
        without.len() < BGZF_EOF.len() || without[without.len() - BGZF_EOF.len()..] != BGZF_EOF,
        "{test}: exactly one EOF"
    );
    let mut reader = noodles::bam::io::reader::Builder.build_from_path(bam).unwrap();
    let header = reader.read_header().unwrap();
    let decoded = reader.records().map(Result::unwrap).count();
    let expected = record_bytes(blocks);
    let header_len = header_bytes(&header).len();
    assert_eq!(&inflate(bam)[header_len..], &expected[..], "{test}: the records, in order");
    assert_eq!(decoded, sorted_records(refs).len(), "{test}: noodles decodes every record");

    let ours = query_results(bam, bai);
    assert_same_results(&ours, &scan_results(bam), &format!("{test}: the index against a scan"));

    let copy_dir = tempfile::tempdir().unwrap();
    let copy = copy_dir.path().join("copy.bam");
    std::fs::copy(bam, &copy).unwrap();
    let noodles_index = noodles::bam::fs::index(&copy).unwrap();
    let noodles_bai = copy_dir.path().join("copy.bam.bai");
    let noodles::bam::Index::Bai(noodles_index) = noodles_index else {
        panic!("{test}: noodles indexed a coordinate-sorted BAM as CSI");
    };
    noodles::bam::bai::fs::write(&noodles_bai, &noodles_index).unwrap();
    assert_same_results(
        &query_results(&copy, &noodles_bai),
        &ours,
        &format!("{test}: noodles' index against ours"),
    );

    let index = noodles::bam::bai::fs::read(bai).unwrap();
    assert_eq!(index.reference_sequences().len(), refs, "{test}: one entry per reference");

    assert_samtools_agrees(bam, bai, copy_dir.path(), test);
}

/// The eager sink's inline index (`new` + `with_bai_index`) agrees with
/// noodles re-indexing the BAM, a linear scan and `samtools index`, for a
/// header of one and of several BGZF blocks, at levels 0, 1 and 6.
#[rstest]
fn eager_inline_index_matches_independent_indexers(
    #[values(3, 4_000)] refs: usize,
    #[values(0, 1, 6)] level: u32,
    #[values(1, 2)] threads: usize,
) {
    let header = header_with_refs(refs);
    let blocks = sorted_blocks(&header);
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let bai = dir.path().join("out.bam.bai");
    let sink = WriteBgzfFile::new(&bam, &header, level).unwrap().with_bai_index(bai.clone(), refs);
    run_sink(sink, indexed_blocks(&blocks, level), threads).unwrap();

    let test = format!("eager refs={refs} level={level} threads={threads}");
    assert_index_is_right(&bam, &bai, &blocks, refs, &test);
    let header_blocks = blocks_holding(&bam, header_bytes(&header).len());
    if refs == 4_000 {
        assert!(header_blocks > 1, "{test}: the header spans {header_blocks} BGZF block(s)");
    } else {
        assert_eq!(header_blocks, 1, "{test}: the header fits one BGZF block");
    }
}

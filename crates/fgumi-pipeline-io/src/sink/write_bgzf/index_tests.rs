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
use std::path::{Path, PathBuf};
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

use super::{HeaderHandle, ResolvedHeaderTransform, SinkHeader, WriteBgzfFile};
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

/// [`header_with_refs`] without `@HD SO`.
pub(super) fn unsorted_header_with_refs(refs: usize) -> Header {
    header_text(refs, false).parse().expect("valid SAM header")
}

/// A header with `refs` `@SQ` lines and `SO:coordinate`. `refs = 3`
/// compresses to one BGZF block; `refs = 4_000` to several (asserted by the
/// caller).
pub(super) fn header_with_refs(refs: usize) -> Header {
    header_text(refs, true).parse().expect("valid SAM header")
}

/// A sorted header with one reference, `chr0`, `len` bp long.
fn header_with_reference_of(len: usize) -> Header {
    format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr0\tLN:{len}\n")
        .parse()
        .expect("valid SAM header")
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

    /// Set `flag` once the first block was pushed.
    pub(super) fn signalling(mut self, flag: Arc<AtomicBool>) -> Self {
        self.pushed_one = Some(flag);
        self
    }

    /// Fail after pushing `n` blocks.
    pub(super) fn failing_after(mut self, n: usize) -> Self {
        self.fail_after = Some(n);
        self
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

/// How the sink under test is built, and when its index is requested.
#[derive(Clone, Copy, Debug)]
enum Build {
    /// `new`, then the request.
    EagerNew,
    /// `deferred_from` with an eager header, the request, then `open()`.
    DeferredRequestedBeforeOpen,
    /// `deferred_from` with an eager header, `open()`, then the request.
    DeferredRequestedAfterOpen,
    /// `deferred` (the rejects constructor), the request, then `open()`.
    DeferredViaDeferred,
    /// `new_with_handle` and the request; the handle resolves before the run.
    PendingResolvedBeforeRun,
    /// As above; the handle resolves once the source pushed its first block.
    PendingResolvedAfterBlocksQueued,
    /// `deferred_from` with a runtime header, the request, then `open()`; the
    /// handle resolves before the run.
    DeferredPendingResolvedBeforeRun,
    /// As above; the handle resolves once the source pushed its first block.
    DeferredPendingResolvedAfterBlocksQueued,
    /// As above, with a transform that sets `SO:coordinate` and appends an
    /// `@CO` to a resolved header that has neither.
    DeferredPendingWithTransform,
    /// `deferred_from` with a runtime header, `open()`, then the request; the
    /// handle resolves before the run.
    DeferredPendingRequestedAfterOpen,
}

/// When a sink's pending header is resolved.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Resolve {
    /// The header is eager: nothing to resolve.
    Never,
    /// Before the pipeline runs.
    BeforeRun,
    /// Once the source pushed its first block.
    AfterBlocksQueued,
}

/// The comment [`transform`] appends.
const TRANSFORM_COMMENT: &str = "added by the transform";

/// A transform that sets `SO:coordinate` and appends [`TRANSFORM_COMMENT`].
fn transform() -> ResolvedHeaderTransform {
    use noodles::sam::header::record::value::map::header::tag::SORT_ORDER;
    Arc::new(|mut header: Header| {
        let hd = header.header_mut().get_or_insert_with(Default::default);
        hd.other_fields_mut().insert(SORT_ORDER, "coordinate".into());
        header.comments_mut().push(TRANSFORM_COMMENT.into());
        Ok(header)
    })
}

/// A sink under test: the sink, its handle and the header to resolve it with
/// (for a runtime header), and when to resolve it.
struct Built {
    sink: WriteBgzfFile,
    handle: Option<(HeaderHandle, Header)>,
    resolve: Resolve,
}

impl Build {
    /// The header the sink under test writes, given the fixture's `refs`.
    fn final_header(self, refs: usize) -> Header {
        let mut header = header_with_refs(refs);
        if matches!(self, Self::DeferredPendingWithTransform) {
            header.comments_mut().push(TRANSFORM_COMMENT.into());
        }
        header
    }

    /// The sink under test, writing `path`, whose written header is
    /// [`Self::final_header`].
    fn sink(self, path: &Path, refs: usize, level: u32) -> Built {
        let sidecar = fgumi_bam_io::bai_sidecar_path(path);
        let header = header_with_refs(refs);
        let eager = || SinkHeader::Eager(Box::new(header.clone()));
        let request =
            |sink: WriteBgzfFile| sink.with_bai_index_from_header(sidecar.clone()).unwrap();
        let handle = HeaderHandle::new();
        let pending = |transform: Option<ResolvedHeaderTransform>| SinkHeader::Deferred {
            handle: handle.clone(),
            transform,
        };
        let (sink, resolve) = match self {
            Self::EagerNew => {
                (request(WriteBgzfFile::new(path, &header, level).unwrap()), Resolve::Never)
            }
            Self::DeferredRequestedBeforeOpen => {
                let (sink, open) = WriteBgzfFile::deferred_from(path.to_path_buf(), eager(), level);
                let sink = request(sink);
                open.open().unwrap();
                (sink, Resolve::Never)
            }
            Self::DeferredRequestedAfterOpen => {
                let (sink, open) = WriteBgzfFile::deferred_from(path.to_path_buf(), eager(), level);
                open.open().unwrap();
                (request(sink), Resolve::Never)
            }
            Self::DeferredViaDeferred => {
                let (sink, open) =
                    WriteBgzfFile::deferred(path.to_path_buf(), header.clone(), level);
                let sink = request(sink);
                open.open().unwrap();
                (sink, Resolve::Never)
            }
            Self::PendingResolvedBeforeRun | Self::PendingResolvedAfterBlocksQueued => {
                let sink =
                    WriteBgzfFile::new_with_handle(path, handle.clone(), level, None).unwrap();
                let resolve = if matches!(self, Self::PendingResolvedBeforeRun) {
                    Resolve::BeforeRun
                } else {
                    Resolve::AfterBlocksQueued
                };
                (request(sink), resolve)
            }
            Self::DeferredPendingResolvedBeforeRun
            | Self::DeferredPendingResolvedAfterBlocksQueued
            | Self::DeferredPendingWithTransform => {
                let with = matches!(self, Self::DeferredPendingWithTransform).then(transform);
                let (sink, open) =
                    WriteBgzfFile::deferred_from(path.to_path_buf(), pending(with), level);
                let sink = request(sink);
                open.open().unwrap();
                let resolve = if matches!(self, Self::DeferredPendingResolvedBeforeRun) {
                    Resolve::BeforeRun
                } else {
                    Resolve::AfterBlocksQueued
                };
                (sink, resolve)
            }
            Self::DeferredPendingRequestedAfterOpen => {
                let (sink, open) =
                    WriteBgzfFile::deferred_from(path.to_path_buf(), pending(None), level);
                open.open().unwrap();
                (request(sink), Resolve::BeforeRun)
            }
        };
        let resolved = if matches!(self, Self::DeferredPendingWithTransform) {
            unsorted_header_with_refs(refs)
        } else {
            header
        };
        let handle = (resolve != Resolve::Never).then_some((handle, resolved));
        Built { sink, handle, resolve }
    }
}

/// Runs `built` on `blocks` to completion, resolving its handle when it
/// says. For [`Resolve::AfterBlocksQueued`], waits (at most 10 s) until the
/// source pushed its first block, asserts the BAM at `bam` is still empty,
/// then resolves the handle while the pipeline runs.
fn run_built(built: Built, blocks: Vec<BgzfBlock>, threads: usize, bam: &Path) -> io::Result<()> {
    let Built { sink, handle, resolve } = built;
    match resolve {
        Resolve::Never => run_sink(sink, blocks, threads),
        Resolve::BeforeRun => {
            let (handle, header) = handle.expect("a pending header");
            handle.set(header).unwrap();
            run_sink(sink, blocks, threads)
        }
        Resolve::AfterBlocksQueued => {
            let (handle, header) = handle.expect("a pending header");
            let pushed = Arc::new(AtomicBool::new(false));
            let source = BlockSource::new(blocks).signalling(Arc::clone(&pushed));
            let run = std::thread::spawn(move || run_source(sink, source, threads));
            let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
            while !pushed.load(Ordering::Acquire) {
                assert!(std::time::Instant::now() < deadline, "the source pushed no block in 10 s");
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
            assert_eq!(
                std::fs::metadata(bam).unwrap().len(),
                0,
                "nothing written before the header"
            );
            handle.set(header).unwrap();
            run.join().expect("the pipeline thread")
        }
    }
}

/// Runs the oracle sink (`new` + `with_bai_index(sidecar, refs)`) on `blocks`
/// behind `header`, in `dir`, and returns its BAM and `.bai` paths.
fn run_oracle(
    dir: &Path,
    header: &Header,
    blocks: Vec<BgzfBlock>,
    level: u32,
    threads: usize,
) -> (PathBuf, PathBuf) {
    let bam = dir.join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let refs = header.reference_sequences().len();
    let sink = WriteBgzfFile::new(&bam, header, level).unwrap().with_bai_index(bai.clone(), refs);
    run_sink(sink, blocks, threads).unwrap();
    (bam, bai)
}

/// The index a sink built any way writes is the eager sink's (on the header
/// the sink wrote): the same BAM bytes, the same `.bai` bytes, and region
/// queries through it agree with a scan.
#[rstest]
#[case::eager_new(Build::EagerNew)]
#[case::deferred_requested_before_open(Build::DeferredRequestedBeforeOpen)]
#[case::deferred_requested_after_open(Build::DeferredRequestedAfterOpen)]
#[case::deferred_via_deferred(Build::DeferredViaDeferred)]
#[case::pending_resolved_before_run(Build::PendingResolvedBeforeRun)]
#[case::pending_resolved_after_blocks_queued(Build::PendingResolvedAfterBlocksQueued)]
#[case::deferred_pending_resolved_before_run(Build::DeferredPendingResolvedBeforeRun)]
#[case::deferred_pending_resolved_after_blocks_queued(
    Build::DeferredPendingResolvedAfterBlocksQueued
)]
#[case::deferred_pending_with_transform(Build::DeferredPendingWithTransform)]
#[case::deferred_pending_requested_after_open(Build::DeferredPendingRequestedAfterOpen)]
fn inline_index_is_the_eager_sinks_index(
    #[case] build: Build,
    #[values(3, 4_000)] refs: usize,
    #[values(0, 1, 6)] level: u32,
    #[values(1, 2)] threads: usize,
) {
    let header = build.final_header(refs);
    let blocks = sorted_blocks(&header);
    let (oracle_dir, dir) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let (oracle_bam, oracle_bai) =
        run_oracle(oracle_dir.path(), &header, indexed_blocks(&blocks, level), level, threads);

    let bam = dir.path().join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let built = build.sink(&bam, refs, level);
    run_built(built, indexed_blocks(&blocks, level), threads, &bam).unwrap();

    let test = format!("{build:?} refs={refs} level={level} threads={threads}");
    assert!(
        std::fs::read(&bam).unwrap() == std::fs::read(&oracle_bam).unwrap(),
        "{test}: BAM bytes"
    );
    assert!(
        std::fs::read(&bai).unwrap() == std::fs::read(&oracle_bai).unwrap(),
        "{test}: .bai bytes"
    );
    assert_same_results(&query_results(&bam, &bai), &scan_results(&bam), &test);
}

/// A request on a pending header counts the references of the header the
/// sink resolves (the request itself takes no count), including none.
#[rstest]
#[case::none(0)]
#[case::one(1)]
#[case::several(5)]
fn pending_index_counts_the_resolved_headers_references(#[case] resolved: usize) {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let handle = HeaderHandle::new();
    let header = SinkHeader::Deferred { handle: handle.clone(), transform: None };
    let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), header, 1);
    let sink = sink.with_bai_index_from_header(bai.clone()).unwrap();
    open.open().unwrap();
    handle.set(header_with_refs(resolved)).unwrap();
    run_sink(sink, vec![], 2).unwrap();
    let index = noodles::bam::bai::fs::read(&bai).unwrap();
    assert_eq!(index.reference_sequences().len(), resolved);
}

/// How a sink already carries an index when `with_bai_index` is called on it.
#[derive(Clone, Copy, Debug)]
enum AlreadyIndexed {
    /// `new`, then `with_bai_index_from_header`.
    FromHeaderOnAnOpenSink,
    /// `deferred_from`, then `with_bai_index_from_header`; not opened.
    FromHeaderOnAnUnopenedSink,
    /// `new`, then `with_bai_index`.
    WithBaiIndex,
}

/// `with_bai_index` on a sink that already carries an index (from either
/// method) panics, naming the output, rather than replacing the first
/// request's sidecar and reference count.
#[rstest]
#[case::from_header_on_an_open_sink(AlreadyIndexed::FromHeaderOnAnOpenSink)]
#[case::from_header_on_an_unopened_sink(AlreadyIndexed::FromHeaderOnAnUnopenedSink)]
#[case::with_bai_index(AlreadyIndexed::WithBaiIndex)]
fn with_bai_index_panics_on_an_indexed_sink(#[case] case: AlreadyIndexed) {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let header = header_with_refs(3);
    let (sink, open) = match case {
        AlreadyIndexed::FromHeaderOnAnOpenSink => (
            WriteBgzfFile::new(&bam, &header, 1)
                .unwrap()
                .with_bai_index_from_header(bai.clone())
                .unwrap(),
            None,
        ),
        AlreadyIndexed::FromHeaderOnAnUnopenedSink => {
            let eager = SinkHeader::Eager(Box::new(header.clone()));
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager, 1);
            (sink.with_bai_index_from_header(bai.clone()).unwrap(), Some(open))
        }
        AlreadyIndexed::WithBaiIndex => {
            (WriteBgzfFile::new(&bam, &header, 1).unwrap().with_bai_index(bai.clone(), 3), None)
        }
    };
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        drop(sink.with_bai_index(bai.clone(), 3));
    }))
    .expect_err("a second index request panics");
    let expected =
        format!("with_bai_index: an inline BAI index was already requested for {}", bam.display());
    assert_eq!(fgumi_bam_io::panic_message(&*payload, "<not a string>"), expected, "{case:?}");
    drop(open);
}

/// A pending-header sink with no block writes one EOF and an empty index
/// with an entry per resolved reference, byte-equal to the eager oracle's.
#[rstest]
fn pending_empty_stream_writes_an_empty_index(#[values(3, 4_000)] refs: usize) {
    let header = header_with_refs(refs);
    let oracle_dir = tempfile::tempdir().unwrap();
    let (oracle_bam, oracle_bai) = run_oracle(oracle_dir.path(), &header, vec![], 1, 2);

    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let handle = HeaderHandle::new();
    let sink = WriteBgzfFile::new_with_handle(&bam, handle.clone(), 1, None)
        .unwrap()
        .with_bai_index_from_header(bai.clone())
        .unwrap();
    handle.set(header).unwrap();
    run_sink(sink, vec![], 2).unwrap();

    let bytes = std::fs::read(&bam).unwrap();
    assert_eq!(&bytes[bytes.len() - BGZF_EOF.len()..], &BGZF_EOF);
    assert!(bytes == std::fs::read(&oracle_bam).unwrap(), "BAM bytes");
    assert!(std::fs::read(&bai).unwrap() == std::fs::read(&oracle_bai).unwrap(), ".bai bytes");
    let index = noodles::bam::bai::fs::read(&bai).unwrap();
    assert_eq!(index.reference_sequences().len(), refs);
    assert!(index.reference_sequences().iter().all(|r| r.bins().is_empty()));
}

/// Negative control for the byte comparison above: the same blocks behind
/// headers of different lengths give different `.bai` bytes, so equal bytes
/// mean the offsets were joined against the header actually written.
#[test]
fn a_different_header_length_moves_the_index() {
    let blocks = sorted_blocks(&header_with_refs(3));
    let bai = |refs: usize| {
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&bam);
        let sink = WriteBgzfFile::new(&bam, &header_with_refs(refs), 1)
            .unwrap()
            .with_bai_index(bai.clone(), 3);
        run_sink(sink, indexed_blocks(&blocks, 1), 2).unwrap();
        std::fs::read(&bai).unwrap()
    };
    assert_ne!(bai(3), bai(4), "the index must move with the header's length");
}

/// Requesting an index on an unopened deferred sink touches nothing: neither
/// the BAM nor the sidecar exists until the sink is opened, the request is
/// visible on its `DeferredOpen`, and dropping both halves leaves nothing.
#[test]
fn deferred_index_request_touches_nothing_until_opened() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("side.bam");
    let sidecar = fgumi_bam_io::bai_sidecar_path(&bam);
    let header = SinkHeader::Eager(Box::new(header_with_refs(3)));
    let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), header, 1);
    assert_eq!(open.index_path(), None);
    let sink = sink.with_bai_index_from_header(sidecar.clone()).unwrap();
    assert_eq!(open.index_path(), Some(sidecar.clone()));
    assert!(!bam.exists() && !sidecar.exists(), "an unopened request creates nothing");
    drop(open);
    drop(sink);
    assert!(!bam.exists() && !sidecar.exists(), "dropping both halves leaves nothing");
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
}

/// Makes a FIFO at `path` with `mkfifo(1)`.
fn mkfifo(path: &Path) {
    let status = Command::new("mkfifo").arg(path).status().expect("mkfifo runs");
    assert!(status.success(), "mkfifo {}", path.display());
}

/// Whether `path` is a FIFO (not following a final symlink's target).
fn is_fifo(path: &Path) -> bool {
    use std::os::unix::fs::FileTypeExt as _;
    std::fs::metadata(path).is_ok_and(|m| m.file_type().is_fifo())
}

/// An index request the sink refuses, and the target it is made on.
#[derive(Clone, Copy, Debug)]
enum Refused {
    StdoutDash,
    DevStdout,
    Fifo,
    NullDevice,
    NullDeviceAlreadyOpen,
    Directory,
    SymlinkToFifo,
    BecameAFifoBeforeOpen,
    SidecarIsTheOutput,
    SidecarIsASymlinkedDirectoryAliasOfTheOutput,
    SidecarIsADotDotAliasOfTheOutput,
    SidecarIsAHardLinkToTheOutput,
    SidecarIsADirectory,
    SidecarIsStdout,
    SidecarDirectoryIsMissing,
    ReferenceTooLong,
    ReferenceTooLongOnAnOpenSink,
    RequestedTwice,
    RequestedAfterWithBaiIndex,
}

/// R1: a stdout output.
const R1: &str = "an inline BAI index needs a regular file, but the output is stdout";
/// R2: an output that exists and is not a regular file.
const R2: &str = "an inline BAI index needs a regular file, but {output} is not one";
/// R3: the sidecar is the output.
const R3: &str = "the index {sidecar} and the output {output} are the same file";
/// R4: a sidecar that exists and is not a regular file.
const R4: &str = "the index path {sidecar} exists and is not a regular file";
/// R5: a second request.
const R5: &str = "an inline BAI index was already requested for {output}";
/// R6: a block with records but no manifest reached an indexing sink.
const R6: &str = "WriteBgzfFile: a block with records reached the indexing sink for {output} without its index manifest";
/// R7: a stdout sidecar.
const R7: &str = "the index path {sidecar} is stdout, not a regular file";
/// R8: a sidecar whose directory does not exist.
const R8: &str = "the directory of the index {sidecar} does not exist or is not a directory";
/// R9: a reference longer than a `.bai` can index (the post-hoc indexer's
/// words, `fgumi_bam_io::write_bai_sidecar`).
const R9: &str = "Cannot write a BAI for {output}: a reference sequence is longer than 2^29 bp";

/// `template` with `{output}` and `{sidecar}` replaced by the paths.
fn expand(template: &str, output: &Path, sidecar: &Path) -> String {
    template
        .replace("{output}", &output.display().to_string())
        .replace("{sidecar}", &sidecar.display().to_string())
}

/// What a request leaves at a path.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Left {
    Missing,
    Fifo,
    Directory,
    /// A regular file holding the bytes it held before.
    Unchanged(Vec<u8>),
}

fn left_at(path: &Path) -> Left {
    if is_fifo(path) {
        Left::Fifo
    } else if path.is_dir() {
        Left::Directory
    } else if let Ok(bytes) = std::fs::read(path) {
        Left::Unchanged(bytes)
    } else {
        Left::Missing
    }
}

/// Each refused target, refused with its whole error text, at the moment the
/// table names (the request, or the open). A refusal leaves both paths as
/// they were: nothing created, a FIFO still a FIFO, an open that never blocks
/// on a FIFO and never reports the file created.
#[rstest]
#[case::stdout_dash(Refused::StdoutDash, R1)]
#[case::dev_stdout(Refused::DevStdout, R1)]
#[case::fifo(Refused::Fifo, R2)]
#[case::null_device(Refused::NullDevice, R2)]
#[case::null_device_already_open(Refused::NullDeviceAlreadyOpen, R2)]
#[case::directory(Refused::Directory, R2)]
#[case::symlink_to_fifo(Refused::SymlinkToFifo, R2)]
#[case::became_a_fifo_before_open(Refused::BecameAFifoBeforeOpen, R2)]
#[case::sidecar_is_the_output(Refused::SidecarIsTheOutput, R3)]
#[case::sidecar_is_a_symlinked_directory_alias_of_the_output(
    Refused::SidecarIsASymlinkedDirectoryAliasOfTheOutput,
    R3
)]
#[case::sidecar_is_a_dot_dot_alias_of_the_output(Refused::SidecarIsADotDotAliasOfTheOutput, R3)]
#[case::sidecar_is_a_hard_link_to_the_output(Refused::SidecarIsAHardLinkToTheOutput, R3)]
#[case::sidecar_is_a_directory(Refused::SidecarIsADirectory, R4)]
#[case::sidecar_is_stdout(Refused::SidecarIsStdout, R7)]
#[case::sidecar_directory_is_missing(Refused::SidecarDirectoryIsMissing, R8)]
#[case::reference_too_long(Refused::ReferenceTooLong, R9)]
#[case::reference_too_long_on_an_open_sink(Refused::ReferenceTooLongOnAnOpenSink, R9)]
#[case::requested_twice(Refused::RequestedTwice, R5)]
#[case::requested_after_with_bai_index(Refused::RequestedAfterWithBaiIndex, R5)]
fn index_request_is_refused(#[case] case: Refused, #[case] expected: &str) {
    let dir = tempfile::tempdir().unwrap();
    let in_dir = dir.path().join("out.bam");
    let output: PathBuf = match case {
        Refused::StdoutDash => "-".into(),
        Refused::DevStdout => "/dev/stdout".into(),
        Refused::NullDevice | Refused::NullDeviceAlreadyOpen => "/dev/null".into(),
        Refused::Directory => dir.path().join("a_directory"),
        Refused::SymlinkToFifo => dir.path().join("link.bam"),
        _ => in_dir.clone(),
    };
    let sidecar = match case {
        Refused::SidecarIsTheOutput => output.clone(),
        Refused::SidecarIsASymlinkedDirectoryAliasOfTheOutput => {
            dir.path().join("link").join("out.bam")
        }
        Refused::SidecarIsADotDotAliasOfTheOutput => dir.path().join("sub/../out.bam"),
        Refused::SidecarIsStdout => "-".into(),
        Refused::SidecarDirectoryIsMissing => dir.path().join("missing/out.bam.bai"),
        _ => dir.path().join("out.bam.bai"),
    };
    match case {
        // `link` is the temporary directory itself, by another name.
        Refused::SidecarIsASymlinkedDirectoryAliasOfTheOutput => {
            std::os::unix::fs::symlink(dir.path(), dir.path().join("link")).unwrap();
        }
        Refused::SidecarIsADotDotAliasOfTheOutput => {
            std::fs::create_dir(dir.path().join("sub")).unwrap();
        }
        Refused::SidecarIsAHardLinkToTheOutput => {
            std::fs::write(&output, BAM_SENTINEL).unwrap();
            std::fs::hard_link(&output, &sidecar).unwrap();
        }
        Refused::ReferenceTooLongOnAnOpenSink => {
            std::fs::write(&sidecar, SIDECAR_SENTINEL).unwrap();
        }
        Refused::Fifo => mkfifo(&output),
        Refused::Directory => std::fs::create_dir(&output).unwrap(),
        Refused::SymlinkToFifo => {
            mkfifo(&in_dir);
            std::os::unix::fs::symlink(&in_dir, &output).unwrap();
        }
        Refused::SidecarIsADirectory => std::fs::create_dir(&sidecar).unwrap(),
        _ => {}
    }
    let ours = !matches!(
        case,
        Refused::StdoutDash
            | Refused::DevStdout
            | Refused::NullDevice
            | Refused::NullDeviceAlreadyOpen
    );
    let before = (ours.then(|| left_at(&output)), left_at(&sidecar));

    let bam_header = match case {
        Refused::ReferenceTooLong | Refused::ReferenceTooLongOnAnOpenSink => {
            header_with_reference_of(fgumi_bam_io::BAI_MAX_REFERENCE_LENGTH + 1)
        }
        _ => header_with_refs(3),
    };
    let header = || SinkHeader::Eager(Box::new(bam_header.clone()));
    let request = |sink: WriteBgzfFile| sink.with_bai_index_from_header(sidecar.clone());
    let err = match case {
        Refused::ReferenceTooLongOnAnOpenSink => {
            request(WriteBgzfFile::new(&output, &bam_header, 1).unwrap()).err()
        }
        Refused::NullDeviceAlreadyOpen => {
            request(WriteBgzfFile::new(&output, &header_with_refs(3), 1).unwrap()).err()
        }
        Refused::RequestedTwice => {
            let (sink, _open) = WriteBgzfFile::deferred_from(output.clone(), header(), 1);
            request(request(sink).unwrap()).err()
        }
        Refused::RequestedAfterWithBaiIndex => {
            let sink = WriteBgzfFile::new(&output, &header_with_refs(3), 1)
                .unwrap()
                .with_bai_index(sidecar.clone(), 3);
            request(sink).err()
        }
        Refused::BecameAFifoBeforeOpen => {
            let (sink, open) = WriteBgzfFile::deferred_from(output.clone(), header(), 1);
            let sink = request(sink).expect("a missing output is accepted");
            mkfifo(&output);
            let created = Arc::new(AtomicBool::new(false));
            let seen = Arc::clone(&created);
            let (tx, rx) = std::sync::mpsc::channel();
            std::thread::spawn(move || {
                let result = open.open_then(|_| seen.store(true, Ordering::Release));
                tx.send(result).unwrap();
            });
            let result = rx
                .recv_timeout(std::time::Duration::from_secs(10))
                .expect("a refused open returns without blocking on the FIFO");
            assert!(
                !created.load(Ordering::Acquire),
                "on_created is not called for a refused target"
            );
            drop(sink);
            result.err()
        }
        _ => {
            let (sink, _open) = WriteBgzfFile::deferred_from(output.clone(), header(), 1);
            request(sink).err()
        }
    };
    let err = err.unwrap_or_else(|| panic!("{case:?}: the request must be refused"));
    assert_eq!(err.to_string(), expand(expected, &output, &sidecar), "{case:?}");

    let after = (ours.then(|| left_at(&output)), left_at(&sidecar));
    let before = match case {
        // The FIFO was made after the request, as the case's name says.
        Refused::BecameAFifoBeforeOpen => (Some(Left::Fifo), before.1),
        // The eager sink created the BAM before the request.
        Refused::RequestedAfterWithBaiIndex | Refused::ReferenceTooLongOnAnOpenSink => {
            (after.0.clone(), before.1)
        }
        _ => before,
    };
    assert_eq!(after, before, "{case:?}: the refusal left both paths as they were");
    if matches!(case, Refused::StdoutDash) {
        assert!(!Path::new("-").exists(), "no file named `-` was created");
    }
}

/// Targets an index request accepts.
#[derive(Clone, Copy, Debug)]
enum Accepted {
    MissingOutput,
    ExistingRegularOutput,
    SymlinkToRegularFile,
    ExistingRegularSidecar,
    SidecarInTheWorkingDirectory,
    ReferenceAtTheBaiLimit,
}

/// A regular file (or a symlink to one), a missing output, an existing
/// regular sidecar, a bare sidecar name (in the working directory) and a
/// reference exactly as long as a `.bai` can index are accepted; an unopened
/// sink touches none of them.
#[rstest]
#[case::missing_output(Accepted::MissingOutput)]
#[case::existing_regular_output(Accepted::ExistingRegularOutput)]
#[case::symlink_to_regular_file(Accepted::SymlinkToRegularFile)]
#[case::existing_regular_sidecar(Accepted::ExistingRegularSidecar)]
#[case::sidecar_in_the_working_directory(Accepted::SidecarInTheWorkingDirectory)]
#[case::reference_at_the_bai_limit(Accepted::ReferenceAtTheBaiLimit)]
fn index_request_is_accepted(#[case] case: Accepted) {
    let dir = tempfile::tempdir().unwrap();
    let target = dir.path().join("target.bam");
    let output = match case {
        Accepted::SymlinkToRegularFile => dir.path().join("link.bam"),
        _ => target.clone(),
    };
    let sidecar = match case {
        Accepted::SidecarInTheWorkingDirectory => PathBuf::from("fgumi-index-test-unused.bam.bai"),
        _ => dir.path().join("out.bam.bai"),
    };
    let header = match case {
        Accepted::ReferenceAtTheBaiLimit => {
            header_with_reference_of(fgumi_bam_io::BAI_MAX_REFERENCE_LENGTH)
        }
        _ => header_with_refs(3),
    };
    match case {
        Accepted::MissingOutput
        | Accepted::SidecarInTheWorkingDirectory
        | Accepted::ReferenceAtTheBaiLimit => {}
        Accepted::ExistingRegularOutput => std::fs::write(&output, b"old").unwrap(),
        Accepted::SymlinkToRegularFile => {
            std::fs::write(&target, b"old").unwrap();
            std::os::unix::fs::symlink(&target, &output).unwrap();
        }
        Accepted::ExistingRegularSidecar => std::fs::write(&sidecar, b"old index").unwrap(),
    }
    let before = (left_at(&output), left_at(&sidecar));
    let header = SinkHeader::Eager(Box::new(header));
    let (sink, open) = WriteBgzfFile::deferred_from(output.clone(), header, 1);
    let sink = sink.with_bai_index_from_header(sidecar.clone()).expect("accepted");
    assert_eq!(open.index_path(), Some(sidecar.clone()), "{case:?}");
    assert_eq!((left_at(&output), left_at(&sidecar)), before, "{case:?}: nothing touched");
    drop((sink, open));
}

/// How a manifest-less block reaches an indexing sink.
#[derive(Clone, Copy, Debug)]
enum Manifestless {
    WithBaiIndex,
    FromHeader,
    EmptyBlockWithBaiIndex,
    EmptyBlockFromHeader,
}

/// A block with records but no manifest fails an indexing sink (either
/// method) with R6 and writes no sidecar; an empty block without one is not
/// an error.
#[rstest]
#[case::with_bai_index(Manifestless::WithBaiIndex, Some(R6))]
#[case::from_header(Manifestless::FromHeader, Some(R6))]
#[case::empty_block_with_bai_index(Manifestless::EmptyBlockWithBaiIndex, None)]
#[case::empty_block_from_header(Manifestless::EmptyBlockFromHeader, None)]
fn manifestless_block_fails_an_indexing_sink(
    #[case] case: Manifestless,
    #[case] expected: Option<&str>,
) {
    let header = header_with_refs(3);
    let blocks = sorted_blocks(&header);
    let block = match case {
        Manifestless::WithBaiIndex | Manifestless::FromHeader => {
            blocks.iter().find(|b| !b.bytes.is_empty()).unwrap()
        }
        _ => blocks.iter().find(|b| b.bytes.is_empty()).unwrap(),
    };
    let unindexed = OutputCompressor::new(1, false)
        .compress(DecompressedBlock { batch_serial: 0, bytes: block.bytes.clone() })
        .unwrap();
    assert!(unindexed.index.is_none());

    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let bai = fgumi_bam_io::bai_sidecar_path(&bam);
    let sink = WriteBgzfFile::new(&bam, &header, 1).unwrap();
    let sink = match case {
        Manifestless::WithBaiIndex | Manifestless::EmptyBlockWithBaiIndex => {
            sink.with_bai_index(bai.clone(), 3)
        }
        _ => sink.with_bai_index_from_header(bai.clone()).unwrap(),
    };
    let result = run_sink(sink, vec![unindexed], 2);
    if let Some(text) = expected {
        let expected = expand(text, &bam, &bai);
        assert_eq!(result.expect_err("refused").to_string(), expected, "{case:?}");
        assert!(!bai.exists(), "{case:?}: no sidecar for a failed stream");
    } else {
        result.expect("an empty block needs no manifest");
        assert!(bai.exists(), "{case:?}: the index is written");
    }
}

/// How a stream with an index request ends.
#[derive(Clone, Copy, Debug)]
enum Ending {
    NeverOpened,
    OpenedAfterSinkDropped,
    RefusedAtOpen,
    OpenedNotRun,
    SourceFailsMidStream,
    HandlePoisoned,
    PendingReferenceTooLong,
    DrainedBeforeHeader,
    EagerRequestedOnOpenSink,
    Finished,
}

/// What a stream leaves at its BAM path.
#[derive(Clone, Copy, Debug)]
enum BamAfter {
    /// The sentinel written before the test.
    Sentinel,
    /// A FIFO.
    Fifo,
    /// The header and no EOF.
    HeaderOnly,
    /// The header, possibly some blocks, and no EOF.
    Truncated,
    /// Nothing.
    Empty,
    /// The eager oracle's BAM.
    Complete,
}

/// What a stream leaves at its sidecar path.
#[derive(Clone, Copy, Debug)]
enum SidecarAfter {
    /// The sentinel written before the test.
    Sentinel,
    Absent,
    /// The eager oracle's index.
    NewIndex,
}

const BAM_SENTINEL: &[u8] = b"an earlier run's BAM";
const SIDECAR_SENTINEL: &[u8] = b"an earlier run's index";

/// The error the pipeline reports when its pending header never resolved.
const DRAINED: &str = "WriteBgzfFile: input drained before HeaderHandle was resolved";

/// A stream that did not finish leaves no sidecar: an old one survives only
/// while nothing was created, and is removed just before the BAM is created or
/// truncated; a finished stream replaces it with its own index.
#[rstest]
#[case::never_opened(Ending::NeverOpened, BamAfter::Sentinel, SidecarAfter::Sentinel)]
#[case::opened_after_sink_dropped(
    Ending::OpenedAfterSinkDropped,
    BamAfter::Sentinel,
    SidecarAfter::Sentinel
)]
#[case::refused_at_open(Ending::RefusedAtOpen, BamAfter::Fifo, SidecarAfter::Sentinel)]
#[case::opened_not_run(Ending::OpenedNotRun, BamAfter::HeaderOnly, SidecarAfter::Absent)]
#[case::source_fails_mid_stream(
    Ending::SourceFailsMidStream,
    BamAfter::Truncated,
    SidecarAfter::Absent
)]
#[case::handle_poisoned(Ending::HandlePoisoned, BamAfter::Empty, SidecarAfter::Absent)]
#[case::pending_reference_too_long(
    Ending::PendingReferenceTooLong,
    BamAfter::Empty,
    SidecarAfter::Absent
)]
#[case::drained_before_header(Ending::DrainedBeforeHeader, BamAfter::Empty, SidecarAfter::Absent)]
#[case::eager_requested_on_open_sink(
    Ending::EagerRequestedOnOpenSink,
    BamAfter::HeaderOnly,
    SidecarAfter::Absent
)]
#[case::finished(Ending::Finished, BamAfter::Complete, SidecarAfter::NewIndex)]
#[allow(clippy::too_many_lines)] // one arm per ending, each with its own expected error
fn no_sidecar_outlives_a_stream_that_did_not_finish(
    #[case] ending: Ending,
    #[case] bam_after: BamAfter,
    #[case] sidecar_after: SidecarAfter,
) {
    let header = header_with_refs(3);
    let blocks = sorted_blocks(&header);
    let oracle_dir = tempfile::tempdir().unwrap();
    let (oracle_bam, oracle_bai) =
        run_oracle(oracle_dir.path(), &header, indexed_blocks(&blocks, 1), 1, 2);

    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let sidecar = fgumi_bam_io::bai_sidecar_path(&bam);
    std::fs::write(&sidecar, SIDECAR_SENTINEL).unwrap();
    if !matches!(ending, Ending::RefusedAtOpen) {
        std::fs::write(&bam, BAM_SENTINEL).unwrap();
    }
    let eager = || SinkHeader::Eager(Box::new(header.clone()));
    let request = |sink: WriteBgzfFile| sink.with_bai_index_from_header(sidecar.clone()).unwrap();
    let handle = HeaderHandle::new();
    let pending = || SinkHeader::Deferred { handle: handle.clone(), transform: None };
    let shown = bam.display();

    match ending {
        Ending::NeverOpened => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            drop((request(sink), open));
        }
        Ending::OpenedAfterSinkDropped => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            drop(request(sink));
            let err = open.open().expect_err("the sink was dropped");
            let expected = format!("cannot open {shown}: its WriteBgzfFile sink was dropped");
            assert_eq!(err.to_string(), expected);
        }
        Ending::RefusedAtOpen => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            let sink = request(sink);
            mkfifo(&bam);
            let err = open.open().expect_err("refused");
            assert_eq!(err.to_string(), expand(R2, &bam, &sidecar));
            drop(sink);
        }
        Ending::OpenedNotRun => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            let sink = request(sink);
            open.open().unwrap();
            drop(sink);
        }
        Ending::SourceFailsMidStream => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            let sink = request(sink);
            open.open().unwrap();
            let source = BlockSource::new(indexed_blocks(&blocks, 1)).failing_after(3);
            let err = run_source(sink, source, 2).expect_err("the source fails");
            assert_eq!(err.to_string(), SOURCE_FAILED);
        }
        Ending::HandlePoisoned => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), pending(), 1);
            let sink = request(sink);
            open.open().unwrap();
            handle.poison(io::Error::other("the aligner died")).unwrap();
            let err = run_sink(sink, indexed_blocks(&blocks, 1), 2).expect_err("poisoned");
            assert_eq!(err.to_string(), "the aligner died");
        }
        Ending::PendingReferenceTooLong => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), pending(), 1);
            let sink = request(sink);
            open.open().unwrap();
            let long = header_with_reference_of(fgumi_bam_io::BAI_MAX_REFERENCE_LENGTH + 1);
            handle.set(long).unwrap();
            let err = run_sink(sink, indexed_blocks(&blocks, 1), 2).expect_err("too long");
            assert_eq!(err.to_string(), expand(R9, &bam, &sidecar));
        }
        Ending::DrainedBeforeHeader => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), pending(), 1);
            let sink = request(sink);
            open.open().unwrap();
            let err = run_sink(sink, vec![], 2).expect_err("drained before the header");
            assert_eq!(err.to_string(), DRAINED);
        }
        Ending::EagerRequestedOnOpenSink => {
            drop(request(WriteBgzfFile::new(&bam, &header, 1).unwrap()));
        }
        Ending::Finished => {
            let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), eager(), 1);
            let sink = request(sink);
            open.open().unwrap();
            run_sink(sink, indexed_blocks(&blocks, 1), 2).unwrap();
        }
    }

    let context = format!("{ending:?}");
    let has_eof = |b: &[u8]| b.len() >= BGZF_EOF.len() && b[b.len() - BGZF_EOF.len()..] == BGZF_EOF;
    match bam_after {
        BamAfter::Sentinel => assert_eq!(std::fs::read(&bam).unwrap(), BAM_SENTINEL, "{context}"),
        BamAfter::Fifo => assert!(is_fifo(&bam), "{context}: still a FIFO"),
        BamAfter::Empty => assert_eq!(std::fs::read(&bam).unwrap().len(), 0, "{context}"),
        BamAfter::HeaderOnly => {
            assert!(!has_eof(&std::fs::read(&bam).unwrap()), "{context}: no EOF");
            assert_eq!(inflate(&bam), header_bytes(&header), "{context}: the header only");
        }
        BamAfter::Truncated => {
            assert!(!has_eof(&std::fs::read(&bam).unwrap()), "{context}: no EOF");
            // How many blocks the sink wrote before the failure stopped it
            // depends on scheduling: anything from none to all but the last.
            let inflated = inflate(&bam);
            let expected = [header_bytes(&header), record_bytes(&blocks)].concat();
            assert!(inflated.len() < expected.len(), "{context}: not every record");
            assert_eq!(inflated, expected[..inflated.len()], "{context}: a prefix of the stream");
            assert!(inflated.len() >= header_bytes(&header).len(), "{context}: the header");
        }
        BamAfter::Complete => {
            let bytes = std::fs::read(&bam).unwrap();
            assert!(bytes == std::fs::read(&oracle_bam).unwrap(), "{context}: the oracle's BAM");
        }
    }
    match sidecar_after {
        SidecarAfter::Sentinel => {
            assert_eq!(std::fs::read(&sidecar).unwrap(), SIDECAR_SENTINEL, "{context}");
        }
        SidecarAfter::Absent => assert!(!sidecar.exists(), "{context}: no sidecar"),
        SidecarAfter::NewIndex => assert!(
            std::fs::read(&sidecar).unwrap() == std::fs::read(&oracle_bai).unwrap(),
            "{context}: the oracle's index"
        ),
    }
    let temps: Vec<_> = std::fs::read_dir(dir.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.starts_with(".bai-"))
        .collect();
    assert!(temps.is_empty(), "{context}: index temporaries left: {temps:?}");
}

/// An old sidecar that cannot be removed fails the open with that error
/// before the BAM is created: nothing is reported to `on_created` and the
/// output path is untouched.
#[test]
fn old_sidecar_that_cannot_be_removed_fails_the_open() {
    use std::os::unix::fs::PermissionsExt as _;
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("out.bam");
    let locked = dir.path().join("locked");
    std::fs::create_dir(&locked).unwrap();
    let sidecar = locked.join("out.bam.bai");
    std::fs::write(&sidecar, SIDECAR_SENTINEL).unwrap();
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o555)).unwrap();
    if std::fs::write(locked.join("probe"), b"").is_ok() {
        println!("SKIP old_sidecar_that_cannot_be_removed_fails_the_open: running as root");
        std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o755)).unwrap();
        return;
    }

    std::fs::write(&bam, BAM_SENTINEL).unwrap();
    let header = SinkHeader::Eager(Box::new(header_with_refs(3)));
    let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), header, 1);
    let sink = sink.with_bai_index_from_header(sidecar.clone()).unwrap();
    let mut created = Vec::new();
    let err = open.open_then(|p| created.push(p.to_path_buf())).expect_err("removal fails");
    std::fs::set_permissions(&locked, std::fs::Permissions::from_mode(0o755)).unwrap();

    let expected = format!(
        "failed to remove the old index {}: {}",
        sidecar.display(),
        io::Error::from_raw_os_error(13)
    );
    assert_eq!(err.to_string(), expected);
    assert!(created.is_empty(), "the BAM was not created");
    assert_eq!(std::fs::read(&bam).unwrap(), BAM_SENTINEL, "the old BAM is untouched");
    assert_eq!(std::fs::read(&sidecar).unwrap(), SIDECAR_SENTINEL);
    drop(sink);
}

/// How the file a deferred open creates becomes its own sidecar.
#[derive(Clone, Copy, Debug)]
enum AliasMadeByTheOpen {
    /// The output is a dangling symlink to the sidecar's path, so creating
    /// the output creates the sidecar.
    DanglingSymlinkToTheSidecar,
    /// The sidecar is hard-linked to the output once it is created.
    HardLinkedOnceCreated,
}

/// A sidecar that becomes the output only when the open creates the file
/// (which no check before the creation can see) is refused once it exists,
/// by device and inode: the open removes the file at the sidecar's path and
/// reports the created path to `on_created`, and once the caller removes that
/// path nothing is left.
#[rstest]
#[case::dangling_symlink_to_the_sidecar(AliasMadeByTheOpen::DanglingSymlinkToTheSidecar)]
#[case::hard_linked_once_created(AliasMadeByTheOpen::HardLinkedOnceCreated)]
fn alias_made_by_the_open_is_refused_once_created(#[case] case: AliasMadeByTheOpen) {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("out.bam");
    let sidecar = dir.path().join("out.bam.bai");
    if matches!(case, AliasMadeByTheOpen::DanglingSymlinkToTheSidecar) {
        std::os::unix::fs::symlink(&sidecar, &output).unwrap();
    }
    let header = SinkHeader::Eager(Box::new(header_with_refs(3)));
    let (sink, open) = WriteBgzfFile::deferred_from(output.clone(), header, 1);
    let sink = sink.with_bai_index_from_header(sidecar.clone()).expect("not yet the same file");
    let mut created = Vec::new();
    let err = open
        .open_then(|path| {
            created.push(path.to_path_buf());
            if matches!(case, AliasMadeByTheOpen::HardLinkedOnceCreated) {
                std::fs::hard_link(path, &sidecar).unwrap();
            }
        })
        .expect_err("the created file is the sidecar");
    assert_eq!(err.to_string(), expand(R3, &output, &sidecar), "{case:?}");
    assert_eq!(created, vec![output.clone()], "{case:?}: the created BAM was reported");
    assert!(!sidecar.exists(), "{case:?}: the open removed the file at the sidecar's path");
    // The caller's cleanup: remove each path it was told was created.
    for path in &created {
        std::fs::remove_file(path).unwrap();
    }
    let left: Vec<_> = std::fs::read_dir(dir.path()).unwrap().map(|e| e.unwrap().path()).collect();
    assert!(left.is_empty(), "{case:?}: left after the cleanup: {left:?}");
    drop(sink);
}

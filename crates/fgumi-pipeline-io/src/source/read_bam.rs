//! `ReadBgzfBlocks` source step + `read_bam(path)` convenience helper.
//!
//! Reads raw BGZF blocks from a file (no decompression) and emits them as
//! `BgzfBlock` items with monotonically increasing `batch_serial`. The
//! header bytes are NOT skipped here — they pass through as part of the
//! first block(s); `FindBamBoundaries` strips them downstream.

use std::collections::VecDeque;
use std::fs::File;
use std::io;
use std::path::Path;

use fgumi_bam_io::PipelineReaderOpts;
use fgumi_bgzf::reader::read_raw_blocks;
use noodles::sam::Header;

use crate::types::BgzfBlock;
use fgumi_pipeline_core::{
    Unpushed, external_wait,
    held::HeldSlot,
    outputs::OrderedBytesSingle,
    queues::QueueSpec,
    reorder::BranchOrdering,
    step::{Affinity, CounterSpec, Step, StepCtx, StepKind, StepOutcome, StepProfile},
};

/// Legacy default blocks-per-batch.
pub const DEFAULT_BLOCKS_PER_BATCH: usize = 16;

/// Counter slot index for BGZF blocks read from the fd this call.
const BLOCKS: usize = 0;
/// Counter slot index for compressed bytes read from the fd this call.
const BYTES_READ: usize = 1;

/// One raw BGZF block of a multi-input stream and the index of the input it
/// came from.
#[derive(Debug)]
pub struct SourcedBlock {
    /// The block, never an empty EOF marker.
    pub block: fgumi_bgzf::reader::RawBgzfBlock,
    /// Index of the input the block belongs to.
    pub source: u32,
}

/// Several inputs read as one BGZF block stream, each block tagged with its
/// input so the sort's boundary scan can require every input to end on a
/// record boundary. Unlike a byte stream, the tags make a record that one input
/// leaves incomplete impossible to complete silently with the next input's bytes.
pub trait BgzfBlockSource: Send {
    /// The next block, or `None` at the end of the last input. Source indices
    /// never decrease, and no block holds bytes of two inputs.
    ///
    /// # Errors
    ///
    /// Any I/O or format error of the underlying inputs.
    fn next_block(&mut self) -> io::Result<Option<SourcedBlock>>;
}

/// What [`ReadBgzfBlocks`] reads: one BGZF byte stream (every block tagged `0`)
/// or a tagged multi-input block source.
enum Feed {
    Stream(Box<dyn io::Read + Send>),
    Tagged(Box<dyn BgzfBlockSource>),
}

/// `Serial + sticky` source step that reads raw BGZF blocks from a file.
///
/// The reader and the finished flag are plain owned fields, not `Arc`/atomics:
/// this is a `Serial` step, so the runtime drives a single shared instance and
/// never calls `new_worker_copy` on it (only `Parallel` steps are cloned per
/// worker). There is no second owner to share them with.
pub struct ReadBgzfBlocks {
    reader: Option<Feed>,
    blocks_per_batch: usize,
    next_serial: u64,
    pending: VecDeque<BgzfBlock>,
    held: HeldSlot<Unpushed<BgzfBlock>>,
    output_byte_limit: u64,
    finished: bool,
}

impl ReadBgzfBlocks {
    #[must_use]
    pub fn new(
        reader: Box<dyn io::Read + Send>,
        blocks_per_batch: usize,
        output_byte_limit: u64,
    ) -> Self {
        Self::with_feed(Feed::Stream(reader), blocks_per_batch, output_byte_limit)
    }

    /// Read a tagged multi-input block stream; each emitted block carries its
    /// input index in [`BgzfBlock::source`].
    #[must_use]
    pub fn from_block_source(
        blocks: Box<dyn BgzfBlockSource>,
        blocks_per_batch: usize,
        output_byte_limit: u64,
    ) -> Self {
        Self::with_feed(Feed::Tagged(blocks), blocks_per_batch, output_byte_limit)
    }

    fn with_feed(feed: Feed, blocks_per_batch: usize, output_byte_limit: u64) -> Self {
        Self {
            reader: Some(feed),
            blocks_per_batch: blocks_per_batch.max(1),
            next_serial: 0,
            pending: VecDeque::new(),
            held: HeldSlot::new(),
            output_byte_limit,
            finished: false,
        }
    }
}

impl Step for ReadBgzfBlocks {
    type Input = ();
    type Outputs = OrderedBytesSingle<BgzfBlock>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "ReadBgzfBlocks",
            kind: StepKind::Serial,
            sticky: true,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.output_byte_limit }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn affinity(&self) -> Affinity {
        Affinity::Reader
    }

    fn counters(&self) -> &'static [CounterSpec] {
        const SPECS: &[CounterSpec] =
            &[CounterSpec::new("blocks", "blocks"), CounterSpec::new("bytes_read", "bytes")];
        SPECS
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        // 1. Drain the held slot first.
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        // 2. Drain pending blocks (one per call iteration).
        if let Some(block) = self.pending.pop_front() {
            match ctx.outputs.push(block) {
                Ok(()) => return Ok(StepOutcome::Progress),
                Err(unpushed) => {
                    self.held.put(unpushed);
                    return Ok(StepOutcome::Progress);
                }
            }
        }

        if self.finished {
            return Ok(StepOutcome::Finished);
        }

        // 3. Read up to `blocks_per_batch` raw BGZF blocks. The reader is taken
        // only at end of stream, so `None` here means `try_run` was called again
        // after it already returned `Finished`.
        let raw_blocks = {
            let reader = self
                .reader
                .as_mut()
                .expect("ReadBgzfBlocks: try_run called after the source reported Finished");
            // A read from a pipe whose writer is slow (an aligner still
            // loading its index) blocks on the outside world (#1068).
            external_wait(|| -> io::Result<Vec<(fgumi_bgzf::reader::RawBgzfBlock, u32)>> {
                match reader {
                    Feed::Stream(reader) => {
                        Ok(read_raw_blocks(reader.as_mut(), self.blocks_per_batch)?
                            .into_iter()
                            .map(|raw| (raw, 0))
                            .collect())
                    }
                    Feed::Tagged(blocks) => {
                        let mut out = Vec::with_capacity(self.blocks_per_batch);
                        while out.len() < self.blocks_per_batch {
                            let Some(SourcedBlock { block, source }) = blocks.next_block()? else {
                                break;
                            };
                            out.push((block, source));
                        }
                        Ok(out)
                    }
                }
            })?
        };

        if raw_blocks.is_empty() {
            self.finished = true;
            // Release the reader (and its 2 MiB BufReader) as soon as the stream
            // is drained rather than holding it for the rest of the run.
            self.reader = None;
            return Ok(StepOutcome::Finished);
        }

        // Batch totals for this call: one bump per `try_run`, not per block. Gate
        // the whole thing on live counter slots so the `.sum()` pass is not run on
        // the telemetry-off path — `add` alone is a no-op when disabled, but the
        // fold over the batch is not, and the crate's zero-cost-off invariant
        // requires no extra work when counters are absent.
        if !ctx.counters.is_empty() {
            let batch_bytes: u64 = raw_blocks.iter().map(|(raw, _)| raw.data.len() as u64).sum();
            ctx.counters.add(BLOCKS, raw_blocks.len() as u64);
            ctx.counters.add(BYTES_READ, batch_bytes);
        }

        for (raw, source) in raw_blocks {
            let serial = self.next_serial;
            self.next_serial += 1;
            self.pending.push_back(BgzfBlock {
                source,
                batch_serial: serial,
                uncompressed_size: u32::try_from(raw.uncompressed_size()).map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "ReadBgzfBlocks: BGZF uncompressed_size out of range: {}",
                            raw.uncompressed_size()
                        ),
                    )
                })?,
                bytes: raw.data.into(),
                index: None,
            });
        }

        if let Some(block) = self.pending.pop_front() {
            match ctx.outputs.push(block) {
                Ok(()) => Ok(StepOutcome::Progress),
                Err(unpushed) => {
                    self.held.put(unpushed);
                    Ok(StepOutcome::Progress)
                }
            }
        } else {
            Ok(StepOutcome::NoProgress)
        }
    }
}

/// Build a [`ReadBgzfBlocks`] step from an already-prepared reader + header.
#[must_use]
pub fn read_bam_from_reader(
    reader: Box<dyn io::Read + Send>,
    header: Header,
    blocks_per_batch: usize,
    output_byte_limit: u64,
) -> (ReadBgzfBlocks, Header) {
    (ReadBgzfBlocks::new(reader, blocks_per_batch, output_byte_limit), header)
}

/// Convenience helper: open a BAM file, parse its header, return the
/// `(step, header)` pair.
///
/// The file is deliberately opened twice: first via
/// `create_raw_bam_reader_with_opts` to parse and return the `Header`, then
/// re-opened with `File::open` and a fresh `BufReader` at offset 0 so the raw
/// BGZF stream — including the header blocks — is emitted in full. Those header
/// blocks are stripped downstream by `FindBamBoundaries`. Do not "optimize" this
/// by reusing the first reader's position: skipping the header blocks corrupts
/// the raw-block stream.
///
/// The re-opened stream is checked for the BGZF end-of-file marker as the
/// stdin route's is ([`read_bam_stdin`]): a file without one fails the read
/// that reaches its end.
///
/// # Errors
///
/// Returns I/O errors from file open or BAM-header parse.
pub fn read_bam<P: AsRef<Path>>(
    path: P,
    opts: PipelineReaderOpts,
    blocks_per_batch: usize,
    output_byte_limit: u64,
) -> io::Result<(ReadBgzfBlocks, Header)> {
    let path = path.as_ref();
    let (_, header) = fgumi_bam_io::create_raw_bam_reader_with_opts(path, 1, opts)
        .map_err(|e| io::Error::other(format!("create_raw_bam_reader_with_opts: {e:#}")))?;

    let file = File::open(path)?;
    let reader = sequential_or_async_reader(file, path, opts.async_reader);
    let reader: Box<dyn io::Read + Send> = Box::new(fgumi_bam_io::eof_marker::require_eof_marker(
        reader,
        fgumi_bam_io::input_label(path),
    ));
    Ok(read_bam_from_reader(reader, header, blocks_per_batch, output_byte_limit))
}

/// The plain sequential / async-prefetch reader (`--read-streams 1` and every
/// non-sort command). `verify_crc` does not apply here — `ReadBgzfBlocks`
/// forwards compressed bytes without decoding them.
fn sequential_or_async_reader(
    file: File,
    path: &Path,
    async_reader: bool,
) -> Box<dyn io::Read + Send> {
    if async_reader {
        log::info!("async read enabled: spawning fgumi-prefetch thread for {}", path.display());
        Box::new(fgumi_bam_io::prefetch_reader::PrefetchReader::from_file(file))
    } else {
        Box::new(io::BufReader::with_capacity(2 * 1024 * 1024, file))
    }
}

/// Stdin counterpart to [`read_bam`].
///
/// # Errors
///
/// Returns I/O errors from stdin read or BAM-header parse.
pub fn read_bam_stdin(
    opts: PipelineReaderOpts,
    blocks_per_batch: usize,
    output_byte_limit: u64,
) -> io::Result<(ReadBgzfBlocks, Header)> {
    let (reader, header) =
        fgumi_bam_io::create_bam_reader_for_pipeline_with_opts(Path::new("-"), opts).map_err(
            |e| io::Error::other(format!("create_bam_reader_for_pipeline_with_opts: {e}")),
        )?;
    Ok(read_bam_from_reader(reader, header, blocks_per_batch, output_byte_limit))
}

/// Path-aware dispatcher: routes to [`read_bam_stdin`] when `path` is a
/// stdin sentinel (`-` or `/dev/stdin`) and to [`read_bam`] otherwise.
///
/// # Errors
///
/// Returns I/O errors from file open, stdin read, or BAM-header parse.
pub fn read_bam_auto<P: AsRef<Path>>(
    path: P,
    opts: PipelineReaderOpts,
    blocks_per_batch: usize,
    output_byte_limit: u64,
) -> io::Result<(ReadBgzfBlocks, Header)> {
    if fgumi_bam_io::is_stdin_path(path.as_ref()) {
        read_bam_stdin(opts, blocks_per_batch, output_byte_limit)
    } else {
        read_bam(path, opts, blocks_per_batch, output_byte_limit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[test]
    fn profile_advertises_serial_reader_byordinal() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let header = noodles::sam::Header::default();
        let writer = fgumi_bam_io::create_raw_bam_writer(&path, &header, 1, 1).unwrap();
        writer.finish().unwrap();

        let (step, _hdr) =
            read_bam(&path, PipelineReaderOpts::default(), DEFAULT_BLOCKS_PER_BATCH, 1024 * 1024)
                .unwrap();
        let profile = step.profile();
        assert_eq!(profile.name, "ReadBgzfBlocks");
        assert_eq!(profile.kind, StepKind::Serial);
        assert!(profile.sticky);
        assert_eq!(step.affinity(), Affinity::Reader);
        assert_eq!(profile.branch_ordering, vec![BranchOrdering::ByItemOrdinal]);
        assert!(matches!(profile.output_queues[0], QueueSpec::ByteBounded { .. }));
    }

    // ---------------------------------------------------------------------
    // Driving the step through a real pipeline
    // ---------------------------------------------------------------------

    /// Sink that records every `BgzfBlock` the source emits, in arrival order.
    struct BlockSink {
        received: std::sync::Arc<parking_lot::Mutex<Vec<BgzfBlock>>>,
    }

    impl Step for BlockSink {
        type Input = BgzfBlock;
        type Outputs = ();

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "BlockSink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }

        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(block) => {
                    self.received.lock().push(block);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// Write `record_count` records to a temp BAM and return its `path` plus the
    /// on-disk bytes.
    fn temp_bam(record_count: usize) -> (tempfile::TempPath, Vec<u8>) {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let header = noodles::sam::Header::default();
        let mut writer = fgumi_bam_io::create_raw_bam_writer(&path, &header, 1, 1).unwrap();
        for i in 0..record_count {
            let name = format!("q{i}");
            let bytes = fgumi_raw_bam::testutil::make_bam_bytes(
                0,
                i32::try_from(i).unwrap(),
                0,
                name.as_bytes(),
                &[],
                10,
                -1,
                -1,
                &[],
            );
            writer.write_raw_record(&bytes).unwrap();
        }
        writer.finish().unwrap();
        let on_disk = std::fs::read(&path).unwrap();
        (path, on_disk)
    }

    /// Run a `ReadBgzfBlocks -> BlockSink` pipeline and return the emitted blocks.
    fn drive(path: &Path, blocks_per_batch: usize, threads: usize) -> Vec<BgzfBlock> {
        drive_with_opts(path, blocks_per_batch, threads, PipelineReaderOpts::default())
    }

    /// `drive` with explicit reader opts.
    fn drive_with_opts(
        path: &Path,
        blocks_per_batch: usize,
        threads: usize,
        opts: PipelineReaderOpts,
    ) -> Vec<BgzfBlock> {
        let received = std::sync::Arc::new(parking_lot::Mutex::new(Vec::new()));
        let (source, _hdr) = read_bam(path, opts, blocks_per_batch, 1024 * 1024).unwrap();
        let sink = BlockSink { received: std::sync::Arc::clone(&received) };

        let builder = fgumi_pipeline_core::builder::Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        let pipeline = builder.build().unwrap();
        pipeline
            .run(fgumi_pipeline_core::builder::PipelineConfig { threads, ..Default::default() })
            .unwrap();

        // Returned in ARRIVAL order, deliberately unsorted: the step declares
        // `BranchOrdering::ByItemOrdinal`, so the sink must already see blocks in
        // serial order. Sorting here would normalize out-of-order delivery and let
        // an ordering regression pass.
        std::mem::take(&mut *received.lock())
    }

    #[rstest]
    #[case::single_block_batches(1)]
    #[case::default_batching(DEFAULT_BLOCKS_PER_BATCH)]
    #[case::larger_than_the_file(1024)]
    fn try_run_emits_every_block_with_dense_serials(#[case] blocks_per_batch: usize) {
        const BGZF_EOF_LEN: usize = 28;
        let (path, on_disk) = temp_bam(64);
        let blocks = drive(&path, blocks_per_batch, 1);

        assert!(!blocks.is_empty(), "a non-empty BAM must yield at least one block");

        // Serials are dense and start at zero.
        for (i, block) in blocks.iter().enumerate() {
            assert_eq!(block.batch_serial, i as u64, "serial {i} must be dense");
            // `bytes` is the raw *compressed* block (this step does not inflate),
            // so it is not the same length as `uncompressed_size`; only that the
            // declared inflated size is populated is checkable here.
            assert!(block.uncompressed_size > 0, "block {i} must declare an inflated size");
            assert!(!block.bytes.is_empty(), "block {i} must carry its compressed bytes");
        }

        // Concatenating the payloads reproduces the file minus its BGZF EOF block,
        // which is what `FindBamBoundaries` downstream expects to receive.
        let concatenated: Vec<u8> = blocks.iter().flat_map(|b| b.bytes.to_vec()).collect();
        assert_eq!(concatenated, on_disk[..on_disk.len() - BGZF_EOF_LEN]);
    }

    #[rstest]
    #[case::sequential(fgumi_bam_io::ReadStreams::Fixed(1))]
    #[case::four_streams(fgumi_bam_io::ReadStreams::Fixed(4))]
    #[case::auto(fgumi_bam_io::ReadStreams::Auto)]
    fn read_streams_emit_identical_blocks(#[case] read_streams: fgumi_bam_io::ReadStreams) {
        // The sort's chain-native trio (`PlanInputReads → PreadInputSlices →
        // FrameBgzfBlocks`) under every `--read-streams` value must yield
        // byte-identical blocks to this sequential reader. 2000 records keep the
        // file comfortably larger than the 64-record fixture while staying fast
        // to build.
        let (path, _) = temp_bam(2000);
        let baseline = drive(&path, 4, 1);
        let actual = crate::source::native_input_tests::read_with_native_trio(
            &path,
            fgumi_bam_io::pread::ReadStreamsPolicy::from_flag(read_streams),
            4,
        );
        assert_eq!(actual.len(), baseline.len(), "block count must not depend on read-streams");
        for (a, b) in actual.iter().zip(baseline.iter()) {
            assert_eq!(a.batch_serial, b.batch_serial);
            assert_eq!(a.uncompressed_size, b.uncompressed_size);
            assert_eq!(
                a.bytes[..],
                b.bytes[..],
                "block bytes must be identical across read-streams"
            );
        }
    }

    #[test]
    fn try_run_emits_the_same_blocks_regardless_of_thread_count() {
        let (path, _) = temp_bam(64);
        let one = drive(&path, 4, 1);
        let many = drive(&path, 4, 4);
        assert_eq!(one.len(), many.len(), "block count must not depend on threads");
        for (a, b) in one.iter().zip(many.iter()) {
            assert_eq!(a.batch_serial, b.batch_serial);
            assert_eq!(a.bytes[..], b.bytes[..]);
        }
    }

    #[test]
    fn try_run_on_a_header_only_bam_still_emits_the_header_block() {
        const BGZF_EOF_LEN: usize = 28;
        let (path, on_disk) = temp_bam(0);
        let blocks = drive(&path, DEFAULT_BLOCKS_PER_BATCH, 1);
        let concatenated: Vec<u8> = blocks.iter().flat_map(|b| b.bytes.to_vec()).collect();
        assert_eq!(concatenated, on_disk[..on_disk.len() - BGZF_EOF_LEN]);
    }

    // ---------------------------------------------------------------------
    // Domain counters (T-BW2)
    // ---------------------------------------------------------------------

    /// Sink that sleeps briefly per received block before recording it. A plain
    /// in-memory `ReadBgzfBlocks -> BlockSink` run over a modest file completes
    /// within a single sampler tick (observed: an un-throttled version of this
    /// test recorded `blocks_final=0`), so — mirroring
    /// `fgumi_pipeline_core::tests::CountingSink`'s per-item
    /// `thread::sleep` — this sink deliberately slows the drain so the pipeline
    /// spans several sampler ticks and the telemetry file can observe the
    /// counter mid-climb, not just its (possibly still-zero) starting sample.
    struct ThrottledBlockSink {
        received: std::sync::Arc<parking_lot::Mutex<Vec<BgzfBlock>>>,
    }

    impl Step for ThrottledBlockSink {
        type Input = BgzfBlock;
        type Outputs = ();

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ThrottledBlockSink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }

        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(block) => {
                    std::thread::sleep(std::time::Duration::from_micros(500));
                    self.received.lock().push(block);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// Drives `ReadBgzfBlocks` with telemetry enabled and asserts its `blocks` /
    /// `bytes_read` counters land in the telemetry files with sane, bounded
    /// values. `blocks_per_batch = 1` and a large-enough record count give the
    /// source several BGZF blocks (several `try_run` calls); the downstream
    /// `ThrottledBlockSink` throttles the drain so the 1ms sampler gets several
    /// ticks before the pipeline finishes.
    #[test]
    fn try_run_bumps_blocks_and_bytes_read_counters() {
        use fgumi_pipeline_core::builder::{InstrumentationLevel, Pipeline, PipelineConfig};
        use fgumi_pipeline_core::runtime::telemetry::TelemetryConfig;
        use std::time::Duration;

        const RECORD_COUNT: usize = 20_000;
        const BGZF_EOF_LEN: usize = 28;
        let (path, on_disk) = temp_bam(RECORD_COUNT);
        let expected_bytes = (on_disk.len() - BGZF_EOF_LEN) as u64;

        let received = std::sync::Arc::new(parking_lot::Mutex::new(Vec::new()));
        let (source, _hdr) =
            read_bam(&path, PipelineReaderOpts::default(), 1, 1024 * 1024).unwrap();
        let sink = ThrottledBlockSink { received: std::sync::Arc::clone(&received) };

        let dir = std::env::temp_dir()
            .join(format!("fgumi-tbw2-read-bgzf-blocks-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stem = dir.join("run");

        let builder = Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        let pipeline = builder.build().unwrap();
        pipeline
            .run(PipelineConfig {
                threads: 1,
                instrumentation: InstrumentationLevel::Summary,
                telemetry: Some(TelemetryConfig {
                    stem: stem.clone(),
                    interval: Duration::from_millis(1),
                }),
                ..Default::default()
            })
            .unwrap();

        // Ground truth, reconstructed from what actually flowed through the
        // pipeline — independent of the (sampled) telemetry file.
        let blocks = std::mem::take(&mut *received.lock());
        assert!(!blocks.is_empty(), "at least one block must have been emitted");
        let total_blocks = blocks.len() as u64;
        let total_bytes: u64 = blocks.iter().map(|b| b.bytes.len() as u64).sum();
        assert_eq!(total_bytes, expected_bytes, "sanity: reconstructed total matches the file");

        // `ReadBgzfBlocks` is step index 0 (the only source in this 2-step chain).
        let names = std::fs::read_to_string(dir.join("run.ticks.counter_names.tsv")).unwrap();
        let name_rows: Vec<&str> = names.lines().skip(1).filter(|l| l.starts_with("0\t")).collect();
        assert_eq!(
            name_rows,
            vec!["0\t0\tblocks\tblocks", "0\t1\tbytes_read\tbytes"],
            "ReadBgzfBlocks declares blocks + bytes_read, in slot order"
        );

        let counters = std::fs::read_to_string(dir.join("run.ticks.counters.tsv")).unwrap();
        let last_value_for = |step: &str, counter: &str| -> Option<u64> {
            counters
                .lines()
                .skip(1)
                .filter(|l| {
                    let f: Vec<&str> = l.split('\t').collect();
                    f[2] == step && f[3] == counter
                })
                .last()
                .map(|l| l.split('\t').nth(5).unwrap().parse::<u64>().unwrap())
        };

        let blocks_final = last_value_for("0", "0").expect("blocks counter recorded at least once");
        let bytes_final =
            last_value_for("0", "1").expect("bytes_read counter recorded at least once");
        // Exact oracle: `value` is cumulative, and the reader (step 0) drains every
        // block up front and then freezes its counter for the rest of the run,
        // which the downstream decode/sink phase re-samples over many later ticks —
        // so the LAST recorded value is the true total, not a mid-climb sample. (An
        // end-incrementing counter, e.g. a writer, could not use `==` here because
        // the final increment can land after the last emitted tick; a source can.)
        // A systematic under-count would now fail rather than pass a loose bound.
        assert_eq!(blocks_final, total_blocks, "blocks_final={blocks_final}");
        assert_eq!(bytes_final, total_bytes, "bytes_final={bytes_final}");

        std::fs::remove_dir_all(&dir).ok();
    }

    // ---------------------------------------------------------------------
    // Constructor + dispatch
    // ---------------------------------------------------------------------

    #[rstest]
    #[case::zero_clamps_to_one(0, 1)]
    #[case::one_stays_one(1, 1)]
    #[case::larger_is_preserved(32, 32)]
    fn new_clamps_blocks_per_batch_to_at_least_one(
        #[case] requested: usize,
        #[case] expected: usize,
    ) {
        let reader: Box<dyn io::Read + Send> = Box::new(io::Cursor::new(Vec::new()));
        let step = ReadBgzfBlocks::new(reader, requested, 1024);
        assert_eq!(step.blocks_per_batch, expected);
    }

    #[test]
    fn read_bam_auto_routes_a_regular_path_to_the_file_reader() {
        let (path, _) = temp_bam(4);
        // `read_bam_auto` on a non-stdin path must behave exactly like `read_bam`:
        // same header, and a step that reads the same file.
        let (_, auto_hdr) =
            read_bam_auto(&path, PipelineReaderOpts::default(), 4, 1024 * 1024).unwrap();
        let (_, direct_hdr) =
            read_bam(&path, PipelineReaderOpts::default(), 4, 1024 * 1024).unwrap();
        assert_eq!(auto_hdr, direct_hdr);
        assert!(!fgumi_bam_io::is_stdin_path(AsRef::<Path>::as_ref(&path)));
    }

    #[rstest]
    #[case::dash("-")]
    #[case::dev_stdin("/dev/stdin")]
    fn stdin_sentinels_are_recognised(#[case] sentinel: &str) {
        // Guards the branch condition in `read_bam_auto` without consuming the
        // process's real stdin, which a test must not do.
        assert!(fgumi_bam_io::is_stdin_path(Path::new(sentinel)));
    }

    /// A file without its BGZF end-of-file marker fails `read_bam`, as the same
    /// bytes on stdin fail `read_bam_stdin`: when it is opened if the header
    /// read reaches the end of the file, and otherwise when the step reads its
    /// last block. Either way the error says what is missing.
    #[rstest]
    #[case::ends_within_the_header_read(4)]
    #[case::ends_after_many_blocks(200_000)]
    fn read_bam_fails_on_a_file_without_the_eof_marker(
        #[case] records: usize,
        #[values(false, true)] async_reader: bool,
    ) {
        let (path, bytes) = temp_bam(records);
        let cut = bytes.strip_suffix(&fgumi_bgzf::BGZF_EOF).expect("the fixture ends with it");
        std::fs::write(&path, cut).unwrap();
        let opts = PipelineReaderOpts { async_reader, ..Default::default() };

        let error = match read_bam(&path, opts, 4, 1024 * 1024) {
            Err(error) => error.to_string(),
            Ok((source, _)) => {
                let received = std::sync::Arc::new(parking_lot::Mutex::new(Vec::new()));
                let builder = fgumi_pipeline_core::builder::Pipeline::builder();
                builder.chain(source).chain(BlockSink { received }).into_sink_marker();
                let config = fgumi_pipeline_core::builder::PipelineConfig {
                    threads: 2,
                    ..Default::default()
                };
                let run = builder.build().unwrap().run(config);
                run.expect_err("a file without its marker fails the run").to_string()
            }
        };

        let expected = format!("{}: no BGZF end-of-file marker", path.display());
        assert!(error.contains(&expected), "{error}");
    }

    #[test]
    fn read_bam_errors_on_a_missing_file() {
        // `ReadBgzfBlocks` is not `Debug`, so inspect the variant directly rather
        // than via `expect_err`.
        let result = read_bam(
            Path::new("/nonexistent/definitely/not/here.bam"),
            PipelineReaderOpts::default(),
            4,
            1024,
        );
        match result {
            Ok(_) => panic!("a missing file must not open"),
            Err(e) => assert!(!e.to_string().is_empty()),
        }
    }
}

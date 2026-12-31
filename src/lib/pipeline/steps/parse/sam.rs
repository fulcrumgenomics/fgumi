//! `ParseSamChunk` mid-step. `Parallel + ByItemOrdinal`. Consumes a
//! `SamChunk` from the SAM source, parses each line via noodles' SAM
//! reader, re-encodes the record into its BAM body bytes via
//! `bam::io::Writer`, computes a `GroupKey`, and emits a
//! `DecodedRecordBatch` — the same output type `DecodeRecords`
//! produces for the BAM chain.
//!
//! Each chunk is independent (the upstream Read step splits at line
//! boundaries, so records never cross chunks). Workers process
//! different chunks concurrently — this is the parallel-parse phase
//! that lets the SAM ingest path keep up with the multi-MB/s aligner
//! output stream.

use std::io;
use std::sync::Arc;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::io::Write as _;

use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::core::{PhaseCap, admit_input};
use crate::pipeline::steps::types::{DecodedRecordBatch, SamChunk};
use fgumi_bam_io::{DecodedRecord, GroupKeyConfig, key_and_umi_for_mode};

/// Parse each non-empty line of a [`SamChunk`]'s `bytes`, passing the records to
/// `f` in order.
///
/// # Errors
///
/// A line does not parse, `line_offsets` lie outside `bytes`, or `f` fails.
fn for_each_sam_record(
    bytes: &[u8],
    line_offsets: &[u32],
    mut f: impl FnMut(&sam::Record) -> io::Result<()>,
) -> io::Result<()> {
    let mut sam_record = sam::Record::default();

    // Walk lines explicitly so we can skip empty ones (e.g. a trailing
    // `\n\n` in the input shows up as a length-1 empty offset slot;
    // feeding `\n` to noodles' `sam::io::Reader` errors with
    // "unexpected EOL"). Each non-empty line is read with a fresh
    // single-line reader so we don't have to coordinate state across
    // skipped lines.
    for i in 0..line_offsets.len().saturating_sub(1) {
        let start = line_offsets[i] as usize;
        let end = line_offsets[i + 1] as usize;
        // Validate the range BEFORE any length arithmetic. `line_offsets` is
        // caller-supplied (`parse_sam_chunk_into_decoded` is `pub`), so a reversed or
        // out-of-bounds pair must surface as `InvalidData` rather than panic on
        // the slice below and unwind a pipeline worker. A `saturating_sub`
        // length check does not cover this: `start = 100, end = 105` over a
        // 12-byte buffer has span 5, sails past any length test, and then
        // indexes out of bounds.
        let Some(line) = bytes.get(start..end) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "SAM chunk: line {i} has an invalid offset range \
                     ({start}..{end}) for a {}-byte chunk",
                    bytes.len(),
                ),
            ));
        };
        // Length 1 means just the `\n`; length 0 would be an
        // ill-formed offset (defensive — shouldn't happen with the
        // current splitter, but skipping is the right behavior either way).
        if line.len() <= 1 {
            continue;
        }
        let mut sam_reader = sam::io::Reader::new(line);
        // Labelled the same way `fgumi_bam_io::sam_input`'s single-threaded SAM
        // transcode labels this exact fault: without it, the raw noodles message
        // (e.g. "unexpected EOL") is the only clue the fault is in a record
        // rather than in the chunk framing around it, and reads as a truncated
        // or corrupted stream rather than one bad line.
        let n = sam_reader
            .read_record(&mut sam_record)
            .map_err(|e| io::Error::new(e.kind(), format!("Failed to parse SAM record: {e}")))?;
        if n == 0 {
            continue;
        }
        f(&sam_record)?;
    }
    Ok(())
}

/// The records of `chunk` as BAM: length-prefixed bodies, back to back.
///
/// # Errors
///
/// Returns I/O errors from SAM line parsing or BAM encoding, and rejects an empty
/// (or one-byte) line, as `samtools` does: it is more likely damage than intended.
pub(crate) fn encode_sam_chunk(chunk: &SamChunk, header: &sam::Header) -> io::Result<Vec<u8>> {
    if chunk.line_offsets.windows(2).any(|line| line[1].saturating_sub(line[0]) <= 1) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Failed to parse SAM record: line without fields",
        ));
    }
    // Text is nearly always longer than the BAM it encodes to.
    let mut encoder = bam::io::Writer::from(Vec::with_capacity(chunk.bytes.len()));
    for_each_sam_record(&chunk.bytes, &chunk.line_offsets, |record| {
        encoder.write_alignment_record(header, record)
    })?;
    Ok(encoder.into_inner())
}

/// Parse every line in `chunk` and produce a `DecodedRecordBatch` carrying
/// the chunk's batch serial. SAM lines are encoded into BAM record body
/// bytes via `bam::io::Writer` (which writes `u32 LE block_size` +
/// record body to its inner buffer); the 4-byte length prefix is
/// stripped so the resulting `DecodedRecord` matches the shape produced
/// by the BAM-side `DecodeRecords`.
///
/// # Errors
///
/// Returns I/O errors from SAM line parsing or BAM encoding.
pub fn parse_sam_chunk_into_decoded(
    chunk: SamChunk,
    header: &sam::Header,
    key_config: &GroupKeyConfig,
) -> io::Result<DecodedRecordBatch> {
    let mut decoded: Vec<DecodedRecord> = Vec::with_capacity(chunk.record_count());
    let SamChunk { batch_serial, bytes, line_offsets } = chunk;

    let library_index = &key_config.library_index;
    let cell_tag = key_config.cell_tag;
    let key_mode = key_config.key_mode;

    let mut encoder = bam::io::Writer::from(Vec::<u8>::with_capacity(4096));

    for_each_sam_record(&bytes, &line_offsets, |sam_record| {
        encoder.get_mut().clear();
        encoder.write_alignment_record(header, sam_record)?;
        // Copy the encoded body into a *right-sized* buffer, stripping the
        // 4-byte little-endian `block_size` prefix `bam::io::Writer` prepends.
        // The encoder's scratch buffer is retained and reused (it is cleared at
        // the top of the next iteration), so it grows once to the largest record
        // and never reallocates; only this right-sized `to_vec()` allocates per
        // record.
        //
        // A record must NOT inherit the encoder's scratch capacity. A previous
        // `mem::replace(encoder.get_mut(), Vec::with_capacity(cap.max(4096)))`
        // handed every `DecodedRecord` a >=4 KiB buffer to hold a ~60-byte body
        // — a ~20x per-record over-allocation. Because records are held in
        // flight through the pipeline, that blew `zipper` (and any SAM-input
        // pipeline) to tens of GiB on large inputs, while the BAM-input path
        // stayed bounded (its records are right-sized). The single memcpy per
        // record here is far cheaper than that blowup and matches the BAM path's
        // right-sized records.
        let body_bytes = encoder.get_ref()[4..].to_vec();
        // Match the BAM decode path (`DecodeFromRecords`): compute only as much
        // key as the downstream stage reads (see `KeyMode`) so SAM- and
        // BAM-ingested records group identically. Parity also requires caching
        // the UMI value position (#334); fold it into the key's aux scan, as the
        // BAM paths do, so a SAM-ingested record is not walked a second time.
        let (key, umi_pos) = key_and_umi_for_mode(
            key_mode,
            &body_bytes,
            library_index,
            cell_tag,
            key_config.umi_tag,
        );
        let mut record = DecodedRecord::from_raw_bytes(body_bytes, key);
        super::decode::apply_cached_umi(&mut record, umi_pos, key_config.umi_tag);
        decoded.push(record);
        Ok(())
    })?;

    Ok(DecodedRecordBatch::new(batch_serial, decoded))
}

/// `Parallel + ByItemOrdinal` SAM parser. `SamChunk → DecodedRecordBatch`.
/// Sibling of `parse::decode::DecodeRecords` for the SAM ingest path —
/// converging at `DecodedRecordBatch` so every downstream step
/// (`GroupBam`/`GroupByPosition`/`process_ordered`/…) is reused
/// unchanged.
pub struct ParseSamChunk {
    /// Reference header. Shared across all worker clones — encoding
    /// needs it for reference-sequence ID resolution. `Arc` so cloning
    /// the step is cheap.
    header: Arc<sam::Header>,
    /// Group-key config (library index + cell tag). Shared via the
    /// `Arc<LibraryIndex>` inside `GroupKeyConfig`.
    key_config: GroupKeyConfig,
    held: HeldSlot<Unpushed<DecodedRecordBatch>>,
    output_byte_limit: u64,
    /// See `DecodeRecords::closed_batches`: marks emitted batches closed under
    /// queryname when the upstream `ReadSamChunks` runs the queryname cut.
    closed_batches: bool,
    /// Phase-1 admission cap, set by the chain builder only when this step
    /// is sort ingest (`None` = uncapped, every other chain).
    cap: Option<Arc<PhaseCap>>,
}

impl ParseSamChunk {
    /// Share the sort's phase-1 admission cap (see `ChainBuilder::add_sort`).
    #[must_use]
    pub fn with_phase_cap(mut self, cap: Option<Arc<PhaseCap>>) -> Self {
        self.cap = cap;
        self
    }

    #[must_use]
    pub fn new(
        header: Arc<sam::Header>,
        key_config: GroupKeyConfig,
        output_byte_limit: u64,
    ) -> Self {
        Self {
            header,
            key_config,
            held: HeldSlot::new(),
            output_byte_limit,
            closed_batches: false,
            cap: None,
        }
    }

    /// See `DecodeRecords::with_closed_batches`.
    #[must_use]
    pub fn with_closed_batches(mut self, closed: bool) -> Self {
        self.closed_batches = closed;
        self
    }
}

impl Clone for ParseSamChunk {
    fn clone(&self) -> Self {
        Self {
            header: Arc::clone(&self.header),
            key_config: self.key_config.clone(),
            held: HeldSlot::new(),
            output_byte_limit: self.output_byte_limit,
            closed_batches: self.closed_batches,
            cap: self.cap.clone(),
        }
    }
}

impl Step for ParseSamChunk {
    type Input = SamChunk;
    type Outputs = OrderedBytesSingle<DecodedRecordBatch>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "ParseSamChunk",
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.output_byte_limit }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        // Phase-1 admission when the chain builder capped this step (sort
        // ingest under `--sort-threads`); a no-op otherwise. See the
        // pipeline-core `admission` module.
        let _permit = match admit_input(ctx.input, self.cap.as_deref()) {
            Ok(permit) => permit,
            Err(outcome) => return Ok(outcome),
        };

        let Some(chunk) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };

        let batch = parse_sam_chunk_into_decoded(chunk, &self.header, &self.key_config)?
            .closed_under_queryname_marked(self.closed_batches);

        match ctx.outputs.push(batch) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(unpushed) => {
                self.held.put(unpushed);
                Ok(StepOutcome::Progress)
            }
        }
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }

    fn step_cap(&self) -> Option<fgumi_pipeline_core::StepCapRef<'_>> {
        self.cap.as_deref().map(fgumi_pipeline_core::StepCapRef::Fixed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::steps::types::SamChunk;
    use fgumi_bam_io::GroupKeyConfig;
    use noodles::sam;
    use rstest::rstest;

    const SAM_TEXT: &str = "\
@HD\tVN:1.6\tSO:unsorted\n\
@SQ\tSN:chr1\tLN:1000\n\
read1\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n\
read2\t16\tchr1\t20\t60\t5M\t*\t0\t0\tTGCAT\t!!!!!\n";

    fn parse_header(text: &str) -> sam::Header {
        let mut reader = sam::io::Reader::new(text.as_bytes());
        reader.read_header().expect("header parses")
    }

    fn key_config_for(header: &sam::Header) -> GroupKeyConfig {
        let library_index = fgumi_bam_io::LibraryIndex::from_header(header).expect("builds");
        GroupKeyConfig::new_raw_no_cell(library_index)
    }

    /// Build a `SamChunk` from the two record lines in `SAM_TEXT` (skipping
    /// the header lines). This is what `ReadSamChunks` would emit downstream
    /// of header consumption.
    fn sam_chunk_from_records(serial: u64) -> SamChunk {
        let records = "\
read1\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n\
read2\t16\tchr1\t20\t60\t5M\t*\t0\t0\tTGCAT\t!!!!!\n";
        let bytes = records.as_bytes().to_vec();
        // Two lines: offsets at [0, end_of_line_0, end_of_line_1].
        let mut line_offsets = vec![0u32];
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'\n' {
                line_offsets.push(u32::try_from(i + 1).unwrap());
            }
        }
        SamChunk { batch_serial: serial, bytes, line_offsets }
    }

    #[test]
    fn parse_sam_chunk_emits_one_decoded_record_per_input_line() {
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let chunk = sam_chunk_from_records(7);

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.batch_serial(), 7, "serial propagated from input chunk");
        assert_eq!(batch.records().len(), 2);
    }

    #[test]
    fn parse_sam_chunk_records_are_right_sized_not_encoder_buffer() {
        // Regression: each SAM record must own a *right-sized* buffer, not the
        // shared >=4 KiB encoder scratch buffer. Handing every record the
        // encoder's `Vec::with_capacity(>=4096)` (via `mem::replace`) made a
        // ~60-byte record carry a 4 KiB allocation — a ~20x per-record blowup
        // that drove pipeline-mode `zipper` to tens of GiB on large inputs
        // (fast-path/BAM-input stayed bounded because those records are
        // right-sized). The BAM decode path is the reference: its records'
        // capacity tracks their length.
        use fgumi_bam_io::MemoryEstimate;
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let chunk = sam_chunk_from_records(0);

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        for rec in batch.records() {
            let len = rec.raw_bytes().len();
            let cap = rec.estimate_heap_size(); // RawRecord::capacity()
            assert!(
                cap <= len * 2 + 64,
                "SAM-parsed record over-allocated: len={len} cap={cap} — each record \
                 must own a right-sized buffer, not the shared >=4096 B encoder scratch",
            );
        }
    }

    #[test]
    fn parse_sam_chunk_emits_records_with_correct_read_names() {
        // Round-trip test: SAM text → BAM body bytes → decode names. Proves
        // the encode step preserves identity (per SAM spec, BAM record body
        // layout: refID/pos/l_read_name/.../read_name@offset 32).
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let chunk = sam_chunk_from_records(0);

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");

        let mut names: Vec<Vec<u8>> = Vec::new();
        for rec in batch.records() {
            let body = rec.raw_bytes();
            // BAM record body layout: bytes 0..32 are fixed fields;
            // byte 8 is l_read_name (including NUL); read_name starts at
            // byte 32 and is `l_read_name - 1` bytes (excluding NUL).
            let l_read_name = body[8] as usize;
            names.push(body[32..32 + l_read_name - 1].to_vec());
        }
        assert_eq!(names, vec![b"read1".to_vec(), b"read2".to_vec()]);
    }

    #[test]
    fn parse_sam_chunk_skips_empty_lines() {
        // A SAM file ending in `record\n\n` produces offsets that include an
        // empty line slot. The parser must skip such empty offsets — feeding
        // an empty line to noodles' SAM reader raises "unexpected EOL".
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        // Construct a chunk with a real record followed by an empty line.
        let records = b"read1\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n\n";
        let bytes = records.to_vec();
        let mut line_offsets = vec![0u32];
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'\n' {
                line_offsets.push(u32::try_from(i + 1).unwrap());
            }
        }
        // Three offsets => two "lines", second is empty (the `\n` after `\n`).
        assert_eq!(line_offsets.len(), 3);
        let chunk = SamChunk { batch_serial: 0, bytes, line_offsets };

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.records().len(), 1, "empty line should be skipped, not parsed");
    }

    #[test]
    fn parse_sam_chunk_with_empty_record_count_returns_empty_batch() {
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let chunk = SamChunk { batch_serial: 11, bytes: Vec::new(), line_offsets: Vec::new() };

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.batch_serial(), 11);
        assert!(batch.records().is_empty());
    }

    /// Full-field parity: BAM-encode a record via noodles + `DecodeRecords`
    /// produces the same `DecodedRecord.raw_bytes()` as SAM-encode of the
    /// equivalent text via `ParseSamChunk`. This is the strongest correctness
    /// assertion for the SAM parse path — every BAM record field (flags,
    /// refID, pos, MAPQ, CIGAR, sequence, quality, mate info, tags) must
    /// round-trip identically.
    #[test]
    fn parse_sam_chunk_record_bytes_match_bam_decode_path() {
        use fgumi_bam_io::DecodedRecord as _DecodedRecord;
        use noodles::bam;
        use noodles::sam::alignment::io::Write as _;

        // Header with one ref + a read group.
        let header_text = "\
@HD\tVN:1.6\tSO:coordinate\n\
@SQ\tSN:chr1\tLN:1000\n\
@RG\tID:rg1\tSM:sample\n";
        let header = parse_header(header_text);
        let key_config = key_config_for(&header);

        // Record with the full menagerie of fields: mapped, paired with mate,
        // MAPQ 60, multi-op CIGAR (M/I/D/S/H), full sequence + qualities,
        // and several optional tag types (Z string, i int, B array, A char).
        // `RX` is a UMI tag the group-key extractor reads (relevant via
        // GroupKeyConfig).
        let sam_line = "rec1\t99\tchr1\t100\t60\t3M1I2M1D2S1H\t=\t200\t300\tACGTGCAC\tIIIIIIII\tRX:Z:ACGT\tNM:i:2\tBQ:Z:GGGGGGGG\tBI:B:S,10,20,30\n";

        // ── BAM path: parse to noodles record, encode body bytes via the
        // same encoder DecodeRecords would consume after BgzfDecompress +
        // FindBamBoundaries.
        let bam_body = {
            let mut reader = noodles::sam::io::Reader::new(sam_line.as_bytes());
            let mut rec = noodles::sam::Record::default();
            reader.read_record(&mut rec).expect("sam parse");
            let mut buf = bam::io::Writer::from(Vec::<u8>::new());
            buf.write_alignment_record(&header, &rec).expect("encode");
            // Strip the 4-byte block_size prefix.
            buf.get_ref()[4..].to_vec()
        };
        let bam_decoded = _DecodedRecord::from_raw_bytes(
            bam_body.clone(),
            fgumi_bam_io::compute_group_key_from_raw(
                &bam_body,
                &key_config.library_index,
                key_config.cell_tag,
            ),
        );

        // ── SAM path: same line through ParseSamChunk.
        let bytes = sam_line.as_bytes().to_vec();
        let mut line_offsets = vec![0u32];
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'\n' {
                line_offsets.push(u32::try_from(i + 1).unwrap());
            }
        }
        let chunk = SamChunk { batch_serial: 0, bytes, line_offsets };
        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.records().len(), 1);
        let sam_decoded = &batch.records()[0];

        // Byte-identical raw record bytes (the SAM and BAM encoder paths
        // both go through `bam::io::Writer::write_alignment_record`).
        assert_eq!(
            sam_decoded.raw_bytes(),
            bam_decoded.raw_bytes(),
            "SAM and BAM paths must produce byte-identical DecodedRecord.raw_bytes()",
        );
    }

    /// Under `name_hash_only`, the SAM parse path must key records by the read
    /// name hash alone — identical to the BAM `DecodeFromRecords` path — so
    /// SAM- and BAM-ingested reads group together. Regression for the SAM path
    /// previously ignoring `name_hash_only` and always computing the full
    /// position/library key.
    #[test]
    fn parse_sam_chunk_honors_name_hash_only() {
        let header = parse_header(SAM_TEXT);
        let library_index = fgumi_bam_io::LibraryIndex::from_header(&header).expect("builds");
        let key_config = GroupKeyConfig::name_hash_only(library_index);

        let chunk = sam_chunk_from_records(0);
        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.records().len(), 2);

        for rec in batch.records() {
            let raw = rec.raw_bytes();
            assert_eq!(
                rec.key,
                fgumi_bam_io::name_hash_key(raw),
                "name_hash_only SAM key must be the name-hash key, not the full group key",
            );
            // The fixture reads are mapped (chr1:10 / chr1:20), so the full
            // position/library key differs from the name-hash key — confirming
            // the branch actually changed paths.
            assert_ne!(
                rec.key,
                fgumi_bam_io::compute_group_key_from_raw(
                    raw,
                    &key_config.library_index,
                    key_config.cell_tag,
                ),
                "name_hash_only key must differ from the full position/library key for a mapped read",
            );
        }
    }

    /// `line_offsets` is caller-supplied data, and `parse_sam_chunk_into_decoded`
    /// is `pub`. A malformed table must produce `InvalidData`, never an
    /// out-of-bounds slice panic that would unwind a pipeline worker.
    ///
    /// The `saturating_sub(start) <= 1` skip does not cover this: for
    /// `start=100, end=105` over a 12-byte buffer the span is 5, so the old code
    /// proceeded straight to `&bytes[100..105]` and panicked.
    #[rstest]
    #[case::start_and_end_past_the_buffer(100, 105)]
    #[case::end_past_the_buffer(0, 999)]
    #[case::reversed_range_with_a_wide_span(9, 2)]
    fn parse_sam_chunk_rejects_a_malformed_line_offset_table(#[case] start: u32, #[case] end: u32) {
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let chunk = SamChunk {
            batch_serial: 0,
            bytes: b"read1\t0\t*\n".to_vec(),
            line_offsets: vec![start, end],
        };

        let err = parse_sam_chunk_into_decoded(chunk, &header, &key_config)
            .expect_err("a malformed offset table must be rejected, not sliced");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }

    /// The SAM path must cache the UMI value position exactly as the BAM paths
    /// (`DecodeRecords` / `DecodeFromRecords`) do. Both converge on
    /// `DecodedRecordBatch` for the same downstream Group step, so a SAM record
    /// without the cache forces that step to re-scan aux data once per template
    /// while a BAM record does not.
    #[test]
    fn parse_sam_chunk_caches_the_umi_position_like_the_bam_paths() {
        use crate::sam::SamTag;

        let header = parse_header(SAM_TEXT);
        let library_index = fgumi_bam_io::LibraryIndex::from_header(&header).expect("builds");
        let key_config = GroupKeyConfig::new_raw_no_cell(library_index).with_umi_tag(*SamTag::RX);

        let line = "read1\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRX:Z:ACGTACGT\n";
        let bytes = line.as_bytes().to_vec();
        let line_offsets = vec![0u32, u32::try_from(bytes.len()).expect("fits u32")];
        let chunk = SamChunk { batch_serial: 0, bytes, line_offsets };

        let batch = parse_sam_chunk_into_decoded(chunk, &header, &key_config).expect("parses");
        assert_eq!(batch.records().len(), 1);
        assert_eq!(
            batch.records()[0].cached_umi(),
            Some(&b"ACGTACGT"[..]),
            "SAM-ingested records must carry the same UMI cache as BAM-ingested ones",
        );
    }

    #[test]
    fn parse_sam_chunk_step_profile_is_parallel_byordinal() {
        let header = std::sync::Arc::new(parse_header(SAM_TEXT));
        let key_config = key_config_for(&header);
        let step = ParseSamChunk::new(header, key_config, 1024 * 1024);
        let profile = step.profile();
        assert_eq!(profile.name, "ParseSamChunk");
        assert_eq!(profile.kind, crate::pipeline::core::step::StepKind::Parallel);
        assert!(!profile.sticky);
        assert_eq!(
            profile.branch_ordering,
            vec![crate::pipeline::core::reorder::BranchOrdering::ByItemOrdinal]
        );
        assert!(matches!(
            profile.output_queues[0],
            crate::pipeline::core::queues::QueueSpec::ByteBounded { .. }
        ));
    }

    /// Sort-first SAM ingest under `--sort-threads`: the phase-1 admission
    /// contract.
    #[test]
    fn capped_step_follows_the_admission_contract() {
        let header = parse_header(SAM_TEXT);
        let key_config = key_config_for(&header);
        let header = Arc::new(header);
        crate::pipeline::core::testing::assert_admission_contract(
            "sort-phase1",
            |cap| {
                ParseSamChunk::new(Arc::clone(&header), key_config.clone(), 1 << 20)
                    .with_phase_cap(cap)
            },
            sam_chunk_from_records(0),
        );
    }
}

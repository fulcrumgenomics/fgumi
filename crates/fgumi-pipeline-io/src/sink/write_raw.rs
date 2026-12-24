//! `WriteRawFile` sink step: writes a byte stream verbatim to a file or stdout,
//! with **no** container header and **no** BGZF EOF marker.
//!
//! Unlike [`super::write_bgzf::WriteBgzfFile`] (which is BAM-specific — it emits
//! a BAM header on open and a BGZF EOF on drain), this sink just concatenates
//! the `bytes` of each block it receives. It backs FASTQ output: the chain's
//! FASTQ-encode step produces `DecompressedBlock`s of FASTQ text, which either
//! go straight here (plain output / stdout) or through `BgzfCompress` first
//! (`.gz`/`.bgz` output, producing `BgzfBlock`s — still just bytes to write).
//!
//! `Serial + Affinity::Writer + sticky`, matching `WriteBgzfFile`: exactly one
//! shared instance drains the (reorder-ordered) block stream to the sink.

use std::io::{self, BufWriter, Write};
use std::path::Path;

use fgumi_bam_io::{OutputSink, close_buffered, open_output_sink};
use parking_lot::Mutex;

use crate::types::{BgzfBlock, DecompressedBlock};
use fgumi_pipeline_core::{
    external_wait,
    item::HeapSize,
    step::{Affinity, Step, StepCtx, StepKind, StepOutcome, StepProfile},
};

/// A pipeline block whose payload is a run of bytes to write verbatim.
pub trait RawBytesBlock: Send + HeapSize + 'static {
    /// The bytes to write for this block.
    fn bytes(&self) -> &[u8];
}

impl RawBytesBlock for DecompressedBlock {
    fn bytes(&self) -> &[u8] {
        &self.bytes
    }
}

impl RawBytesBlock for BgzfBlock {
    fn bytes(&self) -> &[u8] {
        &self.bytes
    }
}

/// `Serial + sticky` sink that writes each block's bytes verbatim to a file or
/// stdout. Generic over the block type so it serves both the plain
/// (`DecompressedBlock`) and BGZF-compressed (`BgzfBlock`) FASTQ tails.
pub struct WriteRawFile<B> {
    state: Mutex<Option<BufWriter<Box<dyn OutputSink>>>>,
    /// Bytes appended once, after the last block, on a clean drain. Empty for
    /// plain output; the 28-byte BGZF EOF marker for BGZF output so the `.gz`
    /// stream is a complete, non-truncated BGZF file.
    trailer: &'static [u8],
    /// Bytes written once, before anything else, when the sink first runs (see
    /// [`Self::with_leader`]). Empty once written, or when there is none.
    leader: Vec<u8>,
    _marker: std::marker::PhantomData<fn(B)>,
}

impl<B> WriteRawFile<B> {
    /// Open `path` for writing, appending `trailer` once after the final block
    /// on clean completion. No header is written (see [`Self::with_leader`]).
    ///
    /// Opens through [`open_output_sink`], as `WriteBgzfFile` does through
    /// `open_output_writer`: `-` and `/dev/stdout` select a block-buffered
    /// duplicate of stdout whose close is checked, and any other path an
    /// output file that is closed with its errors checked.
    ///
    /// # Errors
    ///
    /// Returns I/O errors from opening the file or duplicating stdout.
    pub fn new<P: AsRef<Path>>(path: P, trailer: &'static [u8]) -> io::Result<Self> {
        let path = path.as_ref();
        let inner = open_output_sink(path).map_err(|e| {
            io::Error::new(e.kind(), format!("failed to open output {}: {e}", path.display()))
        })?;
        Ok(Self {
            state: Mutex::new(Some(BufWriter::with_capacity(256 * 1024, inner))),
            trailer,
            leader: Vec::new(),
            _marker: std::marker::PhantomData,
        })
    }

    /// Write `leader` to the output before any block, e.g. a text header that
    /// must appear even when no block carries a byte. `leader` must already be
    /// in the stream's encoding (BGZF-compressed for a BGZF stream). It is
    /// written when the sink first runs, not here, so a pipeline that fails to
    /// build never writes it.
    #[must_use]
    pub fn with_leader(mut self, leader: &[u8]) -> Self {
        self.leader = leader.to_vec();
        self
    }
}

impl<B: RawBytesBlock> Step for WriteRawFile<B> {
    type Input = B;
    type Outputs = ();

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "WriteRawFile",
            kind: StepKind::Serial,
            sticky: true,
            output_queues: vec![],
            branch_ordering: vec![],
        }
    }

    fn affinity(&self) -> Affinity {
        Affinity::Writer
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let mut guard = self.state.lock();
        let Some(out) = guard.as_mut() else {
            return Ok(StepOutcome::Finished);
        };
        // The leader goes first, whatever follows (blocks, or only the end of
        // the stream).
        if !self.leader.is_empty() {
            let leader = std::mem::take(&mut self.leader);
            external_wait(|| out.write_all(&leader))?;
        }

        if let Some(block) = ctx.input.pop() {
            // A write to a full pipe blocks until the reader drains it: an
            // external wait, not a wedge (#1068).
            external_wait(|| out.write_all(block.bytes()))?;
            return Ok(StepOutcome::Progress);
        }

        if ctx.input.is_drained() {
            let out = guard.take().expect("sink is open: checked above");
            external_wait(|| finish_stream(out, self.trailer))?;
            return Ok(StepOutcome::Finished);
        }
        Ok(StepOutcome::NoProgress)
    }
}

/// Clean end-of-stream: append `trailer` (e.g. the BGZF EOF marker) exactly
/// once, then flush and close the output (see [`OutputSink::close`]).
fn finish_stream(mut out: BufWriter<Box<dyn OutputSink>>, trailer: &[u8]) -> io::Result<()> {
    if !trailer.is_empty() {
        out.write_all(trailer)?;
    }
    close_buffered(out)
}

impl<B> Drop for WriteRawFile<B> {
    /// Cleanup-only drop: flush buffered bytes but deliberately do **not** write
    /// `trailer`. The trailer (e.g. the BGZF EOF marker for `.gz` output) is
    /// written exclusively by the drained-finish path in `try_run`, which then
    /// takes the state so this drop is a no-op for a cleanly-finished sink. If
    /// state is still present here the stream was aborted mid-way, and stamping
    /// the BGZF EOF onto a truncated `.gz` would make it look complete and hide
    /// the truncation from readers — so we withhold it, exactly as
    /// `WriteBgzfFile::drop` does.
    fn drop(&mut self) {
        if let Some(mut out) = self.state.lock().take() {
            let _ = out.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sink::test_support::{CLOSE_ERROR, CloseProbe};

    #[test]
    fn finish_stream_appends_trailer_once_and_closes_once() {
        let probe = CloseProbe::default();
        let mut out: BufWriter<Box<dyn OutputSink>> = BufWriter::new(Box::new(probe.clone()));
        out.write_all(b"PAYLOAD").unwrap();
        finish_stream(out, b"TRAILER").unwrap();

        assert_eq!(probe.bytes(), b"PAYLOADTRAILER");
        assert_eq!(probe.closes(), 1);
    }

    #[test]
    fn finish_stream_propagates_close_error() {
        let probe = CloseProbe::failing_close();
        let out: BufWriter<Box<dyn OutputSink>> = BufWriter::new(Box::new(probe.clone()));
        let err = finish_stream(out, b"").expect_err("close error must surface");
        assert!(err.to_string().contains(CLOSE_ERROR), "{err}");
    }

    /// Both stdout spellings stream to stdout rather than creating a file
    /// named `-` or reopening `/dev/stdout`, and finish cleanly.
    #[test]
    fn new_treats_both_stdout_spellings_as_stdout() {
        let cwd_dash = std::path::Path::new("-");
        let existed = cwd_dash.exists();
        for path in ["-", "/dev/stdout"] {
            let sink = WriteRawFile::<DecompressedBlock>::new(path, b"").unwrap();
            let out = sink.state.lock().take().expect("sink is open");
            finish_stream(out, b"").unwrap();
        }
        assert_eq!(cwd_dash.exists(), existed, "`-` must not create a file");
    }

    #[test]
    fn new_writes_a_file_and_finishes_it() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.fq");
        let sink = WriteRawFile::<DecompressedBlock>::new(&path, b"").unwrap();
        let mut out = sink.state.lock().take().expect("sink is open");
        out.write_all(b"@r\nACGT\n+\nIIII\n").unwrap();
        finish_stream(out, b"").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"@r\nACGT\n+\nIIII\n");
    }

    /// The leader is held until the sink runs: building a sink (here, then
    /// dropping it unrun, as a failed pipeline build would) writes nothing.
    /// That it precedes every block, and is written with no block at all, is
    /// covered end to end by the `fgumi fastq --format sam` tests.
    #[test]
    fn with_leader_defers_the_leader_until_the_sink_runs() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.sam");
        let sink =
            WriteRawFile::<DecompressedBlock>::new(&path, b"").unwrap().with_leader(b"@HD\n");
        assert_eq!(sink.leader, b"@HD\n");
        drop(sink);
        assert_eq!(std::fs::read(&path).unwrap(), b"", "an unrun sink writes no leader");
    }

    #[test]
    fn raw_bytes_block_exposes_payload() {
        let plain = DecompressedBlock { batch_serial: 0, bytes: b"ACGT".to_vec() };
        assert_eq!(RawBytesBlock::bytes(&plain), b"ACGT");
        let bgzf = BgzfBlock {
            source: 0,
            batch_serial: 0,
            bytes: b"\x1f\x8b".to_vec().into(),
            uncompressed_size: 4,
            index: None,
        };
        assert_eq!(RawBytesBlock::bytes(&bgzf), b"\x1f\x8b");
    }

    #[test]
    fn profile_is_serial_writer_sink() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let step = WriteRawFile::<DecompressedBlock>::new(&path, b"").unwrap();
        let profile = step.profile();
        assert_eq!(profile.name, "WriteRawFile");
        assert_eq!(profile.kind, StepKind::Serial);
        assert!(profile.sticky);
        assert_eq!(step.affinity(), Affinity::Writer);
    }

    /// A sink dropped before the drained-finish path (an aborted stream) must
    /// NOT append its trailer — stamping the BGZF EOF onto a truncated `.gz`
    /// would hide the truncation. Mirrors
    /// `WriteBgzfFile::drop_before_finish_does_not_append_eof_marker`.
    #[test]
    fn drop_before_finish_omits_trailer() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        let path = tmp.path().to_path_buf();
        let trailer = b"\x1f\x8bTRAILER";
        let step = WriteRawFile::<BgzfBlock>::new(&path, trailer).unwrap();
        // Write some payload bytes directly, then drop without draining (abort).
        {
            let mut guard = step.state.lock();
            guard.as_mut().unwrap().write_all(b"PAYLOAD").unwrap();
        }
        drop(step);

        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(bytes, b"PAYLOAD", "aborted stream must contain payload only, no trailer");
        assert!(!bytes.ends_with(trailer), "aborted stream must not end with the trailer");
    }

    #[test]
    fn dash_path_selects_stdout_without_error() {
        // `-` must construct a stdout-backed sink without touching the filesystem.
        let step = WriteRawFile::<DecompressedBlock>::new("-", b"").unwrap();
        assert!(step.state.lock().is_some());
    }
}

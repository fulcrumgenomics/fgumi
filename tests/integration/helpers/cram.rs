//! CRAM fixtures and comparisons.

use noodles::sam;

/// Write `records` to a reference-free CRAM at `path` under `header_text`.
#[cfg(feature = "cram")]
pub fn write_cram(path: &std::path::Path, header_text: &str, records: &[fgumi_raw_bam::RawRecord]) {
    use fgumi_htslib::{CramWriteOptions, CramWriter};

    let options = CramWriteOptions { no_ref: true, ..CramWriteOptions::default() };
    let mut writer = CramWriter::create(path, header_text, &options).expect("create CRAM");
    for record in records {
        writer.write_raw(record.as_ref()).expect("write CRAM record");
    }
    let (jobs, finisher) = writer.seal().expect("seal CRAM");
    for job in jobs {
        job.encode().expect("encode").write().expect("write container");
    }
    finisher.finish().expect("finish CRAM");
}

/// Normalize only the documented record-level differences of a CRAM round trip.
pub fn normalize_cram_record(
    mut record: sam::alignment::RecordBuf,
    strip_md_nm: bool,
) -> sam::alignment::RecordBuf {
    use sam::alignment::record::data::field::Tag;
    if strip_md_nm {
        record.data_mut().remove(&Tag::MISMATCHED_POSITIONS);
        record.data_mut().remove(&Tag::EDIT_DISTANCE);
    }
    // CRAM does not preserve MAPQ/CIGAR for unmapped records.
    if record.flags().is_unmapped() {
        *record.mapping_quality_mut() = None;
        record.cigar_mut().as_mut().clear();
    }
    // Aux tag order is not content; htslib moves RG/MD/NM to the end.
    let mut fields: Vec<_> = record.data().iter().map(|(t, v)| (t, v.clone())).collect();
    fields.sort_by_key(|(t, _)| <[u8; 2]>::from(*t));
    *record.data_mut() = fields.into_iter().collect();
    record
}

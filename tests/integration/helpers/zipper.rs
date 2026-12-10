//! Zipper inputs for integration tests that start a chain at `zipper`.

use std::path::{Path, PathBuf};

use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{SamBuilder, flags};

use crate::helpers::bam_generator::{create_minimal_header, create_test_reference, write_bam};

/// Matched unmapped and mapped BAMs and a reference for a zipper start.
pub struct ZipperInputs {
    pub unmapped: PathBuf,
    pub mapped: PathBuf,
    pub reference: PathBuf,
}

/// Zipper inputs in `dir`: `reads` unmapped reads with UMIs and their mapped
/// copies (queryname order, both), at descending positions on the 10 kb test
/// reference.
pub fn zipper_inputs(dir: &Path, reads: usize) -> ZipperInputs {
    let unmapped = dir.join("unmapped.bam");
    let mapped = dir.join("mapped.bam");
    let reference = create_test_reference(dir);
    let name = |i: usize| format!("read{i:06}");
    let unmapped_records: Vec<_> = (0..reads)
        .map(|i| {
            let mut b = SamBuilder::new();
            b.read_name(name(i).as_bytes())
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, format!("AACC{}", i % 7).as_bytes());
            b.build()
        })
        .collect();
    write_bam(&unmapped, &noodles::sam::Header::default(), &unmapped_records);
    let mapped_records: Vec<_> = (0..reads)
        .map(|i| {
            let mut b = SamBuilder::new();
            let pos = 9_900 - (i * 7) % 9_800;
            b.read_name(name(i).as_bytes())
                .ref_id(0)
                .pos(i32::try_from(pos).expect("pos fits i32"))
                .mapq(60)
                .flags(0)
                .cigar_ops(&[8u32 << 4])
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8]);
            b.build()
        })
        .collect();
    write_bam(&mapped, &create_minimal_header("chr1", 10_000), &mapped_records);
    ZipperInputs { unmapped, mapped, reference }
}

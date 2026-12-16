//! Coordinate policy must survive command boundaries without certifying incompatible tags.

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use fgumi_raw_bam::{ClippingPolicy, SamTag};
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::merge_fixtures::{read_raw, write_raw_bam};

fn fgumi(subcommand: &str) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_fgumi"));
    command.arg(subcommand);
    command
}

fn success(command: &mut Command) {
    let result = command.output().expect("run fgumi");
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stderr));
}

fn sam(path: &Path, hd: &str, records: &str) {
    fs::write(path, format!("@HD\tVN:1.6\t{hd}\n@SQ\tSN:chr1\tLN:1000\n{records}")).unwrap();
}

/// The literal `@HD tc` value, so absence is distinguishable from an unrecognized value.
fn raw_tc_field(header: &noodles::sam::Header) -> Option<String> {
    header.header().and_then(|hd| hd.other_fields().get(&*SamTag::TC)).map(ToString::to_string)
}

fn declared_policy(header: &noodles::sam::Header) -> Option<ClippingPolicy> {
    fgumi_sam::template_coordinate_tag_clipping_policy(header)
}

/// Every merge order preserves homogeneous provenance and refuses ambiguous mixtures.
#[rstest]
#[case::unversioned(None, None, true)]
#[case::soft(Some("soft-only"), Some("soft-only"), true)]
#[case::hard(Some("soft-and-hard"), Some("soft-and-hard"), true)]
#[case::conflicting(Some("soft-only"), Some("soft-and-hard"), false)]
#[case::known_and_unversioned(Some("soft-only"), None, false)]
#[case::hard_and_unversioned(Some("soft-and-hard"), None, false)]
#[case::unknown(Some("unknown"), Some("unknown"), false)]
#[case::unknown_and_unversioned(Some("unknown"), None, false)]
#[case::unknown_and_known(Some("unknown"), Some("soft-and-hard"), false)]
fn merge_tc_provenance(
    #[case] left: Option<&str>,
    #[case] right: Option<&str>,
    #[case] accepted: bool,
    #[values("coordinate", "queryname")] order: &str,
    #[values(false, true)] reverse_inputs: bool,
) {
    let dir = TempDir::new().unwrap();
    let inputs: Vec<_> = [left, right]
        .into_iter()
        .enumerate()
        .map(|(i, policy)| {
            let path = dir.path().join(format!("{i}.sam"));
            let provenance = policy.map_or(String::new(), |p| format!("\ttc:{p}"));
            sam(
                &path,
                &format!("SO:{order}{provenance}"),
                &format!("r{i}\t0\tchr1\t100\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n"),
            );
            path
        })
        .collect();
    let mut inputs = inputs;
    if reverse_inputs {
        inputs.reverse();
    }
    let output = dir.path().join("merged.bam");
    let sentinel = b"existing destination must survive rejection";
    fs::write(&output, sentinel).unwrap();
    let result =
        fgumi("merge").args(["--order", order, "-o"]).arg(&output).args(&inputs).output().unwrap();
    assert_eq!(result.status.success(), accepted, "{}", String::from_utf8_lossy(&result.stderr));
    if accepted {
        let (header, records) = read_raw(&output);
        assert_eq!(raw_tc_field(&header).as_deref(), left, "@HD tc must be copied verbatim");
        let mut actual = records;
        let mut expected_records: Vec<_> = inputs.iter().flat_map(|p| read_raw(p).1).collect();
        actual.sort();
        expected_records.sort();
        assert_eq!(actual, expected_records);
    } else {
        assert_eq!(fs::read(&output).unwrap(), sentinel);
        fs::remove_file(&output).unwrap();
        let result = fgumi("merge")
            .args(["--order", order, "-o"])
            .arg(&output)
            .args(&inputs)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(!output.exists(), "rejected merge must not publish a new destination");
    }
}

/// Segment and alignment class of a `tc` carrier.
const CARRIER_CLASS: u16 = fgumi_raw_bam::flags::FIRST_SEGMENT
    | fgumi_raw_bam::flags::LAST_SEGMENT
    | fgumi_raw_bam::flags::SECONDARY
    | fgumi_raw_bam::flags::SUPPLEMENTARY;
const SECONDARY_R1: u16 = fgumi_raw_bam::flags::FIRST_SEGMENT | fgumi_raw_bam::flags::SECONDARY;
const SUPPLEMENTARY_R2: u16 =
    fgumi_raw_bam::flags::LAST_SEGMENT | fgumi_raw_bam::flags::SUPPLEMENTARY;

/// Every stored `tc` value, in its on-disk order, with the read name, segment and
/// alignment class that carries it, so a stamp moving to a different alignment of
/// the same template, or reordered triples, fail. A present but malformed tag panics.
fn tc_carriers(records: &[Vec<u8>]) -> Vec<(Vec<u8>, u16, [i32; 6])> {
    records
        .iter()
        .filter_map(|r| {
            let aux = fgumi_raw_bam::aux_data_slice(r);
            fgumi_raw_bam::find_tag_type(aux, SamTag::TC)?;
            let values = fgumi_raw_bam::read_tc_template_coordinate(aux)
                .expect("tc must be a 6-element B:i array");
            let flags = fgumi_raw_bam::RawRecordView::new(r).flags();
            Some((fgumi_raw_bam::read_name(r).to_vec(), flags & CARRIER_CLASS, values))
        })
        .collect()
}

fn metric_path(prefix: &Path, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}.{suffix}", prefix.display()))
}

/// T1, T2 and separate-pass metrics must use the same raw-input endpoint policy.
#[cfg(feature = "consensus")]
#[rstest]
#[case::soft(false, "1", "2")]
#[case::hard(true, "2", "1")]
fn consensus_metrics_inherit_input_policy(
    #[values("simplex", "duplex", "codec")] mode: &str,
    #[case] hard: bool,
    #[case] expected_size: &str,
    #[case] expected_count: &str,
    #[values("1", "4")] threads: &str,
    #[values(
        "template-coordinate",
        "query-grouped",
        "implicit-prefixed",
        "implicit-bare",
        "implicit-prefixed-no-tc",
        "implicit-bare-no-tc",
        "mi-subsort"
    )]
    input_order: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.sam");
    let sorted = dir.path().join("sorted.bam");
    let grouped = dir.path().join("grouped.bam");
    let mut rows = String::new();
    for (name, start, cigar) in [("A", 105, "5H10M"), ("B", 100, "10M")] {
        writeln!(rows,"{name}\t99\tchr1\t{start}\t60\t{cigar}\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\tRX:Z:AAA-TTT").unwrap();
        writeln!(rows,"{name}\t147\tchr1\t200\t60\t10M\t=\t{start}\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:{cigar}\tRX:Z:AAA-TTT").unwrap();
    }
    sam(&input, "SO:unsorted", &rows);
    let mut sort = fgumi("sort");
    sort.arg("-i").arg(&input).arg("-o").arg(&sorted);
    if hard {
        sort.arg("--include-hard-clips");
    }
    success(&mut sort);
    let strategy = if mode == "duplex" { "paired" } else { "identity" };
    let mut group = fgumi("group");
    group.arg("-i").arg(&sorted).arg("-o").arg(&grouped).args([
        "--strategy",
        strategy,
        "--edits",
        "0",
    ]);
    if hard {
        group.arg("--include-hard-clips");
    }
    success(&mut group);
    if input_order != "template-coordinate" {
        let (header, records) = read_raw(&grouped);
        let header = if matches!(input_order, "query-grouped" | "mi-subsort") {
            fgumi_sam::header_as_query_grouped(&header)
        } else {
            header
        };
        let mut header = fgumi_sam::header_with_template_coordinate_tag_policy(
            &header,
            if hard { ClippingPolicy::SoftAndHard } else { ClippingPolicy::SoftOnly },
        );
        if input_order.starts_with("implicit-") {
            let fields = header.header_mut().as_mut().unwrap().other_fields_mut();
            fields.shift_remove(b"SO");
            if input_order.starts_with("implicit-bare") {
                fields.insert(
                    (*b"SS").try_into().unwrap(),
                    if hard { "template-coordinate:hard-clips" } else { "template-coordinate" }
                        .into(),
                );
            }
            if input_order.ends_with("-no-tc") {
                fields.shift_remove(&*SamTag::TC);
            }
        }
        if input_order == "mi-subsort" {
            // A non-molecular sub-sort declares no policy; tc provenance supplies it.
            header
                .header_mut()
                .as_mut()
                .unwrap()
                .other_fields_mut()
                .insert((*b"SS").try_into().unwrap(), "unsorted:MI:coordinate".into());
        }
        assert!(fgumi_sam::is_query_grouped_unsorted(&header));
        assert!(!fgumi_sam::is_template_coordinate_sorted(&header));
        write_raw_bam(&grouped, &header, &records);
    }
    let separate = dir.path().join("separate");
    let metric_command = if mode == "simplex" { "simplex-metrics" } else { "duplex-metrics" };
    let mut metrics = fgumi(metric_command);
    metrics.arg("-i").arg(&grouped).arg("-o").arg(&separate).args(["--threads", threads]);
    if hard {
        metrics.arg("--include-hard-clips");
    }
    success(&mut metrics);
    let inline = dir.path().join("inline");
    success(
        fgumi(mode)
            .arg("-i")
            .arg(&grouped)
            .arg("-o")
            .arg(dir.path().join("consensus.bam"))
            .arg("--metrics")
            .arg(&inline)
            .args(["--min-reads", "1", "--threads", threads]),
    );
    let fused = dir.path().join("fused");
    let mut runall = fgumi("runall");
    runall
        .arg("-i")
        .arg(&sorted)
        .arg("-o")
        .arg(dir.path().join("fused.bam"))
        .args([
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "--consensus",
            mode,
            "--group::strategy",
            strategy,
            "--group::edits",
            "0",
            "--threads",
            threads,
        ])
        .arg(format!("--{mode}::min-reads"))
        .arg("1")
        .arg(format!("--{mode}::metrics"))
        .arg(&fused);
    if hard {
        runall.arg("--include-hard-clips");
    }
    success(&mut runall);
    let sizes = fs::read_to_string(metric_path(&separate, "family_sizes.txt")).unwrap();
    let counts: Vec<_> = sizes
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|row| row[1] != "0")
        .map(|row| (row[0], row[1]))
        .collect();
    assert_eq!(counts, [(expected_size, expected_count)], "{sizes}");
    let mut suffixes = vec!["family_sizes.txt", "umi_counts.txt"];
    if mode == "simplex" {
        suffixes.push("simplex_yield_metrics.txt");
    } else {
        suffixes.extend(["duplex_family_sizes.txt", "duplex_yield_metrics.txt"]);
    }
    for suffix in suffixes {
        let expected = fs::read_to_string(metric_path(&separate, suffix)).unwrap();
        assert_eq!(
            fs::read_to_string(metric_path(&inline, suffix)).unwrap(),
            expected,
            "{mode} T2 {suffix}"
        );
        assert_eq!(
            fs::read_to_string(metric_path(&fused, suffix)).unwrap(),
            expected,
            "{mode} T1 {suffix}"
        );
    }
}

/// Kept mapped tc tags retain their provenance even when the unmapped header lacks it.
#[rstest]
#[case::mapped_only(None, Some("soft-and-hard"), true)]
#[case::same(Some("soft-and-hard"), Some("soft-and-hard"), true)]
#[case::conflicting(Some("soft-only"), Some("soft-and-hard"), false)]
#[case::unmapped_only(Some("soft-and-hard"), None, false)]
#[case::unknown_mapped(None, Some("unknown"), false)]
#[case::unknown_unmapped(Some("unknown"), Some("soft-and-hard"), false)]
fn zipper_skip_tc_preserves_mapped_provenance(
    #[case] unmapped_policy: Option<&str>,
    #[case] mapped_policy: Option<&str>,
    #[case] accepted: bool,
    #[values("1", "4")] threads: &str,
) {
    let hd = |policy: Option<&str>| {
        format!("SO:queryname{}", policy.map_or(String::new(), |p| format!("\ttc:{p}")))
    };
    let dir = TempDir::new().unwrap();
    let reference = dir.path().join("ref.fa");
    fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(1000))).unwrap();
    fs::write(dir.path().join("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").unwrap();
    let unmapped_sam = dir.path().join("unmapped.sam");
    sam(
        &unmapped_sam,
        &hd(unmapped_policy),
        "A\t77\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\nA\t141\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n",
    );
    let (header, records) = read_raw(&unmapped_sam);
    let unmapped = dir.path().join("unmapped.bam");
    write_raw_bam(&unmapped, &header, &records);
    let mapped = dir.path().join("mapped.sam");
    sam(
        &mapped,
        &hd(mapped_policy),
        "A\t99\tchr1\t105\t60\t5H10M\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\nA\t355\tchr1\t700\t60\t10M\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\ttc:B:i,0,100,0,0,209,1\nA\t147\tchr1\t200\t60\t10M\t=\t105\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:5H10M\n",
    );
    let output = dir.path().join("zipped.bam");
    let result = fgumi("zipper")
        .arg("-i")
        .arg(&mapped)
        .arg("-u")
        .arg(&unmapped)
        .arg("-r")
        .arg(&reference)
        .arg("-o")
        .arg(&output)
        .args(["--skip-tc-tags", "--threads", threads])
        .output()
        .unwrap();
    assert_eq!(result.status.success(), accepted, "{}", String::from_utf8_lossy(&result.stderr));
    if !accepted {
        assert!(String::from_utf8_lossy(&result.stderr).contains("tc"));
        return;
    }
    let (header, records) = read_raw(&output);
    assert_eq!(declared_policy(&header), Some(ClippingPolicy::SoftAndHard));
    let arrays = tc_carriers(&records);
    assert_eq!(arrays, [(b"A".to_vec(), SECONDARY_R1, [0, 100, 0, 0, 209, 1])]);
    let result = fgumi("sort")
        .arg("-i")
        .arg(&output)
        .arg("-o")
        .arg(dir.path().join("resorted.bam"))
        .output()
        .unwrap();
    assert!(!result.status.success(), "soft sort must not accept retained hard tc tags");
    assert!(String::from_utf8_lossy(&result.stderr).contains("tc tag clipping policy mismatch"));
}

/// Canonical identity for commands that only assign MI and duplicate status.
fn identity(bytes: &[u8]) -> Vec<u8> {
    let mut record = fgumi_raw_bam::RawRecord::from(bytes.to_vec());
    record.set_flags(record.flags() & !fgumi_raw_bam::flags::DUPLICATE);
    fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::MI);
    record.as_ref().to_vec()
}

/// Exercise real tc production before downstream sorting and molecular operations.
#[rstest]
#[case::soft(false, [0, 97, 0, 0, 213, 1])]
#[case::hard(true, [0, 92, 0, 0, 219, 1])]
fn zipper_tc_producer_to_consumers(
    #[case] hard: bool,
    #[case] expected_tc: [i32; 6],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let reference = dir.path().join("ref.fa");
    fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(1000))).unwrap();
    fs::write(dir.path().join("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").unwrap();
    let mut unmapped_rows = String::new();
    let mut mapped_rows = String::new();
    for (name, qual) in [("A", "I"), ("B", "5")] {
        for (flag, length) in [(77, 13), (141, 14)] {
            writeln!(
                unmapped_rows,
                "{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\tRX:Z:AAA",
                "A".repeat(length),
                qual.repeat(length)
            )
            .unwrap();
        }
        for (flag, pos, cigar, mate, mc, length) in [
            (99, 100, "5H3S10M", 200, "10M4S6H", 13),
            (355, 700, "13M", 200, "10M4S6H", 13),
            (147, 200, "10M4S6H", 100, "5H3S10M", 14),
            (2195, 800, "14M", 100, "5H3S10M", 14),
        ] {
            writeln!(
                mapped_rows,
                "{name}\t{flag}\tchr1\t{pos}\t60\t{cigar}\t=\t{mate}\t0\t{}\t{}\tMC:Z:{mc}",
                "A".repeat(length),
                qual.repeat(length)
            )
            .unwrap();
        }
    }
    let source = dir.path().join("unmapped.sam");
    sam(&source, "SO:queryname", &unmapped_rows);
    let (header, records) = read_raw(&source);
    let unmapped = dir.path().join("unmapped.bam");
    write_raw_bam(&unmapped, &header, &records);
    let mapped = dir.path().join("mapped.sam");
    sam(&mapped, "SO:queryname", &mapped_rows);
    let zipped = dir.path().join("zipped.bam");
    let mut zipper = fgumi("zipper");
    zipper
        .arg("-i")
        .arg(&mapped)
        .arg("-u")
        .arg(&unmapped)
        .arg("-r")
        .arg(&reference)
        .arg("-o")
        .arg(&zipped)
        .args(["--threads", threads]);
    if hard {
        zipper.arg("--include-hard-clips");
    }
    success(&mut zipper);
    let (header, original) = read_raw(&zipped);
    assert_eq!(
        declared_policy(&header),
        Some(if hard { ClippingPolicy::SoftAndHard } else { ClippingPolicy::SoftOnly })
    );
    let arrays = tc_carriers(&original);
    let expected: Vec<_> = [b"A", b"B"]
        .into_iter()
        .flat_map(|name| {
            [
                (name.to_vec(), SUPPLEMENTARY_R2, expected_tc),
                (name.to_vec(), SECONDARY_R1, expected_tc),
            ]
        })
        .collect();
    assert_eq!(arrays, expected);
    let sorted = dir.path().join("sorted.bam");
    let mut sort = fgumi("sort");
    sort.arg("-i").arg(&zipped).arg("-o").arg(&sorted).args(["--threads", threads]);
    if hard {
        sort.arg("--include-hard-clips");
    }
    success(&mut sort);
    for consumer in ["group", "dedup"] {
        let output = dir.path().join(format!("{consumer}.bam"));
        let mut command = fgumi(consumer);
        command.arg("-i").arg(&sorted).arg("-o").arg(&output).args([
            "--threads",
            threads,
            "--verify",
            "--no-umi",
        ]);
        if consumer == "group" {
            command.args(["--strategy", "identity"]);
        }
        if hard {
            command.arg("--include-hard-clips");
        }
        success(&mut command);
        let mut expected: Vec<_> = original
            .iter()
            .filter(|r| {
                consumer == "dedup"
                    || fgumi_raw_bam::RawRecordView::new(r).flags()
                        & (fgumi_raw_bam::flags::SECONDARY | fgumi_raw_bam::flags::SUPPLEMENTARY)
                        == 0
            })
            .map(|r| identity(r))
            .collect();
        let actual = read_raw(&output).1;
        let mut identities: Vec<_> = actual.iter().map(|r| identity(r)).collect();
        identities.sort();
        expected.sort();
        assert_eq!(identities, expected, "{consumer} preserves original retained records");
        if consumer == "dedup" {
            let duplicate_names: Vec<_> = actual
                .iter()
                .filter(|r| {
                    fgumi_raw_bam::RawRecordView::new(r).flags() & fgumi_raw_bam::flags::DUPLICATE
                        != 0
                })
                .map(|r| fgumi_raw_bam::read_name(r))
                .collect();
            assert_eq!(duplicate_names, vec![b"B".as_slice(); 4]);
        } else {
            // A and B share both molecular endpoints under either policy, so every
            // retained primary belongs to one molecule.
            let molecules: Vec<_> = actual
                .iter()
                .map(|r| {
                    fgumi_raw_bam::find_string_tag_in_record(r, SamTag::MI)
                        .expect("grouped record carries MI")
                        .to_vec()
                })
                .collect();
            assert_eq!(molecules.len(), 4);
            assert!(molecules.iter().all(|mi| *mi == molecules[0]), "{molecules:?}");
        }
    }
}

/// The realign CLI must refresh tc with the requested policy after promoting XA.
#[rstest]
#[case::soft(false, [0, 101, 0, 0, 209, 1])]
#[case::hard(true, [0, 96, 0, 0, 214, 1])]
fn realign_tc_producer_after_primary_selection(
    #[case] hard: bool,
    #[case] expected_tc: [i32; 6],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = crate::test_realign_command::write_consensus(dir.path(), 1, |_| {
        (Some("chr1:90-120:+"), None)
    });
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let output = dir.path().join("realigned.bam");
    let aligner = r#"awk 'BEGIN { OFS="\t"; print "@HD","VN:1.6"; print "@SQ","SN:chr1","LN:10000" }
NR % 4 == 1 { name=substr($1,2) } NR % 4 == 2 { seq=$0 }
NR % 4 == 0 { n++; if (n % 2) print name,97,"chr1",501,0,"5H10M","=",200,0,seq,$0,"XA:Z:chr1,+101,5H10M,0;"; else { print name,145,"chr1",200,60,"10M5H","=",501,0,seq,$0; print name,2193,"chr1",700,60,"10M","=",501,0,seq,$0 } }' # {ref}"#;
    let mut realign = fgumi("realign");
    realign.arg("-i").arg(&input).arg("-o").arg(&output).arg("-r").arg(&reference).args([
        "--aligner::command",
        aligner,
        "--threads",
        threads,
    ]);
    if hard {
        realign.arg("--include-hard-clips");
    }
    success(&mut realign);
    let (header, records) = read_raw(&output);
    assert_eq!(
        declared_policy(&header),
        Some(if hard { ClippingPolicy::SoftAndHard } else { ClippingPolicy::SoftOnly })
    );
    assert_eq!(records.len(), 3);
    let primary_r1 = records
        .iter()
        .find(|r| {
            fgumi_raw_bam::RawRecordView::new(r).flags()
                & (fgumi_raw_bam::flags::FIRST_SEGMENT
                    | fgumi_raw_bam::flags::SECONDARY
                    | fgumi_raw_bam::flags::SUPPLEMENTARY)
                == fgumi_raw_bam::flags::FIRST_SEGMENT
        })
        .unwrap();
    assert_eq!(fgumi_raw_bam::RawRecordView::new(primary_r1).pos(), 100, "XA primary was promoted");
    let arrays = tc_carriers(&records);
    let name = fgumi_raw_bam::read_name(&records[0]).to_vec();
    assert_eq!(
        arrays,
        [(name, SUPPLEMENTARY_R2, expected_tc)],
        "literal refreshed tc on R2's supplementary record"
    );
}

/// A subprocess aligner's retained stamps also carry provenance through its runtime header.
#[rstest]
fn align_skip_tc_preserves_runtime_provenance(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().unwrap();
    let input = crate::test_realign_command::write_consensus(dir.path(), 1, |_| (None, None));
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let output = dir.path().join("aligned.bam");
    let aligner = r#"awk 'BEGIN { OFS="\t"; print "@HD","VN:1.6","SO:queryname","tc:soft-and-hard"; print "@SQ","SN:chr1","LN:10000" }
NR % 4 == 1 { name=substr($1,2) } NR % 4 == 2 { seq=$0 }
NR % 4 == 0 { n++; if (n % 2) { print name,97,"chr1",105,60,"5H10M","=",200,0,seq,$0; print name,353,"chr1",700,60,"10M","=",200,0,seq,$0,"tc:B:i,0,100,0,0,209,1" } else print name,145,"chr1",200,60,"10M","=",105,0,seq,$0 }' # {ref}"#;
    let mut command = fgumi("runall");
    command.arg("-i").arg(&input).arg("-o").arg(&output).arg("--ref").arg(&reference).args([
        "--start-from",
        "align",
        "--stop-after",
        "zipper",
        "--zipper::skip-tc-tags",
        "--aligner::command",
        aligner,
        "--threads",
        threads,
    ]);
    success(&mut command);
    let (header, records) = read_raw(&output);
    assert_eq!(declared_policy(&header), Some(ClippingPolicy::SoftAndHard));
    let arrays = tc_carriers(&records);
    let name = fgumi_raw_bam::read_name(&records[0]).to_vec();
    assert_eq!(arrays, [(name, SECONDARY_R1, [0, 100, 0, 0, 209, 1])]);
    let result = fgumi("sort")
        .arg("-i")
        .arg(&output)
        .arg("-o")
        .arg(dir.path().join("resorted.bam"))
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("tc tag clipping policy mismatch"));
    // In the fused chain the aligner header arrives only at runtime; its policy must
    // also be checked before the intermediate sort can certify soft-only output.
    let result = fgumi("runall")
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(dir.path().join("fused.bam"))
        .arg("--ref")
        .arg(&reference)
        .args([
            "--start-from",
            "align",
            "--stop-after",
            "dedup",
            "--dedup::no-umi",
            "--zipper::skip-tc-tags",
            "--aligner::command",
            aligner,
            "--threads",
            threads,
        ])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("tc tag clipping policy mismatch"));
}

/// Input policy validation must run even when consensus or another aligner replaces the sink header.
#[cfg(feature = "consensus")]
#[rstest]
#[case::soft_match(false, false, true)]
#[case::hard_match(true, true, true)]
#[case::hard_stamps_soft_request(true, false, false)]
#[case::soft_stamps_hard_request(false, true, false)]
fn runtime_sort_policy_survives_consensus_header_replacement(
    #[case] stamped_hard: bool,
    #[case] requested_hard: bool,
    #[case] accepted: bool,
    #[values("simplex", "duplex", "codec")] mode: &str,
    #[values(false, true)] later_realign: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input_sam = dir.path().join("unmapped.sam");
    fs::write(&input_sam, "@HD\tVN:1.6\tSO:queryname\nA\t77\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIII\tRX:Z:AAA-TTT\nA\t141\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIII\tRX:Z:AAA-TTT\n").unwrap();
    let (header, records) = read_raw(&input_sam);
    let input = dir.path().join("unmapped.bam");
    write_raw_bam(&input, &header, &records);
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let output = dir.path().join("output.bam");
    let aligner = r#"awk 'BEGIN { OFS="\t"; print "@HD","VN:1.6","SO:queryname","tc:TC_POLICY"; print "@SQ","SN:chr1","LN:10000" }
NR % 4 == 1 { name=substr($1,2) } NR % 4 == 2 { seq=$0 }
NR % 4 == 0 { n++; if (n % 2) { r1=seq; q1=$0; nm=name } else { s=(length(r1)>10 ? substr(r1,6) : r1); q=(length(q1)>10 ? substr(q1,6) : q1); print nm,97,"chr1",105,60,"5H" length(s) "M","=",200,0,s,q; print nm,353,"chr1",700,60,length(r1) "M","=",200,0,r1,q1,"tc:B:i,0,TC_R1,0,0," 199+length(seq) ",1"; print name,145,"chr1",200,60,length(seq) "M","=",105,0,seq,$0 } }' # {ref}"#
        .replace("TC_POLICY", if stamped_hard { "soft-and-hard" } else { "soft-only" })
        .replace("TC_R1", if stamped_hard { "100" } else { "105" });
    let mut command = fgumi("runall");
    command
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .arg("--ref")
        .arg(&reference)
        .args([
            "--start-from",
            "align",
            "--stop-after",
            "consensus",
            "--consensus",
            mode,
            "--zipper::skip-tc-tags",
            "--group::strategy",
            if mode == "duplex" { "paired" } else { "identity" },
            "--group::edits",
            "0",
            "--aligner::command",
            &aligner,
            "--threads",
            threads,
        ])
        .arg(format!("--{mode}::min-reads"))
        .arg("1");
    if requested_hard {
        command.arg("--include-hard-clips");
    }
    if later_realign {
        command.arg("--realign");
    }
    let result = command.output().unwrap();
    let error = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.success(), accepted, "{error}");
    if accepted {
        let (header, _) = read_raw(&output);
        assert!(
            !fgumi_sam::is_template_coordinate_sorted(&header),
            "the old raw-read sort rewrite must not stamp the new output header"
        );
        if later_realign {
            assert!(fgumi_sam::is_sorted(&header, b"coordinate"));
        } else {
            assert!(header.reference_sequences().is_empty());
        }
    } else {
        assert!(error.contains("tc tag clipping policy mismatch"), "{error}");
    }
}

/// Unversioned unmapped tc is not alignment metadata and must never overwrite mapped tc.
#[rstest]
#[case::soft(false, 105, 100)]
#[case::hard(true, 100, 105)]
fn unmapped_tc_cannot_replace_alignment_coordinates(
    #[case] hard: bool,
    #[case] endpoint: i32,
    #[case] stale_endpoint: i32,
    #[values("1", "4")] threads: &str,
    #[values(false, true)] runtime_align: bool,
    #[values(false, true)] regenerate: bool,
) {
    let dir = TempDir::new().unwrap();
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let mut rows = String::new();
    for name in ["A", "B"] {
        for (flag, length) in [(77, if name == "A" { 15 } else { 10 }), (141, 10)] {
            let stale = if name == "A" && flag == 77 {
                format!("\ttc:B:i,0,{stale_endpoint},0,0,209,1")
            } else {
                String::new()
            };
            writeln!(
                rows,
                "{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\tRX:Z:AAA{stale}",
                "A".repeat(length),
                "I".repeat(length)
            )
            .unwrap();
        }
    }
    let source = dir.path().join("unmapped.sam");
    fs::write(&source, format!("@HD\tVN:1.6\tSO:queryname\n{rows}")).unwrap();
    let (header, records) = read_raw(&source);
    let unmapped = dir.path().join("unmapped.bam");
    write_raw_bam(&unmapped, &header, &records);
    let policy = if hard { "soft-and-hard" } else { "soft-only" };
    let mut rows = String::new();
    for (name, start, cigar) in [("A", 105, "5H10M"), ("B", 102, "10M")] {
        writeln!(
            rows,
            "{name}\t97\tchr1\t{start}\t60\t{cigar}\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M"
        )
        .unwrap();
        if name == "A" {
            writeln!(rows, "A\t353\tchr1\t700\t60\t15M\t=\t200\t0\tAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIII\tMC:Z:10M\ttc:B:i,0,{endpoint},0,0,209,1").unwrap();
        }
        writeln!(
            rows,
            "{name}\t145\tchr1\t200\t60\t10M\t=\t{start}\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:{cigar}"
        )
        .unwrap();
    }
    let mapped = dir.path().join("mapped.sam");
    fs::write(
        &mapped,
        format!("@HD\tVN:1.6\tSO:queryname\ttc:{policy}\n@SQ\tSN:chr1\tLN:10000\n{rows}"),
    )
    .unwrap();
    let aligner = r#"awk 'BEGIN { OFS="\t"; print "@HD","VN:1.6","SO:queryname","tc:TC_POLICY"; print "@SQ","SN:chr1","LN:10000" }
NR % 4 == 1 { name=substr($1,2) } NR % 4 == 2 { seq=$0 }
NR % 4 == 0 { n++; if (n % 2) { if (name=="A") { print name,97,"chr1",105,60,"5H10M","=",200,0,substr(seq,6),substr($0,6); print name,353,"chr1",700,60,"15M","=",200,0,seq,$0,"tc:B:i,0,TC_ENDPOINT,0,0,209,1" } else print name,97,"chr1",102,60,"10M","=",200,0,seq,$0 } else print name,145,"chr1",200,60,"10M","=",(name=="A" ? 105 : 102),0,seq,$0 }' # {ref}"#
        .replace("TC_POLICY", policy).replace("TC_ENDPOINT", &endpoint.to_string());
    let zipped = dir.path().join("zipped.bam");
    let mut command = if runtime_align { fgumi("runall") } else { fgumi("zipper") };
    if runtime_align {
        command
            .arg("-i")
            .arg(&unmapped)
            .args([
                "--start-from",
                "align",
                "--stop-after",
                "zipper",
                "--aligner::command",
                &aligner,
            ])
            .arg("--ref")
            .arg(&reference);
    } else {
        command.arg("-i").arg(&mapped).arg("-u").arg(&unmapped).arg("-r").arg(&reference);
    }
    if !regenerate {
        command.arg(if runtime_align { "--zipper::skip-tc-tags" } else { "--skip-tc-tags" });
    }
    if hard {
        command.arg("--include-hard-clips");
    }
    success(command.arg("-o").arg(&zipped).args(["--threads", threads]));
    let (header, original) = read_raw(&zipped);
    assert_eq!(
        declared_policy(&header),
        Some(if hard { ClippingPolicy::SoftAndHard } else { ClippingPolicy::SoftOnly })
    );
    let sorted = dir.path().join("sorted.bam");
    let mut sort = fgumi("sort");
    sort.arg("-i").arg(&zipped).arg("-o").arg(&sorted).args(["--threads", threads]);
    if hard {
        sort.arg("--include-hard-clips");
    }
    success(&mut sort);
    let output = dir.path().join("dedup.bam");
    let mut dedup = fgumi("dedup");
    dedup.arg("-i").arg(&sorted).arg("-o").arg(&output).args([
        "--no-umi",
        "--verify",
        "--threads",
        threads,
    ]);
    if hard {
        dedup.arg("--include-hard-clips");
    }
    success(&mut dedup);
    let actual = read_raw(&output).1;
    assert_eq!(actual.len(), 5, "intervening template must not separate and drop A's secondary");
    let mut expected: Vec<_> = original.iter().map(|r| identity(r)).collect();
    let mut retained: Vec<_> = actual.iter().map(|r| identity(r)).collect();
    expected.sort();
    retained.sort();
    assert_eq!(retained, expected);
    let arrays = tc_carriers(&original);
    assert_eq!(
        arrays,
        [(b"A".to_vec(), SECONDARY_R1, [0, endpoint, 0, 0, 209, 1])],
        "only mapped alignment-derived tc may survive metadata copying"
    );
}

/// Inline metrics reject invalid policies without relaxing consensus input-order guards.
#[cfg(feature = "consensus")]
#[rstest]
#[case::soft_sort_hard_tags(
    "SO:unsorted\tGO:query\tSS:unsorted:template-coordinate\ttc:soft-and-hard",
    "clipping policy"
)]
#[case::hard_sort_soft_tags(
    "SO:unsorted\tGO:query\tSS:unsorted:template-coordinate:hard-clips\ttc:soft-only",
    "clipping policy"
)]
#[case::unknown_tags("SO:unsorted\tGO:query\ttc:unknown", "clipping policy")]
#[case::implicit_soft_sort_hard_tags(
    "GO:query\tSS:unsorted:template-coordinate\ttc:soft-and-hard",
    "clipping policy mismatch"
)]
#[case::implicit_hard_sort_soft_tags(
    "GO:query\tSS:unsorted:template-coordinate:hard-clips\ttc:soft-only",
    "clipping policy mismatch"
)]
#[case::implicit_bare_soft_sort_hard_tags(
    "GO:query\tSS:template-coordinate\ttc:soft-and-hard",
    "clipping policy mismatch"
)]
#[case::implicit_bare_hard_sort_soft_tags(
    "GO:query\tSS:template-coordinate:hard-clips\ttc:soft-only",
    "clipping policy mismatch"
)]
#[case::implicit_unknown_tags(
    "GO:query\tSS:unsorted:template-coordinate\ttc:unknown",
    "clipping policy"
)]
#[case::implicit_bare_unknown_tags(
    "GO:query\tSS:template-coordinate:hard-clips\ttc:unknown",
    "clipping policy"
)]
#[case::implicit_unknown_sort(
    "GO:query\tSS:unsorted:template-coordinate:unknown\ttc:soft-only",
    "clipping policy"
)]
#[case::incompatible_coordinate_order(
    "SO:coordinate\tGO:query\tSS:unsorted:template-coordinate\ttc:soft-only",
    "is not sorted correctly for consensus calling"
)]
#[case::incompatible_queryname_order(
    "SO:queryname\tGO:query\tSS:template-coordinate:hard-clips\ttc:soft-and-hard",
    "is not sorted correctly for consensus calling"
)]
#[case::missing_query_grouping(
    "SS:unsorted:template-coordinate\ttc:soft-only",
    "is not sorted correctly for consensus calling"
)]
fn inline_metrics_reject_conflicting_policy(
    #[case] hd: &str,
    #[case] expected_error: &str,
    #[values("simplex", "duplex", "codec")] mode: &str,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("grouped.sam");
    sam(
        &input,
        hd,
        "A\t99\tchr1\t100\t60\t10M\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\tRX:Z:AAA-TTT\tMI:Z:0/A\nA\t147\tchr1\t200\t60\t10M\t=\t100\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\tRX:Z:AAA-TTT\tMI:Z:0/A\n",
    );
    let result = fgumi(mode)
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(dir.path().join("consensus.bam"))
        .arg("--metrics")
        .arg(dir.path().join("metrics"))
        .args(["--min-reads", "1", "--threads", threads])
        .output()
        .unwrap();
    assert!(!result.status.success(), "invalid molecular-policy header must fail");
    assert!(
        String::from_utf8_lossy(&result.stderr).contains(expected_error),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

/// Content comparison verifies template-coordinate order only under one clipping policy.
#[cfg(feature = "compare")]
#[rstest]
#[case::matching_soft(
    "SS:unsorted:template-coordinate\ttc:soft-only",
    "SS:unsorted:template-coordinate",
    None
)]
#[case::matching_hard(
    "SS:unsorted:template-coordinate:hard-clips\ttc:soft-and-hard",
    "SS:unsorted:template-coordinate:hard-clips",
    None
)]
#[case::sort_and_tags_disagree(
    "SS:unsorted:template-coordinate\ttc:soft-and-hard",
    "SS:unsorted:template-coordinate",
    Some("tc tag clipping policy mismatch")
)]
#[case::inputs_disagree(
    "SS:unsorted:template-coordinate",
    "SS:unsorted:template-coordinate:hard-clips",
    Some("Template-coordinate clipping policy mismatch")
)]
fn content_compare_rejects_conflicting_template_policy(
    #[case] left: &str,
    #[case] right: &str,
    #[case] expected_error: Option<&str>,
) {
    let dir = TempDir::new().unwrap();
    let records = "A\t99\tchr1\t100\t60\t10M\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\nA\t147\tchr1\t200\t60\t10M\t=\t100\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\n";
    let bam = |name: &str, ss: &str| {
        let sam_path = dir.path().join(format!("{name}.sam"));
        sam(&sam_path, &format!("SO:unsorted\tGO:query\t{ss}"), records);
        let (header, raw) = read_raw(&sam_path);
        let bam_path = dir.path().join(format!("{name}.bam"));
        write_raw_bam(&bam_path, &header, &raw);
        bam_path
    };
    let (left, right) = (bam("left", left), bam("right", right));
    let result = fgumi("compare")
        .args(["bams", "--mode", "content"])
        .arg(&left)
        .arg(&right)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    match expected_error {
        None => assert!(result.status.success(), "{stderr}"),
        Some(expected) => {
            assert!(!result.status.success(), "conflicting policies must be rejected");
            assert!(stderr.contains(expected), "{stderr}");
        }
    }
}

/// `runall --start-from consensus` metrics use `--include-hard-clips` for undeclared
/// input and reject it when the input declares soft-only coordinates.
#[cfg(feature = "consensus")]
#[rstest]
#[case::undeclared_soft(None, false, Some(("1", "2")))]
#[case::undeclared_hard(None, true, Some(("2", "1")))]
#[case::declared_hard_inherited(Some(ClippingPolicy::SoftAndHard), false, Some(("2", "1")))]
#[case::declared_soft_conflicts(Some(ClippingPolicy::SoftOnly), true, None)]
fn runall_consensus_metrics_follow_requested_policy(
    #[values("simplex", "duplex")] mode: &str,
    #[case] declared: Option<ClippingPolicy>,
    #[case] hard: bool,
    #[case] expected: Option<(&str, &str)>,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.sam");
    let sorted = dir.path().join("sorted.bam");
    let grouped = dir.path().join("grouped.bam");
    let mut rows = String::new();
    for (name, start, cigar) in [("A", 105, "5H10M"), ("B", 100, "10M")] {
        writeln!(rows,"{name}\t99\tchr1\t{start}\t60\t{cigar}\t=\t200\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:10M\tRX:Z:AAA-TTT").unwrap();
        writeln!(rows,"{name}\t147\tchr1\t200\t60\t10M\t=\t{start}\t0\tAAAAAAAAAA\tIIIIIIIIII\tMC:Z:{cigar}\tRX:Z:AAA-TTT").unwrap();
    }
    sam(&input, "SO:unsorted", &rows);
    success(fgumi("sort").arg("-i").arg(&input).arg("-o").arg(&sorted));
    let strategy = if mode == "duplex" { "paired" } else { "identity" };
    // Group soft-only so every template is its own family; the metrics policy then
    // decides whether A and B share coordinates.
    success(fgumi("group").arg("-i").arg(&sorted).arg("-o").arg(&grouped).args([
        "--strategy",
        strategy,
        "--edits",
        "0",
    ]));
    let (header, records) = read_raw(&grouped);
    let mut header = fgumi_sam::header_as_query_grouped(&header);
    let fields = header.header_mut().as_mut().unwrap().other_fields_mut();
    fields.shift_remove(b"SS");
    fields.shift_remove(&*SamTag::TC);
    let header = match declared {
        Some(policy) => fgumi_sam::header_with_template_coordinate_tag_policy(&header, policy),
        None => header,
    };
    write_raw_bam(&grouped, &header, &records);
    let prefix = dir.path().join("metrics");
    let mut runall = fgumi("runall");
    runall
        .arg("-i")
        .arg(&grouped)
        .arg("-o")
        .arg(dir.path().join("consensus.bam"))
        .args(["--start-from", "consensus", "--stop-after", "consensus", "--consensus", mode])
        .arg(format!("--{mode}::min-reads"))
        .arg("1")
        .arg(format!("--{mode}::metrics"))
        .arg(&prefix);
    if hard {
        runall.arg("--include-hard-clips");
    }
    let result = runall.output().unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    let Some(expected) = expected else {
        assert!(!result.status.success(), "a conflicting request must be rejected");
        assert!(stderr.contains("input declares SoftOnly, requested SoftAndHard"), "{stderr}");
        return;
    };
    assert!(result.status.success(), "{stderr}");
    let sizes = fs::read_to_string(metric_path(&prefix, "family_sizes.txt")).unwrap();
    let counts: Vec<_> = sizes
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|row| row[1] != "0")
        .map(|row| (row[0], row[1]))
        .collect();
    assert_eq!(counts, [expected], "{sizes}");
}

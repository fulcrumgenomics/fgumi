<h1><span style="color:#26a8e0">fg</span><span style="color:#38b44a">umi</span></h1>

High-performance tools for UMI-tagged sequencing data: extraction, grouping, and consensus calling.

![fgumi Pipeline](images/fgumi_subway.png)

The diagram shows the workflow from FASTQ files to filtered consensus reads:
- **Red**: Simplex (single-strand) consensus
- **Blue**: Duplex (double-strand) consensus
- **Green**: CODEC consensus
- **Orange**: Optional UMI correction for fixed UMI sets

## Where to Use fgumi

### Command Line

Install and run fgumi directly on your data. See the [Getting Started](guide/getting-started.md) guide.

### Nextflow Pipeline

Use [fastquorum](https://github.com/fulcrumgenomics/fastquorum) for an end-to-end Nextflow workflow from FASTQ to consensus reads using fgumi.

### Latch.bio

Run fgumi in the cloud with a point-and-click interface via [Latch.bio](https://latch.bio) — no installation required.

## Installation

### Cargo

```bash
cargo install fgumi
```

This builds `fgumi` without the in-process aligner, so it needs no C++ toolchain and no AVX2. To include the aligner, enable the `aligner-bwa-mem3` feature. It needs a C++17 compiler and the zlib headers, and on x86_64 the resulting binary needs a CPU with AVX2:

```bash
cargo install fgumi --features aligner-bwa-mem3
```

Building the reference index still needs the `bwa-mem3` command-line tool (`bwa-mem3 index ref.fa`).

### Bioconda

```bash
conda install -c bioconda fgumi
```

### From Source

```bash
git clone https://github.com/fulcrumgenomics/fgumi
cd fgumi
cargo build --release
```

### CRAM Support

CRAM input and output are opt-in through the `cram` feature, which compiles a vendored htslib and so needs a C toolchain:

```bash
cargo install fgumi --features cram
```

With it, CRAM input is detected by content, and alignment outputs named `*.cram` are written as CRAM (`--write-index` writes a `.crai`). Give the reference as `fgumi --reference <fa>` before the subcommand or as the subcommand's own `--ref`/`-r` (the two must agree), or set `FGUMI_REFERENCE`. Without any of these, CRAM input falls back to htslib's `REF_PATH`/`REF_CACHE`/`@SQ UR:` lookup, and CRAM output uses htslib's lookup if `REF_PATH` or `REF_CACHE` is set and is otherwise written reference-free. CRAM input older than version 2.1 is refused: it has no EOF container, so a truncated file could not be told from a complete one. A build without the feature rejects any output named `*.cram`.

As with samtools, a CRAM round trip is not lossless at the record level: reading regenerates `MD`/`NM` on mapped records (so a record read from CRAM can carry tags the source BAM lacked), unmapped records keep no MAPQ or CIGAR, aux tag order is not preserved (`RG`/`MD`/`NM` move to the end), and a reference-based CRAM's header gains `M5`/`UR` on its `@SQ` lines. CRAM output bytes also differ from run to run, so compare decoded records rather than checksums.

## Available Commands

| Command | Description |
|---------|-------------|
| `extract` | Extract UMIs from FASTQ files |
| `correct` | Correct UMIs based on sequence similarity |
| `fastq` | Convert BAM to FASTQ (interleaved or paired split), optionally embedding the UMI in the read name |
| `zipper` | Merge alignments back onto the unmapped BAM, restoring its tags |
| `sort` | Sort BAM by coordinate/queryname/template |
| `group` | Group reads by UMI |
| `dedup` | Mark/remove UMI-aware duplicates |
| `simplex` | Call single-strand consensus reads |
| `duplex` | Call duplex consensus reads |
| `codec` | Call CODEC consensus |
| `filter` | Filter consensus reads |
| `realign` | Re-align consensus reads, preferring each molecule's raw-read window (see [Best Practices](guide/best-practices.md#step-2a2-re-alignment)) |
| `runall` | Fuse two or more pipeline stages into a single streaming pass (see [Running Pipelines](guide/running-pipelines.md)) |
| `clip` | Clip overlapping read pairs |
| `duplex-metrics` | Collect duplex metrics |
| `review` | Review consensus variants |
| `downsample` | Downsample BAM by UMI family |
| `retag` | Rewrite SAM tags (copy/move/delete/pair) |
| `simplex-metrics` | Collect simplex metrics |
| `merge` | Merge sorted BAM files |

See the [Tool Reference](tools/index.md) for detailed documentation of each command.

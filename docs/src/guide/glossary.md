# Glossary

Definitions of the terms and tags used throughout this guide.

## Concepts

**UMI (Unique Molecular Identifier).** A short, often random, sequence attached to each original molecule before amplification. Reads that share a UMI and a mapping position are presumed to come from the same source molecule, which lets fgumi collapse PCR and sequencing duplicates into a consensus.

**Template.** The pair of reads (R1 and R2) sequenced from one molecule. fgumi groups and sorts by template, not by individual reads.

**Read structure.** A compact description of where UMI, template, sample-barcode, cell-barcode, and skip bases sit within each sequencing read, e.g. `8M+T` = an 8 bp UMI followed by all remaining template bases. See [Read Structures](read-structures.md).

**Family / family size.** A *family* is the set of reads grouped to one source molecule; *family size* is how many templates it contains (on paired-end data a read pair counts as one template), matching the `family_sizes.txt` histogram. The distribution of family sizes is a key QC signal — see [Working with Metrics](working-with-metrics.md).

**Simplex (single-strand) consensus.** A consensus built from reads of a single strand of the source molecule. Produced by `fgumi simplex`. See [Consensus Calling](consensus-calling.md).

**Duplex (double-strand) consensus.** A consensus that combines evidence from *both* strands of the source molecule, which suppresses errors that occur on only one strand. Produced by `fgumi duplex`. See [Duplex Consensus Calling](duplex-consensus-calling.md).

**CODEC.** A library protocol (Bae et al. 2023) in which a single read pair sequences both strands of the duplex molecule, so even one read pair can yield a duplex consensus. Produced by `fgumi codec`.

**Template-coordinate order.** A sort order that keeps all reads of a template together and orders templates by the outer 5′ coordinates of the pair. It is the required input order for `fgumi group`, `fgumi dedup`, and `fgumi downsample`, and is produced by `fgumi sort --order template-coordinate`. (Use `fgumi sort`, not `samtools sort`, ahead of these commands — see [Troubleshooting](troubleshooting.md).)

**Half-mapped template.** A paired template with exactly one mapped primary read. By default `fgumi group` matches them to the full-pair molecule they copy, and `fgumi dedup` marks them as duplicates of the full pair they copy; with `--no-half-mapped-join`, both handle them apart from full pairs. See [Half-Mapped Templates](umi-grouping.md#half-mapped-templates).

**Cross-contig molecule.** A molecule whose read pairs map to two different contigs. By default `fgumi group` joins half-mapped templates to it at either end and writes it, with them, on its far contig, marked by the "carried" form of `tc`, unless no template joins it at its lower end and `fgumi sort` found none at its far end, when it stays on its lower contig; `fgumi sort`, `fgumi merge` and `--verify` keep it there, while `samtools sort` and fgbio place it back at its lower end. See [Matching rule](umi-grouping.md#matching-rule).

**Phred quality.** A base-quality score `Q = -10·log₁₀(P_error)`; higher is better (Q30 ≈ 1 error in 1000).

**Pre-UMI / post-UMI error rate.** The consensus model splits sequencing error into errors that occur *before* the UMI is integrated into the molecule (`--error-rate-pre-umi`) and *after* (`--error-rate-post-umi`). See [Consensus Calling](consensus-calling.md).

**CpG.** A C followed by a G. Each CpG site has one cytosine on each strand, methylated independently. See [Methylation Concepts](methylation-concepts.md).

**Informative position.** A position where a read can show methylation. For simplex, reference C for Read 1 (C→T) and reference G for Read 2 (G→A), in read orientation, for a directional library; for duplex, the molecule's confirmed C or G.

**Hemimethylation.** A CpG methylated on one strand only.

**Reference-anchored / molecule-based.** Simplex methylation calls find cytosines from the reference; two-strand duplex calls find them from the molecule's own two strands.

## Strand labels

**`/A` and `/B`.** Suffixes on the `MI` tag that `fgumi group --strategy paired` assigns to the two single-strand sub-families of one duplex molecule (e.g. `1/A` and `1/B`). The `/A` sub-family is the read pair whose read 1 5′ end comes at or before read 2's, ignoring soft-clipping and reference strand. See [Tracking Reads](tracking-reads.md).

**AB / BA strand.** The two strand orientations combined into a duplex consensus. Per-strand thresholds in `fgumi duplex` and `fgumi filter` take up to three values, `[duplex, AB, BA]`.

## BAM tags

| Tag | Set by | Meaning |
|-----|--------|---------|
| `RX` | `extract` | Raw UMI bases (input to `group`/`correct`). |
| `QX` | `extract` | UMI base qualities (optional). |
| `OX` | `correct` | Original UMI, before correction. |
| `MI` | `group` | Molecule ID assigning each read to a UMI family; carries `/A`·`/B` suffixes under the `paired` strategy. |
| `rw` | `group --realign-window` | The molecule's raw-read window for one segment (R1/R2), `<contig>:<start>-<end>:<strand>` (1-based, inclusive, extended over soft clips but not hard clips). Consensus callers copy it onto the consensus reads and `filter` keeps it; `realign` uses it to prefer the alignment inside the window and removes it. See [Best Practices](best-practices.md#step-2a2-re-alignment). |
| `CB` | upstream | Cell barcode for single-cell data; reads are partitioned by `CB` before grouping, sorting, and deduplication. Not corrected by fgumi. |
| `tc` | `zipper`, `group` | Template-coordinate sort key added to secondary/supplementary reads so they sort and deduplicate correctly. By default `zipper` also stamps it on every record of a half-mapped template, in the "first" form, which sorts the template first on its mapped read's contig, and on every record of a cross-contig pair, in the "cross-first" form, which keeps the pair's two real ends and marks the far end's strand value (mask 4, bit 2) so the pair sorts right after the half-mapped templates of its lower contig; `sort` adds mask 16 to that value when the file holds no stamped half-mapped template at the far end (a value without it says nothing either way), and `merge` clears it; `zipper --no-half-mapped-join` stamps neither form. `group` (unless `--no-half-mapped-join`) rewrites it to the joined molecule's coordinate (in a "joined" form, 2 added to its last value) or, for a template that joins nothing, to the one-primary form that places it at the contig end; on every record of a molecule whose reads map to two contigs and that a half-mapped template may join, and of the templates joined to it, it writes the "carried" form (8 added to the last value), which sorts the molecule on its far contig, after that contig's pairs. `samtools sort` ignores it. (Releases before 0.2.0 wrote this under the name `pa`, since renamed to avoid a clash with bwa-mem's `pa:f` score tag.) |

With `--methylation-mode`, consensus callers also add methylation tags: `cu`/`ct` (reads showing the unconverted / converted base at each informative position), the per-strand `au`/`at`/`bu`/`bt` on duplex, and on duplex the SAM-spec `MM`/`ML`/`MN` plus per-strand `am`/`bm`. A duplex record with `bD` = 0 was built from one strand only. See [Methylation Pipeline Guide](methylation.md#output-tags).

Consensus callers add a family of per-read and per-base tags (`cD`, `cM`, `cE`, `cd`, `ce`, and the `a*`/`b*` single-strand variants for duplex). See [Tracking Reads](tracking-reads.md) for the full scheme.

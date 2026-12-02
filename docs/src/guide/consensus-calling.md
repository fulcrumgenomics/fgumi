# Calling Consensus Reads

## Overview

Reads with the same molecular identifier (MI tag) are examined base-by-base to determine the most likely base in the original source molecule. The consensus calling model has three steps:

1. Adjusting input base qualities
2. Computing the maximum posterior probability base
3. Adjusting the output consensus base quality

## Glossary

| Symbol | Description |
|--------|-------------|
| Q | Phred-scaled base quality for a single base (measures sequencing error) |
| S_Q | Value subtracted from input base qualities (prior to capping) |
| M_Q | Maximum base quality cap (applied after shifting) |
| Err_pre | Phred-scaled error rate for errors *before* UMI integration (e.g. deamination, oxidation during library prep) |
| Err_post | Phred-scaled error rate for errors *after* UMI integration but before sequencing (e.g. amplification, target capture) |
| B_i | The base of the i-th read at a given position |

## Step 1: Adjusting Input Base Qualities

Base qualities are assumed to represent the probability of a sequencing error. Two optional adjustments are applied:

1. **Shift**: Subtract a fixed value from the phred-scaled qualities (e.g., Q30 with shift of 10 becomes Q20)
2. **Cap**: Limit to a maximum phred-scaled value

```text
Q' = min(Q - S_Q, M_Q)
```

These adjustments should only be used if input base qualities are systematically over-estimated.

The adjusted quality is converted to an error probability:

```text
P_Q' = 10^(-Q'/10)
```

Then combined with the post-UMI error rate to produce a compound error probability covering all processes from UMI integration through sequencing:

```text
P_Q'' = Err_post * (1 - P_Q') + (1 - Err_post) * P_Q' + (Err_post * P_Q' * 2/3)
```

This formula sums three terms:
1. Error in post-UMI processes, no sequencing error
2. No post-UMI error, but sequencing error
3. Both errors occur, but the second doesn't reverse the first (probability 2/3 for DNA with 4 bases)

## Step 2: Computing the Consensus Base

For each position, the likelihood that the true base is A, C, G, or T is computed by multiplying across all reads:

```
L(Call=B) = ∏_i { P_Q''/3  if B ≠ B_i
                 { 1 - P_Q'' if B = B_i
```

The likelihoods are normalized to posterior probabilities (assuming a uniform prior):

```
Post(Call=B) = L(Call=B) / Σ L(Call=C) for C in {A, C, G, T}
```

The base with the maximum posterior probability becomes the consensus call.

## Step 3: Adjusting Output Quality

The consensus posterior is converted to an error probability and then modified to incorporate the pre-UMI error rate (errors before UMI integration, such as deamination or oxidation):

```
Pr_err = 1 - Post(Call)
Pr_err' = Err_pre * (1 - Pr_err) + (1 - Err_pre) * Pr_err + (Err_pre * Pr_err * 2/3)
Q_call = -10 * log10(Pr_err')
```

The final consensus base quality represents the probability of error across the entire process: from sample extraction through library preparation, UMI integration, amplification, and sequencing.

Any consensus base with quality below the minimum threshold is masked to `N`.

## Caveats

- Each end of a pair is treated independently; overlapping bases within a pair are jointly called by default (disable with `--consensus-call-overlapping-bases false`)
- Indel errors in the reads are not considered in the consensus model
- Bases at a read's 3' end that extend past its mate (read-through into adapter) are clipped before consensus calling. `simplex` and `duplex` find the mate's alignment from the read's `MC` (mate CIGAR) tag; a read without `MC` takes the CIGAR of its mate in the same UMI group instead, and a read lacking `MC` whose mate is mapped to the same reference on the opposite strand but is not in the group is an error naming the read. That error is raised only for a read that can still reach a consensus: in `simplex`, a read in an emitted consensus (not one rejected by `--min-reads`, the alignment filter or `--max-reads`, or left in an orphaned single-end consensus); in `duplex`, a read of a group that passes the `--min-reads` and strand-orientation checks. An `MC` tag that is present is used as written, so it must match the mate's alignment (`fgumi zipper` writes it correctly); an in-group mate that is unmapped, or whose CIGAR is not valid for a mapped read, is ignored just as an invalid `MC` tag is. Only primary reads are filled in. `codec` always uses the in-group mate.
- `simplex` and `codec` do not accept a `--sort-order` flag; consensus reads are emitted as
  unmapped and should be sorted by the downstream pipeline (`fgumi realign` or `fgumi zipper`,
  then `fgumi sort`)
- By default, reads that are unmapped and lack a mapped mate — along with all secondary and
  supplementary alignments — are dropped before consensus calling, matching fgbio's
  `ConsensusCallingIterator`. Pass `--allow-unmapped` to `simplex`, `duplex`, or `codec` to call
  consensus on fully-unmapped input (e.g. ribosome/protein display, or cell-free DNA fragments
  that fall outside the target region but still share UMIs with mapped molecules). This mirrors
  `fgumi group --allow-unmapped`. `--allow-unmapped` relaxes **only** the unmapped-without-mapped-mate
  rule; secondary and supplementary alignments are always dropped before grouping, regardless of the flag.
- A molecule can hold half-mapped pairs (one read mapped, its mate not) beside pairs with both
  reads mapped. The consensus UMI is then built only from the reads of the fully mapped pairs, in
  `simplex`, `duplex` and `codec`. With `--allow-unmapped`, all unmapped reads of such a molecule,
  including those of fully unmapped pairs that share its MI, are dropped before consensus calling
  and are neither counted in the statistics nor written to `--rejects`. A molecule with no fully
  mapped pair keeps all its reads, unless `--rescue-half-mapped` is set (see below).
- In `duplex`, a third `--min-reads` value of 0 also calls a molecule that has a fully mapped
  pair and whose other strand has reads at one end only, from half-mapped pairs. That end is
  called from both strands and the other end from one strand, and each strand's depths and errors
  are written to its own `a*` or `b*` tags on both reads. fgbio calls one-end molecules too, but
  for any molecule, including one made only of half-mapped pairs, and writes the single-strand
  data of a `/B`-only end to the `a*` tags. Without a fully mapped pair, such a molecule is
  rejected, unless `--rescue-half-mapped` is set (see below).

## Molecules Seen Only as Half-Mapped Pairs

A molecule whose templates are all half-mapped pairs (one read mapped, its mate not) has no fully
mapped pair, and by default it is not called from its mapped reads. Without `--allow-unmapped` its
unmapped reads are dropped before grouping, which leaves reads at one end of the molecule, and a
consensus of one end only is rejected. With `--allow-unmapped` it is called with its unmapped
reads, whose consensus has no alignment behind it and often realigns with many mismatches.

`--rescue-half-mapped` (in `simplex` and `duplex`, and as `--simplex::rescue-half-mapped` and
`--duplex::rescue-half-mapped` in `runall`) calls such a molecule from its mapped reads instead:

- Its unmapped reads are dropped, with or without `--allow-unmapped`, and are neither counted in
  the statistics nor written to `--rejects`. A molecule with no mapped read is unaffected, so
  `--allow-unmapped` still calls fully unmapped molecules.
- Where the mapped reads cover both ends of the molecule, from different templates, a consensus
  pair is written as usual.
- Where they cover one end, or only one end has enough reads for `--min-reads`, that end is
  written as a single unpaired consensus read: flag 4, no paired flags and no mate fields, with
  the usual consensus tags. Reads at the other end are rejected.
- In `duplex`, each end is called on its own: from both strands where both have reads there and
  from one strand otherwise, and checked against `--min-reads` alone, so an end that falls short
  is rejected while the other is still written. Each strand's depths and errors go to its own
  `a*` or `b*` tags, so a molecule seen only on `/B` keeps its data in the `b*` tags, and its R1
  is the end that `/A` reads would call R1. For the input check of `--min-reads`, a strand's count
  is that of its R1s or its R2s, whichever is larger.
- Molecules with a fully mapped pair are called exactly as without the flag.
- The statistics gain the rows `half_mapped_molecules_rescued` (molecules called this way) and
  `half_mapped_fragments_emitted` (unpaired reads written, also counted in
  `consensus_reads_emitted`).

Use it when molecules covered only by half-mapped pairs are worth keeping, for example where one
read of many pairs runs into sequence that is absent from the reference. The output then mixes
pairs with unpaired reads. `fgumi fastq` writes an unpaired read as a single record, and
`fgumi zipper`, `fgumi filter` and `fgumi sort` accept unpaired reads beside pairs. The aligner
must accept mixed input, for example `bwa mem -p`. With such input `bwa mem -p` can split a pair
across a chunk boundary and align its two reads as two unpaired reads. The `bwa` presets of
`runall` merge these, and aligning with `bwa mem -p` before standalone `fgumi zipper` needs a
zipper that accepts such split pairs.

`codec` has no such option: a CODEC consensus is built from the overlap of each template's R1
and R2, so a molecule with no fully mapped pair has nothing to call.

fgbio's consensus callers do not look at mapping state. fgbio keeps the unmapped read of a
half-mapped pair, so it calls a one-end molecule as a pair whose other read is a consensus of the
unmapped mates, as fgumi does with `--allow-unmapped`. It has no option to write the mapped end
alone.

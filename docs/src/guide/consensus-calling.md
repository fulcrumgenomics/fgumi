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
- The mapped read of a half-mapped pair (one read mapped, its mate not) has no mate to be clipped
  against. Where it shares a molecule and an end with fully mapped pairs, `simplex` and `duplex` clip
  it where those pairs show that the fragment ends; if they disagree, at the end of the longest
  fragment. Only FR pairs on one reference with a usable mate CIGAR show an end, so such a read
  keeps all its bases in a molecule without one, or whose pairs span two contigs. A pair whose mate
  aligns only short of where the half-mapped read starts to align has no say. fgbio does not clip
  these reads. `codec` does not use them.
- Reads at one end whose alignments differ in their indels are not combined: the alignment with the
  most reads is used. In `simplex` and `duplex`, where alignments have equally many reads, the one
  with more reads from fully mapped pairs, rather than half-mapped ones, is used, so that half-mapped
  reads do not decide a tie against the pairs. In `duplex` this comes before the preference for an
  alignment with reads of both strands. A molecule that would have reads of both strands only because
  a half-mapped read tipped the tie can therefore lose a strand at that end, and is then not called
  if `--min-reads` requires both. fgbio does not distinguish half-mapped reads.
- `simplex` and `codec` do not accept a `--sort-order` flag; consensus reads are emitted as
  unmapped and should be sorted by the downstream pipeline (`fgumi realign` or `fgumi zipper`,
  then `fgumi sort`)
- By default, reads that are unmapped and have no mapped mate are dropped before consensus calling,
  along with all secondary and supplementary alignments, as in fgbio.
  Pass `--allow-unmapped` to `simplex`, `duplex`, or `codec` to call
  consensus on fully-unmapped input (e.g. ribosome/protein display, or cell-free DNA fragments
  that fall outside the target region but still share UMIs with mapped molecules). This mirrors
  `fgumi group --allow-unmapped`. `--allow-unmapped` admits **only** unmapped primary reads;
  secondary and supplementary alignments are always dropped before grouping, regardless of the flag.
- A molecule can hold half-mapped pairs (one read mapped, its mate not) beside pairs with both
  reads mapped. Each consensus read's UMI is then built only from the fully mapped pairs among its
  source reads, or from all its source reads when none is from a fully mapped pair, in `simplex`,
  `duplex` and `codec`. As in fgbio, the source reads are those left at that end after alignment
  filtering, except in `codec`, which uses every read of the molecule. fgbio builds the UMI from all
  of them, half-mapped pairs included, so `RX` can differ for such a molecule. All unmapped reads of
  such a molecule, including those of fully unmapped pairs that share its MI, are dropped before
  consensus calling and are neither counted in the statistics nor written to `--rejects`.
- `simplex` and `duplex` call a molecule made only of half-mapped pairs as a pair, so the consensus
  of an end at which no read mapped is built from unmapped reads, unless `--rescue-half-mapped` is
  given (see [below](#calling-half-mapped-molecules-from-their-mapped-reads)). An unmapped read is never combined
  with mapped ones. Where an end has both, because some pairs have only R1 mapped and others only
  R2, the larger group is used: the unmapped reads, or the mapped reads that share an alignment. The
  mapped reads are used in a tie. The others are rejected as a minority alignment. With
  `--allow-unmapped`, reads of fully unmapped pairs are not used at an end that has a mapped read,
  but are combined with the unmapped reads of an end that has none. `codec` needs
  pairs with both reads mapped, so it rejects every read of such a molecule.
- In a library with many noisy reads, molecules made only of half-mapped pairs can add many
  consensus reads that `fgumi filter` then removes, because the reads that did not map often
  disagree with each other.
- In `duplex`, a third `--min-reads` value of 0 also calls a molecule in which a strand has reads
  left at one end only. A strand can lose an end to half-mapped pairs, to alignment filtering when
  the strands disagree about an indel, or because every base of its reads there is below
  `--min-input-base-quality`. Each end is called from the strands that have reads there, and an end
  called from one strand has that strand's depths and errors in the `a*` tags, as in fgbio, so `a*` can describe a different strand on R1 than on R2.

## Calling Half-Mapped Molecules from Their Mapped Reads

Some molecules are made only of half-mapped pairs (one read mapped, its mate not), for example where
the mates fall in sequence that the reference does not have. `simplex` and `duplex` can call them in
two ways:

| | Default | `--rescue-half-mapped` |
|---|---|---|
| Output | A consensus pair | Only the ends with enough mapped reads: usually one unpaired read |
| End where nothing mapped | Consensus of the unmapped mates | Not written; its sequence is lost |
| Use it | To keep the mates' sequence, as for finding insertions, or to let the consensus be aligned again | To keep only consensus reads that are built from aligned reads |

Neither choice affects a molecule that has a fully mapped pair, or one in which no read is mapped. Nor,
in `simplex`, does the flag affect a molecule that also holds an unpaired read, mapped or not: it is not
made only of half-mapped pairs, and is called as by default. `duplex` rejects unpaired reads and applies
the flag to the rest. In `runall` the flag is `--simplex::rescue-half-mapped` or
`--duplex::rescue-half-mapped`.

With the flag:

- The unmapped reads of these molecules are dropped, with or without `--allow-unmapped`. They are
  not counted in the statistics or written to `--rejects`.
- Each end is called on its own, and its reads are rejected if they fall short of `--min-reads`. If
  one end is called, it is written as an unpaired read: flag 4, with no mate fields and the usual
  consensus tags. If both are, because some pairs have only R1 mapped and others only R2, they are
  written as a pair.
- In `duplex`, an end is called from both strands if both have mapped reads there. An end called from
  one strand needs a third `--min-reads` value of 0, and has that strand's depths and errors in the
  `a*` tags. Where an end has enough reads but only of one strand, and `--min-reads` asks for both,
  the statistics count its reads in `raw_reads_rejected_for_single_strand_only`. That row covers only
  the molecules that this flag applies to. In all others such reads are counted in
  `raw_reads_rejected_for_insufficient_support`.
- R1 and R2 are the same ends as by default, except where `--allow-unmapped` adds fully unmapped pairs
  and the only `/A` reads of a `duplex` molecule are theirs. An unpaired read does not record which
  of the two it is.
- The statistics gain the rows `half_mapped_molecules_rescued`, the molecules called this way, and
  `half_mapped_fragments_emitted`, the unpaired reads, which are also counted in
  `consensus_reads_emitted`.

`codec` has no such option, as it needs both reads of a pair to be mapped. Nor has fgbio, which calls
these molecules as pairs.

### Recommendations

- **Trim adapters before alignment.** Adapter can be the reason that a mate does not map: in one
  library, most half-mapped templates contained adapter. An unpaired consensus read has no mate that
  shows where the fragment ends, so adapter in it cannot be clipped later.
- **Run `fgumi filter` on the consensus reads,** with or without the flag. These molecules often come
  from noisy reads. By default, `filter` removes both reads of a pair if either fails, so a noisy
  unmapped mate also costs the mapped end. With the flag, the mapped end is filtered by itself.
- **Align pairs and unpaired reads separately.** With the flag, the output mixes them. See
  [Input That Mixes Pairs and Unpaired Reads](best-practices.md#input-that-mixes-pairs-and-unpaired-reads).
  `fgumi zipper`, `fgumi filter`, `fgumi sort` and `fgumi merge` accept both in one file, unless a
  `simplex` molecule has both unpaired reads and pairs. Its consensus reads then share a name, with or
  without the flag, so give `zipper` and `filter` the pairs and the unpaired reads separately.
- **Do not use `runall --realign` with the flag.** It aligns the pairs and the unpaired reads together,
  and logs a warning. Replace `--realign` and its options with `--group::realign-window`, so that the
  run stops at consensus or filter, and run `fgumi realign` on the pairs and on the unpaired reads. A
  run that starts from consensus has no grouping step: there, drop `--realign` and its options. The
  input must already have been grouped with `fgumi group --realign-window`.
- **For methylation data, use the flag only in `duplex`.** `simplex` refuses it with
  `--methylation-mode`: an unpaired simplex read does not record whether it was called from R1s or
  R2s, which aligners for converted reads, `fgumi filter` and `fgumi clip` need to know. A duplex read
  holds the sequence of the molecule, so they do not need it there.

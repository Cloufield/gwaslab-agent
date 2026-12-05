---
title: Reference allele alignment
kind: procedure
definition: Compare EA and NEA with the reference genome sequence at POS, then swap or reverse-complement the alleles so that NEA is the reference allele.
interpretation: A SNP is resolved when exactly one of its four allele forms matches. Palindromic SNPs and indels whose alleles both match stay for frequency-based inference.
implementation:
  - gwaslab_agent.harmonize.check_ref._fast_check_status
  - gwaslab_agent.harmonize.check_ref.check_status
  - gwaslab_agent.qc.flip.flip_allele_stats
ops: [harmonize.check_ref, harmonize.harmonize, qc.flip_allele_stats]
---

**Definition** Studies report the effect allele (EA) and the other allele
(NEA) in an arbitrary order and on either DNA strand. Comparing the alleles
with the reference genome of the study's build settles both for most
variants: after alignment, NEA is the reference allele and EA the alternative,
on the forward strand. Allele-specific statistics then refer to the same
allele in every aligned study.

## Rule

An allele *matches* when the FASTA sequence starting at the one-based POS
equals the allele over the allele's length. RC is the reverse complement.
The check tries the reported alleles first, then their reverse complements:

| Matches | `align` | Correction by `flip_allele_stats` |
| --- | --- | --- |
| Only NEA | `match` | None |
| Only EA | `flip` | Swap EA and NEA, flip statistics; `fixed` `swapped` |
| Both, with different lengths | `ambiguous` | None; left for frequency inference |
| Neither; only RC(NEA) | `rc` | Reverse-complement both alleles; `fixed` `rc` |
| Neither; only RC(EA) | `rc_flip` | Reverse-complement and swap, flip statistics; `fixed` `swapped` and `rc` |
| Neither; both RCs, with different lengths | `rc_ambiguous` | None |
| Nothing | `not_on_ref` | None |
| Chromosome absent from the FASTA | `no_ref` | None |

Two equal-length alleles that both match (identical alleles kept by QC) get
no outcome. A palindromic SNP (A/T or C/G) is never recorded as `rc` or
`rc_flip`: its reverse complement is the same allele pair, so it is `match`,
`flip` or `not_on_ref`. Its strand is decided later from allele frequencies
(see [palindromic SNPs](palindromic-snps.md)).
`check_ref` only records the outcome. `flip_allele_stats`, or `harmonize`
which runs both, applies the correction and rewrites `align` as `match`. The
[harmonization decision tree](../HarmonizationDecisionTree.md#fasta-alignment)
lists every status write.

<!-- implementation -->

## Worked example

Reference sequence: POS 101 is A; POS 201–204 are ACGT. EA/NEA as reported,
then after `harmonize`:

| Reported EA/NEA | POS | `align` | After correction | `fixed` |
| --- | --- | --- | --- | --- |
| G/A | 101 | `match` | G/A | — |
| A/G | 101 | `flip` | G/A | `swapped` |
| C/T | 101 | `rc` | G/A | `rc` |
| T/C | 101 | `rc_flip` | G/A | `swapped`, `rc` |
| C/G | 101 | `not_on_ref` | C/G | — |
| AT/A | 201 | `match` | AT/A | — |
| AC/A | 201 | `ambiguous` | AC/A | — |

T/C at 101 matches nothing directly. RC(EA) = A matches, so the alleles
become A/G and are swapped to G/A, and a BETA of 0.1 becomes −0.1. For
AC/A, both A and AC match the sequence starting at 201, so the deletion and
insertion readings cannot be told apart from the sequence.

## Interpreting a low match rate

Most variants of a correctly aligned study are `match` or `flip`. Many
`not_on_ref` rows usually mean a genome build mismatch, a zero-based POS, or
a FASTA whose contig names do not map to CHR. Check the
[genome build](../InferBuild.md) before correcting. After
[liftover](liftover.md), compare against the target build's FASTA.

## Related operations

<!-- entry-points -->

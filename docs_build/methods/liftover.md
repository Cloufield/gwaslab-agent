---
title: Liftover
kind: procedure
definition: Convert CHR and POS from one genome build to another through the ungapped aligned blocks of a UCSC chain file, taking the highest-scoring block that covers each position.
interpretation: A position in a gap between blocks, or one that maps to another chromosome or an alternate contig, is unmapped. Alleles are not checked; align them against the target build's FASTA afterwards.
implementation:
  - gwaslab_agent.algorithm.core.liftover.index_blocks
  - gwaslab_agent.algorithm.core.liftover.lift_points
  - gwaslab_agent.harmonize.liftover._liftover_variant
ops: [harmonize.liftover]
---

**Definition** A chain file aligns a source assembly to a target assembly
(Kent et al., 2003). Each chain is a run of ungapped blocks; a block maps
a source interval base by base onto a target interval of the same length,
on the target's forward or reverse strand, and the chain carries an alignment
score. Lifting a position finds the block that contains it and applies that
block's offset, as UCSC `liftOver` does (Hinrichs et al., 2006).

## Rule

Chain coordinates are zero-based and half-open; POS is one-based, so the
lookup uses POS − 1 and writes back target + 1.

1. **Index the blocks of each source chromosome.** Sweep the block starts and
   ends to split overlapping blocks into disjoint intervals. Each interval
   keeps the block with the highest chain score; ties go to the earlier block
   start, then to file order. Intervals covered by more than one block are
   flagged as multiple hits.
2. **Find the interval.** `searchsorted` finds the last interval starting at
   or before the position. A position at or past that interval's end is in a
   gap and stays unmapped.
3. **Map the position.** With $s$ the block's source start and $t$ its
   target start, the target is $t + (x - s)$ for the zero-based position $x$.
   On a reverse-strand block the target counts from the end of the target
   sequence of length $n$, so the forward position is
   $n - 1 - \big(t + (x - s)\big)$.
4. **Reject other contigs.** A mapping to another chromosome or to an
   alternate contig counts as unmapped.
5. **Handle the reverse strand.** A SNP on a reverse-strand block gets the
   complement of each allele and `fixed` `rc`. An indel or other multi-base
   variant on such a block is left unmapped: its left-anchored target record
   needs a padding base that only the target FASTA has. See
   [reverse-strand chain blocks](../LiftOver.md#reverse-strand-blocks).

Mapped rows get the target build and `fixed` `lifted`; unmapped rows get
`build` `unmapped` and missing CHR and POS. Distinct source positions that
land on the same target position are kept and counted in the log. With
`bridge_chain=True`, GRCh37 positions left unmapped by the primary chain are
tried through the UCSC bridge chain to GRCh38.

<!-- implementation -->

## Worked example

A chain file with three chains on chr1 (source length 1000, target length
3000), each a single 100-base block:

| Chain | Score | Source | Target |
| --- | --- | --- | --- |
| 1 | 1000 | [0, 100) | + [500, 600) |
| 2 | 5000 | [50, 150) | + [2000, 2100) |
| 3 | 1000 | [200, 300) | − [0, 100) |

The index splits chains 1 and 2 into [0, 50) from chain 1, [50, 100) from
chain 2 with a multiple-hit flag, and [100, 150) from chain 2, then adds
[200, 300) from chain 3. Lifting six chr1 variants:

| Source POS | EA/NEA | Interval | Target POS | EA/NEA | `fixed` |
| --- | --- | --- | --- | --- | --- |
| 11 | G/A | [0, 50), chain 1 | 500 + 10 + 1 = 511 | G/A | `lifted` |
| 61 | G/A | [50, 100), chain 2 wins | 2000 + 10 + 1 = 2011 | G/A | `lifted` |
| 121 | G/A | [100, 150), chain 2 | 2000 + 70 + 1 = 2071 | G/A | `lifted` |
| 181 | G/A | gap | unmapped | G/A | — |
| 211 | G/A | [200, 300), chain 3 | 3000 − 1 − 10 + 1 = 2990 | C/T | `rc`, `lifted` |
| 221 | AT/A | [200, 300), chain 3 | unmapped | AT/A | — |

POS 61 lies in both chain 1 and chain 2. Chain 2 has the higher score, so it
maps to 2011 rather than to 561, and the log counts one source position
hitting multiple chains.

## After lifting

Run [reference alignment](reference-alignment.md) against the target build's
FASTA. Liftover moves coordinates only, so a study whose alleles were aligned
on the source build is not guaranteed to match the target reference where
the two assemblies differ.

## Related operations

<!-- entry-points -->

## References

- [Kent WJ, Baertsch R, Hinrichs A, Miller W, Haussler D (2003)](https://pubmed.ncbi.nlm.nih.gov/14500911/). Evolution's cauldron: duplication, deletion, and rearrangement in the mouse and human genomes. Proceedings of the National Academy of Sciences, 100(20), 11484–11489.
- [Hinrichs AS, Karolchik D, Baertsch R, et al. (2006)](https://pubmed.ncbi.nlm.nih.gov/16381938/). The UCSC Genome Browser Database: update 2006. Nucleic Acids Research, 34(Database issue), D590–D598.

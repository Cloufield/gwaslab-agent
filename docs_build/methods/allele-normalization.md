---
title: Allele normalization
kind: procedure
definition: Trim bases shared by both alleles so that a variant is written with the fewest bases, shifting POS when leading bases are removed.
interpretation: Trimming uses only the reported alleles. An indel inside a repeat can still differ from a left-aligned reference representation.
implementation:
  - gwaslab_agent.qc.fix_allele.normalize_allele
  - gwaslab_agent.qc.fix_allele.normalizae_chunk
ops: [qc.basic_check, qc.normalize_allele]
---

**Definition** The same variant can be written in several ways. AT/GT at
position $x$ is the SNP A/G at $x$, and AC/AG at $x$ is the SNP C/G at
$x+1$. Files that use different forms do not match on position and alleles,
so QC rewrites each eligible variant in its shortest form before checks
that compare variants.

## Rule

Normalization applies to rows whose alleles are both longer than one base
(STATUS `allele` `mnp` or `long_indel`). Identical alleles are left as they
are. For each row:

1. While both alleles end with the same base and both are longer than one
   base, remove that last base from both.
2. Then, while both alleles start with the same base and both are longer than
   one base, remove that first base from both and add 1 to POS.

Trimming stops as soon as one allele has a single base, so an allele is never
emptied and an indel keeps one anchor base. A row that was trimmed records
`fixed` `normalized`. Rows whose result is two single bases or one single base
and a longer allele are reclassified as `snp`, `insertion` or `deletion`. The
[QC decision tree](../QCDecisionTree.md#statistics-normalization-and-initial-sorting)
lists the status writes and the status fields reset after a change.

<!-- implementation -->

## Worked example

| Reported EA/NEA | POS | Result EA/NEA | POS | Step |
| --- | --- | --- | --- | --- |
| AT/GT | 100 | A/G | 100 | Shared last base T removed |
| AC/AG | 100 | C/G | 101 | Shared first base A removed, POS + 1 |
| TAA/TA | 100 | TA/T | 100 | Shared last base A removed |
| ACA/AA | 100 | AC/A | 100 | Last base removed first; NEA now has one base |
| AC/GT | 100 | AC/GT | 100 | Nothing shared; stays an MNP |

The order matters for ACA/AA. Removing the shared first base would give
CA/A at 101, an equally short form at another position. Trimming the end
first keeps the leftmost of the two.

## Limitation: no left alignment against the reference

Full normalization (Tan et al., 2015) also moves an indel to the leftmost
position at which it gives the same sequence, which needs the reference
genome. GWASLab does not use the reference here. On the reference
`GCAAAAT`, deleting one A from the run can be reported as AA/A at position 5
or as AAA/AA at position 4. GWASLab writes AA/A at 5 and AA/A at 4, while
`bcftools norm -f` writes both as CA/C at position 2. Normalize with a
reference-aware tool before loading when indels must match another
left-aligned source on position and alleles.

## Related operations

<!-- entry-points -->

## References

- [Tan A, Abecasis GR, Kang HM (2015)](https://pubmed.ncbi.nlm.nih.gov/25701572/). Unified representation of genetic variants. Bioinformatics, 31(13), 2202–2204.

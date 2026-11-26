---
title: FST and ancestry
definition: A heterozygosity-based comparison of study and reference allele frequencies.
interpretation: The ancestry tool selects the reference population with the lowest mean FST over matched variants.
methods:
  Pairwise heterozygosity ratio: gwaslab_agent.algorithm.population.fst.fst_from_allele_frequencies
ops: [analysis.infer_ancestry]
---

**Definition** $F_{ST}$ summarizes frequency differentiation between a study
and a reference population at one variant. GWASLab averages the valid
per-variant values separately for each candidate reference population.

## Formula

<!-- formulas -->

## Worked example

For same-allele frequencies 0.20 and 0.80, $H_T=0.50$ and $H_S=0.32$,
giving **FST = 0.36**. Complementing both frequencies preserves the result.
When both are fixed at the same allele, $H_T=0$ and the per-variant
comparison is missing.

`infer_ancestry` joins the study to a human reference panel by chromosome
and position and requires both alleles to match in either order. It
complements study EAF when EA is the panel ALT, since the reference
population columns count REF. It returns
the closest label among the populations represented in that panel. Interpret
this as a study-level frequency comparison that depends on matched variants,
genome build, allele orientation and the reference populations.
Zero overlap with compatible alleles and valid EAF raises an input error.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

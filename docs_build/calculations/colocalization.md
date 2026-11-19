---
title: Colocalization
definition: Compare evidence for a shared association signal across traits at a locus.
interpretation: Shared-signal probabilities depend on the priors, the locus and the variants included.
ops: [analysis.run_coloc_susie, analysis.run_hyprcoloc]
---

**Definition** Colocalization evaluates whether association signals
for multiple traits can be explained by the same causal variant.

## Posterior comparison

<!-- external-method -->
$$
\Pr(H_4\mid D)=\frac{m_4(D)\pi_4}{\sum_{h=0}^{4}m_h(D)\pi_h}.
$$

For a two-trait coloc comparison, $m_h$ is evidence under hypothesis $H_h$
and $\pi_h$ is its prior weight. The hypotheses cover neither trait, only
trait 1, only trait 2, two distinct variants ($H_3$), or one shared
variant ($H_4$). Coloc with SuSiE compares modeled signal pairs.
HyPrColoc extends Bayesian shared-signal analysis to groups of traits.
<!-- /external-method -->

## Interpretation example

If the five prior-weighted hypothesis scores are $[1,1,1,2,15]$,
the shared-variant posterior is **15/20 = 0.75**. This example illustrates
normalization of model evidence.

## GWASLab implementation

`run_coloc_susie` builds aligned two-study loci with signed LD and reports
results from `coloc.abf` and `coloc.susie`, identified by `METHOD`.
`run_coloc_abf` runs `coloc.abf` alone and needs no LD. Both use a built-in
NumPy translation of coloc 5.2.3 by default; `run_coloc_susie(backend="R")`
calls the R package.
`run_hyprcoloc` sends aligned BETA and SE matrices to R HyPrColoc after
dropping rows that lack the required statistics in any study.
Use comparable genome builds, matched alleles, suitable priors and
well-covered loci.

## Related operations

<!-- entry-points -->

## References

- [Wallace (2021), coloc with SuSiE](https://pmc.ncbi.nlm.nih.gov/articles/PMC8504726/).
- [Giambartolomei et al. (2014), coloc](https://doi.org/10.1371/journal.pgen.1004383).
- [Foley et al. (2021), HyPrColoc](https://www.nature.com/articles/s41467-020-20885-8).

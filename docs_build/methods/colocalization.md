---
title: Colocalization
definition: Compare evidence for a shared association signal across traits at a locus.
interpretation: Shared-signal probabilities depend on the priors, the locus and the variants included.
ops: [analysis.run_coloc_abf, analysis.run_coloc_susie, analysis.run_hyprcoloc]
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
`run_coloc_abf` runs `coloc.abf` alone and needs no LD. It always uses the
built-in NumPy translation of coloc 5.2.3 and has no backend option.
`run_coloc_susie` uses the same translation by default, and
`run_coloc_susie(backend="R")` calls the R package instead.
Each locus is the half-open $[x-w, x+w)$ around the lead position $x$ with
$w$ = `window_kb` kb. When sdY of a quantitative trait is estimated from EAF
and N, `run_coloc_abf` drops variants with a missing study-1 EAF and logs the
count, so one missing EAF does not make every posterior missing.

For either backend, `run_coloc_susie` checks the signed LD matrix it builds from
the reference genotypes before fitting. Use `fillldna=True` or `--fillldna` to
allow paired missing off-diagonal correlations to be set to zero.
[LD input and validation](../GenomicIO.md#validate-ld-for-fine-mapping)

`run_hyprcoloc` sends aligned BETA and SE matrices to R HyPrColoc after
dropping rows that lack the required statistics in any study.
Use comparable genome builds, matched alleles, suitable priors and
well-covered loci.

## Comparison with coloc 5.2.3

Both implementations used the same simulated 40-SNP locus, with one shared
and two trait-specific signals. The five colors denote hypotheses H0–H4.
The `coloc.abf` panel compares one posterior distribution across the locus.
The `coloc.susie` panel compares four matched signal pairs. Both axes use
logarithmic scales and every paired probability is shown.

![Paired H0 through H4 posterior probabilities from GWASLab and coloc 5.2.3 for ABF and four SuSiE signal pairs.](../images/calculations/coloc-agreement.png)

From a source checkout with `gwaslab-agent[viz]` installed, run
`python scripts/plot_port_agreement.py coloc`.
[Synthetic locus and R reference probabilities](https://github.com/Cloufield/gwaslab-agent/blob/main/test/_support/susie_case.py)

## Related operations

<!-- entry-points -->

## References

- [Wallace (2021), coloc with SuSiE](https://pmc.ncbi.nlm.nih.gov/articles/PMC8504726/).
- [Giambartolomei et al. (2014), coloc](https://doi.org/10.1371/journal.pgen.1004383).
- [Foley et al. (2021), HyPrColoc](https://www.nature.com/articles/s41467-020-20885-8).

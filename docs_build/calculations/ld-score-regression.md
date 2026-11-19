---
title: LD Score regression
definition: Regress association statistics on reference LD scores to estimate SNP heritability or genetic covariance.
interpretation: The weighted slope carries the genetic signal under the model.
ops: [analysis.estimate_h2_by_ldsc, analysis.estimate_rg_by_ldsc, analysis.estimate_partitioned_h2_by_ldsc, analysis.estimate_h2_cts_by_ldsc]
---

**Definition** LD Score regression measures how association statistics vary
with the number and strength of nearby correlations tagged by each SNP.

## Model

<!-- external-method -->
$$
\operatorname{E}[\chi_j^2]=a+\frac{N h_{\mathrm{SNP}}^2}{M}\ell_j,\qquad
\ell_j=\sum_k r_{jk}^2 .
$$

In the simplified univariate model with uniform sample size $N$,
$M$ is the number of SNPs in the heritability model, $a$ is the intercept
including the null baseline, and $\ell_j$ is the reference LD score.
GWASLab supports annotation-specific LD scores for partitioning heritability
and testing focal cell-type-specific annotations.

Cross-trait LDSC uses products of aligned signed Z scores to estimate
genetic covariance $\mathrm{cov}_g$. Genetic correlation is
$r_g=\mathrm{cov}_g/\sqrt{h_1^2h_2^2}$. The cross-trait intercept accounts
for contributions such as sample overlap under the model.
<!-- /external-method -->

## Interpretation example

In the simplified equation, a slope of 0.02 with $M=N$ corresponds to
$h_{\mathrm{SNP}}^2=0.02$. Genetic covariance 0.06 and heritabilities
0.20 and 0.45 correspond to **$r_g=0.20$**. These examples convert
already estimated quantities.

## GWASLab implementation

The Python wrapper normalizes column names and uses supplied Z or
derives it from BETA and SE. It passes summary statistics, regression
weights and reference LD score files to the bundled LDSC implementation.
Check the reference build and population, allele alignment for cross-trait
analyses, intercept constraints and any liability-scale conversion.

## Related operations

<!-- entry-points -->

## References

- [Bulik-Sullivan et al. (2015), LD Score regression](https://pubmed.ncbi.nlm.nih.gov/25642630/).
- [Bulik-Sullivan et al. (2015), an atlas of genetic correlations](https://pubmed.ncbi.nlm.nih.gov/26414676/).
- [Finucane et al. (2015), partitioning heritability](https://doi.org/10.1038/ng.3404).

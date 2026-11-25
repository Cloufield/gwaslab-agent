---
title: Genomic SEM
definition: Estimate the genetic covariance among traits and fit a structural model to it.
interpretation: Factor effects and heterogeneity depend on the trait scales and the specified measurement model.
methods:
  Genetic and sampling covariance: gwaslab.algorithm.sem.ldsc_multi.ldsc_multi
  Diagonally weighted least squares: gwaslab.algorithm.sem.fit.fit_dwls
  Sandwich standard errors: gwaslab.algorithm.sem.fit.sandwich
  Closed-form SNP effects and omnibus Q: gwaslab.algorithm.sem.gwas.analytic_gwas
ops: [analysis.estimate_gcov_by_ldsc, analysis.fit_sem, analysis.run_sem_gwas]
---

## From trait statistics to a model

`estimate_gcov_by_ldsc` aligns trait Z scores to the same allele, joins
them to LD scores by variant ID and restores genomic order for the
jackknife. `S` contains heritabilities on the diagonal and covariances
off it. `V` is the sampling covariance of the distinct entries of `S`,
in lower-triangle column order. `I` holds the LDSC intercepts. Specify
sample and population prevalences for traits on the liability scale.
See [LD Score regression](ld-score-regression.md) for the univariate
and pairwise routes.

`fit_sem` fits a supported lavaan model or a common-factor model. The
loading and factor variance constraints establish the factor's units.
When needed, the fitting route smooths non-positive-definite covariance
matrices and reports that adjustment.

## Formulas

<!-- formulas -->

## Multivariate GWAS

`run_sem_gwas` prepares SNP effects and standard errors on the model's
trait scales. The default iterative route extends `S` and `V` with the SNP,
fits the specified model and reports the requested parameter as `BETA`
and `SE`. It tests whether each latent factor's SNP-to-trait effects
depart from the pattern explained by that factor. The analytic route
supports fixed measurement loadings and returns an omnibus residual Q
across the included traits. Its Q can be large even for a precisely
estimated factor effect. Review convergence and smoothing diagnostics
with the estimates.

## Worked example

For a fixed factor with loadings $[1,2]$, equally precise independent
trait effects $[0.1,0.2]$ and SE 0.05 in both traits, weighted regression
gives **factor effect 0.10**, **SE $0.05/\sqrt{5}\approx0.02236$** and
**Q=0** with one degree of freedom. The 6,000-SNP reference fixture
compares `S`, `V` and intercepts with GenomicSEM 0.0.5. Additional
fixtures compare DWLS with lavaan 0.6-19 and evaluate SNP effects and
heterogeneity for iterative and analytic fits.
See the [Genomic SEM guide](../guides/analysis/genomic-sem.md).

## Related operations

<!-- entry-points -->

## References

<!-- references -->

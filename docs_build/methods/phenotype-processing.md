---
title: Quantitative phenotype preparation
definition: Derive quantitative outcomes on an explicitly selected sample and scale.
interpretation: Results depend on the fitting sample, grouping, covariates and order of preparation.
methods:
  Rank-based inverse normal transformation: gwaslab_agent.algorithm.core.phenotype.inverse_normal_ranks
  Population-SD z-scores: gwaslab_agent.ops.phenotype.transform_values
  Treatment adjustment: gwaslab_agent.ops.phenotype.medication_values
  Group median centering: gwaslab_agent.ops.phenotype.median_center_frame
  OLS residualization: gwaslab_agent.algorithm.core.phenotype.ols_residuals
  Principal component analysis: gwaslab_agent.algorithm.core.phenotype.standardized_svd
ops: [phenotype.prepare_gwas, phenotype.pca]
---

## Fitting sample and order

Use `Phenotype.adjust_medication` with values in the units of the study
protocol. `Phenotype.median_center` works per feature and group, retaining
the input samples and restoring their order. Select the intended GWAS
sample before fitting a regression or transforming residuals.

`Phenotype.residualize` uses complete observations for the outcome and
requested covariates. It includes an intercept and uses the first sorted
observed level as the reference for each categorical covariate.
`Phenotype.export_gwas` writes each categorical covariate with the same
coding: 0/1 indicator columns `<field>_<level>` for the levels after the
reference.
With a grouping field, regression and `Phenotype.transform` define
separate fitting samples per group. `prepare_gwas` selects the analysis
sample, then applies any requested residualization, then transformation.

`Phenotype.pca` fits on samples complete across all selected traits, with
at least two samples and two traits. Constant columns and requests beyond
the numerical rank raise input errors. PCA scales with sample SD.
Standalone z-scoring scales with population SD.

## Formulas

<!-- formulas -->

## Worked example

Among $[2,2,5,\mathrm{NA}]$, the observed ranks are $[1.5,1.5,3]$.
The transformed probabilities are $9/26,9/26,21/26$.
Centering the same measurements in one group gives **[0, 0, 3, missing]**.
Their standalone z-scores are **$[-1/\sqrt{2},-1/\sqrt{2},\sqrt{2}]$**
for the three observed values. See the
[phenotype guide](../guides/analysis/phenotype-processing.md) and the
[adjustment walkthrough](../phenotype/adjustment.md) for workflows.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

---
title: Individual PRS evaluation
definition: Compare a phenotype model containing one score with a covariate baseline on the same individuals.
interpretation: The change in fit or discrimination describes the contribution of that score in the analyzed sample.
methods:
  Adjusted effects and confidence intervals: gwaslab_agent.algorithm.core.prs.fit_prs_model
  Ordinary and Nagelkerke R²: gwaslab_agent.algorithm.core.prs.prs_model_r2
  In-sample ROC and AUC: gwaslab_agent.algorithm.core.prs.prs_roc
  Liability-scale R²: gwaslab_agent.algorithm.core.prs.prs_liability_r2
  Score quantile boundaries: gwaslab_agent.analysis.prs_evaluation._cutpoints
ops: [analysis.evaluate_prs, viz.plot_prs_distribution, viz.plot_prs_roc, viz.plot_prs_quantiles, viz.plot_prs_comparison]
---

## Analysis sample and score units

Match scores, phenotypes and covariates by sample ID. For each trait, retain individuals with observed values for the phenotype, all selected scores and all adjustment covariates. This gives every score the same baseline and sample size within a trait. `N_UNMATCHED` counts scored individuals lost during matching. `N_MISSING` counts matched individuals excluded from that trait's model. A PLINK score with total `DENOM` zero counts as missing. An observed score of zero contributes to the analysis.

By default the fitted predictor is $x_i=(s_i-\bar s)/d$, with $d^2=\sum_i(s_i-\bar s)^2/n$ on that trait's analysis sample. The coefficient measures change per one score SD. With `standardize=False` it measures change per raw score unit. Quantile boundaries always use raw score units. For the genotype-to-score calculation, see [Polygenic scores](polygenic-scores.md).

## Formulas

<!-- formulas -->

## Quantile contrasts and case counts

Let $G_i$ be the score group and $r$ the selected one-based reference group. Fit the covariates and all observed non-reference groups in a single model,

$$
\eta_i=\alpha+C_i^\top\gamma+\sum_{g\ne r}\delta_g\,\mathbf{1}(G_i=g).
$$

For a quantitative trait, `EFFECT` is the adjusted mean difference $\hat\delta_g$. For a binary trait, `EFFECT` is the adjusted odds ratio $\exp(\hat\delta_g)$. The fitted contrast for the reference group is fixed at 0 or 1, respectively, with no estimated confidence limits. `Q_LOW` and `Q_HIGH` record the probability boundaries. `LOWER` and `UPPER` give the corresponding raw score cutpoints.

For a binary trait $t$, write $n_{tg}$ for analyzed group members, $c_{tg}$ for cases in the group and $C_t=\sum_g c_{tg}$ for total analyzed cases.

| Plot or column | Calculation | Interpretation |
|---|---|---|
| `CASE_FRACTION` | $c_{tg}/n_{tg}$ | Observed case fraction within the group |
| `CASE_SHARE` | $c_{tg}/C_t$ | Fraction of the trait's cases in the group |
| `case_ratio` for traits A and B | $c_{Ag}/c_{Bg}$ | Case count ratio at matching raw score boundaries, using the requested trait order |

A zero denominator produces a missing value and a gap in the plot. Traits can have different observed sample sizes. An empty group retains its count of zero. If the reference group is empty or the grouped logistic fit separates, `EFFECT_STATUS` records the reason and the effect is missing. The counts, defined proportions and successful continuous-score analysis remain available.

## Worked example

In the fixed 60-person R reference example, the 10th and 90th percentiles are 3 and 27. The score range is 0 to 30. The groups $[0,3]$, $(3,27]$ and $(27,30]$ contain 7, 48 and 5 individuals, with 3, 23 and 3 cases. In the upper group the case fraction is $3/5=60\%$ and the share of all cases is $3/29=10.34\%$. Using the middle group as reference, the age-adjusted upper-group OR is **1.61854** (95% CI **0.24741–10.58849**). The two proportions come from counts. The OR and its interval come from the grouped logistic fit.

The distribution plot counts observed individuals in shared histogram bins. The comparison plot displays the stored metric or effect and interval. With `best_by`, it selects one score per phenotype in the requested ascending or descending order. Ties retain input order. For Python and CLI examples, see the [PRS guide](../guides/analysis/prs.md).

## Related operations

<!-- entry-points -->

## References

<!-- references -->

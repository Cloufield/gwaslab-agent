---
title: Meta-analysis
definition: A pooled effect estimate from studies aligned to the same effect allele.
interpretation: Under inverse-variance weighting, studies with smaller standard errors contribute more.
methods:
  Fixed effects, heterogeneity and random effects: gwaslab_agent.ops.meta.meta_analyze_multi
ops: [io.load_multi, ops.run_meta_analysis, analysis.run_meta_regression, viz.plot_forest, viz.plot_compare_effect]
---

**Definition** Meta-analysis pools effect estimates across studies. The models
below assume independent estimates with effects and standard errors on the same scale.
`SumstatsMulti` matches variants by chromosome, position and allele set
and aligns effects to the first contributing input's allele orientation
for the matched variant. Each variant can have a different number of
eligible studies.

## Formulas

<!-- formulas -->

## Columns and study eligibility

| Columns | Meaning |
| --- | --- |
| `BETA`, `SE`, `Z`, `P` | Fixed-effect estimate, standard error on the same scale, signed Wald Z, two-sided P. |
| `BETA_RANDOM`, `SE_RANDOM`, `Z_RANDOM`, `P_RANDOM` | The same quantities from the optional random-effects fit. |
| `Q_HET`, `DOF`, `P_HET`, `I2_HET` | Heterogeneity statistic, degrees of freedom, upper-tail P, and fraction (0 to 1 for a valid fit). |
| `N`, `EAF` | Sum of the sample sizes and sample-size-weighted effect allele frequency from the fixed-effect contributors. `N` is an integer column unless an input N is fractional (for example an effective sample size), in which case the sums keep their fractions. |
| `DIRECTION` | One character per input study in order: `+`, `−` (stored as ASCII `-`), `0`, or `?` for an excluded study. |

Fixed-effect, heterogeneity and random-effect calculations use the
same eligible studies. Eligibility requires nonmissing BETA, SE, N and EAF,
with SE strictly positive.

## Worked example

For aligned effects 0.1 and 0.3, both with SE 0.05, each weight is 400.
The fixed effect is 0.2 with SE 0.03535534, Z 5.656854 and P
approximately $1.54173 \times 10^{-8}$. Q is 8 with one degree of freedom,
so `P_HET≈0.004677735` and `I2_HET=0.875`. DerSimonian–Laird gives
$\hat\tau^2=0.0175$, a random effect of 0.2 and a random-effects SE of 0.1.

## Boundary behavior

- With only one eligible study, the fixed effect inherits its estimate and
  SE, `DOF=0`, and the heterogeneity P is missing. With zero eligible studies,
  both effect estimates and the heterogeneity statistics are missing,
  except for `DOF=-1`.
- Q is evaluated as the sum of weighted squared deviations from the
  fixed-effect estimate. Duplicate wide-table rows with the same variant
  key are reduced to the first row.

## Effect comparisons and forest plots

A forest plot can pool displayed study estimates within each group
using the fixed-effect weights. Its displayed I² is a percentage.
The two-study effect comparison aligns effects to a common allele and
computes the one-degree-of-freedom Q for each pair with valid effects
and positive SEs. It can report raw P or apply Benjamini–Hochberg or
Bonferroni correction across the testable rows. With two testable rows,
Bonferroni maps a raw P of 0.00468 to about 0.00936.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

- [metafor models, including DerSimonian–Laird](https://wviechtb.github.io/metafor/reference/rma.uni.html).

---
title: "Per-SNP R² and F"
definition: The fraction of a phenotype’s variance explained by one variant.
interpretation: R² depends on the phenotype scale and the allele frequency used in the calculation.
methods:
  Quantitative trait with supplied phenotype variance: gwaslab.algorithm.core.h2.per_snp_r2_quantitative
  Quantitative trait with variance estimated from SE: gwaslab.algorithm.core.h2.per_snp_r2_from_se
  Binary trait on the logit liability scale: gwaslab.algorithm.core.h2.population_allele_frequency
  Adjusted R² and F: gwaslab.ops.h2.get_per_snp_r2
ops: [ops.get_per_snp_r2]
---

**Definition** `SNPR2` is the estimated fraction of phenotype variance explained by
a single variant. For a quantitative trait, supply a per-allele `BETA`
and `EAF`, plus `SE` and `N` when estimating phenotype variance. For a
binary trait, supply a log odds ratio, the study `EAF`, case and control
counts, and population disease prevalence. The reported fraction and
the F statistic are unitless.

## Formulas

<!-- formulas -->

## Worked examples

- For `BETA=0.2`, `EAF=0.25` and `var_y=1`, `SNPR2=0.015`.
  With `SE=0.05`, `N=100` and `estimate_var_y=True` on the same
  input, `SNPR2≈0.137931`.
- With equal numbers of cases and controls, case EAF 0.4 and control
  EAF 0.2 imply study EAF 0.3 and allelic OR $8/3$. At prevalence 0.1,
  the estimated population EAF is 0.22 and `SNPR2≈0.04778176`.
- With `N=8`, `k=1` and `SNPR2=1/3`, the adjusted R² is $2/9$.
  GWASLab returns `F=3` with `adjusted=False`, and `F=12/7` with
  `adjusted=True`.

## Boundary behavior

- The binary route can return NaN when `BETA=0` because the population
  frequency calculation divides by $u-1$ at $u=1$. The null effect
  implies zero explained variance for a valid population frequency.
- In the SE-based estimate, a monomorphic allele gives zero for both
  numerator and denominator. A very low nonzero frequency is a separate
  case and ordinarily cancels from that estimate.
- `adjusted=True` requires `N`. The formulas can produce nonfinite outputs
  at `N=k+1` or `R²=1`, and using a negative adjusted R² can yield a
  negative F. The implementation uses the chosen `k` in each row even
  though `SNPR2` remains a per-variant estimate.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

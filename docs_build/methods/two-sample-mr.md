---
title: Two-sample Mendelian randomization
definition: Estimate the effect of an exposure on an outcome from allele-aligned genetic instruments.
interpretation: The estimate is in outcome effect units per exposure effect unit and depends on the instrument assumptions.
methods:
  Wald ratio: gwaslab_agent.algorithm.core.two_sample_mr.mr_wald_ratios
  Inverse-variance weighted regression: gwaslab_agent.algorithm.core.two_sample_mr.mr_ivw
  MR-Egger regression: gwaslab_agent.algorithm.core.two_sample_mr.mr_egger
  Weighted median and mode: gwaslab_agent.algorithm.core.two_sample_mr.mr_ratio_estimate
  Steiger directionality: gwaslab_agent.algorithm.core.two_sample_mr.mr_steiger
ops: [analysis.run_two_sample_mr, analysis.clump_multi]
---

## Instruments and effect scale

Study 1 is the exposure and study 2 is the outcome. The wide table aligns
both studies to the same allele. Supply independent variants or use
[LD clumping](ld-clumping.md) first. An optional instrument table selects
rows by `SNPID`. GWASLab removes unusable effects and SEs, zero exposure
effects and instruments without finite exposure F greater than `f_check`
(10 by default). The quantitative-exposure F calculation assumes unit
phenotypic variance. The first eligible row for each normalized SNP ID is retained.
Binary-trait BETA values use the log-odds scale.

Without a method list, the default methods run. When one instrument remains,
the Wald ratio $b_Y/b_X$ with SE $\mathrm{se}_Y/|b_X|$ runs instead, as
with the TwoSampleMR default method list.

## Formulas

<!-- formulas -->

## Diagnostics

The heterogeneity table reports Q, its degrees of freedom and its upper-tail P.
Single-SNP estimates and leave-one-out IVW refits show how individual
instruments influence the result. Interpretation depends on instrument
relevance, independence from exposure–outcome confounders and exclusion
of pathways to the outcome outside the exposure.

For Steiger, the quantitative-trait per-SNP R² is
$Z^2/(N-2+Z^2)$ when BETA, SE and N are valid. The fallback uses a valid
two-sided P and N. Binary traits use [liability-scale per-SNP R²](per-snp-r2.md)
and require case and control counts, population prevalence and EAF. Missing
directionality inputs can leave the MR effect estimable.

## Worked example

An exposure effect of 0.50 and outcome effect of −0.20 with outcome SE
0.04 give **Wald ratio −0.40**, SE **0.08** and two-sided P
**$5.7330\times 10^{-7}$**. Reversing both effect alleles preserves the
estimate. See [SMR and HEIDI](smr-heidi.md) for the ratio test that propagates
both SEs.

The native tables are compared with TwoSampleMR 0.7.14 on the same aligned
instruments. Weighted median and mode point estimates are compared directly.
Their bootstrap SEs are compared using shared draws because Python and R
use different random streams. A fixed seed reproduces native results.
See the [MR guide](../guides/analysis/mendelian-randomization.md) for Python
and CLI use.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

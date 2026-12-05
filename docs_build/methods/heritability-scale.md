---
title: Heritability scale
definition: Transformation of observed-scale heritability and SE to a latent liability scale.
interpretation: The conversion depends separately on population prevalence and the sample case fraction.
methods:
  Observed to liability scale: gwaslab_agent.algorithm.core.h2.h2_obs_to_liab
  One-sided P for h2 > 0: gwaslab_agent.algorithm.core.h2.h2_se_to_p
ops: [ops.h2_obs_to_liab, ops.h2_se_to_p, analysis.estimate_h2_by_ldsc]
---

**Definition** Observed-scale heritability expresses variance explained on
the measured phenotype scale. The liability conversion expresses it on an
assumed continuous liability scale for a binary trait.

## Formulas

<!-- formulas -->

## Worked example

For an observed estimate of 0.20 with SE 0.05, take population prevalence
and sample case proportion both equal to 0.5. The multiplier is $\pi/2$,
giving liability heritability **0.314159** and SE **0.078540**.
`h2_se_to_p` tests $h^2>0$ one-sided: it returns approximately **0.0000316712**
for $\hat h^2/s=4$ and **0.9999683** for an estimate of $-0.20$ ($\hat h^2/s=-4$).

Supply case proportions strictly inside $(0,1)$. When both prevalences are
NaN, the core function returns the observed estimate as a scalar even if an SE
was supplied. The transform applies a multiplier and does not clamp the result.

The LDSC heritability operations convert to the liability scale only when
both the sample and the population prevalence are given; giving one alone
is a usage error. See [LD Score regression](ld-score-regression.md).

## Related operations

<!-- entry-points -->

## References

<!-- references -->

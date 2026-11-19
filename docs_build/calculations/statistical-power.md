---
title: Statistical power
definition: The probability that an association test passes a specified significance threshold under a modeled effect.
interpretation: Power changes with effect size, allele frequency and sample size.
methods:
  Quantitative trait: gwaslab.algorithm.core.power.power_quantitative
  Case-control trait: gwaslab.algorithm.core.power.power_binary
  Odds ratio to relative risk: gwaslab.algorithm.core.power.or_to_rr
ops: [ops.get_power, ops.get_beta, viz.plot_power, viz.plot_trumpet]
---

**Definition** These calculations predict discovery probability under
a specified genetic model, design and significance threshold.

## Formulas

<!-- formulas -->

## Worked examples

- For a quantitative trait with effect 0.20, EAF 0.50, $N=100$,
  phenotype variance 1 and $\alpha=0.05$, $\lambda=2$ and power is **0.292989**.
- For a case-control trait with relative risk 1.2, allele frequency 0.30,
  1000 cases, 1000 controls, prevalence 0.10 and $\alpha=0.05$, power is **0.809320**.

`get_beta` traces the target-power contour on an allele-frequency and effect
grid. Its points approximate the requested power at the chosen grid resolution.
For binary traits, an explicitly supplied relative risk takes precedence.
An OR or exponentiated BETA can be used as a risk-ratio approximation, or
transformed when `or_to_rr=True`. The additive risk probabilities must be valid
for the chosen frequency, prevalence and risk ratio.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

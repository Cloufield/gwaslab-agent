---
title: Statistical power
definition: The probability that an association test passes a specified significance threshold under a modeled effect.
interpretation: Power changes with effect size, allele frequency and sample size.
methods:
  Quantitative trait: gwaslab_agent.algorithm.core.power.power_quantitative
  Case-control trait: gwaslab_agent.algorithm.core.power.power_binary
  Odds ratio to relative risk: gwaslab_agent.algorithm.core.power.or_to_rr
ops: [ops.get_power, ops.get_beta, viz.plot_power, viz.plot_power_x, viz.plot_trumpet]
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

- For an OR of 1.5, effect allele frequency 0.10, 1000 cases, 2000 controls,
  population prevalence 0.30 and $\alpha=5\times10^{-8}$, the default model
  gives **15.20%** power.

## Choosing an effect model

| Input or option | Binary model |
| --- | --- |
| `genotype_rr` | Additive risk. Takes precedence over OR and log-OR. |
| OR or log-OR with `or_to_rr` omitted | Additive log odds. |
| `or_to_rr=False` or CLI `--no-or-to-rr` | Historical OR≈RR approximation. |
| `or_to_rr=True` or CLI `--or-to-rr` | Zhang & Yu OR→RR approximation, followed by additive risk. |

For example, this command reproduces the historical OR≈RR calculation for
the same input. It returns approximately 86.55% power.

```bash
gwaslab-agent ops get-power --genotype-or 1.5 --daf 0.1 --n-case 1000 --n-control 2000 \
  --prevalence 0.3 --no-or-to-rr
```

`prevalence` is the disease probability in the population. Set it explicitly
for a study-specific calculation. A binary trumpet plot requires it because
the observed case fraction depends on how the study sampled cases and controls.
Binary plots calculate separate positive and negative log-OR curves at the
same minor allele frequency. Quantitative power plots assume phenotype variance 1.

`get_beta()` returns the smallest-magnitude grid effect that reaches the
target at each allele frequency. Reduce the range or increase `n_matrix`
to refine the grid. Frequencies without a valid qualifying effect are omitted.

## Running power in a pipeline

The two power operations can run as standalone steps. Use `or_to_rr: false`
or `or_to_rr: true` on either step to select a historical approximation.
The scalar power is recorded in `run.json` and the effect thresholds can be
written to a table.

```yaml
pipeline: power
steps:
  - op: ops.get_power
    genotype_or: 1.5
    daf: 0.1
    n_case: 1000
    n_control: 2000
    prevalence: 0.3
  - op: ops.get_beta
    mode: b
    n_case: 1000
    n_control: 2000
    prevalence: 0.3
    out: ${out_dir}/effect-thresholds.tsv
```

## Related operations

<!-- entry-points -->

## References

<!-- references -->

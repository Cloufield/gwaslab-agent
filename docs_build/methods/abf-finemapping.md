---
title: ABF fine-mapping
definition: Approximate Bayes factors and posterior probabilities for candidate variants in one locus.
interpretation: PIP depends on the supplied candidate set and the prior effect scale.
methods:
  Approximate Bayes factor: gwaslab_agent.algorithm.finemapping.abf.log_abf_from_summary
  Posterior inclusion probability: gwaslab_agent.algorithm.finemapping.abf.pip_from_log_abf
ops: [ops.run_abf_finemapping]
---

**Definition** Wakefield ABF compares the evidence for association
with a zero-effect null. GWASLab uses a one-causal-variant model to
convert relative evidence within a locus into probabilities.

## Formulas

<!-- formulas -->

## Credible set and example

The credible set takes a prefix of variants sorted by descending PIP. The
implementation crosses the requested coverage strictly when another row
is available. It includes the crossing variant.

With effects `[0.2, 0]`, SEs `[0.1, 0.1]` and prior SD `w=0.2`, the
log ABFs are **[0.795281, −0.804719]** and the PIPs are **[0.832018, 0.167982]**.
At 0.8 coverage the first variant suffices. At 0.95, both are included.
The operation exports `log_ABF`, `PIP`, `log_PIP` and `CREDIBLE_SET`.

Variants with a missing or non-finite effect, or an SE that is missing,
non-finite or not positive, are left out with a logged warning: their
`log_ABF`, `PIP` and `log_PIP` are missing and `CREDIBLE_SET` is false,
and the PIPs of the other variants sum to 1. An empty locus, or one with no
valid variant, raises `InputError`; `w` must be positive.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

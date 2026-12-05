---
title: Effective sample size
definition: The equivalent balanced sample size implied by case and control counts.
interpretation: Strong case-control imbalance can reduce effective N well below total N.
methods:
  Case-control effective sample size: gwaslab_agent.algorithm.core.ess.metal_effective_sample_size
ops: [ops.get_ess]
---

**Definition** `N_EFF` measures case-control sampling balance on the scale
of a study with equal numbers of cases and controls.

## Formula

<!-- formulas -->

## Worked example

Four thousand cases and six thousand controls give **N_EFF = 9600**.
One thousand cases and nine thousand controls give **N_EFF = 3600**
at the same total sample size of 10000.

`get_ess()` computes this row by row from `N_CASE` and `N_CONTROL`.
With `value=...` it uses the supplied constant, which must be a finite
number greater than 0 (otherwise `UsageError`).
A row with zero cases or zero controls gets `N_EFF = 0`, and a row with a
missing count gets a missing value. Use positive counts for an interpretable result.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

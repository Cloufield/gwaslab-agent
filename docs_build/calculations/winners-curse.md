---
title: Winner’s curse
definition: A correction for the bias introduced by selecting significant discovery effects.
interpretation: The corrected estimate accounts for the discovery threshold and the reported standard error.
methods:
  Conditional mean correction: gwaslab.algorithm.finemapping.winners_curse.winners_curse_correct
ops: [ops.get_lead, viz.plot_compare_effect]
---

**Definition** Selection on statistical significance can inflate the magnitude
of the reported discovery effect. The conditional calculation estimates an
effect that would have generated the observed estimate on average among selected results.

## Formula

<!-- formulas -->

## Worked example

With `BETA=0.30`, `SE=0.05` and `sig_level=5e-8`, the observed Z is 6.
The conditional equation gives a corrected effect of about **0.228284**.
Changing the observed effect to −0.30 gives the corresponding negative estimate.

## GWASLab behavior

- `get_lead(wc_correction=True)` adds `BETA_WC` to the selected leads.
  `plot_compare_effect(wc_correction=True)` uses corrected effects for
  each study's significant points.
- Supply a finite, positive SE and a threshold in $(0,1)$ on the same
  test scale used to select the effects. The solver requires finite function
  values and a sign change on its fixed bracket. Invalid or extreme inputs
  can fail even when the calling operation has selected the row.
  For example, at `sig_level=1e-20` the current cutoff computation rounds
  `1 - sig_level` to one in float64 and the root solver raises a ValueError.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

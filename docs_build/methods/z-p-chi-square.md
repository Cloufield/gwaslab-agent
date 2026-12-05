---
title: "Z, P and χ²"
definition: A signed Wald statistic and its two-sided probability under a standard normal null.
interpretation: Z follows the effect allele. P measures evidence against a zero effect.
methods:
  Signed Wald Z and two-sided P: gwaslab_agent.algorithm.core.conversions.betase_to_z
  Chi-square tail and inverse: gwaslab_agent.algorithm.core.conversions.chisq_to_p
  Standard error from an effect and P: gwaslab_agent.algorithm.core.conversions.betap_to_se
  Odds ratio and Wald limits: gwaslab_agent.algorithm.core.conversions.betase_to_or_95l
ops: [qc.fill_data, qc.check_data_consistency, qc.flip_allele_stats]
---

**Definition** `Z` is the signed, unitless ratio of a per-allele effect estimate
to its standard error. Both inputs must use the same scale.
For odds ratios, `BETA` is the log odds ratio and `SE` is on the log-odds
scale. `P` is a probability, `CHISQ` is an
upper-tail test statistic, and `MLOG10P` stores $-\log_{10}P$.

## Formulas

<!-- formulas -->

## How GWASLab chooses inputs

When the source columns are already available, `fill_data` uses the following
priorities. A later pass can use a column produced earlier. With
`overwrite=False`, an existing target column is skipped as a whole. Only the
requested columns are added: an intermediate such as Z (for MLOG10P from BETA
and SE) or P (for MLOG10P from CHISQ alone) is computed and then dropped, and a
column that was not requested is never changed. `DOF` is used as given, so
`CHISQ=10` with `DOF=1.5` gives `P = chi2.sf(10, 1.5) ≈ 0.0035261`; a missing
`DOF` gives a missing P and MLOG10P.

Within a pass, targets are filled in dependency order: Z first, then CHISQ,
MLOG10P and P. CHISQ and MLOG10P prefer Z, then BETA and SE (P does too, after
an existing MLOG10P), so the columns filled in one call share one source: with
BETA and SE present, `CHISQ` equals `Z` squared even when the file also has a
rounded P.

| Target | Sources in order |
| --- | --- |
| `Z` | `BETA` and `SE` |
| `P` | `MLOG10P`, then `Z`, then `BETA` and `SE`, then `CHISQ` with optional `DOF`. With `overwrite=True, only_sig=True`, only rows whose existing P is below `sig_level` are recomputed. |
| `CHISQ` | `Z` squared, then `BETA` and `SE`, then `P` with one degree of freedom |
| `MLOG10P` | `Z`, then `BETA` and `SE`, then `CHISQ` with `DOF`, then `P`. With `CHISQ` alone, an intermediate float64 P is used and not kept. |
| `SE` | `BETA` and `P`, then `OR` and upper 95% bound, then `OR` and lower 95% bound |

## Effect scale and Wald intervals

To recover BETA, take the natural log of OR. To recover SE from
`OR_95L` or `OR_95U`, divide the distance from the log OR to the
chosen log endpoint by $\Phi^{-1}(0.975)\approx1.96$.
Swapping effect alleles reciprocates the OR and reciprocates and
exchanges the interval bounds.

## Worked example

`BETA=-0.2` and `SE=0.1` give `Z=-2`, `CHISQ=4`, `P≈0.0455002638964`
and `MLOG10P≈1.34198608448`. Swapping the effect and non-effect alleles
changes the signs of BETA and Z and preserves CHISQ and the two-sided P.
For `Z=40`, the log-space route gives `MLOG10P≈349.135976464` while float64
P underflows to zero.

## Boundary behavior

- SE must be finite and positive. A zero, negative or nonfinite SE gives a
  missing Z, P and MLOG10P (for example `BETA=0.2` with `SE=0` or `SE=-0.1`).
  `check_sanity` removes (with `remove=False`, flags) a negative or nonfinite SE,
  but its SE range includes 0, so a row with `SE=0` is kept unflagged.
  Missing inputs propagate in the numeric conversions.
- SE from BETA and P is missing when `P=0` (an underflowed P) or when `BETA=0`
  with `P<1`; `P=1` gives an infinite SE for a nonzero effect.
- MLOG10P filled from `P=0` is infinite, so the variant stays the most
  significant; `fill_data` warns with the number of such rows. Fill from BETA
  and SE, or Z, for a finite value.
- The chi-square inverse maps `P=1` to zero and `P=0` to infinity. `DOF`
  affects CHISQ-to-P and CHISQ-to-MLOG10P but is ignored in P-to-CHISQ. The current chi-square
  log-tail route can underflow. For `CHISQ=1600, DOF=2` it yields infinite
  `MLOG10P` even though the exact value is $800/\ln 10$.
- `check_data_consistency` logs comparisons among BETA/SE-derived P or
  MLOG10P, stored P/MLOG10P, and sample counts where available. P comparisons
  use a fold check on positive pairs followed by an absolute/relative
  tolerance fallback. An underflowed P of zero can be reported as a
  discrepancy even when both calculations return zero.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

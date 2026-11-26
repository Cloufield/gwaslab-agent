---
title: "Genomic inflation (λGC)"
definition: An observed chi-square quantile (the median by default) divided by the same null quantile.
interpretation: Values above 1 at the default level indicate an elevated median test statistic.
methods:
  Z or chi-square input: gwaslab.algorithm.core.genomic_control.lambda_gc_from_z
  P or minus-log10-P input: gwaslab.algorithm.core.genomic_control.lambda_gc_from_p
  QQ plot label: gwaslab.viz.prepare.qq.lambda_gc
  QQ reference quantiles: gwaslab.viz.prepare.qq._expected
ops: [ops.get_gc, viz.plot_qq, viz.plot_mqq]
---

**Definition** Genomic inflation compares the center of an observed set of association
statistics with its one-degree-of-freedom chi-square null. λGC is a
unitless ratio. P inputs should come from a test equivalent to a
one-degree-of-freedom statistic. Compare values using the same variants
and filtering settings.

## Formulas

<!-- formulas -->

## Worked example

Two variants with `Z=[1, 3]` have `CHISQ=[1, 9]` and two-sided
`P≈[0.3173105, 0.002699796]`. At the default `level=0.5`, the observed
median chi-square is the mean of the middle two values, 5, and every mode of
`get_gc` (P, MLOG10P, Z, CHISQ) returns approximately **10.99055**. The QQ label
uses the same calculation and shows **10.991**. Every route converts its input to
chi-square first, so the result does not depend on the input scale.

For two plotted variants, the expected QQ probabilities before the
log transform are 0.25 and 0.75. Each MAF stratum uses its own $n$.

## Boundary behavior

- `get_gc` automatically takes the first available column in the order
  `P`, `Z`, `CHISQ`, `MLOG10P`. It includes X, Y and MT by default.
  QQ uses the plotted significance data, prefers `MLOG10P` if present,
  and excludes X, Y and MT from its λGC label when chromosome and position
  are available. Row preparation for QQ can affect which observations contribute.
- `level` sets the quantile of both the observed and the null chi-square:
  `level=0.9` divides the 90th percentile of the observed chi-square by the null
  90th percentile, about 1 under the null. It must lie strictly between 0 and 1.
- An unknown `mode`, or a `level` outside (0, 1), raises `UsageError`. A `mode` whose
  column is absent, or `include_xymt=False` without `CHR`, raises `InputError`.
- Calculation routes drop nonfinite values in the input scale. `P=0` is kept as an
  infinite chi-square. `MLOG10P` is converted from the log tail, so `MLOG10P=400`
  gives the finite chi-square 1834.10 instead of underflowing to P=0.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

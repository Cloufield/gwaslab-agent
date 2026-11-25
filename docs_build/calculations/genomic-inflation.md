---
title: "Genomic inflation (λGC)"
definition: The observed median chi-square statistic divided by a null quantile.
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
median chi-square is 5 and `get_gc(mode="Z")` or `mode="CHISQ"` returns
approximately **10.99055**. The P and MLOG10P modes return **4.33946**.
The QQ label is **10.445** for the same two plotted variants. Odd-sized
samples with the same valid observations and representable probabilities
avoid this particular difference between the median definitions.

For two plotted variants, the expected QQ probabilities before the
log transform are 0.25 and 0.75. Each MAF stratum uses its own $n$.

## Boundary behavior

- `get_gc` automatically takes the first available column in the order
  `P`, `Z`, `CHISQ`, `MLOG10P`. It includes X, Y and MT by default.
  QQ uses the plotted significance data, prefers `MLOG10P` if present,
  and excludes X, Y and MT from its λGC label when chromosome and position
  are available. Row preparation for QQ can affect which observations contribute.
- `level=0.9` keeps the observed median and changes the null denominator.
  For the example above, Z mode returns approximately 1.84806.
- Calculation routes drop nonfinite values in the input scale. A finite
  `MLOG10P=400` can underflow to P=0 during back-transformation and produce
  infinite λGC. Use the Z or CHISQ route when the matching one-degree-of-freedom
  statistics are available.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

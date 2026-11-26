---
title: MR-MEGA
definition: Inverse-variance meta-regression on axes derived from between-study allele-frequency differences.
interpretation: Separate evidence of association, ancestry-correlated heterogeneity and residual heterogeneity.
ops: [analysis.run_meta_regression]
---

**Definition** MR-MEGA combines aligned study effects while allowing
their expected values to vary with study-level axes of genetic variation.

## Weighted model

<!-- external-method -->
$$
\hat{\boldsymbol\theta}=
(X^\mathsf{T}WX)^{-1}X^\mathsf{T}W\boldsymbol b,\qquad
W_{ii}=1/s_i^2.
$$

For a locus variant, $b_i,s_i$ are the effect estimate and SE for cohort
$i$. The design $X$ has an intercept and the retained axes from
multidimensional scaling of cross-cohort allele-frequency distances.
The association test compares the fitted model with a zero-effect
model. The ancestry heterogeneity test compares it with an
intercept-only model. Residual heterogeneity uses the weighted residual
sum of squares.
<!-- /external-method -->

## Worked model example

If an axis takes values $[-1,0,1]$ and the aligned effects are
$[0.1,0.2,0.3]$ with equal SE, the fitted intercept and slope are
**0.20 and 0.10**. This illustrates the weighted model. A GWASLab
analysis estimates the axes using many eligible markers and requires
enough contributing cohorts per tested variant.

## GWASLab implementation

`run_meta_regression` uses an independent implementation of the published
model under GWASLab's GPL-3.0-only license. It accepts allele-aligned BETA,
positive SE and EAF for each study. Optional N supplies the sample size and
pooled EAF annotations. The reported BETA and SE describe the intercept.
The association P value tests the intercept and ancestry coefficients jointly.

Coefficient SEs scale the inverse weighted information by the residual
weighted sum of squares divided by $K-p$, for $K$ cohorts and $p$
coefficients. As in v0.2, this factor has no floor at 1. A near-perfect
fit therefore gives a near-zero SE, and a Z computed as BETA/SE can be very
large. That Z is not the joint association test behind the reported P.

Per-study BETA, SE and EAF are stored as 32-bit floats before fitting, as
v0.2 stores them. Inputs keep about seven significant digits (relative
precision near $10^{-7}$), which bounds agreement with double-precision
calculations.

### Cohort and PC limits

The official v0.2 executable requires $T < K_v-2$ for each variant, where
$T$ is the requested PC count and $K_v$ is the number of contributing cohorts
for that variant. GWASLab applies the same strict limit. The paper's model
allows $T \le K_v-2$. [Official software](https://genomics.ut.ee/en/tools)

| Requested PCs | Minimum contributing cohorts | Association degrees of freedom |
| ---: | ---: | ---: |
| 0 | 3 | 1 |
| 1 | 4 | 2 |
| 2 (GWASLab default) | 5 | 3 |

GWASLab keeps the requested PC count. Variants with too few contributing
cohorts carry `SmallCohortCount` when at least one cohort contributes. For a
four-cohort analysis, specify `num_pcs=1` in Python or `--num-pcs 1` on the CLI.

### Batched weighted regression

Each variant gets its own weighted regression. Its effect estimates, standard
errors and contributing cohorts determine its response, weights and design
rows. GWASLab processes up to 8,192 variants at a time and shares the ancestry
design among variants with the same contributing cohorts. Each variant keeps
its own weights $W$ and fitted coefficients. Cohort ancestry axes and genomic
control factors are computed across the analysis and apply across blocks.

The official executable solves the weighted normal equations variant by
variant. GWASLab applies a batched singular value decomposition (SVD) to
$W^{1/2}X$ and solves against $W^{1/2}\boldsymbol b$. Both give the same
mathematical estimate for a full-rank design. GWASLab reuses the SVD to derive
coefficient standard errors and reports rank-deficient fits as `collinear`.
A regression test checks that using blocks of three gives the same results
as the default with missing cohorts. [Regression tests](https://github.com/Cloufield/gwaslab-agent/blob/main/test/extension/test_mrmega.py)

### Marker selection and genomic control

Reference comparisons use the official MR-MEGA v0.2 executable with the same
aligned inputs sorted by chromosome and position. Ancestry marker selection
keeps the last eligible marker per 1 Mb bin, with v0.2's convention of omitting
the first discovered record. If that record is the sole eligible marker,
GWASLab keeps it and logs a warning. Variants with insufficient cohorts,
unavailable ancestry markers or collinear fits carry a reason in `Comments`.

Input and output genomic control reproduce the v0.2 order statistic. For an
even number of observations they average the two central values. For an odd
number of at least three observations they use the value immediately below
the median. Input GC inflates SE only when λ exceeds 1. Output GCO uses all
successful fits, including zero association statistics. If λ is undefined or
nonpositive, GWASLab uses 1 and logs a warning. Tail probabilities use SciPy.

## Comparison with official MR-MEGA v0.2

### Numerical results

The validation fixtures use six allele-aligned cohorts and two ancestry axes.
The following rows come from the 18-variant case with input and output
genomic control enabled. [Official v0.2 reference output](https://github.com/Cloufield/gwaslab-agent/blob/main/test/golden/mrmega_v02.tsv)

| Variant | Statistic | Official v0.2 | GWASLab | Absolute difference |
| --- | --- | ---: | ---: | ---: |
| `v15` | Intercept BETA | 0.188328 | 0.18832845003 | 4.50e-7 |
| `v6` (five cohorts) | Intercept SE | 0.0127323 | 0.01273227744 | 2.26e-8 |
| `v1` | Association χ² | 7.79319 | 7.7931839734 | 6.03e-6 |
| `v6` (five cohorts) | Residual heterogeneity χ² | 0.302241 | 0.30224098235 | 1.77e-8 |
| `v18` | Association P | 0.715188 | 0.71518764059 | 3.59e-7 |
| `v1` | Association P | `NA` | 0.0504850499 | — |
| `v11` (four cohorts) | Fit status | `SmallCohortCount` | `SmallCohortCount` | — |

![Scatter plots comparing intercept BETA, intercept SE, association chi-square and association negative log10 P between official MR-MEGA v0.2 and GWASLab. Points follow the identity line. The P panel marks reported and recomputed values separately.](../images/calculations/mrmega-v02-agreement.png)

The dashed line marks equality. Each point pairs the same variant and GC/GCO
setting. For the P panel, circles use a positive P value printed by v0.2 and
triangles use the upper-tail probability recomputed from v0.2's exported χ²
and degrees of freedom. Both axes in that panel show $-\log_{10}(P)$, with
a symmetric-log scale that keeps values near zero visible. [Figure generator](https://github.com/Cloufield/gwaslab-agent/blob/main/scripts/plot_mrmega_agreement.py)

The 17- and 18-variant fixtures across all four GC/GCO settings yielded 132
fitted variant–run pairs. The numerical tolerance for coefficients, standard
errors and χ² statistics is `2e-7 + 8e-6 × |official value|`. The largest
observed absolute differences were `4.50e-7` for intercept BETA, `4.96e-8`
for intercept SE and `4.13e-4` for association χ². Direct P-value comparisons
use v0.2 values above `1e-10` and a tolerance of `2e-9 + 2e-4 × |official
value|`. For the 60 association P values compared directly, the largest
absolute difference was `5.11e-7`.

In 64 fitted rows, the official binary returned `NA` for the association P
value and GWASLab returned a finite result. This included moderate P values.
For `v1`, recalculating the tail probability from the official χ² of `7.79319`
and three degrees of freedom gives `0.0504849136`. Over the 124 positive
association χ² values, recomputing P from the exported v0.2 statistics gave
a maximum absolute difference of `1.09e-6` from GWASLab's P values.

### P-value precision

The official website documents a practical precision limit around `1e-14`
for its C++ P-value calculation and provides `fixP.r` to recompute probabilities
from exported χ² and degrees of freedom. The general v0.2 calculation subtracts
the lower-tail probability from 1, which loses precision in the upper tail.
For two degrees of freedom it uses the direct formula $\exp(-\chi^2/2)$.
[Official precision notes and fixP.r](https://genomics.ut.ee/en/tools)

On the tested macOS arm64 build, `long double` has the same exponent range
as `double`. Intermediate products in v0.2's general calculation can then
overflow. At three degrees of freedom, the direct v0.2 routine returned
`NaN` from χ² ≈ 4.0671 in this build. GWASLab uses SciPy's direct upper-tail
calculation. The table shows observed values for the same χ² and degrees of
freedom. An underflowed `0` is the floating-point output for a positive tail
probability smaller than the numeric range of the calculation.

| Degrees of freedom | χ² | Official v0.2 on macOS arm64 | GWASLab |
| ---: | ---: | ---: | ---: |
| 2 | 1,000 | 7.12e-218 | 7.12e-218 |
| 3 | 4 | 0.26146413 | 0.26146413 |
| 3 | 4.0671 | `NaN` | 0.254309 |
| 3 | 40 | `NaN` | 1.07e-8 |
| 3 | 100 | `NaN` | 1.55e-21 |
| 3 | 1,000 | `NaN` | 1.80e-216 |
| 3 | 1,400 | `NaN` | 2.95e-303 |
| 3 | 1,500 | `NaN` | `0` |

### Runtime

Both implementations used the same pre-aligned synthetic TSV inputs, two
ancestry axes and a single thread on macOS arm64, with both GC steps disabled.
The official executable was compiled with the release Makefile. File-to-file
timing includes input parsing and writing the same set of result fields.
Python imports and synthetic data generation were outside the timed interval.
The smaller run reports the median of three measurements. The larger run
reports one measurement.

| Variants | Cohorts | Official v0.2, TSV to TSV | GWASLab, TSV to TSV | GWASLab, in-memory fit |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 6 | 1.23 s | 1.22 s | 0.29 s |
| 1,000,000 | 24 | 33.56 s | 21.16 s | 4.77 s |

A separate timed run at one million variants identified the largest difference
in input parsing and matching. The official reader tokenizes each row, looks up
the marker and checks allele alignment. In this benchmark, GWASLab's input path
reads columns with pandas and checks the matching marker order before assembling
the wide table. It assumes that the inputs have already been allele-aligned.
During regression, the official code allocates small matrices per variant, while
GWASLab uses blockwise NumPy linear algebra.

| Timed stage | Official v0.2 | GWASLab |
| --- | ---: | ---: |
| Read and match TSV inputs | 27.40 s | 6.34 s |
| Select markers and compute MDS | 0.08 s | 0.02 s |
| Fit regressions and calculate test statistics | 5.56 s | 3.07 s |
| Write output | 3.15 s | 8.45 s |

The official executable formats some result fields during regression and
computes association P values during output. GWASLab computes P values in a
separate vectorized step. The timed stages use those implementation boundaries.

## Related operations

<!-- entry-points -->

## References

- [Mägi et al. (2017), MR-MEGA](https://pubmed.ncbi.nlm.nih.gov/28911207/).
- [University of Tartu, MR-MEGA v0.2](https://genomics.ut.ee/en/tools).

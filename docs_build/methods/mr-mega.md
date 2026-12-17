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

`run_meta_regression` is a clean-room implementation written from the
published model (Mägi et al. 2017) and the MR-MEGA user documentation, without
reference to the MR-MEGA program's source code. Points the publications leave
open were settled by comparison with the output of the official v0.2
executable run as a black box. The specification, the sources consulted and
the calibration evidence are kept in `development/cleanroom/mrmega/`.

It accepts allele-aligned BETA, positive SE and EAF for each study. Optional N
supplies the sample size and the sample-size-weighted pooled EAF. The reported
BETA and SE describe the intercept. The association P value tests the
intercept and ancestry coefficients jointly with $T+1$ degrees of freedom; the
ancestry heterogeneity test has $T$ and the residual heterogeneity test
$K_v-T-1$. `lnBF` is $(\chi^2_{\mathrm{assoc}}-(T+1)\ln K_v)/2$.

Coefficient SEs scale the inverse weighted information by the residual
weighted sum of squares divided by $K_v-T-1$, without a floor at 1, which
reproduces the official output. A near-perfect fit therefore gives a
near-zero SE, and a Z computed as BETA/SE can be very large. That Z is not
the joint association test behind the reported P.

### Cohort and PC limits

Each fitted variant needs $K_v\ge T+3$ contributing cohorts, the limit the
MR-MEGA documentation states for the number of PCs; the paper's model would
allow $K_v\ge T+2$. [Official software](https://genomics.ut.ee/en/tools)

| Requested PCs | Minimum contributing cohorts | Association degrees of freedom |
| ---: | ---: | ---: |
| 0 | 3 | 1 |
| 1 | 4 | 2 |
| 2 (GWASLab default) | 5 | 3 |

GWASLab keeps the requested PC count. Variants with too few contributing
cohorts carry `SmallCohortCount` when at least one cohort contributes. For a
four-cohort analysis, specify `num_pcs=1` in Python or `--num-pcs 1` on the CLI.

### Ancestry axes

Markers for the axes have MAF of at least `min_maf` in every study, lie on
autosomes, and are thinned to one per 1 Mb bin (the bin's marker with the
largest position). The distance between two cohorts is the mean squared EAF
difference over the markers, treated as a squared Euclidean distance in
classical multidimensional scaling. Explicit marker IDs can replace the
automatic selection.

### Batched weighted regression

Variants with the same contributing cohorts share a design and are fitted
together in blocks; each keeps its own weights $W$ and coefficients. Rank
deficient designs are reported as `collinear`. One million variants in six
cohorts with two axes took 2.5 s in memory, one process, on the macOS arm64
development machine (median of three runs, 2026-12-17).

### Genomic control

Input genomic control divides each study's SEs by $\sqrt{\lambda}$ with
$\lambda=\max\{1,\operatorname{median}(z^2)/0.4549\}$. Output genomic control
divides the association statistic by
$\max\{1,\operatorname{median}(\chi^2_{\mathrm{assoc}})/\operatorname{median}(\chi^2_{T+1})\}$
and leaves SEs, `lnBF` and the heterogeneity tests unchanged, as the official
output does. P values use SciPy's direct upper-tail functions, so they keep
relative precision far below the `1e-14` limit the MR-MEGA documentation
states for its own P values.

## Comparison with official MR-MEGA v0.2

The validation fixture has six allele-aligned cohorts, two ancestry axes and
17 or 18 variants, run with every combination of input and output genomic
control. [Official v0.2 reference output](https://github.com/Cloufield/gwaslab-agent/blob/main/test/golden/mrmega_v02.tsv)

`Comments`, `Effects`, `Nsample`, `Ncohort`, degrees of freedom and pooled EAF
match the official output in all 140 rows. GWASLab deliberately differs from
the official program in the following places. The first two are behaviours of
the official program that no published description explains; the third could
not be observed in the official output.

| Behaviour | Official v0.2 | GWASLab | Effect |
| --- | --- | --- | --- |
| Ancestry markers | Left out the fixture's first variant (position 1,000, alone in its 1 Mb bin), although it passes every documented filter | Keeps every marker that passes the filters | On the fixture (about 15 markers) the axes, coefficients and test statistics change. At genome scale, adding or removing one marker changes the axes by less than $10^{-5}$ |
| Genomic-control median for an odd count | The order statistic just below the median, for input and output GC | The median | Practically identical for genome-wide data; on the 17- and 18-variant fixtures, GC-corrected results differ |
| Output GC when λ < 1 | Not determined (every λ in the reference runs exceeds 1) | λ is floored at 1, so statistics are never inflated | None when λ ≥ 1 |
| P values | `NA` for many odd-df statistics above about 4 and for a zero statistic; documented precision limit about `1e-14` | Upper tail of the χ² statistic from SciPy, accurate far below `1e-14` | Where v0.2 prints a P value above `1e-10`, the two agree within `1e-4` relative |

When the official marker set and genomic-control factors are supplied, all
coefficients, SEs, χ² statistics and `lnBF` agree within a relative `2e-5`
over the eight runs, the precision of the official six-digit output.

### Changes from earlier GWASLab releases

Earlier GWASLab releases (v4 and pre-release v5) reproduced the official
program's marker omission and odd-count median, and applied output GC with
λ < 1, which inflated the association statistic. This implementation keeps
every eligible marker, uses the median and floors output λ at 1. On simulated
data with six cohorts from three ancestries and one million variants, the
association, ancestry and residual statistics changed by a median relative
`3e-4`, and the same variants passed P < `1e-5`.

## Related operations

<!-- entry-points -->

## References

- [Mägi et al. (2017), MR-MEGA](https://pubmed.ncbi.nlm.nih.gov/28911207/).
- [University of Tartu, MR-MEGA v0.2](https://genomics.ut.ee/en/tools).

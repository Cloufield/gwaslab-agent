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

`run_meta_regression` uses the Python implementation bundled with
GWASLab. The merged table supplies study-specific BETA, SE, EAF and N.
It supports genomic control for input SE and association output.
The reported intercept BETA and SE differ in meaning from the
joint association test, which includes the axes.

## Related operations

<!-- entry-points -->

## References

- [Mägi et al. (2017), MR-MEGA](https://pubmed.ncbi.nlm.nih.gov/28911207/).

---
title: Case-case GWAS (CC-GWAS)
definition: Test allele frequency differences between cases of two disorders using their case-control GWAS.
interpretation: The contrast is directional and uses the stated disorder order and effect allele.
ops: [analysis.run_ccgwas]
---

## Model

<!-- external-method -->
CC-GWAS first converts the aligned case-control ORs to effects
$\hat b_A,\hat b_B$ on the standardized observed scale for balanced
case-control ascertainment. It uses two sets of weights for the case-case
contrast. For either weight vector $w$, write

$$
\hat b_{A:B}=w_A\hat b_A+w_B\hat b_B,\qquad
\operatorname{Var}(\hat b_{A:B})=w^\top\Sigma w,
$$

where $\Sigma$ describes the sampling covariance of the two input
estimates. The OLS weighting uses the genetic relationship, prevalence
and sampling parameters for power. The Exact component uses prevalence
information to help control false positives at SNPs with case-control
effects but equal allele frequencies among the two case groups.
<!-- /external-method -->

## GWASLab inputs and output

`run_ccgwas` sends two aligned tables to R `CCGWAS`, with study 1 as A
and study 2 as B. It writes `SNP`, `CHR`, `BP`, `EA`, `NEA`, `FRQ`,
`OR`, `SE`, `P` and `Neff`. OR uses the shared effect allele and SE is
on its log scale. The wrapper forwards `EAF` as `FRQ`. CCGWAS expects
the effect-allele frequency in controls, so use control frequencies
for the input EAF columns. `N_EFF` is passed as `Neff` using the
[four-over-reciprocal convention](effective-sample-size.md).

When only the prevalence $K$ of a disorder is given, the upper and lower
prevalence bounds default to $1.1K$ and $K/1.1$.
The call passes prevalences and bounds, liability
heritabilities, genetic correlation, LDSC cross-trait intercept,
case and control counts and the number of overlapping controls.
Prevalence and LDSC information can come from the study metadata and
earlier regressions when available. The wrapper returns both input paths
and the result prefix. The upstream `.results.gz` contains OLS and
Exact effects, SEs and P values, plus the combined significance flag.

## Interpretation example

For illustrative weights $(0.8,-0.6)$ and effects $(0.10,0.05)$
on the standardized observed scale, the contrast is **0.05** for the
reported allele. Swapping the effect and other allele reverses the sign.
The upstream significance flag uses both component tests, prevalence
sensitivity checks and a filter for differential tagging.

## Related operations

<!-- entry-points -->

## References

- [Peyrot and Price (2021), CC-GWAS](https://doi.org/10.1038/s41588-021-00787-1).
- [CCGWAS input schema and contrast definitions](https://github.com/wouterpeyrot/CCGWAS).

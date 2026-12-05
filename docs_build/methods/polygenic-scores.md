---
title: Polygenic scores
definition: A weighted sum of effect-allele dosages across a scoring model.
interpretation: GWASLab can estimate weights with PRS-CS and score target genotypes with PLINK.
ops: [io.read_prs, analysis.calculate_prs, analysis.run_prscs, analysis.score_pgs, analysis.evaluate_prs]
---

**Definition** A polygenic score combines the genotypes of a target
sample with supplied per-allele weights.

## Scoring and weights

<!-- external-method -->
$$
S_i=\sum_j G_{ij}w_j.
$$

$G_{ij}$ is the dosage of the scored allele for sample $i$ at variant $j$.
$w_j$ is the matching weight on the chosen phenotype or log-odds scale.
When scoring is split by chromosome, GWASLab adds PLINK's
`SCORE1_SUM` and `DENOM` over chromosomes, and computes
`SCORE1_AVG_recal = SCORE1_SUM / DENOM`. Scoring modifiers affect
genotype handling and the denominator. With `--score se`, PLINK propagates
independent per-variant standard errors $s_j$. The standard error of the sum
is $\sqrt{\sum_j (G_{ij}s_j)^2}$. GWASLab combines chromosome-level standard
errors in quadrature and divides by the total effective denominator for the
standard error of the average. Under default mean imputation, PLINK includes
the expected contribution for missing genotypes, so the effective denominator
can differ from the observed allele count. With `no-mean-imputation`, PLINK
omits missing genotypes and reduces the denominator. `score_pgs` uses this
observed-dosage mode. `read_prs` uses supplied score sums when available and
can reconstruct sums from an average and its effective denominator. For PLINK 1
profiles, reconstructing an allele-based average from chromosome files requires
the appropriate denominator. Supply `profile_no_mean_imputation=True` when
the original run used that mode to use `CNT` as the denominator.

PRS-CS estimates posterior weights using summary statistics, reference
LD and continuous shrinkage. It supplies weights for a separate scoring run:

$$
\beta_j\mid\psi_j\sim N\!\left(0,\tfrac{\sigma^2}{n}\psi_j\right),\qquad
\psi_j\sim G(a,\delta_j),\quad \delta_j\sim G(b,\phi).
$$

$\psi_j$ is the local shrinkage of variant $j$ and $\phi$ the global
shrinkage, learned from the data or fixed. A Gibbs sampler updates the
effects one LD block at a time.
<!-- /external-method -->

## Worked example

For dosages **[2, 1]** with weights **[0.20, −0.10]**, the raw
score is **0.30**. If PLINK reports `DENOM=4` for the two diploid
variants, the average score is **0.075**.

## GWASLab implementation

`calculate_prs` matches summary-statistic variants and alleles to the
target genotype files and passes the matching effect allele and BETA (SE in `se` mode) to
PLINK 2 `--score`. `run_prscs` prepares the matched HapMap3 variants and
passes them to an external PRS-CS installation with the LD reference and the target BIM.
The per-sample output feeds directly into `evaluate_prs`. For regression
effects, incremental R² and AUC, liability conversion and quantile-group
calculations, see [Individual PRS evaluation](prs-evaluation.md).

See the [polygenic score guide](../guides/analysis/prs.md) for setup and usage.
Retain the scoring allele and the scale of the weights when comparing scores.

## Related operations

<!-- entry-points -->

## References

- [PLINK 2.0 linear scoring](https://www.cog-genomics.org/plink/2.0/score).
- [Ge et al. (2019), PRS-CS](https://www.nature.com/articles/s41467-019-09718-5).

---
title: Conditional and joint association
definition: Approximate conditional and joint SNP effects using marginal GWAS estimates and reference LD.
interpretation: Conditional significance depends on the adjustment set and how well the reference represents study LD.
methods:
  Phenotypic variance and effective sample size: gwaslab_agent.algorithm.conditional.cojo.phenotype_variance
  Joint SNP effects: gwaslab_agent.algorithm.conditional.cojo.fit_cojo
  Conditional SNP effects: gwaslab_agent.algorithm.conditional.cojo.conditional_cojo
ops: [analysis.run_cojo]
---

## Inputs and modes

Use autosomal marginal BETA, SE, EAF and N plus an ancestry-matched BED
or PGEN reference on the same build. Matching uses SNPID or rsID and
the allele pair, with coordinates checked where available. Reference
genotype columns are oriented to the study EA before estimating signed
covariances. The reference covariance calculation mean-imputes missing
dosages and uses zero cross-covariances between chromosomes or outside
the LD window.

`condition_on` holds a user-specified set fixed and reports `BETA_COND`,
`SE_COND` and `P_COND` for the other variants. `cojo_slct=True` allows
significant conditional candidates to enter and drops SNPs that cease
to meet the selection threshold after refitting. It reports `BETA_JOINT`,
`SE_JOINT` and `P_JOINT` for selected variants.

## Formulas

<!-- formulas -->

## Worked example

Suppose a two-SNP cross-product matrix has diagonal 40 and 60 and
off-diagonal 10, with marginal effects 0.20 and −0.10 and phenotype
variance 1.5. The joint fit solves $B b^J=(8,-6)^\top$, giving
**$b^J=(0.234783,-0.139130)$**. The joint SEs use diagonal entries
60/2300 and 40/2300 of $B^{-1}$.

A singular conditioning set cannot be fitted. GWASLab also keeps GCTA's
pivot rule: the set is rejected when the largest diagonal entry of the
Cholesky factor of the reference genotype covariance exceeds 30 times the
smallest. The covariance is scaled by allele frequency, so this rule can
reject uncorrelated variants whose genotype variances differ by more than
900-fold, such as a common and a very rare variant. A conditional
candidate at or above the reference multiple-R² cutoff has missing
conditional statistics. The [COJO guide](../guides/loci/cojo.md) shows comparisons
for fixed and stepwise modes against GCTA on matched panels.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

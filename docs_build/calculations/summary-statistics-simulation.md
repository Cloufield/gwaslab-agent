---
title: Summary-statistics simulation
definition: Generate synthetic GWAS summary statistics from simulated effects and a reference LD panel.
interpretation: Causal effects propagate through LD, and the seed controls random draws.
ops: [ops.simulate_sumstats_region, ops.simulate_sumstats_global]
---

**Definition** Regional and global simulation generate Z scores directly from
causal effects and a reference genotype panel. They then derive GWAS-style
effect estimates, SEs and P values.

## Panel model

<!-- external-method -->
$$
\operatorname{E}[\mathbf{Z}]=
\operatorname{diag}(\sqrt{\mathbf N_{\mathrm{eff}}})\,R\boldsymbol\beta
\quad\text{for a quantitative trait}.
$$

For $n_{\rm ref}$ reference individuals, the standardized genotype
matrix $X$ gives $R=X^\mathsf{T}X/n_{\rm ref}$. True effects $\beta$
are expressed per standardized genotype. With fixed causal effects, the
panel path adds two independent projections of standard normal noise
through $X^\mathsf{T}/\sqrt{n_{\rm ref}}$. Therefore

$$
\operatorname{Cov}(\mathbf Z)=(\lambda_{\mathrm{param}}^2+\sigma_{\mathrm{strat}}^2)R.
$$

The option `lambda_gc` is $\lambda_{\mathrm{param}}$, the noise **amplitude**
in the implementation. For the null panel path, the variance multiplier
from this option alone is its square. The binary model can additionally
scale the causal mean. Effective N includes the INFO adjustment when used.

GWASLab derives `SE` as $1/\sqrt{N_{\mathrm{eff}}}$, `BETA` as $Z\cdot SE$,
and the two-sided P and MLOG10P as on the [conversion page](z-p-chi-square.md).
<!-- /external-method -->

## Worked example

With two standardized variants, LD $r=0.5$, effect vector $(0.1,0)$
and $N_{\mathrm{eff}}=100$ for both, the expected Z vector is **(1, 0.5)**.
The expected values describe repeated simulation draws. A single draw
also contains correlated noise.

## Implementation

GWASLab samples causal effects and can rescale them to a target genetic
variance. The global route processes chromosome blocks. With
`null_mode="iid_far"`, variants outside the causal LD windows receive
independent null draws. The reference panel, seed, architecture and null
mode affect the resulting summary statistics.

## Related operations

<!-- entry-points -->

## References

- [GWASLab summary-statistics simulation](../SimulateSumstats.md).
- [Zou et al. (2022), the summary-data likelihood and LD](https://doi.org/10.1371/journal.pgen.1010299).

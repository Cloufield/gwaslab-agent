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
from this option alone is its square. Effective N includes the INFO adjustment when used.

GWASLab derives `SE` as $1/\sqrt{N_{\mathrm{eff}}}$, `BETA` as $Z\cdot SE$,
and the two-sided P and MLOG10P as on the [conversion page](z-p-chi-square.md).
<!-- /external-method -->

## Case-control traits

A binary trait uses $N_{\mathrm{eff}}=4/(1/n_{\rm case}+1/n_{\rm ctrl})$,
so `SE` is $1/\sqrt{N_{\mathrm{eff}}}$ and `BETA` is on the
standardized-genotype Z scale, not a log odds ratio. With
`trait_model="linear"` the effects enter the panel model unchanged.

With `trait_model="liability"`, $\beta$ is a liability-scale effect. Let $K$
be the population prevalence (`prevalence=`, default the sample case
fraction), $t_K=\Phi^{-1}(1-K)$ the threshold and $\phi$ the standard
normal density. Under the liability threshold model
$\operatorname{Cov}(x,y)=\phi(t_K)\,b$, and a sample with case fraction
$P$ gives a regression Z with mean
$\sqrt{N}\,b\,\phi(t_K)\sqrt{P(1-P)}/(K(1-K))$. Since
$N P(1-P)=N_{\mathrm{eff}}/4$,

$$
\operatorname{E}[\mathbf Z]=
\operatorname{diag}(\sqrt{\mathbf N_{\mathrm{eff}}})\,R\boldsymbol\beta\,
\frac{\phi(t_K)}{2K(1-K)}.
$$

The factor is 0.798, 0.975 and 1.346 for $K=0.5$, 0.1 and 0.01. It holds
for small effects, as in a GWAS of single variants.

## Panel matching and missing values

Each simulated variant is a panel ALT allele: CHR, POS, NEA = REF and EA = ALT,
with EAF from that ALT's `AF` (0.5 when the panel has no `AF`). An unsplit
multi-allelic record gives one variant per ALT. Genotypes are matched on
POS, REF and ALT, so split multi-allelic records keep their own genotypes and
the dosage of each ALT of an unsplit record counts only copies of that ALT
(GT allele index $k$ for the $k$-th ALT). Without a
`region`, every chromosome is read and simulated separately. A missing call is
set to the variant's observed mean dosage before standardizing, so it adds 0 to
$X$ and $\operatorname{diag}(R)=1$. A variant without a panel match, or
monomorphic in the panel, gets $Z=0$, `BETA` 0 and P 1.

## Worked example

With two standardized variants, LD $r=0.5$, effect vector $(0.1,0)$
and $N_{\mathrm{eff}}=100$ for both, the expected Z vector is **(1, 0.5)**.
With `trait_model="liability"` and $K=0.1$ it is **(0.975, 0.488)**.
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
- [Falconer (1965), the liability threshold model](https://doi.org/10.1111/j.1469-1809.1965.tb00500.x).

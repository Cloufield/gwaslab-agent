---
title: Multi-trait analysis of GWAS (MTAG)
definition: Estimate trait-specific SNP effects using summary statistics from genetically correlated traits.
interpretation: Each result targets one input trait. Gain in precision depends on the assumed genetic and sampling covariances.
ops: [analysis.run_mtag]
---

## Model

<!-- external-method -->
Let $\hat b_j$ be the vector of single-trait GWAS estimates for SNP $j$.
Let $\Omega$ be the genome-wide covariance of true trait effects and
$\Sigma_j$ the SNP's GWAS sampling covariance. For target trait $t$,
set $a=\Omega_{\cdot t}/\Omega_{tt}$ and
$C_j=\Omega-\Omega_{tt}aa^\top+\Sigma_j$. The MTAG estimate is

$$
\hat b_{jt}^{\mathrm{MTAG}}
=\frac{a^\top C_j^{-1}\hat b_j}{a^\top C_j^{-1}a}.
$$

Cross-trait LDSC informs the sampling covariance, including dependence
from overlapping samples. The method uses a common effect covariance
across SNPs. A departure from that assumption can affect the
trait-specific false discovery rate.
<!-- /external-method -->

## GWASLab inputs and output

`run_mtag` sends the aligned wide table to the supplied `mtag.py`.
For each trait it writes rsID as `snpid`, CHR, POS as `bpos`,
EA/NEA as `a1`/`a2`, EAF as `freq`, Z, P and N. Make sure Z follows
the reported effect allele and input traits use compatible builds.
The wrapper passes `n_min` and any requested LD reference,
`perfect_gencov`, `equal_h2`, `no_overlap` and `fdr` options.
It runs MTAG to completion and returns the input file paths and output
prefix; a missing `Z_i`, `P_i`, `EAF_i` or `N_i` column stops before MTAG
runs, and an MTAG failure raises an error. MTAG writes the
trait-specific estimates, SEs and P values under that prefix.

## Interpretation example

With zero cross-trait genetic and sampling covariance, $a$ selects the
target trait alone. Its MTAG estimate equals the input effect. Correlated
traits can change both the estimate and its precision. The example
illustrates the formula.

## Related operations

<!-- entry-points -->

## References

- [Turley et al. (2018), MTAG](https://pmc.ncbi.nlm.nih.gov/articles/PMC5805593/).
- [MTAG implementation and options](https://github.com/omeed-maghzian/mtag).

---
title: LD Score regression
definition: Regress association statistics on reference LD scores to estimate SNP heritability or genetic covariance.
interpretation: The weighted slope carries the genetic signal under the model.
ops: [analysis.compute_ld_scores, analysis.estimate_h2_by_ldsc, analysis.estimate_rg_by_ldsc, analysis.estimate_partitioned_h2_by_ldsc, analysis.estimate_h2_cts_by_ldsc]
---

**Definition** LD Score regression measures how association statistics vary
with the number and strength of nearby correlations tagged by each SNP.

## Model

<!-- external-method -->
$$
\operatorname{E}[\chi_j^2]=a+\frac{N h_{\mathrm{SNP}}^2}{M}\ell_j,\qquad
\ell_j=\sum_k r_{jk}^2 .
$$

In the simplified univariate model with uniform sample size $N$,
$M$ is the number of SNPs in the heritability model, $a$ is the intercept
including the null baseline, and $\ell_j$ is the reference LD score.
GWASLab supports annotation-specific LD scores for partitioning heritability
and testing focal cell-type-specific annotations.

Cross-trait LDSC uses products of aligned signed Z scores to estimate
genetic covariance $\mathrm{cov}_g$. Genetic correlation is
$r_g=\mathrm{cov}_g/\sqrt{h_1^2h_2^2}$. The cross-trait intercept accounts
for contributions such as sample overlap under the model.
<!-- /external-method -->

## Interpretation example

In the simplified equation, a slope of 0.02 with $M=N$ corresponds to
$h_{\mathrm{SNP}}^2=0.02$. Genetic covariance 0.06 and heritabilities
0.20 and 0.45 correspond to **$r_g=0.20$**. These examples convert
already estimated quantities.

## GWASLab implementation

The Python wrapper normalizes column names and uses supplied Z or
derives it from BETA and SE. It passes summary statistics, regression
weights and reference LD score files to the bundled LDSC implementation.
Check the reference build and population, allele alignment for cross-trait
analyses, intercept constraints and any liability-scale conversion.

Input needs SNP IDs (rsID) and a per-SNP sample size N for every trait;
without either, GWASLab stops with an input error. N is read as a float
(not truncated), and rows with a missing N are dropped and counted in the
log. For every input, rows repeating an earlier SNP ID are dropped and
counted, keeping the first, as in upstream LDSC. A liability-scale result
needs both the sample and the population prevalence; giving only one is a
usage error.

## Computing LD scores

`compute_ld_scores` builds the reference LD scores from a PLINK panel. For SNP
$j$ and annotation $c$,

$$
\ell_{jc}=\sum_{k:\,|x_j-x_k|\le w} a_{kc}\,\tilde r_{jk}^2,\qquad
\tilde r^2=r^2-\frac{1-r^2}{n-2},
$$

where $x$ is the position in cM, kb or SNP index, $w$ the window, $a_{kc}$ the
annotation (1 without one), $n$ the number of samples and the sum includes $k=j$.
Genotypes are hardcalls standardized per SNP after setting missing calls to the
SNP mean, with the variance divided by $n$. SNPs with MAF not above `maf`
(0 by default) and SNPs whose samples are all heterozygous or missing are
dropped before the calculation. `.l2.M` sums each annotation over the SNPs kept
and `.l2.M_5_50` over those with MAF above 0.05. These conventions are those of
LDSC 1.0.1 `--l2`.

LDSC 1.0.1 processes SNPs in chunks of 50 and pairs every SNP of a chunk with all
SNPs from the window start of the chunk's first SNP, rounded down to a multiple
of 50. It therefore counts some pairs up to 98 SNPs outside the window, and its
result changes with `--chunk-size`. The default `window_mode="exact"` sums
exactly the pairs inside each SNP's window, so `chunk_size` affects only speed
and memory. `window_mode="ldsc"` sums the same pairs as LDSC 1.0.1 with its
default chunk size, to reproduce published LD score files.

The calculation correlates each pair in the window once and adds it to both
SNPs. When `print_snps` keeps a small part of the panel, or the annotations are
nonzero on few SNPs (gene-set annotations), it instead correlates only the
reported SNPs with the annotated SNPs in their windows, whichever needs fewer
SNP pairs. Both give the same scores. On a 1000 Genomes EAS region (15,208 SNPs,
504 samples, 1 Mb window), reporting 12% of the SNPs took 2.5 times less time,
a 10% annotation 2.4 times less, and both together 10 times less.

The tests compare both modes with a port of the LDSC 1.0.1 loop and with
brute-force sums over the full correlation matrix, to `1e-9`
(`test/algorithm/test_ld_ldscore.py`, `test/analysis/test_ldscore.py`).

## Comparison with LDSC 1.0.1

The original LDSC and GWASLab used the same four simulated traits, up to
6,000 SNPs per fit, and 200 jackknife blocks. Both read the same signed
Z scores, alleles, integer sample sizes, LD scores and regression weights.
The panels cover observed-scale heritability and intercepts for each
trait, and genetic correlation for all six trait pairs, with their SEs.
Retained SNP counts matched in all ten fits. The largest difference from
the rounded upstream log values was below `5 × 10⁻⁵`.
The comparison runs in the test suite (`test/analysis/test_ldsc_inputs.py`).

These upstream behaviours are kept:

- Genetic correlation does not use the two-step estimator by default (the
  upstream check compares a per-trait intercept list with `None`).
- The LD score condition-number check receives column names, not the LD
  score matrix, so it never triggers.
- With overlapping annotations, the overlap matrix is not reduced when
  zero-variance annotations are dropped.
- Chromosomes missing from per-chromosome LD score files are skipped.
- Cell-type-specific P values are one-sided (enrichment > 0).

GWASLab differs from upstream as follows:

- Least squares use `numpy.linalg.lstsq(..., rcond=None)`.
- NumPy floating-point errors raise only inside LDSC calls; upstream sets
  `np.seterr` for the whole process.
- `munge=False` is the default: the input is not munged unless asked.
- `munge=True` also excludes the HLA region and the sex chromosomes, which
  upstream `munge_sumstats.py` does not.
- Genetic correlation converts heritability to the liability scale only when
  every trait has both prevalences; the table then has `h2_liab` and
  `h2_liab_se` columns instead of `h2_obs` and `h2_obs_se`.
- N is kept as a float and rows without N are dropped, where upstream reads N
  from the munged file; duplicate SNP IDs are dropped for every input.
[Original LDSC source at commit 2fdeeb3](https://github.com/bulik/ldsc/tree/2fdeeb3b44379408794154993dbd6101b8946b7e)

![GWASLab versus LDSC 1.0.1 for observed-scale heritability, LDSC intercepts, genetic correlations and their standard errors.](../images/calculations/ldsc-v101-agreement.png)

From a source checkout with `gwaslab-agent[viz]` installed, run
`python scripts/plot_port_agreement.py ldsc` to use the saved official results.
[Official reference values](https://github.com/Cloufield/gwaslab-agent/blob/main/test/golden/ldsc_v101.tsv)

To regenerate the reference, check out the linked LDSC commit and use its
Python 2.7 environment for the upstream runs. Run the other commands in the
GWASLab environment.
[LDSC environment](https://github.com/bulik/ldsc/blob/2fdeeb3b44379408794154993dbd6101b8946b7e/environment.yml)

```bash
python scripts/ldsc_agreement.py prepare --work-dir /tmp/gwaslab-ldsc-comparison
sh /tmp/gwaslab-ldsc-comparison/run-official.sh /path/to/python2.7 /path/to/ldsc/ldsc.py
python scripts/plot_port_agreement.py ldsc --results-dir /tmp/gwaslab-ldsc-comparison
```

## Related operations

<!-- entry-points -->

## References

- [Bulik-Sullivan et al. (2015), LD Score regression](https://pubmed.ncbi.nlm.nih.gov/25642630/).
- [Bulik-Sullivan et al. (2015), an atlas of genetic correlations](https://pubmed.ncbi.nlm.nih.gov/26414676/).
- [Finucane et al. (2015), partitioning heritability](https://doi.org/10.1038/ng.3404).

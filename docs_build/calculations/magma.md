---
title: MAGMA gene and gene-set analysis
definition: Aggregate SNP association evidence by gene with LD and test for enrichment across genes.
interpretation: Gene-level evidence depends on the annotation and the reference LD. A competitive gene-set result is relative to other genes.
ops: [analysis.run_magma]
---

## Model

<!-- external-method -->
With SNP association P values, the default MAGMA SNP-wise mean test
uses squared normal scores. For the $m_g$ SNPs mapped to gene $g$,

$$
T_g=\frac{1}{m_g}\sum_{j\in g}F_{\chi^2_1}^{-1}(1-P_j).
$$

The gene-level tail uses reference LD to account for correlated SNP
statistics. The optional gene-set analysis compares the association
scores of genes in the set with those of other genes, accounting for
gene-level covariates and gene–gene correlations.
<!-- /external-method -->

## GWASLab inputs and output

`run_magma` exports the chosen variant ID as `SNP` with `CHR` and `POS`
for `--annotate`, then exports `SNP`, `P` and `N` for `--pval` with
`ncol=N`. Each file drops only rows missing one of its own columns. Annotation uses the supplied gene coordinates and upstream
and downstream windows in kilobases. The LD panel is a PLINK BED prefix.
P values are unsigned, so swapping effect alleles preserves the gene
test input. Use consistent variant IDs and coordinate builds.

The wrapper returns `.genes.annot`, `.genes.out` and `.genes.raw`
paths. When given a gene-set annotation, it runs `--gene-results`
on the raw gene results and also returns `.gsa.out`. Gene-level P and
competitive gene-set P test different hypotheses. The MAGMA steps stop
at the first failing step, and a failure raises an error.

## Interpretation example

Two mapped SNPs with chi-square statistics 4 and 0 give a mean of **2**.
The gene P also depends on their reference LD, even with those same two
marginal statistics.

## Related operations

<!-- entry-points -->

## References

- [de Leeuw et al. (2015), MAGMA](https://doi.org/10.1371/journal.pcbi.1004219).
- [MAGMA author manual, SNP-wise models](https://ibg.colorado.edu/cdrom2021/Day10-posthuma/magma_session/manual_v1.09a.pdf).

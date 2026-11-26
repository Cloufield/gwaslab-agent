---
title: Single-cell disease relevance score (scDRS)
definition: Test whether a cell expresses GWAS-prioritized genes more strongly than matched control gene sets.
interpretation: Cell-level P measures expression enrichment against the empirical control distribution.
ops: [analysis.run_scdrs, analysis.run_magma]
---

## Model

<!-- external-method -->
For cell $c$, let $X_{cg}$ be expression of gene $g$ and $w_g$ its
scDRS weight. The raw score over selected genes $G$ is

$$
S_c^{\mathrm{raw}}
=\frac{\sum_{g\in G}w_g X_{cg}}{\sum_{g\in G}w_g}.
$$

With MAGMA input, the weight combines the gene association Z score
with an inverse technical-noise SD factor. scDRS selects control gene
sets matched on expression properties, normalizes disease and control
scores, and compares the normalized disease score with the pooled
empirical null.
<!-- /external-method -->

## GWASLab inputs and output

`run_scdrs` uses gene Z scores, for example from [MAGMA](magma.md), and
an annotated single-cell expression `.h5ad`. Each Z score measures
association evidence for a gene. The wrapper can run
`munge-gs` with `--weight zscore --n-max 1000` and `compute-score` with
1,000 matched control sets. It forwards gene-set and expression species
and the data filter and raw-count flags. Optional downstream analysis
uses the requested cell-group annotation or gene analysis.

The result lists the gene-set file and output folder. The upstream
scoring outputs contain per-cell normalized scores and empirical P
values. Interpret these within the dataset and supplied gene set.
Downstream analysis reads `<out_folder>/<trait>.full_score.gz`, the file
`compute-score` writes, with the trait from the gene-set file (or from the
Z-score file header when `munge-gs` runs in the same call); several traits
use the scDRS `@` wildcard. The steps run in one script that stops at the
first failing step, and a failure raises an error.

## Interpretation example

For two genes with expressions 3 and 1 and weights 2 and 1, the raw
score is **$7/3$**. The empirical P is evaluated after normalization
against matched controls.

## Related operations

<!-- entry-points -->

## References

- [Zhang et al. (2022), scDRS](https://pmc.ncbi.nlm.nih.gov/articles/PMC9891382/).
- [scDRS score output fields](https://martinjzhang.github.io/scDRS/reference/scdrs.score_cell.html).

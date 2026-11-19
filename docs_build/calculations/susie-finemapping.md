---
title: SuSiE fine-mapping
definition: Fine-map a locus with multiple single-effect components and signed LD.
interpretation: PIP combines evidence across fitted effects, while each credible set summarizes one signal.
ops: [analysis.run_susie_rss, analysis.run_multisusie_rss, analysis.run_mesusie, analysis.calculate_ld_matrix, analysis.calculate_ld_matrix_multi]
---

**Definition** Sum of Single Effects models a locus with a sum of
effects, each of which selects one candidate variant. RSS uses summary
statistics and a signed LD correlation matrix.

## Model

<!-- external-method -->
$$
\boldsymbol b=\sum_{\ell=1}^{L}\boldsymbol b_\ell,\qquad
\mathrm{PIP}_j\approx 1-\prod_{\ell}(1-\alpha_{\ell j}).
$$

$\boldsymbol b_\ell$ has one nonzero entry and $\alpha_{\ell j}$ is the
approximate posterior probability of assigning component $\ell$ to
variant $j$. The product formula describes the variational PIP over the
included components. Per-component credible sets accumulate assignment
probability and may be filtered by LD purity.

MultiSuSiE uses cohort-specific summary statistics and LD matrices with
correlated effect priors across populations. MESuSiE is another
multi-ancestry model with its own effect-sharing assumptions.
<!-- /external-method -->

## Interpretation example

If two included components assign variant $j$ probabilities 0.6 and 0.2,
its combined PIP under the product formula is **0.68**. A credible set
targets a single component; it is defined using that component's weights.

## GWASLab implementation

- `run_susie_rss` fits SuSiE-RSS on per-locus inputs using BETA and SE or Z,
  a sample size and signed LD. It collects PIP and credible-set results and
  draws the `kriging_rss` LD-consistency plot. The default backend is a
  built-in NumPy translation of `susieR::susie_rss` (susieR 0.14.2, PIPs
  within 10⁻⁷ of susieR); `backend="R"` calls susieR through Rscript.
- `run_multisusie_rss` calls bundled Python MultiSuSiE code with per-study
  signed LD, BETA, SE, sample sizes and prior correlation options.
- `run_mesusie` calls the R MESuSiE implementation using two studies.

Align variant order and effect-allele coding between the locus table
and every LD matrix. Sample sizes, ancestry and LD quality affect the fit.

## Related operations

<!-- entry-points -->

## References

- [Zou et al. (2022), SuSiE RSS](https://doi.org/10.1371/journal.pgen.1010299).
- [MultiSuSiE](https://pmc.ncbi.nlm.nih.gov/articles/PMC13091671/).
- [MESuSiE](https://doi.org/10.1038/s41588-023-01604-7).

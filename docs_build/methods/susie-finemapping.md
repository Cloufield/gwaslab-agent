---
title: SuSiE fine-mapping
definition: Fine-map a locus with multiple single-effect components and signed LD.
interpretation: PIP combines evidence across fitted effects, while each credible set summarizes one signal.
ops: [analysis.run_susie_rss, analysis.run_multisusie_rss, analysis.run_mesusie, analysis.get_cs_lead, analysis.calculate_ld_matrix, analysis.calculate_ld_matrix_multi, analysis.extract_ld_matrix]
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
  Without `n`, the sample size is the floor of the mean non-missing N of the
  locus file; a locus file without any N is an input error, as is a missing
  or non-finite BETA, SE or Z. `calculate_ld_matrix` leaves such variants out
  of the exported locus ($[x-w, x+w)$ around the lead) and its LD matrix.
- `run_multisusie_rss` passes validated per-study signed LD, BETA, SE, sample
  sizes and prior correlation options to the separately installed MultiSuSiE Python package.
- `run_mesusie` calls the R MESuSiE implementation using two studies.

All three methods check the signed LD declaration, effect-allele coding, SNP
order and matrix values before fitting. MESuSiE and MultiSuSiE also compare
variant order and alleles across studies. SuSiE RSS's `kriging_rss` diagnostic
then compares observed and LD-predicted z-scores. [Shared checks, legacy file lists and missing values](../GenomicIO.md#validate-ld-for-fine-mapping)

## Comparison with susieR 0.14.2

GWASLab and susieR fitted the same 40-SNP synthetic locus with signed LD,
once with `n=10,000` and once with `n` omitted. The saved reference PIPs have
eight decimal places. Values below half a unit at that precision appear as
zero. The axes are logarithmic away from zero and linear below `10⁻⁸`. Both
implementations returned the same two singleton credible sets in each fit.

![Paired SuSiE-RSS PIPs for 40 SNPs with and without the sample size. Values track the identity line and both credible sets match.](../images/calculations/susier-agreement.png)

From a source checkout with `gwaslab-agent[viz]` installed, run
`python scripts/plot_port_agreement.py susie`.
[Synthetic locus and R reference PIPs](https://github.com/Cloufield/gwaslab-agent/blob/main/test/_support/susie_case.py)

## Credible-set leads

`get_cs_lead` selects the variant with the highest PIP within each
`STUDY`, `LOCUS` and positive `CREDIBLE_SET_INDEX`. It uses the posterior
values from the fitted model or supplied PIP table.

## Related operations

<!-- entry-points -->

## References

- [Zou et al. (2022), SuSiE RSS](https://doi.org/10.1371/journal.pgen.1010299).
- [MultiSuSiE](https://pmc.ncbi.nlm.nih.gov/articles/PMC13091671/).
- [MESuSiE](https://doi.org/10.1038/s41588-023-01604-7).

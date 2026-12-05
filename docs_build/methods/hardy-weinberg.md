---
title: Hardy–Weinberg equilibrium
definition: An exact test using weights $w(h)$ for the feasible heterozygote counts at one locus.
interpretation: A small P indicates departure from equilibrium. GWASLab accepts upstream HWE P values.
ops: [io.load, io.save, ops.filter_value, qc.check_sanity]
---

**Definition** The Hardy–Weinberg equilibrium (HWE) test uses diploid genotype counts
at a biallelic locus. The null genotype proportions at allele frequencies
$p$ and $1-p$ are $p^2$, $2p(1-p)$, and $(1-p)^2$. Record which samples and
calls the upstream tool included, especially when comparing studies.

## Exact test and mid-p

<!-- external-method -->
$$
w(h)=\frac{n!\,2^h}{n_{AA}!\,h!\,n_{BB}!}.
$$

Let $n$ be the number of called diploid genotypes, $b$ the number of copies
of allele B, and $h$ a possible number of heterozygotes. The homozygote counts
are $n_{BB}=(b-h)/2$ and $n_{AA}=n-n_{BB}-h$. Given $n$ and $b$, each
feasible table has probability proportional to its weight $w(h)$.

Normalize the weights over feasible $h$. The probability-ordering
two-sided exact P sums probabilities of tables at most as probable as the
observed table. The mid-p convention subtracts half the probability of the
observed table from that exact P. PLINK `--hardy` computes the report from
genotype calls. Choose the `midp` option explicitly when that convention
is required.
<!-- /external-method -->

## Worked example

Counts $(n_{AA},n_{AB},n_{BB})=(3,0,3)$ give six B copies in six
individuals. The feasible heterozygote counts are 0, 2, 4 and 6. Only
the observed table has probability at most its own probability. The
exact P is $5/231\approx 0.02164502$ and mid-p is
$5/462\approx 0.01082251$.

## Using HWE results in GWASLab

GWASLab accepts an upstream `HWE_P` column. A tabular GWASLab-format file
containing that header keeps it with `gl.load(path, fmt="gwaslab")`, as it
keeps every reserved column; other formats select it with `other=["HWE_P"]`.
The reserved column has
canonical type `float64` and represents a probability in $[0,1]$.
GSF preserves the loaded values, including missing entries. Use
`ss.filter_value(expr="HWE_P < 0.05")` to select rows below a chosen cutoff.

The current GWASLab API exposes the supplied field for storage and filtering.
Compute a new HWE P value with a genotype tool such as PLINK. `check_sanity`
can leave an out-of-range value in this supplied column. An imported
`HWE_P` carries no exact-versus-mid-p indicator, so retain that provenance
with the source results.

## Related operations

<!-- entry-points -->

## References

- [Wigginton, Cutler & Abecasis (2005)](https://pubmed.ncbi.nlm.nih.gov/15789306/).
  A note on exact tests of Hardy–Weinberg equilibrium.
  American Journal of Human Genetics, 76(5), 887–893.
- [PLINK 2.0 Hardy–Weinberg exact test report](https://www.cog-genomics.org/plink/2.0/basic_stats#hardy).

---
title: LD clumping
definition: Select index variants by significance and assign nearby LD-correlated variants to them.
interpretation: Lead membership depends on the association statistic, LD reference, window and cutoff.
methods:
  Greedy index and member selection: gwaslab_agent.algorithm.population.clumping.assign_clumps
ops: [analysis.clump, analysis.clump_multi]
---

## Thresholds and inputs

An index candidate has $P\le p_1$ on both backends, so a variant with
$P=p_1$ exactly can lead a clump; the PLINK 2 backend passes
variants with $P\le\max(p_1,p_2)$ to PLINK. With `scaled=True` the
same rule is applied in `MLOG10P` units ($\ge -\log_{10}p_1$),
preserving the ranking of representable log probabilities even when
raw P underflows. The PLINK 2 backend passes X, Y and MT (GWASLab codes
23, 24 and 25) to PLINK by name, because PLINK reads code 25 as XY. The built-in backend
uses the first eligible lead in increasing P order, with reference
order breaking ties. `clump_p2` sets the inclusive reporting threshold
for `SP2`. `TOTAL` and the report's P-value bins also count assigned
members above that threshold.

Use a matching genotype reference. The built-in backend uses biallelic
autosomal variants and founder genotypes. Available phase is used for
haplotype LD, and unknown phase is estimated from the available calls.
The [LD topic](linkage-disequilibrium.md) describes the distinction
between haplotype and dosage correlation.

## Formula

<!-- formulas -->

## Worked example

Two variants 999 bp apart have $P=10^{-10}$ and $P=10^{-7}$, with
$r^2=0.25$. Set $p_1=10^{-8}$, $p_2=10^{-6}$ and the radius to
1 kb. At an LD cutoff of 0.20, the second variant appears in the first
variant's `SP2`. At a cutoff of 0.25 it is unassigned. The first variant
remains the sole eligible index in both cases. The window is
$|\Delta x|<1000\,k$ for a radius of $k$ kb, as in PLINK 2, so at
exactly 1,000 bp apart the second variant is outside the window and
unassigned at either cutoff.

`clump_multi` uses the first study's significance. For paired studies,
`require_outcome=True` filters candidates to finite outcome BETA and
positive finite SE before clumping so the returned leads can be passed
to [two-sample MR](two-sample-mr.md). The offline comparison checks
native and PLINK 2 reports for hard calls, phases and dosages. See
[Clumping](../Clumping.md) for backend and CLI options.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

---
title: SMR and HEIDI
definition: Test a molecular QTL association with a GWAS trait and compare ratios across nearby instruments.
interpretation: The SMR effect is in GWAS effect units per molecular trait unit. HEIDI measures heterogeneity among the ratios.
methods:
  Single-instrument SMR: gwaslab_agent.algorithm.core.smr_statistics.smr_wald
  HEIDI ratio covariance: gwaslab_agent.algorithm.core.smr_statistics.heidi_p
ops: [analysis.run_smr]
---

## Variant selection and alignment

Match the GWAS and QTL by build, chromosome, position and allele pair.
The GWAS effects, frequencies and LD are oriented to the QTL effect
allele. Binary GWAS effects use log odds. The strongest eligible QTL
in the probe's cis window supplies the SMR ratio. By default the window
extends 2,000 kb in each direction and the lead requires $P_{\mathrm{QTL}}\le5\times10^{-8}$.
Aligned frequency differences can exclude variants when comparable EAFs are available.

## Formulas

<!-- formulas -->

## HEIDI instruments and missing results

HEIDI uses significant QTLs in the cis window and signed LD from BED,
PGEN or a signed LD bundle. It first limits the candidate pool, filters
by LD to the anchor and prunes highly correlated pairs. The default
anchor LD interval for the other instruments is $0.05\le r^2\le0.9$ and the
test needs 3–20 retained SNPs, including the anchor. Pruning visits the
candidates from the strongest QTL down, as in PLINK clumping, and drops a
candidate whose $r^2$ with an already retained one exceeds 0.9, so the
stronger instrument of a high-LD pair is kept. The SMR documentation
gives the thresholds but not which member of a pair is removed. A small HEIDI P
indicates that the ratios vary more than expected under the common-ratio
model. The shared-signal interpretation allows both mediation and pleiotropy.

`HEIDI_STATUS` reports `ok`, `disabled`, `insufficient_snps`, `invalid_ld`
or `numerical_failure`. The last four statuses have missing `P_HEIDI`
and `N_HEIDI`. With `heidi=False` the SMR estimate is available without LD.

## Worked example

For QTL BETA 0.50 and SE 0.08, and GWAS BETA −0.20 and SE 0.04, the
SMR effect is **−0.40** with SE **0.10245** and P about **$9.45\times10^{-5}$**.
The signed-LD fixture checks allele reversals, a shared signal, a
heterogeneous signal and a probe with too few instruments. A separate
fixture compares the native BED and BESD route with SMR 1.4.3: the SMR
columns agree within a relative `5e-6`, and HEIDI reaches the same
SNP counts and decisions. HEIDI P values differ because GWASLab computes
the tail exactly above $10^{-6}$ and keeps the stronger instrument when
pruning. The native code was written from the published method and the
SMR documentation, not from the SMR program's source code.
See the [SMR guide](../guides/analysis/smr.md) for input formats and commands.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

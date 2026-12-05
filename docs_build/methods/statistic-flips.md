---
title: Statistic flips
kind: procedure
definition: Rewrite every allele-dependent column for the other allele when EA and NEA are swapped, so that the statistics still describe the reported effect allele.
interpretation: Signed effects change sign, ratios are inverted and frequencies complemented. Tests of association (SE, P, chi-square) do not depend on which allele is the effect allele and stay unchanged.
implementation:
  - gwaslab_agent.qc.flip.flip_stats
  - gwaslab_agent.qc.flip.flip_allele_stats
  - gwaslab_agent.schema.headers.flip_plan
ops: [qc.flip_allele_stats, harmonize.harmonize]
---

**Definition** An additive association estimate describes the change per
copy of the effect allele. Counting the other allele instead gives the same
model with the opposite sign: $\beta_{\mathrm{NEA}}=-\beta_{\mathrm{EA}}$,
and on the ratio scale $\mathrm{OR}_{\mathrm{NEA}}=1/\mathrm{OR}_{\mathrm{EA}}$.
When [reference alignment](reference-alignment.md) swaps EA and NEA, every
column that names the effect allele must change with it.

## Rule

The rule for each column comes from its schema header:

| Columns | New value |
| --- | --- |
| EA, NEA; EAC, NEAC | Swapped |
| BETA, Z, T, DAF | $-x$ |
| BETA_95L, BETA_95U | $[-U,\,-L]$ |
| OR, HR | $1/x$ |
| OR_95L/U, HR_95L/U | $[1/U,\,1/L]$ |
| EAF, NEAF | $1-x$ |
| DIRECTION | `+` and `-` exchanged, `?` kept |
| SE, P, MLOG10P, CHISQ, MAF, N, INFO, F, SNPR2 | Unchanged |

$L$ and $U$ are the old lower and upper bounds. Every old value is read
before any column is written, so each new bound comes from the opposite old
bound. A bound whose opposite is absent becomes missing, because its new
value cannot be computed. Study suffixes are kept: `BETA_95L_2` reads
`BETA_95U_2`.

`flip_allele_stats` applies the rule to the rows whose STATUS records a
correction, in this order:

1. `align` `rc` or `rc_flip`: reverse-complement EA and NEA.
2. `align` `flip` (from the FASTA check) or `rc_flip`: flip as above and add
   `fixed` `swapped`.
3. Indels, and SNPs produced by normalization, whose orientation panel
   allele frequencies show to be reversed (`align` `flip` from `panel_af`):
   flip as above and add `fixed` `swapped`.
4. Palindromic SNPs inferred to be on the reverse strand: flip the statistics
   but keep EA and NEA, then add `fixed` `strand_flipped`.

Step 4 keeps the labels because, for a palindromic SNP, correcting the strand
and keeping NEA on the reference cancel out. A reported T/A on the reverse
strand is A/T on the forward strand; swapping it back to T/A, so that NEA is
again the reference base A, restores the reported labels and leaves the
statistics flipped. DAF, the study minus the panel frequency of the EA label,
becomes $\mathrm{DAF}+(1-2\,\mathrm{EAF})$ with the old EAF, because the
panel frequency stays tied to the unchanged label.

<!-- implementation -->

## Worked example

A study reports EA = A, NEA = G at a site whose reference base is A, so EA is the
reference allele and the alleles are swapped:

| Column | Reported | After the flip |
| --- | --- | --- |
| EA/NEA | A/G | G/A |
| BETA | 0.1 | −0.1 |
| OR (95% CI) | 1.105171 (1.062580, 1.149470) | 0.904837 (0.869966, 0.941106) |
| EAF | 0.3 | 0.7 |
| DIRECTION | `+-?+` | `-+?-` |
| SE, P | 0.02, 0.001 | 0.02, 0.001 |

The new lower bound 0.869966 is $1/1.149470$, the old upper bound.

## Related operations

<!-- entry-points -->

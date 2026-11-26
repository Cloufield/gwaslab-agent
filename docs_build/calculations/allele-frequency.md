---
title: Allele frequency
definition: Effect-allele and minor-allele frequencies and their comparison with a reference panel.
interpretation: Orient frequencies to the same allele before comparing them across datasets.
methods:
  Minor-allele frequency from effect-allele frequency: gwaslab_agent.algorithm.core.conversions.eaf_to_maf
ops: [qc.fill_data, harmonize.check_af, harmonize.infer_af]
---

**Definition** `EAF` tracks a named effect allele. `MAF` tracks the
less common allele in a population. Frequency differences use
the same named allele in the study and the reference.

## Formula

<!-- formulas -->

## Reference-based routes

Let $q$ be ALT frequency in a biallelic reference record. Once the
alleles are matched, use $q_{\mathrm{EA}}=q$ for ALT and $1-q$ for REF.

| Operation | Result |
| --- | --- |
| `check_af` | `DAF` is $p_{\mathrm{study}}-q_{\mathrm{EA}}$. When the annotation indicates a flip, GWASLab complements the annotated ALT frequency. |
| `infer_af` | Eligible missing EAF values are taken from the effect-oriented reference frequency. |
| `fill_data(cols=["EAF"])` | Retains the study MAF magnitude $m$. It uses the reference to choose $1-m$ when $q_{\mathrm{EA}}\ge0.5$, and $m$ otherwise. |

## Worked example

A study EAF of 0.8 gives **MAF 0.2**. At a matching VCF record with ALT
frequency 0.25 and EA equal to REF, the reference EAF is 0.75 and the difference
is **0.05**. If the study reports only MAF 0.2, the MAF-based route uses the
reference orientation to reconstruct EAF 0.8. The two inference routes can
therefore give different values.

Missing panel matches leave the frequency difference or inferred EAF missing.
Check the build, allele pairing and reference population before interpreting a
large difference. Near 0.5, finite-sample differences can change which allele
the reference calls minor.

## Boundary behavior

- An EAF outside $[0,1]$ gives a missing MAF; `check_sanity` flags such rows.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

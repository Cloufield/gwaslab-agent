---
title: Linkage disequilibrium
definition: The signed correlation between paired allele dosages and its square.
interpretation: High r² indicates strong LD in either direction.
methods:
  Signed dosage correlation and squared LD: gwaslab.viz.prepare.region.ld_r2
ops: [viz.plot_region, analysis.get_proxy, ops.get_ld_matrix_from_vcf, analysis.calculate_ld_matrix]
---

**Definition** Dosage LD measures correlation between paired allele dosages.
Use a reference panel with the appropriate build, variants and samples.
For two biallelic variants, retain the individuals with observed dosages
at both loci. An allele dosage is a count or expected count of the reported
allele. Phased haplotype LD uses correlations of alleles across haplotypes.
PLINK exposes the phased and unphased calculations as separate modes.

## Formula

<!-- formulas -->

## GWASLab routes

| Route | Output and conventions |
| --- | --- |
| Regional plot with `ld_vcf` | The squared correlation with each lead, used for point coloring. |
| `get_proxy` | `RSQ` from the squared Rogers–Huff genotype-count correlation. The current threshold uses a strict `RSQ > ld_threshold` comparison. |
| `get_ld_matrix_from_vcf` | Squared Rogers–Huff correlations for all matched variants. Use the returned matched table for row and column order. |
| `calculate_ld_matrix` | The fine-mapping wrapper invokes PLINK 1 on a BED panel with the requested `r` or `r2` mode. Signed `r` depends on the alleles used to code each variant. |

## Worked example

Dosages `[0, 0, 1, 1, 2, 2]` and `[2, 2, 1, 1, 0, 0]` give
$r=-1$ and $r^2=1$. For `[0, NA, 1, 2, NA, 1]` paired with the
first variant, the jointly observed dosages are `[0, 1, 1, 2]` and
`[0, 1, 2, 1]`. They give $r=0.5$ and $r^2=0.25$.

## Boundary behavior

- LD is undefined when either paired vector is constant. The regional LD
  calculation and the VCF matrix produced missing values for the
  monomorphic test variant.
- The regional plot excludes missing calls pair by pair. The proxy and VCF
  matrix paths currently convert missing calls to zero ALT dosage through
  scikit-allel's default. That turns the example's `0.25` into approximately
  `0.075` in those paths and can change which variants pass an LD cutoff.
- The VCF matrix can raise an indexing error when exactly one variant
  matches. At a position with only one VCF record, the matrix route can
  accept a row whose alleles disagree with the record. Verify alleles in
  the returned matrix table against the reference when using this route.
- Near the start of a chromosome, `get_proxy` can send a negative start to
  the VCF reader when its search window extends below position 1.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

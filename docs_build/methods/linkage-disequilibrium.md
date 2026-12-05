---
title: Linkage disequilibrium
definition: The signed correlation between paired allele dosages and its square.
interpretation: High r² indicates strong LD in either direction.
methods:
  Signed dosage correlation: gwaslab_agent.ops.ld._dosage_r
  Squared LD for regional plots: gwaslab_agent.viz.prepare.region.ld_r2
ops: [viz.plot_region, analysis.get_proxy, ops.get_ld_matrix_from_vcf, analysis.calculate_ld_matrix, analysis.calculate_ld_matrix_multi, analysis.extract_ld_matrix, analysis.extract_with_ld_proxy]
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
| `calculate_ld_matrix` | Use PLINK to export aligned per-locus summary statistics and LD from BED, PGEN, VCF or BGEN genotypes. The requested statistic is signed `r` or squared `r2`. |
| `calculate_ld_matrix_multi` | Align variants across studies and export the shared order with the study-specific or shared LD sources. |
| `extract_ld_matrix` | Slice precomputed LD to the variants in each locus and write the matched sumstats and matrix. |
| `extract_with_ld_proxy` | Replace a requested variant that is absent from study 2, or has missing or invalid study-2 BETA/SE, by the variant with valid BETA/SE in both studies and the highest `RSQ` above `ld_r2` (ties: nearer, then lower position). |

For fine-mapping, keep LD matrix order tied to the matching variant table.
Reversing the counted allele of one variant reverses its signed correlations.
See [LD inputs and validation](../GenomicIO.md#validate-ld-for-fine-mapping).

## Worked example

Dosages `[0, 0, 1, 1, 2, 2]` and `[2, 2, 1, 1, 0, 0]` give
$r=-1$ and $r^2=1$. For `[0, NA, 1, 2, NA, 1]` paired with the
first variant, the jointly observed dosages are `[0, 1, 1, 2]` and
`[0, 1, 2, 1]`. They give $r=0.5$ and $r^2=0.25$.

## Boundary behavior

- LD is undefined when either paired vector is constant. The regional LD
  calculation and the VCF matrix produced missing values for the
  monomorphic test variant.
- The regional plot, proxy and VCF matrix use pairwise complete calls.
  At a matched multiallelic record, calls containing a different ALT are
  excluded for that allele's comparison.
- The VCF matrix matches allele pairs and returns a 1×1 matrix for one
  matched variant. The returned table defines the row and column order.
- The proxy window of `get_proxy` and `extract_with_ld_proxy` is the
  inclusive $[x-w, x+w]$ and starts at position 1 when the requested
  window extends beyond the start of the chromosome. Fine-mapping and
  colocalization loci (`calculate_ld_matrix`, `extract_ld_matrix`,
  `run_coloc_abf`, `run_coloc_susie`) use the half-open $[x-w, x+w)$.

## Related operations

<!-- entry-points -->

## References

<!-- references -->

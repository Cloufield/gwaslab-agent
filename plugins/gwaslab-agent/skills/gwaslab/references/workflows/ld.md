# LD and reference panels

Read for regional LD coloring, clumping, proxies and LD matrices. For regression
weights and LD scores, use the [LDSC guide](ldsc.md).

## Select and verify a panel

- Match the genome build and genomic interval, including chromosome naming.
  Confirm study ancestry from metadata or the user. If it remains uncertain,
  allele-frequency-based inference is evidence only when usable EAF, alleles, and
  a matching build/reference are available. Resolve discrepancies or a
  multi-ancestry panel choice with the user before an ancestry-sensitive result.
- Verify that reference variants, alleles, and relevant IDs overlap the study.
  Check the VCF/BCF index or the PLINK file set and tool required by the chosen op.
  See [reference data](reference-data.md) for local paths and network checks.
- For a regional plot, the top association and the LD anchor may differ. Confirm
  that the requested anchor is in the plotted region and can be matched by position
  and alleles in the panel. If it is absent or ambiguous, report it and resolve the
  anchor before changing it. Missing LD stays missing. Offer a plot without LD if the
  user accepts it, labeled accordingly.

## Choose the calculation

| Request | Operation |
|---|---|
| LD colors around a specified variant or the region's top association | `viz.plot_region` with the panel and, when specified, `lead` |
| Lead variant by genomic window | [Lead variants](../tasks/lead-variants.md) |
| Independent sets based on a panel's LD | `analysis.clump` |
| Proxies for specified variants | `analysis.get_proxy` |
| LD values for a set of variants | `analysis.calculate_ld_matrix` |

For the regional figure see the [regional plot guide](../tasks/regional-plot.md).
Use the installed op description for its inputs, thresholds and requirements. Report
the measured LD statistic (`r` or `r²`), thresholds, anchor, panel, and number of matched
variants as applicable. Keep the matrix and variant order together.

---
title: Regional plot
summary: Plot the associations of one region with LD colouring, recombination rate and genes.
ops:
  - viz.plot_region
stage: plot
skill: true
---

# Regional plot

Draws one region: variants coloured by LD r² with the lead variant, the recombination rate
on the right axis, and a gene track below.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent plot region</code><code>ss.plot_region()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · figure</span><span class="gl-pill">needs · CHR, POS</span><span class="gl-pill gl-pill--req">network?</span><span class="gl-pill gl-pill--req">matplotlib</span></div>

[All parameters →](../../reference/viz.md#vizplot_region){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Inspect one locus after [lead variants](../loci/lead-variants.md) found it.
- Show the LD structure around a lead variant from a reference panel.
- Several studies over the same region: [stacked regional plots](../../MiamiPlot.md#stacked-regional-plots).
- Extra tracks (signals, chromatin states, contacts): [Panels](../../PanelSystem.md).

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent plot region --in t2d.gsf \
      --region 7:126753550-127753550 --out region.png
    ```

=== "Python"

    ```python
    --8<-- "examples/7_visualization/region.py:basic"
    ```

![Regional plot without LD](../../images/viz/region.png)

`region` is `CHR:START-END`; `chr7:126,753,550-127,753,550` also works. The gene of the
lead variant is highlighted.

## Before you start

<!-- gl:requirements viz.plot_region -->
- Sumstats loaded and checked: `ss.qc()` (CLI `gwaslab-agent qc check`).
- Columns `CHR`, `POS`.
- network access for some options or files not cached yet (see the parameters).
- Python package `matplotlib` (`pip install "gwaslab-agent[viz]"`).
<!-- /gl -->
- A genome build in the meta (`build="19"` when loading), for the default gene annotation
  and recombination map.
- For LD colours: a reference-panel VCF of the same build that covers the region, and the
  `EA`/`NEA` columns.

The examples use BBJ type 2 diabetes sumstats (GRCh37) and the 1000 Genomes EAS panel for
chr7:126,253,550–128,253,550, both in `test/ref/`.

## Recipes

### Colour variants by LD

```python
--8<-- "examples/7_visualization/region.py:ld"
```

[![Regional plot with LD relative to the PAX4 lead variant](../../images/viz/region_ld.png)](../../images/viz/region_ld.png)

r² is the squared correlation of alternative-allele counts between each variant and the
lead. The five r² bins and their colours are the same in every plot (style section `ld`).
The colour bar names the reference variant. In the scatter plot, a red triangle
marks its position. A grey X labelled **NA** in the legend identifies
variants without an r² estimate, including variants missing from the VCF.

### Fix the lead variant, drop the recombination track

```python
--8<-- "examples/7_visualization/region.py:lead"
```

[![Regional plot with a fixed lead variant at PAX4](../../images/viz/region_lead.png)](../../images/viz/region_lead.png)

`lead` takes a `SNPID` or `rsID`; by default the lead is the most significant variant in
the region. `figure.width: double` makes a two-column figure (183 mm).

### Use your own gene annotation

```bash
gwaslab-agent plot region --in t2d.gsf \
  --region 7:126753550-127753550 --gtf genes.gtf.gz \
  --out region.png
```

Only protein-coding genes are drawn when the GTF has `gene_biotype`.

## Two LD leads, genes and recombination { #two-ld-leads-genes-and-recombination }

Use the BBJ T2D study, the 1000 Genomes EAS VCF and the Ensembl PAX4 GTF subset. The script
selects the strongest variant at least 150 kb from the PAX4 lead as the second LD reference for
illustration. Red circles and blue triangles group variants by the reference with the
higher r². A grey X (NA) marks variants with no r² estimate for either reference.

```python
--8<-- "examples/7_visualization/region.py:region_full"
```

![Two LD leads at PAX4](../../images/viz/region_full.png)

[Gallery figure](../../Gallery.md#region_full) · Rebuild with
`python examples/7_visualization/render_all.py region` from the repository root.

## Key options

<!-- gl:options viz.plot_region region ld_vcf lead gtf build sig_level show_genes show_recombination -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `region` | `--region` | required | Genomic region, `CHR:START-END`. |
| `ld_vcf` | `--ld-vcf` | `null` | Reference-panel VCF/BCF (`"auto"`: the study's 1000 Genomes panel); variants are coloured by r² with the lead variant (needs `EA` and `NEA`). |
| `lead` | `--lead` | `null` | Lead variant IDs (`SNPID` or `rsID`; `["rs1"]`); the most significant variant in the region by default. With several leads, each variant takes the colour and marker of the lead it is in highest LD with (`ld.multi_colors`, `ld.multi_markers`) and the r² key has one row per lead. |
| `gtf` | `--gtf` | `null` | GTF file for the gene track; the Ensembl annotation of `build` by default. Only protein-coding genes are drawn when the GTF has `gene_biotype`. |
| `build` | `--build` | `null` | Genome build (`19` or `38`) of the default gene annotation and recombination map; defaults to the build in meta. |
| `sig_level` | `--sig-level` | `5e-08` | Significance threshold on the P scale, drawn as a dashed line. |
| `show_genes` | `--show-genes` | `true` | Draw the gene track. |
| `show_recombination` | `--show-recombination` | `true` | Draw the recombination rate (HapMap genetic map of `build`) on a twin axis. |
<!-- /gl -->

Appearance (colours, sizes, width) is set by `style` and `style_overrides`, not by op
parameters: see [Styles](../../Styles.md).

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| All variants grey | Variants not in the VCF: other build, other region, or other chromosome names | Check the build (`gwaslab-agent ops infer-build`); use a VCF that covers the region |
| No gene track or wrong genes | Build unknown or wrong | Pass `build=` or load with `build=`; or pass `gtf=` |
| Exit 4 on a fresh install | `matplotlib` not installed | `pip install "gwaslab-agent[viz]"` |
| Lead is not the variant you expected | Lead is the most significant variant in the window | Pass `lead=` |

## See also

- [Linkage disequilibrium](../../calculations/linkage-disequilibrium.md) explains the r² used for coloring.
- [Lead variants](../loci/lead-variants.md): find the regions to plot.
- [Manhattan and QQ plots](../../Visualization.md): the genome-wide view.
- [Styles](../../Styles.md): themes and style keys.

??? note "Changes from v4"
    `plot_mqq(mode="r", region=(7, 126753550, 127753550), vcf_path=...)` is
    `plot_region(region="7:126753550-127753550", ld_vcf=...)`. `region_ref` is `lead`;
    `region_grid`, `region_title`, `region_ld_colors` and the `*_kwargs` were dropped;
    colours and sizes are style keys. Several reference variants are still supported:
    pass a list to `lead`.
    The default `gwaslab` theme draws the v4 colours, colour bar and lead line
    ([Styles](../../Styles.md#the-gwaslab-theme)).

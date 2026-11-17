# LD Block Plot

The LD block plot draws the r² matrix of the variants in a region as a 45°-rotated
triangle hanging below the region axis. Each variant gets one equal-width cell (rank
order); a line joins its position on the axis to its cell, so dense and sparse parts of the
region stay readable. Colours are the five r² bins of the theme's `ld` section, the same
scale as the regional plot; pairs without LD use `ld.missing_color`.

Parameters and style keys: [viz reference](reference/viz.md#vizplot_ld_block).

## From a reference panel

```python
import gwaslab as gl

mysumstats = gl.Sumstats("t2d.txt.gz", fmt="gwaslab")
fig = mysumstats.plot_ld_block(
    region="7:126253550-128253550",
    vcf_path="1kg_eas_hg19.chr7.vcf.gz",
    highlight=["7:127253550:A:G"],          # connectors drawn in ld_block.highlight_color
    style_overrides={"figure.width": "double"},
    out="ld_block.pdf",
)
```

```bash
gwaslab viz plot-ld-block --in t2d.gsf --region 7:126253550-128253550 \
    --vcf-path 1kg_eas_hg19.chr7.vcf.gz --out ld_block.pdf
```

The op needs `CHR`, `POS`, `EA` and `NEA` (to match the panel's alleles); it does not
modify the sumstats.

## From an r² matrix

```python
fig = gl.plot_ld_block(r2_matrix, positions, region="7:126253550-128253550")
```

## In stacked panels

The same layers (`ld_block`, `ld_block_positions`) stack under tracks in
[`plot_panels`](PanelSystem.md): `{layer: ld_block, vcf: ref.vcf.gz, data: sumstats}`.

## Style keys

| Key | Meaning |
|---|---|
| `ld.bins`, `ld.colors`, `ld.missing_color` | r² bins and colours (shared with every LD plot) |
| `ld_block.connector_color`, `ld_block.connector_linewidth` | lines from positions to cells |
| `ld_block.position_color`, `ld_block.position_linewidth` | position ticks and baseline |
| `ld_block.highlight_color` | connectors of `highlight` variants |

With neither `figure.height` nor `figure.aspect` set, the figure height makes the cells
square.

## Changes from v4

`mode`, `cmap`, `vmin`/`vmax`, `cbar_*`, `anno_cell`, `ld_block_grid`, `ld_block_anno*`,
`fontsize`, `fig_kwargs` and `save_kwargs` are gone: colours come from the `ld` section,
sizes from the theme. The LD block inside `plot_mqq(mode="r")` is unchanged until the
regional plot is rebuilt.

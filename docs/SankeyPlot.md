# Sankey plot

`plot_sankey` shows how variants flow across ordered categorical stages, for example
from frequency bins to significance bins. Each column of `columns` is a stage:

- presets computed from standard columns: `MAF` (from `EAF`, either allele: ultra rare
  MAF ≤ 0.001, rare 0.001 < MAF ≤ 0.01, low-frequency 0.01 < MAF ≤ 0.05, common
  MAF > 0.05; `EAF` 0.05 and 0.95 fall in the same bin), `P` (significant, suggestive, non-significant), `BETA` (effect size bins),
  `STATUS`;
- any categorical column of the sumstats.

The example uses the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md):

```python
--8<-- "examples/7_visualization/tables.py:sankey"
```

![Sankey plot](images/viz/sankey.png)

`weight` names a column of variant weights (each variant counts 1 otherwise);
`color_by` colours the ribbons by the first stage, the source node or the target node:

```python
--8<-- "examples/7_visualization/tables.py:sankey3"
```

![Sankey plot with three stages](images/viz/sankey_three.png)

Colours carry the order of the presets: `MAF` bins run from dark to light blue
(`sankey.maf_colors`), `P` from red through orange to grey (`sankey.p_colors`), `BETA`
from dark to light purple (`sankey.beta_colors`); other stages take the theme's
`palette` in category order. Nodes are stacked in category order, the first on top.
With `color_by="source"` or `"target"` each node band has the node's own colour.

- `colors` sets single categories (`{"P<5e-8": "#000000"}`);
- `stage_labels` replaces the stage titles (`["Frequency", "Significance"]`);
- `beta_bins` sets the |BETA| thresholds of the `BETA` preset (default 0.3, 0.1, 0.05);
- ribbon opacity, node width and gap, ribbon bend and the lines between node bands are
  style keys: `sankey.link_alpha`, `sankey.node_width`, `sankey.node_gap`,
  `sankey.curvature`, `sankey.separator_color`, `sankey.separator_width`.

## Weighted three-stage example { #weighted-three-stage-example }

Each row of this illustrative table represents a group of variants with the same MAF, effect and P
value. The weight records how many variants the row represents. The ribbon widths count those
variants, and colours follow the source node at each stage.

```python
--8<-- "examples/7_visualization/tables.py:sankey_full"
```

![Weighted three-stage Sankey](images/viz/sankey_full.png)

[Gallery figure](Gallery.md#sankey_full) · Rebuild with
`python examples/7_visualization/render_all.py tables` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-sankey --in t2d.gsf --columns MAF BETA P --out sankey.png
```

Parameters: [plot_sankey](reference/viz.md#vizplot_sankey).

!!! note "Changes from v4"
    `plot_sankey` returns the `Figure` only (v4 returned `fig, ax, tables`); the node and
    link tables come from `gwaslab_agent.viz.prepare.sankey.prepare_sankey_data(df, columns)`.
    `colors`, `stage_labels` and `beta_bins` are kept. `link_alpha` and `palette` are
    style keys (`sankey.link_alpha`, `sankey.*_colors`, `palette`); `node_color_mode`
    is `color_by`. `fig_kwargs`, `fontsize`, `title`, `column_map` (rename columns
    first) and `dropna` (rows with a missing stage are always dropped) were dropped.

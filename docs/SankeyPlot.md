# Sankey plot

`plot_sankey` shows how variants flow across ordered categorical stages, for example
from frequency bins to significance bins. Each column of `columns` is a stage:

- presets computed from standard columns: `MAF` (from `EAF`: rare, low-frequency,
  common), `P` (significant, suggestive, non-significant), `BETA` (effect size bins),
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

Node colours come from the theme's `palette`.

## Command line

```bash
gwaslab viz plot-sankey --in t2d.gsf --columns MAF BETA P --out sankey.png
```

Parameters: [plot_sankey](reference/viz.md#vizplot_sankey).

!!! note "Changes from v4"
    `plot_sankey` returns the `Figure` only (v4 returned `fig, ax, tables`); the node and
    link tables come from `gwaslab.viz.prepare.sankey.prepare_sankey_data(df, columns)`.
    `colors`, `palette`, `node_color_mode`, `link_alpha`, `fig_kwargs`, `fontsize`,
    `title`, `column_map`, `stage_labels`, `beta_bins` and `dropna` were dropped.

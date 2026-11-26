# Genetic correlation heatmap

`gl.plot_rg` draws LDSC genetic correlations as a heatmap: colour is rg on the diverging
scale; a cell is full size when significant after `correction` and shrinks with
−log₁₀(P) otherwise. Stars mark P below `sig_level` before correction (`*`), after FDR
(`**`) and after Bonferroni correction (`***`); `stars` changes these rules (the k-th
correction passed gives k stars, `stars=["fdr"]` keeps one star for FDR only, `stars=[]`
none).

`data` is an LDSC `--rg` log, a whitespace-delimited table with `p1`, `p2`, `rg` and `p`
columns, or a DataFrame (for example from `io.read_table(["rg.log"], format="ldsc", mode="rg")`). The example table
holds rg among BBJ traits; `order` selects and orders the traits on both axes (the same
traits on both, so the matrix is square).

```python
--8<-- "examples/7_visualization/tables.py:rg"
```

![Genetic correlation heatmap](images/viz/rg.png)

`show_rg="upper"` writes the rg values in the upper triangle, bold and in their scale
colour, and keeps the squares and stars below the diagonal (it needs `order`).
`show_rg="all"` writes the values in every cell, stars after the value:

```python
--8<-- "examples/7_visualization/tables.py:rg_values"
```

![Genetic correlation heatmap with values](images/viz/rg_values.png)

## Command line

```bash
gwaslab-agent viz plot-rg --data rg.log --correction bonferroni --out rg.pdf
```

Parameters: [plot_rg](reference/viz.md#vizplot_rg).

!!! note "Changes from v4"
    `p1`, `p2`, `rg`, `p` column options, `full_cell`, `colorbar_args`, `fig_args` and
    the panel/label options were dropped: rename columns first; sizes and colours are
    style keys (`diverging.colors`, `heatmap.grid_color`, `heatmap.value_fontweight`).
    `rganno="half"` / `"full"` is `show_rg="upper"` / `"all"`; `corrections` and
    `panno_texts` are `stars` (one `sig_level` for all rules). `p1order`/`p2order` are one
    `order` for both axes.

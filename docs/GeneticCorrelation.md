# Genetic correlation heatmap

`gl.plot_rg` draws LDSC genetic correlations as a heatmap: colour is rg on the diverging
scale; a cell is full size when significant after `correction` and shrinks with
−log₁₀(P) otherwise. Stars mark P below `sig_level` before correction (`*`), after FDR
(`**`) and after Bonferroni correction (`***`).

`data` is an LDSC `--rg` log, a whitespace-delimited table with `p1`, `p2`, `rg` and `p`
columns, or a DataFrame (for example from `gl.read_ldsc(["rg.log"], mode="rg")`). The example table
holds rg among BBJ traits; `order` selects and orders the traits on both axes.

```python
--8<-- "examples/7_visualization/tables.py:rg"
```

![Genetic correlation heatmap](images/viz/rg.png)

`show_rg=True` writes the rg value in each cell instead of the stars:

```python
--8<-- "examples/7_visualization/tables.py:rg_values"
```

![Genetic correlation heatmap with values](images/viz/rg_values.png)

## Command line

```bash
gwaslab viz plot-rg --data rg.log --correction bonferroni --out rg.pdf
```

Parameters: [plot_rg](reference/viz.md#vizplot_rg).

!!! note "Changes from v4"
    `p1`, `p2`, `rg`, `p` column options, `full_cell`, `colorbar_args`, `fig_args` and
    the panel/label options were dropped: rename columns first; sizes and colours are
    style keys.

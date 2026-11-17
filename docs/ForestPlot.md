# Forest plot

`gl.plot_forest` draws one row per study with its effect and 95% CI and, per group, the
inverse-variance fixed-effect estimate (diamond) with Cochran's Q, its P value and I².

The table needs a study label, an effect and its standard error; `group_col` splits the
studies into blocks. The numbers below are illustrative.

```python
--8<-- "examples/7_visualization/effects.py:forest"
```

![Forest plot](images/viz/forest.png)

`ratio=True` (default) shows exp(effect) as odds ratios with the reference line at 1;
`ratio=False` shows the effects with the line at 0. `meta=False` leaves out the pooled
estimates. `data` may also be a path to a whitespace-delimited table.

## Command line

```bash
gwaslab viz plot-forest --data studies.tsv --study-col study --group-col ancestry --out forest.pdf
```

Parameters: [plot_forest](reference/viz.md#vizplot_forest).

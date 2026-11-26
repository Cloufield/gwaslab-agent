# Forest plot

`gl.plot_forest` draws one row per study with its effect and 95% CI and, per group, the
inverse-variance fixed-effect estimate (diamond) with Cochran's Q, its P value and I².

The table needs a study label, an effect and its standard error; `group_col` splits the
studies into blocks (a missing group is shown as `NA`). Studies with a missing or
non-finite effect, or a missing, non-finite or non-positive standard error, are left out.
The numbers below are illustrative.

```python
--8<-- "examples/7_visualization/effects.py:forest"
```

![Forest plot](images/viz/forest.png)

`ratio=True` (default) shows exp(effect) as odds ratios with the reference line at 1;
`ratio=False` shows the effects with the line at 0. `meta=False` leaves out the pooled
estimates. `data` may also be a path to a whitespace-delimited table.

Colours, the width of the estimate column and the decimals are style keys:
`forest.study_color` and `forest.summary_color` (null = the first two palette colours),
`forest.table_width` (relative to the plot column) and `forest.decimals`. The largest
square is `errorbar.weight_size` points wide; square areas follow the inverse-variance
weights.

```python
gl.plot_forest(studies, study_col="study", group_col="ancestry",
               style_overrides={"forest.study_color": "#555555", "forest.summary_color": "#000000",
                                "forest.decimals": 3})
```

## Command line

```bash
gwaslab-agent viz plot-forest --data studies.tsv --study-col study --group-col ancestry --out forest.pdf
```

Parameters: [plot_forest](reference/viz.md#vizplot_forest).

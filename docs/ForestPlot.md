# Forest plot

!!! info "Available since v3.4.40"

`gl.plot_forest()` draws a forest plot of per-study effect estimates with 95% confidence intervals and, per group, an inverse-variance fixed-effect summary (diamond) with Cochran's Q and I².

!!! info "Coming from GWASLab v4"
    `gl.plot_forest()` returns the `Figure` only (not `fig, axes`). `save=`/`save_kwargs=` are now `out=`; the figure size and DPI come from the theme. `compact_factor`, `width_ratios`, `sharex`, `fontsize`, `font_family`, `colors`, `fig_kwargs` and `combine_effects_kwargs` are gone: use `style=` / `style_overrides=` (below). Effects are drawn as odds ratios (`exp(beta)`, reference line at 1) unless `ratio=False`.

## `gl.plot_forest()`

```python
fig = gl.plot_forest(
    data,                 # path to a whitespace-separated table (or a DataFrame)
    study_col="study",    # study label column
    beta_col="beta",      # effect column (log scale when ratio=True)
    se_col="se",          # standard-error column
    group_col=None,       # optional grouping column, one summary per group
    meta=True,            # add the fixed-effect summary and heterogeneity line
    ratio=True,           # show exp(beta) with the reference at 1
    style="academic",
    style_overrides=None,
    out=None,             # write the figure (format from the extension)
)
```

```bash
gwaslab viz plot-forest --data studies.txt --study-col study --group-col group --out forest.png
```

Parameters: [viz.plot_forest](reference/viz.md#vizplot_forest).

## Style keys

| Key | Used for |
|-----|----------|
| `palette` | Study markers (first colour) and summary diamonds (second colour) |
| `errorbar.linewidth`, `errorbar.capsize` | Confidence-interval bars |
| `scatter.size`, `highlight.lead_size` | Marker size, scaled by the study's inverse-variance weight between the two |
| `thresholds.color`, `thresholds.linestyle`, `thresholds.linewidth` | Reference line at 1 (or 0) |
| `figure.width` | `single` (89 mm), `onehalf`, `double` (183 mm) or a width in mm |

## Examples

!!! example "Basic forest plot"
    ```python
    import pandas as pd
    import gwaslab as gl

    data = pd.DataFrame({
        "study": ["Study1", "Study2", "Study3", "Study4"],
        "beta": [0.5, 0.7, 0.6, 0.65],
        "se": [0.2, 0.15, 0.18, 0.16],
    })
    fig = gl.plot_forest(data, study_col="study")
    ```

!!! example "Groups, custom columns and a wider figure"
    ```python
    data["group"] = ["Cohort1", "Cohort1", "Cohort2", "Cohort2"]
    fig = gl.plot_forest(
        data.rename(columns={"beta": "BETA", "se": "SE"}),
        study_col="study",
        beta_col="BETA",
        se_col="SE",
        group_col="group",
        style_overrides={"figure.width": "double", "palette": ["#597FBD", "#74BAD3"]},
        out="forest_plot.pdf",
    )
    ```

!!! example "Effects instead of odds ratios, from a file"
    ```python
    fig = gl.plot_forest("meta_analysis_results.txt", study_col="STUDY", beta_col="BETA", se_col="SE",
                         ratio=False)
    ```

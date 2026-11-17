# Effect size plots

| Op | Input | Figure |
|---|---|---|
| `plot_effect` | one study | effect sizes (95% CI) of selected variants, with EAF (and SNPR2) side panels |
| `plot_effect_multi` | `SumstatsMulti` | the same variants in every study, coloured by study |
| `plot_compare_effect` | `SumstatsMulti`, 2 studies | effect in study 2 against study 1 for the lead variants |
| `gl.plot_forest` | a table | per-study effects with a fixed-effect estimate: see [Forest plot](ForestPlot.md) |

## One study

The example uses the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md):

```python
--8<-- "examples/7_visualization/effects.py:effect"
```

![Effect sizes of lead variants](images/viz/effect.png)

`variant_ids` are `SNPID`s or rsIDs; without it every row is drawn (at most 100). `label`
names the column used for the row labels (`rsID` when present, else `SNPID`).
`side_panels=False` drops the EAF and SNPR2 panels.

## Several studies

The examples use BBJ BMI and height loaded as in [Miami and stacked plots](MiamiPlot.md).

```python
--8<-- "examples/7_visualization/two_studies.py:effect_multi"
```

![Effect sizes in two studies](images/viz/effect_multi.png)

## Compare two studies

`plot_compare_effect` takes the lead variants of both studies (`sig_level`, `window_kb`),
aligns their alleles and plots `BETA_2` against `BETA_1` with error bars and a regression
line. Points are coloured by the study in which the variant is significant.

```python
--8<-- "examples/7_visualization/two_studies.py:compare_effect"
```

![Effect size comparison](images/viz/compare_effect.png)

`het_test` tests the difference of the two effects (Cochran's Q) and marks heterogeneous
variants: `"q"` at `het_level`, `"fdr"` or `"bonferroni"` after correction.
`wc_correction=True` corrects the effects for the winner's curse first.

```python
--8<-- "examples/7_visualization/two_studies.py:compare_effect_het"
```

![Effect size comparison with heterogeneity test](images/viz/compare_effect_het.png)

## Command line

```bash
gwaslab viz plot-effect --in t2d.gsf --variant-ids 7:127253550_C_T 10:114754088_T_C --out effect.png
gwaslab viz plot-compare-effect --in bmi.gsf --in height.gsf --het-test fdr --out compare.pdf
```

Parameters: [plot_effect](reference/viz.md#vizplot_effect),
[plot_effect_multi](reference/viz.md#vizplot_effect_multi),
[plot_compare_effect](reference/viz.md#vizplot_compare_effect).

!!! note "Changes from v4"
    `gl.compare_effect(path1, path2, ...)` is `SumstatsMulti.plot_compare_effect` and
    returns the figure only. `is_q`/`is_q_mc` are `het_test`; `cols_name_list_*`,
    `scaled*`, `mode`, label and legend options were dropped (columns come from the
    sumstats; text and colours from the theme).

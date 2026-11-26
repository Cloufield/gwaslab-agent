# Effect size plots

| Op | Input | Figure |
|---|---|---|
| `plot_effect` | one study | effect sizes (95% CI) of selected variants, with EAF (and SNPR2) side panels |
| `plot_effect_multi` | `SumstatsMulti` | the same variants in every study, coloured by study |
| `plot_compare_effect` | `SumstatsMulti`, 2 studies | effect in study 2 against study 1 for the lead variants |
| `gl.plot_scatter` | a table | any two numeric columns, with optional error bars, fit and y = x line |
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

Rows run by genomic position. `order="given"` keeps the order of `variant_ids`,
`order="effect"` puts the largest |BETA| first and `order="p"` the smallest P first.
`group="<column>"` splits the rows into blocks under a bold heading, one per value of that
column (for example a gene or locus column), in the order the blocks first appear.

`hue`, `size` and `shape` map columns to the points: `hue` colours them by a column's
values, `shape` gives each value its own marker (style key `errorbar.markers`) and `size`
scales the marker area by a numeric column (for example `MLOG10P`). Each mapping gets its
own key. `plot_effect_multi` takes `size` and `shape` too; there the colour is the study.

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

The fit text is set by the style key `regression.text`: `full` (equation, r and P),
`r` (r and P), `r2` (R²) or `none`. To label only some variants (large differences,
heterogeneous ones), pass their IDs as `anno_set`.

## Any two columns

`gl.plot_scatter` draws two numeric columns of any table, such as the merged table of a
`SumstatsMulti`. `x_se` and `y_se` add error bars (1.96 × SE), `regression` the
least-squares fit and its text, `diagonal` the line y = x, and `hue` colours the points
by a column. Odds ratios are compared on the log scale: fill `BETA` from `OR` first
(`fill_data`), plots do not convert data.

```python
--8<-- "examples/7_visualization/two_studies.py:scatter"
```

![Scatter of two effect columns](images/viz/scatter.png)

## Full multiple-study example { #full-multiple-study-example }

Use the BMI and height studies in the [Miami guide](MiamiPlot.md). Select the six strongest BMI
leads with effects in both studies. Compute quantitative per-variant R² assuming unit phenotype
variance, then assemble the smaller comparison. Both studies contribute effects, EAF and R².

```python
--8<-- "examples/7_visualization/two_studies.py:effect_multi_full"
```

![Multiple-study effects with EAF and R²](images/viz/effect_multi_full.png)

[Gallery figure](Gallery.md#effect_multi_full) · Rebuild with
`python examples/7_visualization/render_all.py two_studies` from the repository root.

## Full single-study example { #full-single-study-example }

Use the six strongest BBJ type 2 diabetes leads with known rsID, effect, standard error and
frequency. Compute liability-scale per-variant R² using the study case and control counts and an
illustrative prevalence of 0.1.

```python
--8<-- "examples/7_visualization/effects.py:effect_full"
```

![Single-study effects with EAF and R²](images/viz/effect_full.png)

[Gallery figure](Gallery.md#effect_full) · Rebuild with
`python examples/7_visualization/render_all.py effects` from the repository root.

## Full effect comparison { #full-effect-comparison }

Use the same BMI and height comparison. Enable winner’s curse correction and FDR-adjusted
Cochran’s Q. Label up to three heterogeneous variants ranked by effect difference.

```python
--8<-- "examples/7_visualization/two_studies.py:compare_effect_full"
```

![Effect comparison with heterogeneity](images/viz/compare_effect_full.png)

[Gallery figure](Gallery.md#compare_effect_full) · Rebuild with
`python examples/7_visualization/render_all.py two_studies` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-effect --in t2d.gsf --variant-ids 7:127253550_C_T 10:114754088_T_C --out effect.png
gwaslab-agent viz plot-compare-effect --in bmi.gsf --in height.gsf --het-test fdr --out compare.pdf
```

Parameters: [plot_effect](reference/viz.md#vizplot_effect),
[plot_effect_multi](reference/viz.md#vizplot_effect_multi),
[plot_compare_effect](reference/viz.md#vizplot_compare_effect).

!!! note "Changes from v4"
    `gl.compare_effect(path1, path2, ...)` is `SumstatsMulti.plot_compare_effect` and
    returns the figure only. `is_q`/`is_q_mc` are `het_test`; `cols_name_list_*`,
    `scaled*`, `mode`, label and legend options were dropped (columns come from the
    sumstats; text and colours from the theme).

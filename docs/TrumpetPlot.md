# Trumpet and power plots

## Trumpet plot

`plot_trumpet` plots the effect size of the significant variants against their minor
allele frequency, with the effect size that reaches a given power at each frequency
(the "trumpet"). It needs `BETA`, `EAF` and `MLOG10P`.

The example uses the BBJ T2D sumstats loaded as in
[Manhattan and QQ plots](Visualization.md) (36,614 cases and 155,150 controls):

```python
--8<-- "examples/7_visualization/effects.py:trumpet"
```

![Trumpet plot](images/viz/trumpet.png)

For a quantitative trait give `n_samples` instead of `n_case`/`n_control`/`prevalence`.
Effects are flipped to the minor allele. `anno` and `highlight` label and colour variants
as in [`plot_manhattan`](Visualization.md).

## Power curves

`gl.plot_power` draws the same curves without sumstats. One quantity may take several
values, one curve each:

```python
--8<-- "examples/7_visualization/effects.py:power"
```

![Power curves](images/viz/power.png)

`gl.plot_power_x` puts another quantity on the x axis (`n_samples`, `n_case`,
`n_control`, `maf`, `effect` or `prevalence`) and power on the y axis:

```python
--8<-- "examples/7_visualization/effects.py:power_x"
```

![Power against sample size](images/viz/power_x.png)

## Command line

```bash
gwaslab viz plot-trumpet --in t2d.gsf --trait binary --n-case 36614 --n-control 155150 \
    --prevalence 0.1 --out trumpet.png
gwaslab viz plot-power --trait quantitative --n-samples 100000 200000 --out power.png
```

Parameters: [plot_trumpet](reference/viz.md#vizplot_trumpet),
[plot_power](reference/viz.md#vizplot_power),
[plot_power_x](reference/viz.md#vizplot_power_x).

!!! note "Changes from v4"
    `mode="b"`/`mode="q"` is `trait="binary"`/`"quantitative"`; `ns`, `ncase`,
    `ncontrol` are `n_samples`, `n_case`, `n_control`; `power_ts` is `power`.
    Colours, sizes and fonts are style keys.

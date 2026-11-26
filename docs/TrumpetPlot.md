# Trumpet and power plots

See [Statistical power](calculations/statistical-power.md) for the quantitative and case-control formulas.

## Trumpet plot

`plot_trumpet` plots the effect size of the significant variants against their minor
allele frequency, with the effect size that reaches a given power at each frequency
(the "trumpet"). It needs `BETA`, `EAF` and `MLOG10P` or `P` (`-log10(P)` is used when
there is no `MLOG10P`). Variants with P ≤ `sig_level` are drawn.

The example uses the BBJ T2D sumstats loaded as in
[Manhattan and QQ plots](Visualization.md) (36,614 cases and 155,150 controls):

```python
--8<-- "examples/7_visualization/effects.py:trumpet"
```

![Trumpet plot](images/viz/trumpet.png)

For a quantitative trait give `n_samples` instead of `n_case`/`n_control`/`prevalence`.
The quantitative curves assume a phenotype variance of 1, so they match `BETA` in
standard-deviation units (a standardized trait, such as an inverse-normal transformed
phenotype); for a trait on another scale divide `BETA` by the phenotype SD first.
Effects are flipped to the minor allele.

### Labels

`anno` labels variants: the label row of positive effects sits above the trumpet, the
row of negative effects below it, each label joined to its point by an elbow line. By
default one variant per locus (`highlight_window_kb`) is labelled, the one with the
largest effect; `anno_max_maf` and `anno_min_effect` keep only rare variants of large
effect. `anno="GENENAME"` labels the nearest gene (give `build`). `anno_set`,
`anno_alias` and `highlight` work as in [`plot_manhattan`](Visualization.md).

```python
s.plot_trumpet(trait="binary", n_case=36614, n_control=155150, prevalence=0.1,
               anno="GENENAME", build="19", anno_max_maf=0.1, anno_min_effect=0.1)
```

### Colour, size and limits

`hue` colours the points by a categorical column and `size` scales their area by a
numeric column (for example `size="MLOG10P"`); each adds a legend. `xlim` and `ylim` set
the axis ranges; by default x starts at the decade of the smallest MAF and y spans 1.25
times the largest effect.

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

## Full trumpet example { #full-trumpet-example }

Take the significant lead table from BBJ T2D. Use MAF class for colour, −log₁₀(P) for point size
and highlight PAX4. The three contours use the reported case and control counts and an
illustrative prevalence of 0.1.

```python
--8<-- "examples/7_visualization/effects.py:trumpet_full"
```

![Trumpet with power, frequency and significance](images/viz/trumpet_full.png)

[Gallery figure](Gallery.md#trumpet_full) · Rebuild with
`python examples/7_visualization/render_all.py effects` from the repository root.

## Full sample-size example { #full-sample-size-example }

Fix the effect size and vary sample size at three minor allele frequencies. The horizontal
guides mark 50% and 80% power.

```python
--8<-- "examples/7_visualization/effects.py:power_x_full"
```

![Power by sample size with reference lines](images/viz/power_x_full.png)

[Gallery figure](Gallery.md#power_x_full) · Rebuild with
`python examples/7_visualization/render_all.py effects` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-trumpet --in t2d.gsf --trait binary --n-case 36614 --n-control 155150 \
    --prevalence 0.1 --out trumpet.png
gwaslab-agent viz plot-power --trait quantitative --n-samples 100000 200000 --out power.png
```

Parameters: [plot_trumpet](reference/viz.md#vizplot_trumpet),
[plot_power](reference/viz.md#vizplot_power),
[plot_power_x](reference/viz.md#vizplot_power_x).

!!! note "Changes from v4"
    `mode="b"`/`mode="q"` is `trait="binary"`/`"quantitative"`; `ns`, `ncase`,
    `ncontrol` are `n_samples`, `n_case`, `n_control`; `power_ts` is `power`.
    `anno_x`/`anno_y` are `anno_max_maf`/`anno_min_effect`. Colours, sizes and fonts
    are style keys. Not available: `xscale`, `or_to_rr`, `yscale_factor`, `pinpoint`.

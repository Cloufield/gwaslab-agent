# SNP density (Brisbane) plot

See [Lead variants and density](calculations/lead-variants-and-density.md) for the window and counting rules.

`plot_snp_density` plots, for every variant, the number of variants within `window_kb`
of it along the genome. With `sig_level`, only significant variants are counted, which
shows how dense the association signals are (the "Brisbane plot" of Yengo et al. 2022,
height GWAS).

The example uses BBJ BMI, loaded as in [Miami and stacked plots](MiamiPlot.md):

```python
--8<-- "examples/7_visualization/two_studies.py:density"
```

![SNP density plot](images/viz/snp_density.png)

Without `sig_level` every variant is counted (marker density of the array or imputation
panel).

## Command line

```bash
gwaslab-agent viz plot-snp-density --in bmi.gsf --window-kb 500 --sig-level 5e-8 --out density.png
```

Parameters: [plot_snp_density](reference/viz.md#vizplot_snp_density).

!!! note "Changes from v4"
    `plot_mqq(mode="b")` is `plot_snp_density`; `bwindowsizekb` is `window_kb`. The
    density is computed for the plot and not added to the sumstats; use
    `ops.get_density` for the column.

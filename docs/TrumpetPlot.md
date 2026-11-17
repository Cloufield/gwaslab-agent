# Trumpet plot

!!! info "Available since v3.4.20"

## Description

Scatter plot of the relationship between minor allele frequency (MAF) and effect size, with power curves.

- X axis: MAF (log scale)
- Y axis: effect size of the minor allele (BETA, or log OR for binary traits; the sign is flipped where EAF > 0.5)
- Curves: the effect size reaching each power level at `sig_level`, given the sample size

Only variants with P < `sig_level` are drawn; significance is read from `MLOG10P` (run `fill_data(cols=["MLOG10P"])` first if you only have P).

!!! info "Coming from GWASLab v4"
    `mode="q"`/`"b"` is now `trait="quantitative"`/`"binary"`; `ts` is `power`; `n` is `n_samples` (an integer; the median of `N` when omitted); `ncase`/`ncontrol` are `n_case`/`n_control`; `highlight_windowkb` is `highlight_window_kb`; `p_level` is merged into `sig_level`; `save=` is `out=`. The plot returns the `Figure` only. `pinpoint`, `xscale`, `yscale_factor`, `or_to_rr`, `hue`/`size`, `anno_style`/`anno_x`/`anno_y`/`repel_force`, `cmap`, fonts and the other styling keywords were dropped: styling comes from the theme (below), and `anno` labels the highlighted variants (or those with the largest effects).

## .plot_trumpet()

```python
fig = mysumstats.plot_trumpet(
    trait="quantitative",      # or "binary"
    sig_level=5e-8,            # variants drawn and the threshold of the power curves
    power=[0.2, 0.4, 0.6, 0.8],
    n_samples=None,            # quantitative: sample size (median of N when omitted)
    n_case=None,               # binary: number of cases (required)
    n_control=None,            # binary: number of controls (required)
    prevalence=None,           # binary: n_case / (n_case + n_control) when omitted
    anno=None,                 # label column, e.g. "rsID"
    highlight=None,            # variant IDs whose loci are highlighted
    highlight_window_kb=500,
    style="academic",
    style_overrides=None,
    out=None,
)
```

```bash
gwaslab viz plot-trumpet --in s.gsf --trait binary --n-case 36614 --n-control 155150 --out trumpet.png
```

Parameters: [viz.plot_trumpet](reference/viz.md#vizplot_trumpet).

### Style keys

| Key | Used for |
|-----|----------|
| `palette` | Power curves, one colour per power level |
| `regression.linewidth` | Width of the power curves |
| `chromosome.colors` | Variants (first colour) |
| `scatter.size`, `scatter.marker`, `scatter.alpha` | Points |
| `highlight.colors`, `highlight.size` | Highlighted loci |
| `labels.fontsize`, `labels.fontstyle`, `labels.max` | Variant labels (`anno`) |
| `thresholds.*` | Zero line |
| `figure.width` | `single` (89 mm), `onehalf`, `double` (183 mm) or a width in mm |

## Examples

!!! example "Trumpet plot for quantitative traits"
    ```python
    mysumstats.fill_data(cols=["MLOG10P"])
    fig = mysumstats.plot_trumpet(
        power=[0.2, 0.4, 0.6, 0.8],
        sig_level=5e-8,
        anno="rsID",
        style_overrides={"labels.max": 15},
        out="trumpet_q.png",
    )
    ```
    ![image](https://github.com/Cloufield/gwaslab/assets/40289485/0b000467-4318-4045-b103-36b59aa3cd3d)


!!! example "Trumpet plot for binary traits"
    ```python
    fig = mysumstats.plot_trumpet(
        trait="binary",
        n_case=36614,
        n_control=155150,
        sig_level=5e-6,
        anno="rsID",
        highlight=["rs7903146"],
        style_overrides={"figure.width": "double"},
        out="trumpet_b.pdf",
    )
    ```
    ![image](https://github.com/Cloufield/gwaslab/assets/40289485/308f9e5b-386c-4f48-8ca4-dabe557ab472)

## Citation

!!! quote Trumpet plot
    This function was adapted from Corte, L., Liou, L., O'Reilly, P. F., & García-González, J. (2023). Trumpet plots: Visualizing The Relationship Between Allele Frequency And Effect Size In Genetic Association Studies. medRxiv, 2023-04. 
    R Shiny app : https://juditgg.shinyapps.io/shinytrumpets/

!!! Power calculation
    For power calculation: 

    - Sham, P. C., & Purcell, S. M. (2014). Statistical power and significance testing in large-scale genetic studies. Nature Reviews Genetics, 15(5), 335-346.
    - Skol, A. D., Scott, L. J., Abecasis, G. R., & Boehnke, M. (2006). Joint analysis is more efficient than replication-based analysis for two-stage genome-wide association studies. Nature genetics, 38(2), 209-213.

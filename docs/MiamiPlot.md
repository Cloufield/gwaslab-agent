# Miami plot

A Miami plot mirrors two Manhattan plots: study 1 on top, study 2 upside down underneath. In GWASLab it is the `plot_miami` op of a two-study `gl.SumstatsMulti`.

!!! info "Coming from GWASLab v4"
    `gl.plot_miami2(path1=gl1, path2=gl2, ...)` is replaced by `gl.SumstatsMulti([gl1, gl2]).plot_miami(...)`. The two studies are merged once (by CHR, POS and alleles) and both panels are drawn from the merged table. See [Meta-analysis](MetaAnalysis.md#overview) for the other v4 to v5 renames.

## `SumstatsMulti.plot_miami()`

```python
import gwaslab as gl

multi = gl.load_multi(["female.tsv.gz", "male.tsv.gz"], fmt="auto",
                      names=["female", "male"], build="19")

fig = multi.plot_miami(
    sig_level=5e-8,               # threshold line (P scale) and lead variants
    suggestive_level=None,        # optional second, dotted line
    anno=None,                    # column labelling lead variants in both panels, or "GENENAME"
    window_kb=500,                # distance separating two loci when finding leads
    highlight_by_study=None,      # {"female": ["rs8098510"], "male": [...]}
    highlight_window_kb=500,      # window around each highlighted variant
    build=None,                   # build for anno="GENENAME"; the studies' build when omitted
    style="academic",             # theme: academic | presentation | theme.yaml
    style_overrides=None,         # dotted style keys, e.g. {"axes.ylim": [0, 30]}
    out="miami.png",              # write the figure (format from the extension)
)
```

```bash
gwaslab viz plot-miami --in female.gsf --in male.gsf --out miami.png
gwaslab viz plot-miami --in pair.gsf --anno rsID --style-overrides '{"figure.width": "double"}' --out miami.pdf
```

`plot_miami` needs exactly two studies; with any other number it raises `UsageError`. It returns the matplotlib figure. Both panels share one theme, one chromosome axis (offsets computed from both studies) and one -log10(P) range; the bottom panel hangs down from the chromosome names between the panels.

## Style

How the plot looks is the theme plus `style_overrides` with dotted keys listed in [viz style keys](reference/viz.md): for example `figure.width` (`single`, `onehalf`, `double` or mm), `axes.ylim`, `scatter.size`, `chromosome.colors`, `highlight.colors`, `labels.fontsize`, `labels.max`, `thresholds.color`, `save.dpi`. Non-significant points are thinned (`thinning.*`) and the scatter is rasterised in PDF/SVG output.

!!! info "Coming from GWASLab v5.0 previews / v4"
    The per-panel keyword pairs (`anno1`, `highlight2`, `cut2`, `pinpoint`, `skip`, `fig_kwargs`, ...) are gone: `anno` applies to both panels, highlights are `highlight_by_study`, and y-axis limits are the style key `axes.ylim`.

## Example

![Miami plot](images/notebooks/visualization_miami2_img_0.png)

A worked example with the BBJ female and male BMI GWAS is in the [Miami plot gallery](visualization_miami2.md).

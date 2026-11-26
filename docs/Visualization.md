# Manhattan and QQ plots

Three ops draw genome-wide significance for one study:

| Op | Figure |
|---|---|
| `plot_manhattan` | Manhattan plot of −log₁₀(P) along the genome |
| `plot_qq` | QQ plot of observed against expected −log₁₀(P), with λGC |
| `plot_mqq` | both side by side on one −log₁₀(P) range |

All three read `MLOG10P` when present and −log₁₀(`P`) otherwise; they never change the
sumstats. Every plot returns a matplotlib `Figure` and writes it when `out=` is given (the
format comes from the extension: `.png`, `.pdf`, `.svg`, ...). How the figure looks
(size, fonts, colours) is set by the theme, see [Styles](Styles.md).

The examples use the BBJ type 2 diabetes sumstats that ship with the repository
(`test/ref/bbj_t2d_hm3_chr7_variants.txt.gz`: HapMap3 variants plus every variant on
chromosome 7, GRCh37). `T2D` is the path to that file:

```python
--8<-- "examples/7_visualization/_common.py:load"
```

## Manhattan + QQ

```python
--8<-- "examples/7_visualization/manhattan_qq.py:mqq"
```

![Manhattan and QQ plot](images/viz/mqq.png)

The default figure width is a single journal column (89 mm); `figure.width` takes
`single`, `onehalf` (120 mm), `double` (183 mm) or a width in mm.

## Manhattan plot

```python
--8<-- "examples/7_visualization/manhattan_qq.py:manhattan"
```

![Manhattan plot](images/viz/manhattan.png)

Variants below −log₁₀(P) = 2 (style key `thinning.floor`) are thinned to one point per
grid cell (`thinning.x_bins` × `thinning.y_bins`), so the plot stays fast and small for
tens of millions of variants. Scatter points
are rasterised in vector files; text and lines stay editable.

### Label the lead variants

`anno` names the column whose value labels each lead variant (one per `window_kb`
window, below `sig_level`). `anno="GENENAME"` labels each lead with its nearest gene;
any other column (for example `rsID`) is used as it is.

The nearest-gene lookup works in Manhattan, MQQ, Miami, genome-wide stacked and
[trumpet](TrumpetPlot.md) plots. It reads the Ensembl GTF of the study's build and
downloads it on first use unless it is already in the
[data directory](get-started/install.md#data-directory-and-registry). Phenogram,
regional and regional stacked labels read only an existing column;
`annotate_genes()` returns the nearest gene of each variant in `GENE`. The gene track under a regional plot is set separately
(`gtf`, `show_genes`).

```python
--8<-- "examples/7_visualization/manhattan_qq.py:anno"
```

![Manhattan plot with gene labels](images/viz/manhattan_anno.png)

### Highlight loci and add a suggestive line

`highlight` takes variant IDs (`SNPID`); every variant within `highlight_window_kb` of
them is coloured. `suggestive_level` adds a second threshold line.

```python
--8<-- "examples/7_visualization/manhattan_qq.py:highlight"
```

![Manhattan plot with highlighted loci](images/viz/manhattan_highlight.png)

## QQ plot

See [Genomic inflation (λGC)](calculations/genomic-inflation.md) for the
formula and the differences between the QQ label and `get_gc`.

```python
--8<-- "examples/7_visualization/manhattan_qq.py:qq"
```

![QQ plot](images/viz/qq.png)

`stratified=True` draws one curve per minor allele frequency bin (needs `EAF`):

```python
--8<-- "examples/7_visualization/manhattan_qq.py:stratified"
```

![MAF-stratified QQ plot](images/viz/qq_stratified.png)

## Full Manhattan and MQQ examples { #full-manhattan-and-mqq-examples }

Use the BBJ T2D study loaded above. Set the two locus aliases and use the same significance and
highlight settings for both plots.

```python
--8<-- "examples/7_visualization/manhattan_qq.py:genome_highlights"
--8<-- "examples/7_visualization/manhattan_qq.py:manhattan_full"
```

![Manhattan with labels and highlights](images/viz/manhattan_full.png)

Reuse those settings for the Manhattan panel and set `stratified=True` to compare QQ curves
across MAF bins.

```python
--8<-- "examples/7_visualization/manhattan_qq.py:mqq_full"
```

![Manhattan and stratified QQ](images/viz/mqq_full.png)

[Manhattan in the Gallery](Gallery.md#manhattan_full) · [MQQ in the Gallery](Gallery.md#mqq_full) · Rebuild with
`python examples/7_visualization/render_all.py manhattan_qq` from the repository root.

## Genome-wide cis and trans associations { #genome-wide-cis-and-trans-associations }

Start from the fixed-seed pairs made by `illustrative_eqtl()` in the example script. Pass the
target coordinates as a separate gene table. GWASLab classifies variants against their target
gene within the 500 kb cis window and uses point size for −log₁₀(P). `manhattan=True` adds
a Manhattan panel of the same associations above the heatmap, on the same genome x axis; its
height is the style key `gwheatmap.top_ratio` (a fraction of the heatmap height).

```python
--8<-- "examples/7_visualization/gallery_only.py:gwheatmap_full"
```

![Genome-wide cis and trans associations](images/viz/gwheatmap_full.png)

[Gallery figure](Gallery.md#gwheatmap_full) · Rebuild with
`python examples/7_visualization/render_all.py gallery_only` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-mqq --in t2d.gsf --out mqq.png --style-overrides '{"figure.width": "double"}'
gwaslab-agent viz plot-manhattan --in t2d.gsf --anno GENENAME --out manhattan.pdf
```

Parameters: [plot_manhattan](reference/viz.md#vizplot_manhattan),
[plot_qq](reference/viz.md#vizplot_qq), [plot_mqq](reference/viz.md#vizplot_mqq).

!!! note "Changes from v4"
    `plot_mqq(mode=...)` is split into `plot_manhattan`, `plot_qq` and `plot_mqq`;
    regional plots are [`plot_region`](guides/plot/regional-plot.md). `*_kwargs` parameters,
    `fig_args`, `save=` and `save_args=` are replaced by `style`, `style_overrides` and
    `out`. Plots do not modify the sumstats; the rows they cannot draw (no valid
    CHR/POS/P) are counted in the log, and `basic_check()` fixes them for good. Variants
    with P = 0 are drawn at the top of the axis instead of being dropped
    (`fill_data(cols=["MLOG10P"])` computes the real value from BETA/SE), and duplicated
    variants are drawn once. `style="classic"` draws the v4 colours described in the
    [theme guide](Styles.md#the-gwaslab-theme).

# Composite figures

Figures that combine several kinds of panels, with legends, colour bars and titles placed
by the panel core. Each is one call; the panels share the genomic x axis.

The association data are real: BBJ type 2 diabetes, BMI and height, with LD from 1000
Genomes EAS (see [Manhattan and QQ plots](Visualization.md) and
[Miami and stacked plots](MiamiPlot.md) for loading them). **The fine-mapping PIPs,
chromatin states, ATAC signal, chromatin loops and AlphaGenome-style predictions are
illustrative**: `examples/7_visualization/complex.py` makes them from fixed random seeds
so the figures can be rebuilt without downloads. Replace them with your own tables or
files; the layout stays the same.

## Two signals, fine-mapped

A regional panel with two leads (each coloured by its own r²), the PIPs of the two credible
sets, and the genes. Each credible set takes the colour and marker of the lead nearest its
top variant, so a signal looks the same in both panels, and a gene holding a lead takes that
lead's colour (the most significant one when it holds two). The r² key, one framed bar per
lead with its marker at the left end, sits above the top panel; the credible-set legend
moves beside the PIP panel because another panel sits above it.

```python
--8<-- "examples/7_visualization/complex.py:finemap"

finemap(s)  # s is the loaded BBJ type 2 diabetes study
```

![Regional plot with two leads, PIPs and genes](images/viz/complex_finemap.png)

`pipcs` is a table with `CHR`, `POS`, `PIP` and `CREDIBLE_SET_INDEX` (`0`: in no set),
as written by `read_pipcs`.

[Gallery figure](Gallery.md#complex_finemap) · [Standalone PIP plot](PanelSystem.md#posterior-inclusion-probabilities-and-credible-sets)

## Two studies with fine-mapping

`plot_stacked` over a region draws one regional panel per study, then the PIPs and the
genes; every panel gets a line at each study's lead.

```python
--8<-- "examples/7_visualization/complex.py:stacked_finemap"
```

![Stacked regional plot of two studies with PIPs](images/viz/complex_stacked_region.png)

## Genome-wide, per-study options

`per_study` sets options for one study's panel: here gene labels for BMI and a QQ plot
beside height. `axes.cut` compresses the −log₁₀(P) axis above 60 in every panel, so the
height peaks do not flatten the rest. The gene labels sit above the top panel, outside the
gap between the rows.

```python
--8<-- "examples/7_visualization/complex.py:stacked_qq"
```

![Stacked Manhattan plots with labels, broken axis and one QQ plot](images/viz/complex_stacked_genome.png)

## Regulatory context

Layer panels from in-memory data: a signal (`x`, `value` table), chromatin states (one row
per sample) and loops coloured by score, with a colour bar in a band above the arcs. A
dashed line marks the variant on every panel.

```python
--8<-- "examples/7_visualization/complex.py:chromatin"
```

![Genes, ATAC signal, chromatin states and loops](images/viz/complex_chromatin.png)

The arcs table is BEDPE (`chrom1`, `chromStart1`, `chromEnd1`, `chrom2`, `chromStart2`,
`chromEnd2`, `score`); `chromatin` reads Roadmap 15-state BED files.

## Predicted variant effect (AlphaGenome)

`alphagenome` panels draw the bundles of gwaslab-alphagenome: REF and ALT RNA-seq on one
axis with an ALT − REF panel under it, a DNase track and a contact map. Track titles come
from the bundle's metadata.

```python
--8<-- "examples/7_visualization/complex.py:alphagenome"
```

![AlphaGenome-style tracks: REF/ALT, difference, DNase, contact map](images/viz/complex_alphagenome.png)

The bundles here are built with `TrackBundle`, `OverlayBundle` and `ContactBundle`
(`gwaslab_agent.viz.prepare.bundles`) from made-up values; gwaslab-alphagenome returns the same
types from the API.

## A figure for a slide

`title`, `xlabel` and `ylabel` replace the plot's own titles, and `style_overrides`
enlarges the fonts and widens the figure.

```python
--8<-- "examples/7_visualization/complex.py:publication"
```

![Regional plot with larger fonts and custom titles](images/viz/complex_publication.png)

See [Styles](Styles.md#title-and-axis-titles) for where each title goes, and
[Tracks and panels](PanelSystem.md) for every panel kind and layer.

# Phenogram

`plot_phenogram` draws the chromosomes as ideograms (cytobands of the bundled hg19 or hg38
UCSC table) and marks the lead variants next to their position.

The example uses the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md):

```python
--8<-- "examples/7_visualization/genome_layouts.py:phenogram"
```

![Phenogram](images/viz/phenogram.png)

Lead variants are extracted with `sig_level` and `window_kb` (`extract_leads=False` marks
every row instead, for a table of loci you prepared). A line across the chromosome marks
each position (style key `phenogram.line_color`) and a leader joins it to its marker or label.

## Labels and groups

`anno` names the label column; a variant without a value there is labelled `CHR:POS`.
The column must exist: unlike the Manhattan plot, `anno="GENENAME"` does not look up the
nearest gene. For gene labels, use a column of gene names; `annotate_genes()` returns the
nearest gene of each variant in `GENE`.
`only_annotated_chr=True` keeps only the chromosomes that carry a mark.

```python
--8<-- "examples/7_visualization/genome_layouts.py:phenogram_anno"
```

![Phenogram with labels](images/viz/phenogram_anno.png)

`group` names a column (for example the trait of each locus): every group gets its own
marker shape and colour (`phenogram.markers`, `phenogram.colors`) and a legend entry. A
locus reported for several groups is written once, with one marker per group.

```python
--8<-- "examples/7_visualization/genome_layouts.py:phenogram_group"
```

![Phenogram with groups](images/viz/phenogram_group.png)

`shape` and `color` encode two columns instead: here marker shape is the trait and
colour tells known from novel loci. A locus gets one marker per (shape, colour) pair, and
there is a Shape legend and a Color legend side by side above the figure (shapes drawn in
`phenogram.legend_color`).

```python
--8<-- "examples/7_visualization/genome_layouts.py:phenogram_shape_color"
```

![Phenogram with shape and colour](images/viz/phenogram_shape_color.png)

Labels are outlined in white so they read over leaders (`phenogram.halo_width`,
`phenogram.halo_color`; 0 turns it off) and can be bold (`phenogram.fontweight`). Markers
have a thin edge (`phenogram.marker_edgecolor`, `phenogram.marker_edgewidth`).

Chromosomes X and Y are drawn with `include_sex_chr=True`.

## Layout

Markers and labels never overlap:

- Variants of one chromosome with the same label, or within `phenogram.merge_kb` of each
  other when one has no label, form one block: its markers, then its label (wrapped at
  commas after `phenogram.wrap_chars` characters).
- Blocks of a chromosome are stacked `phenogram.block_gap` apart, as close to their
  variants as they fit; leaders fan out from the chromosome to the moved blocks. When a
  row is too short for its blocks the figure grows taller (unless `figure.height` or
  `figure.aspect` is set).
- Each chromosome is as wide as its widest block needs, so labels stop
  `phenogram.column_gap` before the next chromosome. A row holds up to `phenogram.ncols`
  chromosomes, fewer when the labels need the width; `figure.width: double` fits more.

Sizes are in points (`ideogram.width`, `phenogram.marker_size`, `phenogram.leader_length`),
so marks keep their size at any figure width.

## Ancestry and subtype { #ancestry-and-subtype }

Use one row per illustrative report. Colour encodes ancestry and shape encodes subtype. Locus A
has four reports and three distinct combinations, so its single label is accompanied by three
markers. The grid includes chromosome X.

```python
import gwaslab_agent as gl
import pandas as pd

--8<-- "examples/7_visualization/genome_layouts.py:phenogram_ancestry_subtype"

phenogram_ancestry_subtype()
```

![Phenogram by ancestry and subtype](images/viz/phenogram_ancestry_subtype.png)

For one grouping column, replace the `shape` and `color` arguments with `group="ancestry"`
or `group="subtype"`. Each group then has its own colour and marker.
Pass `out="phenogram.svg"` to `phenogram_ancestry_subtype()` for editable locus labels.
Set `phenogram.halo_width` above zero to add an outline when text needs to stand out over the leaders.

[Gallery figure](Gallery.md#phenogram_ancestry_subtype) · Rebuild with
`python examples/7_visualization/render_all.py genome_layouts` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-phenogram --in t2d.gsf --anno rsID --out phenogram.pdf
```

Parameters: [plot_phenogram](reference/viz.md#vizplot_phenogram).

!!! note "Changes from v4"
    `anno_shape` and `anno_color` are `shape` and `color`; one column for both is `group`.

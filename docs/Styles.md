# Styles

Every plot takes two arguments that decide how it looks, and nothing else does:

- `style`: the `gwaslab` theme (the default), or the path of a theme YAML file that
  changes some of its keys;
- `style_overrides`: a dict of dotted keys that change single values of the theme,
  for example `{"figure.width": "double", "scatter.size": 2}`.

Plot parameters only choose *what* is shown (region, significance level, labels,
highlights). Fonts, colours, sizes, line widths, figure size and output resolution all
come from the theme, so figures drawn with the same theme match each other.

The examples use the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md).

## The gwaslab theme

Journal figures without post-editing, in the GWASLab v4 colours: 89 / 120 / 183 mm widths,
7 pt Arial, left and bottom spines only, editable text in PDF and SVG, 600 dpi for raster
files. Lead-variant labels are italic at 40°; the regional plot has the r² colour bar above
the panel (right-aligned; inside its top right when another panel sits above), a dashed red
lead line and gene names above the genes.

=== "Example"

    ```python
    --8<-- "examples/7_visualization/styles.py:gwaslab"
    ```

    ![gwaslab theme](images/viz/style_gwaslab.png)

    ![gwaslab theme, regional plot](images/viz/style_gwaslab_region.png)

=== "Colours"

    Every plot draws from the same GWASLab v4 colours, so a colour means the same thing in
    every figure. Chromatin states and ideogram stains follow Roadmap and UCSC and are not
    part of this set.

    | Colour | Name | Used for |
    |---|---|---|
    | <span class="gl-swatch" style="background:#FF0000"></span>`#FF0000` | red | lead variant, lead line, variant position lines, r² 0.8–1 |
    | <span class="gl-swatch" style="background:#CB132D"></span>`#CB132D` | deep red | highlighted loci, first colour of a series, cis, negative correlation |
    | <span class="gl-swatch" style="background:#020080"></span>`#020080` | navy | genes, tracks, arcs, r² < 0.2, darkest step of a scale |
    | <span class="gl-swatch" style="background:#597FBD"></span>`#597FBD` <span class="gl-swatch" style="background:#74BAD3"></span>`#74BAD3` | blues | the two Manhattan chromosome colours; `#597FBD` is also the second colour of a series and positive correlation |
    | <span class="gl-swatch" style="background:#86CEF9"></span>`#86CEF9` | sky blue | r² 0.2–0.4, lightest step of a scale |
    | <span class="gl-swatch" style="background:#5858FF"></span>`#5858FF` | violet | recombination rate |
    | <span class="gl-swatch" style="background:#24FF02"></span>`#24FF02` <span class="gl-swatch" style="background:#008000"></span>`#008000` | greens | r² 0.4–0.6; series green |
    | <span class="gl-swatch" style="background:#FDA400"></span>`#FDA400` | orange | r² 0.6–0.8; series orange |
    | <span class="gl-swatch" style="background:#AD5691"></span>`#AD5691` <span class="gl-swatch" style="background:#800080"></span>`#800080` | purples | series |
    | <span class="gl-swatch" style="background:#000000"></span>`#000000` <span class="gl-swatch" style="background:#555555"></span>`#555555` <span class="gl-swatch" style="background:#808080"></span>`#808080` <span class="gl-swatch" style="background:#CCCCCC"></span>`#CCCCCC` <span class="gl-swatch" style="background:#E4E4E4"></span>`#E4E4E4` <span class="gl-swatch" style="background:#FFFFFF"></span>`#FFFFFF` | greys | text, lines, non-significant points, missing values, background |

    - **r² bins** (0–0.2 to 0.8–1): <span class="gl-swatch" style="background:#020080"></span> <span class="gl-swatch" style="background:#86CEF9"></span> <span class="gl-swatch" style="background:#24FF02"></span> <span class="gl-swatch" style="background:#FDA400"></span> <span class="gl-swatch" style="background:#FF0000"></span>
    - **Series**: several leads, credible sets, highlight groups, tracks and phenogram
      categories, in this order: <span class="gl-swatch" style="background:#CB132D"></span> <span class="gl-swatch" style="background:#597FBD"></span> <span class="gl-swatch" style="background:#008000"></span> <span class="gl-swatch" style="background:#FDA400"></span> <span class="gl-swatch" style="background:#AD5691"></span> <span class="gl-swatch" style="background:#800080"></span>. Highlights skip blue, which would vanish on
      the blue chromosomes.
    - **Scales**: ordered values (power curves) run sky blue to navy;
      correlations run deep red (−1) through white to blue (+1).

## Style a grouped distribution

Histograms, boxplots and bars use the theme's categorical `palette`. The two
calls below use the same score values, bin edges and batch order. The first uses
the GWASLab palette. The second overrides the group colours and moves the key
below the axes. In the [MRI example](phenotype/index.md#center-mri-traits-within-scan-batches)
each batch keeps its colour across both panels.

```python
import pandas as pd
import gwaslab_agent as gl

scores = pd.DataFrame({"IID": list("abcdef"), "score": [-1, 0, 1, 0, 1, 2],
                       "batch": ["A", "A", "A", "B", "B", "B"]})
gl.plot_prs_distribution(scores, score="score", group="batch", bins=3)
gl.plot_prs_distribution(scores, score="score", group="batch", bins=3,
                         style_overrides={"palette": ["#0072B2", "#D55E00"],
                                          "legend.position": "below"})
```

Use `distribution.group_width` to set the fraction of each category occupied by
bars or grouped boxes, and `distribution.box_fraction` for the box width within
each slot. `distribution.overlap_alpha` controls overlapping histogram fills.

## Overriding single keys

```python
--8<-- "examples/7_visualization/styles.py:overrides"
```

![Manhattan plot with style overrides](images/viz/style_overrides.png)

An unknown key or a value of the wrong type raises an error that names the closest valid
keys. Common keys:

| Key | Values |
|---|---|
| `figure.width` | `single` (89 mm), `onehalf` (120 mm), `double` (183 mm) or mm |
| `figure.height`, `figure.aspect` | height in mm, or height / width |
| `font.family`, `font.size`, `font.label_size` | font list; tick/text and axis-label size in pt |
| `font.title_size` | size of the figure `title` in pt |
| `axes.ylim` | `[min, max]` of the −log₁₀(P) axis |
| `axes.cut`, `axes.cut_share` | compress the −log₁₀(P) axis above this value (e.g. `20`) so one extreme peak does not flatten the rest; the part above takes this fraction of the height |
| `axes.skip` | start the −log₁₀(P) axis here (e.g. `2`); points below are not drawn |
| `palette` | categorical colours, in order |
| `chromosome.colors` | the two alternating Manhattan colours |
| `scatter.size`, `scatter.rasterized` | marker diameter in pt (genome-wide plots use 1.6 unless set; `highlight.size` 2.0); rasterise points in vector files |
| `thresholds.color`, `thresholds.linestyle` | significance lines |
| `thresholds.extra_levels`, `thresholds.extra_color` | more P-value lines on genome-wide panels, e.g. `[1e-5]` |
| `miami.shared_ylim` | `false`: each Miami half fits its own study instead of one symmetric range |
| `figure.side_ratio` | width of the Manhattan panel relative to the QQ panel beside it (`3`) |
| `qq.maf_edges` | MAF bin edges of the stratified QQ plot |
| `density.mean_line`, `density.median_line`, `density.color_by_density` | SNP density guides; shade points by density level |
| `ld_block.max_variants`, `ld_block.cell_values`, `ld_block.labels` | at most this many variants in an LD triangle (400; `null` = all); r² in each cell; variant IDs above the positions (`highlight` or `all`) |
| `regression.text` | fit text of effect comparisons: `full`, `r`, `r2` or `none` |
| `heatmap.vmin`, `heatmap.vmax`, `heatmap.value_decimals` | colour range and decimals of the association heatmap |
| `labels.fontsize`, `labels.max`, `labels.rotation` | lead-variant labels |
| `ld.colors` | the five r² bin colours |
| `ld.legend`, `ld.lead_line`, `ld.edgewidth` | Choose an r² key (`colorbar` by default, `bars` or `markers`), draw a line at the lead and set marker outlines. With multiple references, each bar pairs its reference ID with a marker. |
| `ld.links`, `ld.link_threshold` | lines from each variant with r² ≥ the threshold (0.2) to its lead on regional panels, behind the points (off by default) |
| `ld.multi_colors`, `ld.multi_markers` | colour and marker of each lead when there are several |
| `genes.color`, `genes.highlight_color` | gene track; genes at the lead (with several leads, a gene takes the colour of its most significant lead) |
| `genes.label_position`, `genes.label_color` | gene names `below` or `above`; their colour |
| `recombination.ylim` | `[min, max]` of the recombination axis |
| `legend.position` | where legends go: `above` (default), `right`, `below`, `inside` or `none` |
| `legend.hide`, `legend.ncol`, `legend.inside_loc` | legends not drawn, by name (e.g. `[maf]`); entries per row; corner when `inside` |
| `colorbar.position`, `colorbar.length`, `colorbar.thickness` | region r² colour bar `above` (default), `inside` or `none`; its size in mm. Track panels use the same keys for the arc-score, LD-triangle and contact-map colour bars (length capped by the room in the panel; `none` hides them) |
| `save.dpi`, `save.transparent` | raster resolution; transparent background |
| `save.format` | file format (`pdf`, `svg`, `png`, ...); null = from the extension of `out`. When set, it wins over the extension: the file keeps its name and a warning is logged |

## Legends

Every plot draws its legends the same way: no frame, the theme font size, the title on its
own line above the entries, and the entries in a row. They sit outside the plot, above it
and left-aligned, so they never cover data; a row wider than the plot wraps, and several
legends sit side by side. When another panel sits directly above (stacked figures), the
legend goes to the right of the panel instead. The r² colour bar of a regional plot sits
above the panel at its right end, with the lead variant and an NA cell beside it.

```python
mysumstats.plot_qq(stratified=True, style_overrides={"legend.position": "inside"})
mysumstats.plot_trumpet(hue="TRAIT", size="MLOG10P", style_overrides={"legend.hide": ["power"]})
```

Each legend has a name (`maf`, `power`, `hue`, `size`, `group`, `credible_set`, `r2`,
`series`, ...), used by `legend.hide` and set as the legend's `gid` (`gl-key:<name>`) on the
returned figure, so it can be found and changed with matplotlib:

```python
from gwaslab_agent.viz.layers.legend import find_keys
fig = mysumstats.plot_trumpet(...)
find_keys(fig)["power"].set_visible(False)
```

A `legend.hide` name that no plot draws (a typo such as `pwer`) logs a warning that lists
the key names. A valid name that this figure does not draw, such as `r2` on a regional
plot without LD, is ignored without a warning.

## Title and axis titles

Every plot takes `title`, `xlabel` and `ylabel`:

```python
mysumstats.plot_mqq(title="BMI (BBJ)", ylabel="$-\\log_{10}(P)$, GC-corrected")
```

- `title` sits above everything drawn, at the left edge, in `font.title_size`.
- `xlabel` replaces the x-axis title of the main panels (the bottom one in a stack).
- `ylabel` replaces the y-axis title of each main panel. Where the title has a study name on
  its first line (stacked plots), only the last line changes, so the study names stay. Side
  panels (the QQ beside a Manhattan) and panels without a y title (genes) keep theirs.

## Output formats

The format comes from the extension of `out`. Vector files (`.pdf`, `.svg`, `.eps`) keep
text editable (`save.pdf_fonttype: 42`, `save.svg_fonttype: none`), with scatter points
rasterised so files stay small:

```python
--8<-- "examples/7_visualization/styles.py:vector"
```

## Your own theme

A theme file overrides `gwaslab` sparsely; keys it does not set keep their `gwaslab`
value:

```yaml
# lab.yaml
figure: {width: double}
font: {family: [Helvetica, Arial]}
chromosome: {colors: ["#1F4E79", "#9DC3E6"]}
```

```python
s.plot_mqq(style="lab.yaml", out="mqq.png")
```


## All keys

The gwaslab theme sets every key; this is the file itself
(`src/gwaslab_agent/viz/themes/gwaslab.yaml`):

??? note "gwaslab.yaml"
    ```yaml
    --8<-- "src/gwaslab_agent/viz/themes/gwaslab.yaml"
    ```

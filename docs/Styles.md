# Styles

Every plot takes two arguments that decide how it looks, and nothing else does:

- `style`: a theme name (`academic` by default, `presentation`, `classic`) or the path of
  a theme YAML file;
- `style_overrides`: a dict of dotted keys that change single values of the theme,
  for example `{"figure.width": "double", "scatter.size": 2}`.

Plot parameters only choose *what* is shown (region, significance level, labels,
highlights). Fonts, colours, sizes, line widths, figure size and output resolution all
come from the theme, so figures drawn with the same theme match each other.

The examples use the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md).

## academic (default)

Journal figures without post-editing: 89 / 120 / 183 mm widths, 7 pt Arial, left and bottom
spines only, editable text in PDF and SVG, 600 dpi for raster files. The colours are those
of GWASLab v4: the logo-blue chromosome pair, highlighted loci in red, navy-to-red r² bins
with a red lead triangle and lead line, a navy gene track with the gene at the lead in red,
and the v4 palette for categories (studies, groups).

```python
--8<-- "examples/7_visualization/styles.py:academic"
```

![academic theme](images/viz/style_academic.png)

## presentation

The same colours and layout with larger fonts, thicker lines and markers, and double
width, for slides and posters.

```python
--8<-- "examples/7_visualization/styles.py:presentation"
```

![presentation theme](images/viz/style_presentation.png)

## classic

The rest of the GWASLab v4 look at the academic sizes: larger significant points, italic
labels at 40°, the r² colour bar inside the regional panel, a dashed lead line, and gene
names above the genes. The
recombination axis runs from 0 to 100 cM/Mb.

```python
--8<-- "examples/7_visualization/styles.py:classic"
```

![classic theme](images/viz/style_classic.png)

![classic theme, regional plot](images/viz/style_classic_region.png)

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
| `scatter.size`, `scatter.rasterized` | marker size in pt; rasterise points in vector files |
| `thresholds.color`, `thresholds.linestyle` | significance lines |
| `labels.fontsize`, `labels.max`, `labels.rotation` | lead-variant labels |
| `ld.colors` | the five r² bin colours |
| `ld.legend`, `ld.lead_line`, `ld.edgewidth` | r² key as `bars` (framed bar above the panel, the lead's marker at its left end; one per lead), `markers` or `colorbar`; line at the lead; marker outlines |
| `ld.multi_colors`, `ld.multi_markers` | colour and marker of each lead when there are several |
| `genes.color`, `genes.highlight_color` | gene track; genes at the lead (with several leads, a gene takes the colour of its most significant lead) |
| `genes.label_position`, `genes.label_color` | gene names `below` or `above`; their colour |
| `recombination.ylim` | `[min, max]` of the recombination axis |
| `save.dpi`, `save.transparent` | raster resolution; transparent background |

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

A theme file overrides `academic` sparsely; keys it does not set keep their academic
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

`gwaslab list styles` lists the built-in themes.

## All keys

The academic theme sets every key; this is the file itself
(`src/gwaslab/viz/themes/academic.yaml`):

??? note "academic.yaml"
    ```yaml
    --8<-- "src/gwaslab/viz/themes/academic.yaml"
    ```

# Tracks and panels

Genomic tracks over one region, alone or stacked on one x axis:

| Op | Figure |
|---|---|
| `gl.plot_track` | genes or intervals (GTF, BED, bigBed) or a signal (bigWig) |
| `gl.plot_arc` | arcs between the two ends of each contact in a BEDPE file |
| `plot_ld_block` | LD heatmap (rotated triangle) of the variants in a region, LD from a VCF |
| `gl.plot_panels` | any of the above, and other layers, stacked from a YAML layout |

The examples use the BBJ T2D sumstats loaded as in [Manhattan and QQ plots](Visualization.md),
the 1000 Genomes EAS VCF of `test/ref/` (`VCF`) and the Ensembl GRCh37 protein-coding
GTF that gwaslab caches in `~/.gwaslab_agent/` when it first annotates genes (`GTF`).

## Gene track

```python
--8<-- "examples/7_visualization/panels.py:track"
```

![Gene track](images/viz/track.png)

The format comes from the extension (`file_format=` overrides it). For GTF,
`feature_type` picks the feature (`gene` by default); for BED, `name_column` names the
label column. `highlight` takes bp positions: each gets a vertical line and features
containing one are coloured.

## LD block

```python
--8<-- "examples/7_visualization/panels.py:ld_block"
```

![LD block](images/viz/ld_block.png)

Variants of the region found in the VCF form the triangle; the bar on top marks their
positions and `highlight` (variant IDs) colours a variant's connector.

## Arcs

```python
gl.plot_arc("loops.bedpe", region="7:126253550-128253550")
```

Arcs are coloured by the BEDPE `score` column when it holds numbers (`arcs.cmap`), with a
colour bar in a band above the arcs; `score_col` names another column, and
`score_col=None` draws every arc in `arcs.color`. `min_score` and `max_arcs` filter the
contacts. In a layout the `arcs` layer takes the same choice as `score:`.

## Panels from a layout

`gl.plot_panels` stacks panels on one genomic x axis. A layout is a YAML file (or a dict)
that lists panels and, in each panel, the layers to draw:

```yaml
--8<-- "examples/7_visualization/panels_layout.yaml"
```

```python
--8<-- "examples/7_visualization/panels.py:panels"
```

![Stacked panels](images/viz/panels.png)

Relative paths resolve against the layout file. `data=` passes Python objects that layer
entries name with `data:` (an `ld_block` layer uses `data["sumstats"]` by default).
Layer names:

| Layer | Entry keys | Draws |
|---|---|---|
| `feature_track` | `file` (GTF/BED/bigBed), `feature_type`, `name_column` | genes or intervals |
| `signal_track` | `file` (bigWig), `ylabel` | a coverage signal |
| `arcs` | `file` (BEDPE), `score` | contacts |
| `chromatin` | `files`, `labels` | chromatin-state BEDs, one row per file |
| `ld_block` | `vcf`, `data`, `highlight` | LD triangle |
| `contact_map` | `data` | a contact matrix (e.g. AlphaGenome), with a colour bar of its values |
| `variant_lines` | `positions` | vertical lines at bp positions |

Without `height_ratio` (or `figure.height_ratios`), a panel holding an LD or contact
triangle is 3 units high and every other panel 1.

A panel's `title` is its y-axis title; `heading` adds a title at its top left (for a
`kind` that expands into several panels, on the first). A `chromatin` panel gets a legend
of the states it shows (`chromatin.state_names`, the Roadmap 15-state model by default).

The layout's `figure` sets the `figure.*` style keys `width`, `height` and `aspect`, and
`height_ratios` (a layout field, not a style key: one positive number per panel);
`style` and `style_overrides` work as in every plot, and the op's arguments win over the
layout's. `variants` draws a dashed line at those positions on every track panel.

### Whole panels by kind

Instead of `layers`, a panel can name a *kind*: a whole association panel built the same
way as in `plot_region` and `plot_stacked`. `SumstatsMulti.plot_stacked` is such a layout
generated in code, so the two give the same figure.

| Kind | Entry keys | Draws |
|---|---|---|
| `regional` | `data`, `ld_vcf`, `lead`, `anno`, `highlight`, `sig_level` | one study's variants in the region, coloured by r² with its lead |
| `genes` | `gtf` (default: the build's Ensembl genes) | gene track; genes at any lead highlighted (with several leads, in the colour of their most significant lead) |
| `pip` | `pipcs` (file or `data` name) | fine-mapping PIPs by credible set |
| `association` | `data`, `anno`, `highlight`, `sig_level`, `suggestive_level`, `window_kb`, `qq` | one study genome-wide (layouts without a `region`); `qq: true` adds its QQ plot beside it |
| `alphagenome` | `data` or `ag_spec`, `tracks`, `difference`, `strand` | one panel per track of a predicted-track bundle |
| any layer above | that layer's keys | a panel of that one layer: `{kind: ld_block, vcf: ...}` is `{layers: [{layer: ld_block, vcf: ...}]}` |

In a `pip` panel each credible set has its own colour (`credible_sets.colors`) and marker shape
(`credible_sets.markers`), so sets read apart in greyscale; variants in no set are grey
(`credible_sets.other_color`, `credible_sets.other_marker`). With several leads, a set takes the
colour and marker of the lead nearest its top variant (within 250 kb) instead, matching the
regional panel. The `Credible set` legend is a row
above the panel when it is the top one (as in `plot_pipcs`), else beside its right edge,
clear of the panel above. Set `title` on a `pip` panel to label its summary statistics
source or fine-mapping method on the y axis.

Legends and colour bars are placed by the panel core after every panel is drawn: a row
above the panel, beside its right edge, a band inside its top (arc scores) or its
lower-right corner (r² of an LD triangle, the values of a contact map). Legends look the
same in every panel (see [Styles](Styles.md#legends)). A legend that wants the row above
moves beside the panel when another panel sits above it; the r² bar or bars of a regional
panel move into a band inside its top instead, since the recombination axis holds the
right edge.

Kinds and layer panels mix freely over a region. Panels with computed LD share a single r²
legend on the first of those panels when their reference variants and order match.
When the references or their order differ, each panel with computed LD gets its own legend.
The style setting `ld.lead_line` marks the lead variants with vertical lines.

```yaml
region: "7:126753550-127753550"
panels:
  - {kind: regional, data: t2d, ld_vcf: EAS.chr7.vcf.gz, title: T2D}
  - {kind: genes}
  - layers: [{layer: signal_track, file: atac.bw, ylabel: ATAC}]
```

An `alphagenome` panel takes a bundle from gwaslab-alphagenome (`data:` an object passed
in `data=`, or `ag_spec:` to fetch it) and draws one panel per track (`tracks: [0, 2]` for
some):

- a variant-effect bundle (REF and ALT) draws both on one axis and, unless
  `difference: false`, an ALT − REF panel under it, with a line at the variant;
- a contact bundle draws one triangle per map, a junction bundle one arc panel per strand
  (`strand: "+"` for one).

Track titles are horizontal, up to three lines from the track metadata: biosample,
ontology CURIE, assay.

```yaml
region: "7:127000000-127400000"
panels:
  - {kind: genes}
  - {kind: alphagenome, data: effect, tracks: [0]}
  - {kind: alphagenome, data: hic}
```

Without a `region`, `association` panels share one chromosome axis built from all studies:

```yaml
panels:
  - {kind: association, data: t2d, title: T2D, anno: GENENAME}
  - {kind: association, data: bmi, title: BMI}
```

## Gene track with feature names and highlight { #gene-track-with-feature-names-and-highlight }

Use the Ensembl GRCh37 GTF subset in `examples/tutorial/pax4.grch37.gtf`. Use `gene_name` to
label the models and highlight the gene containing the BBJ lead.

```python
--8<-- "examples/7_visualization/panels.py:track_full"
```

![Gene track with PAX4 highlighted](images/viz/track_full.png)

[Gallery figure](Gallery.md#track_full) · Rebuild with
`python examples/7_visualization/render_all.py panels` from the repository root.

## Scored and filtered arcs { #scored-and-filtered-arcs }

The fixed-seed BEDPE contacts in the example script are illustrative. Filter contacts scoring
below 8, keep up to five by score and use the colour bar to read their scores. The vertical line
marks the PAX4 lead.

```python
--8<-- "examples/7_visualization/gallery_only.py:arc_input"
--8<-- "examples/7_visualization/gallery_only.py:arc_full"
```

![Filtered BEDPE contacts with scores](images/viz/arc_full.png)

[Gallery figure](Gallery.md#arc_full) · Rebuild with
`python examples/7_visualization/render_all.py gallery_only` from the repository root.

## Posterior inclusion probabilities and credible sets

The example uses the BBJ T2D PAX4 window with two illustrative credible sets.
Each set gets a distinct marker and colour. Variants outside the sets appear in grey.
The script derives PIPs from the association strengths in each window for this example.

```python
--8<-- "examples/7_visualization/gallery_only.py:pipcs"
```

![Two illustrative credible sets at PAX4](images/viz/pipcs.png)

[Gallery figure](Gallery.md#pipcs) · Rebuild with
`python examples/7_visualization/render_all.py gallery_only` from the repository root.

For multiple aligned tracks, see the [regional association, PIP and gene example](ComplexFigures.md#two-signals-fine-mapped).

## Command line

```bash
gwaslab-agent viz plot-track --track-path genes.gtf.gz --region 7:127053550-127453550 --out track.png
gwaslab-agent viz plot-panels --layout layout.yaml --out panels.pdf
```

Parameters: [plot_track](reference/viz.md#vizplot_track),
[plot_arc](reference/viz.md#vizplot_arc),
[plot_ld_block](reference/viz.md#vizplot_ld_block),
[plot_panels](reference/viz.md#vizplot_panels).

!!! note "Changes from v4"
    `gl.Panel(...)` objects and `Sumstats.Panel` were removed; a figure of panels is a
    layout passed to `gl.plot_panels`. Track colours, line widths and fonts are style keys
    (section `tracks`). Region axes use Mb tick labels chosen by matplotlib, as in
    `plot_region`, instead of five evenly spaced positions.

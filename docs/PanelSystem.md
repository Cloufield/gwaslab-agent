# Stacked panels: `plot_panels`, `plot_track`, `plot_arc`

`gl.plot_panels(layout)` stacks panels over one genomic region on a shared x axis. A
layout (a YAML file, or a dict from Python) lists panels; each panel lists **layers** by
name. The op reads every file, prepares the data and draws the layers with one theme, so a
track, a contact map and an LD block in one figure share fonts, sizes and colours.

`gl.plot_track` and `gl.plot_arc` draw a single track or arc panel; they are the same
layers with a one-panel layout.

Parameters of each op, and every style key, are listed in the
[viz reference](reference/viz.md).

## Layout

```yaml
region: "7:126253550-128253550"          # optional; plot_panels(region=...) wins
figure: {width: double, height_ratios: [1, 1, 1, 2]}
style: academic                          # optional; plot_panels(style=...) wins
style_overrides: {"tracks.color": "#000000"}
variants: [126520000]                    # vertical lines on every track panel
panels:
  - title: Genes                         # y-axis label
    layers: [{layer: feature_track, file: genes.gtf.gz}]
  - title: Loops
    layers: [{layer: arcs, file: loops.bedpe.gz, score: score}]
  - layers: [{layer: chromatin, files: [E098_15_coreMarks_mnemonics.bed.gz], labels: [E098]}]
  - layers: [{layer: ld_block, vcf: ref.vcf.gz, data: sumstats}]
```

```python
import gwaslab as gl

mysumstats = gl.Sumstats("t2d.txt.gz", fmt="gwaslab")
fig = gl.plot_panels("layout.yaml", data={"sumstats": mysumstats}, out="panels.pdf")
```

```bash
gwaslab viz plot-panels --layout layout.yaml --out panels.pdf
```

Relative paths in a layout file are resolved against the file's directory.

| Layer | Entry keys | Draws |
|---|---|---|
| `feature_track` | `file` (GTF/GFF, BED, bigBed) or `data`; `format`, `feature_type` (`gene`), `name_column`, `highlight` (bp), `labels`, `ylabel` | stacked intervals; GTF genes with exons; names with strand arrows |
| `signal_track` | `file` (bigWig), or `data` (a `TrackBundle`/`OverlayBundle`, or a table `x, value`), `track`, `ylabel` | signal line with filled area; REF/ALT overlays |
| `arcs` | `file` (BEDPE) or `data` (BEDPE table, `JunctionBundle`); `score`, `min_score`, `max_arcs`, `strand` | cis contacts / splice junctions as arcs; colour bar when scored |
| `chromatin` | `files`, `labels` | Roadmap 15-state segments, one row per sample |
| `ld_block` | `vcf`, `data` (sumstats; default `sumstats`), `highlight` (variant ids) | r² triangle with variant positions |
| `contact_map` | `data` (a `ContactBundle`), `track` | contact matrix as a triangle |
| `variant_lines` | `positions` | vertical lines |

`data:` names an object passed as `plot_panels(data={...})` (Sumstats, DataFrames,
AlphaGenome bundles). An entry with `ag_spec:` fetches its bundle through the optional
`gwaslab-alphagenome` package. Any other registered layer can be named; it receives
`data` and the remaining keys of its entry (`gwaslab.api.panels.register_panel_loader`
adds a loader for a layer that needs files read).

## Style

There is no `fig_kwargs`, `save_kwargs` or per-panel `fontsize`: use `style` and dotted
`style_overrides` keys. Sections used by these layers: `tracks.*`, `arcs.*`, `ld.*`,
`ld_block.*`, `contact.*`, `chromatin.*`, plus `figure.*`, `font.*` and `save.*`.

```python
gl.plot_track("genes.gtf.gz", region="7:126253550-128253550", highlight=[126520000],
              style_overrides={"figure.width": "double", "tracks.fontstyle": "normal"})
gl.plot_arc("loops.bedpe.gz", region="7:126253550-128253550", score_col="score",
            style_overrides={"arcs.cmap": "plasma"}, out="loops.png")
```

## Changes from v4

- `gl.Panel(...)`, `Sumstats.Panel(...)` and `plot_panels([panel, ...], titles=..., fig_kwargs=...)`
  are replaced by the layout above. Panel types map to layers: `track` → `feature_track`
  or `signal_track`, `arc` → `arcs`, `chromatin` → `chromatin`, `ld_block` → `ld_block`,
  `ag_tracks`/`ag_overlay` → `signal_track`, `ag_contact` → `contact_map`,
  `ag_sashimi` → `arcs`. `region` and `pipcs` panels return when the regional and
  credible-set plots are rebuilt as layers.
- `plot_track(track_path, region=(7, start, end), color=..., taf=...)` →
  `plot_track(track_path, region="7:start-end", style_overrides={"tracks.color": ...})`;
  it returns a Figure instead of `(ax, texts)`.
- `plot_arc(bedpe_path, region, color_by_score=True, cmap=...)` →
  `plot_arc(bedpe_path, region="...", score_col="score", style_overrides={"arcs.cmap": ...})`;
  it returns a Figure instead of `(ax, table)`.

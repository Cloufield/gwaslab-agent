# Phenogram plot

!!! info "Available since v4.2.0; rebuilt in v5"

A **phenogram** draws the chromosomes as ideograms (UCSC cytoband stains, centromere
pinch) in a grid, one row of chromosomes per axis, and marks variants at their positions:
a line across the chromosome and a marker beside it. Labels are spread so they do not
overlap and joined to their variant by a leader line. With `group=`, each group gets its
own colour and a legend entry.

Parameters and style keys: [viz reference](reference/viz.md#vizplot_phenogram).

## `.plot_phenogram()`

```python
import gwaslab as gl

mysumstats = gl.Sumstats("t2d.txt.gz", fmt="gwaslab", build="19")
mysumstats.plot_phenogram(out="phenogram.pdf")                     # lead variants at 5e-8
```

```bash
gwaslab viz plot-phenogram --in t2d.gsf --out phenogram.pdf
```

The op needs `CHR` and `POS`, and `MLOG10P` when it extracts leads (`extract_leads=True`,
the default, with `sig_level` and `window_kb` as in `get_lead`). It does not modify the
sumstats.

### Labels and groups

```python
mysumstats.annotate_genes()                                         # adds GENENAME
mysumstats.plot_phenogram(anno="GENENAME", only_annotated_chr=True,
                          style_overrides={"figure.width": "double"})

# a table of loci from several traits: mark every row, colour by trait
loci = gl.Sumstats(loci_df, fmt="gwaslab")
loci.plot_phenogram(extract_leads=False, anno="GENENAME", group="TRAIT")
```

| Parameter | Meaning |
|---|---|
| `sig_level`, `window_kb`, `extract_leads` | which variants are marked |
| `anno` | column with label text |
| `group` | column grouping variants; colours from `phenogram.colors`, with a legend |
| `include_sex_chr`, `only_annotated_chr` | which chromosomes are drawn |
| `build`, `cytoband_path` | bundled hg19/hg38 cytobands, or your own UCSC `cytoBand.txt` |

## Style keys

| Key | Meaning |
|---|---|
| `phenogram.ncols` | chromosomes per row (12) |
| `phenogram.colors`, `phenogram.marker`, `phenogram.marker_size` | group colours and marker |
| `phenogram.line_color`, `phenogram.linewidth` | line across the chromosome |
| `phenogram.fontsize`, `phenogram.leader_color` | labels and leader lines |
| `ideogram.stains`, `ideogram.stain_colors` | band stain → colour |
| `ideogram.outline_color`, `ideogram.outline_width`, `ideogram.width`, `ideogram.fontsize` | chromosome outline, width and name |

At single-column width the 12-column grid is crowded; use
`style_overrides={"figure.width": "double"}` or a smaller `phenogram.ncols`.

## Changes from v4

The v4 options (`anno_group`, `anno_shape`, `anno_color`, `anno_style`, `repel_force`,
`anno_wrap*`, `fig_kwargs`, `save_kwargs`, colour and font-size arguments, column-name
arguments) are gone. `anno_group` → `group`; `use_lead_extraction` → `extract_leads`;
`anno_sig_level` → `sig_level`; `windowsizekb` → `window_kb`; colours and sizes come from
the `phenogram` and `ideogram` style sections. Groups are encoded by colour only.

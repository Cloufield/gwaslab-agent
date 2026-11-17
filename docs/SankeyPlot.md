# Sankey plot

!!! info "Available since v4.2.0"

## Description

GWASLab can draw **Sankey / alluvial diagrams** to show how variants flow across ordered categorical stages—for example MAF bin → P-value significance → effect-size magnitude, or custom labels such as overall vs subtype GWAS signal.

**Key features:**

- **Preset stages** (`MAF`, `P`, `BETA`, `STATUS`) auto-bin from standard sumstats columns
- **Custom categorical columns** from your DataFrame or `Sumstats.data`
- Nodes show stacked colour bands of the flows passing through them

!!! info "Coming from GWASLab v4"
    `plot_sankey` returns the `Figure` only (v4 returned `fig, ax, tables`); the node and link tables are `gwaslab.viz.prepare.sankey.prepare_sankey_data(df, columns)`. `save=`/`save_kwargs=` are `out=`. `colors`, `palette`, `node_color_mode`, `link_alpha`, `node_width`, `ribbon_curvature`, `fig_kwargs`, `fontsize`, `font_family` and `title` were dropped: colours come from the theme's `palette` (set it with `style_overrides`). `column_map`, `stage_labels`, `beta_bins` and `dropna` are no longer op parameters (rename columns first; missing stage values are always dropped).

## API

```python
# Sumstats method (uses mysumstats.data)
fig = mysumstats.plot_sankey(columns=["MAF", "P"])

# Top-level, on a DataFrame (or a Sumstats)
fig = gl.plot_sankey(df, columns=["MAF", "P", "BETA"], weight=None, color_by="first",
                     style="academic", style_overrides=None, out=None)
```

```bash
gwaslab viz plot-sankey --in s.gsf --columns MAF P BETA --out sankey.png
```

Parameters: [viz.plot_sankey](reference/viz.md#vizplot_sankey).

## Stage columns

Each entry in `columns` is one left-to-right stage (at least two).

### Preset stages

| Preset | Source column | Categories |
|--------|---------------|------------|
| `MAF` | `EAF` | Common, low-frequency, rare, ultra-rare bins |
| `P` | `MLOG10P` (or `P` when there is no `MLOG10P`) | `P<5e-8`, `P<5e-6`, non-significant |
| `BETA` | `BETA` | `\|BETA\|>0.3`, `>0.1`, `>0.05`, Small |
| `STATUS` | `STATUS` | Values from the STATUS column |

### Custom columns

Any column already present in the data is used as-is (string categories). Example: `["overall_signal", "subtype_signal", "MAF"]`.

## Colouring

| Option | Description |
|--------|-------------|
| `color_by="first"` | Ribbon colours follow the first stage category (default) |
| `color_by="source"` | Colours follow the source node category at each hop |
| `color_by="target"` | Colours follow the target node category at each hop |
| `weight` | Column with row weights (each row counts 1 when omitted) |

Categories take the theme's `palette` colours in order (presets in their bin order, custom columns in first-seen order). Pass `style_overrides={"palette": [...]}` to choose them; `figure.width` sets the width (`single`, `onehalf`, `double` or mm).

## Examples

!!! example "MAF → P → BETA preset pipeline"
    ```python
    import gwaslab as gl

    mysumstats = gl.Sumstats("sumstats.txt.gz", fmt="plink2")
    fig = mysumstats.plot_sankey(columns=["MAF", "P", "BETA"], out="sankey.png")
    ```

!!! example "Custom categorical stages and colours"
    ```python
    df = mysumstats.data.copy()
    df["cohort"] = (df["MLOG10P"] > 7.3).map({True: "GW sig", False: "Not sig"})

    fig = gl.plot_sankey(
        df,
        columns=["cohort", "MAF", "P"],
        color_by="first",
        style_overrides={"palette": ["#E51819", "#BBBBBB"]},
    )
    ```

!!! example "Save for a two-column figure"
    ```python
    gl.plot_sankey(mysumstats, columns=["MAF", "P"], style_overrides={"figure.width": "double"},
                   out="sankey_maf_p.pdf")
    ```

Runnable step-by-step examples with figures: [Sankey workflow](visualization_sankey.md).

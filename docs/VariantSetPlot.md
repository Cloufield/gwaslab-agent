# Variant set plot

!!! info "In development"

GWASLab can compare **effect sizes for a chosen set of variants** across two or more GWAS. Merge the studies into a `gl.SumstatsMulti` and call `plot_effect_multi()`: it draws a forest-style figure, one block per variant and one point per study (coloured by study), with optional EAF and SNPR2 side panels. It returns the `Figure` only.

**Key features:**

- Select variants by **SNPID**, **rsID** or **`chr:pos[:ea:nea]`** strings
- Load studies from `Sumstats` objects or from files (including **glob patterns**) with `gl.load_multi`
- Forest-style layout grouped by variant with study-level error bars
- Optional **EAF** and **SNPR2** side panels

!!! info "Coming from GWASLab v4"
    `gl.SumstatsSet(dict_or_glob, variant_set=[...]).plot_effect(...)` is replaced by `gl.SumstatsMulti(...).plot_effect_multi(variant_ids=[...])`; the long table that was `sset.data` is `multi.to_long(variant_ids=[...])`. Coordinate pairs such as `[1, 100000]` are no longer accepted: write `"1:100000"`. The v4 layout keywords (`y`, `group`, `y_sort`, `gap`, `title`, `effect_label`, `eaf_panel`, `snpvar_panel`, ...) were dropped: variants are ordered by CHR/POS, `label=` picks the tick-label column and `side_panels=False` removes the EAF/SNPR2 panels; colours, sizes and fonts come from the theme. See [Meta-analysis](MetaAnalysis.md#overview) for the other v4 to v5 renames.

!!! note "Not the same as plot_compare_effect or plot_forest"
    - [`plot_compare_effect()`](EffectSize.md) — scatter plot for **two** studies with automatic lead extraction
    - [`plot_forest()`](ForestPlot.md) — meta-analysis forest plot with a **combined** estimate
    - **Variant set plot** — a fixed variant list from **two or more** studies, no meta-analysis line

## `SumstatsMulti.plot_effect_multi()`

```python
import gwaslab as gl

multi = gl.SumstatsMulti([gl_eur, gl_eas, gl_afr], names=["EUR", "EAS", "AFR"])
# or: multi = gl.load_multi(["./data/study_*.tsv.gz"], fmt="auto", build="19")

fig = multi.plot_effect_multi(
    variant_ids=["rs12345", "7:156938803", "7:500000:G:A"],  # every variant when omitted (at most 100 rows)
    label=None,             # tick-label column; SNPID by default
    side_panels=True,       # EAF / SNPR2 panels when those columns exist
    style="academic",
    style_overrides=None,   # dotted style keys, see below
    out="variant_set.png",
)
```

```bash
gwaslab viz plot-effect-multi --in eur.gsf --in eas.gsf --in afr.gsf \
    --variant-ids rs12345 7:156938803 --out variant_set.png
```

The long table behind the plot (one row per variant and study, with a `STUDY` column; studies that lack a variant have no row):

```python
long = multi.to_long(variant_ids=["rs12345", "7:156938803"])
```

```bash
gwaslab multi to-long --in eur.gsf --in eas.gsf --in afr.gsf --variant-ids rs12345 --out variant_set.tsv
```

## Prerequisites

- At least **two** studies
- **CHR**, **POS**, **SNPID**, **BETA** and **SE** in each study
- **EAF** / **SNPR2** optional (side panels are drawn when present)
- **At most 100 rows** in the long table (variants x studies); above that the op raises `InputError`, so pass `variant_ids` for genome-wide studies

## Variant ID formats

| Format | Example | Matching |
|--------|---------|----------|
| SNPID or rsID | `"rs12345"`, `"1:100000_A_G"` | Exact match on `SNPID` or `rsID` |
| `chr:pos` | `"1:100000"`, `"chr1-100000"` | `CHR` and `POS` |
| `chr:pos:ea:nea` | `"1:100000:A:G"` | `CHR` and `POS` (separators `:`, `_`, `-`) |

## Layout and styling

Variants are ordered by CHR and POS, one block per variant with one row per study; points are coloured by study and the blocks are labelled by `SNPID` (or the `label` column). The op's parameters are in [viz.plot_effect_multi](reference/viz.md#vizplot_effect_multi). Style keys:

| Key | Used for |
|-----|----------|
| `palette` | One colour per study, in study order |
| `scatter.size`, `scatter.marker` | Points |
| `errorbar.linewidth`, `errorbar.capsize` | 95% CI bars |
| `thresholds.*` | Zero line |
| `figure.width` | `single` (89 mm), `onehalf`, `double` (183 mm) or a width in mm |

A single study works too: `mysumstats.plot_effect(variant_ids=[...])` draws the same figure for one `Sumstats`.

## Examples

!!! example "Three studies, mixed variant IDs"
    ```python
    import gwaslab as gl

    multi = gl.SumstatsMulti([gl_eur, gl_eas, gl_afr], names=["EUR", "EAS", "AFR"])
    fig = multi.plot_effect_multi(
        variant_ids=["rs12345", "7:156938803"],
        label="rsID",
        style_overrides={"figure.width": "double", "palette": ["#0072B2", "#D55E00", "#009E73"]},
        out="variant_set.pdf",
    )
    ```

!!! example "Glob pattern loading"
    ```python
    multi = gl.load_multi(["./meta/cohort_*.tsv.gz"], fmt="auto", build="19")  # names: file names
    fig = multi.plot_effect_multi(variant_ids=["rs12345"], side_panels=False)
    ```

Runnable step-by-step examples with figures: [Variant set plot workflow](visualization_variant_set.md).

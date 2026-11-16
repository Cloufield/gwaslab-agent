# Miami plot

A Miami plot mirrors two Manhattan plots: study 1 on top, study 2 upside down underneath. In GWASLab it is the `plot_miami` op of a two-study `gl.SumstatsMulti`.

!!! info "Coming from GWASLab v4"
    `gl.plot_miami2(path1=gl1, path2=gl2, ...)` is replaced by `gl.SumstatsMulti([gl1, gl2]).plot_miami(...)`. The two studies are merged once (by CHR, POS and alleles) and both panels are drawn from the merged table. See [Meta-analysis](MetaAnalysis.md#overview) for the other v4 to v5 renames.

## `SumstatsMulti.plot_miami()`

```python
import gwaslab as gl

multi = gl.load_multi(["female.tsv.gz", "male.tsv.gz"], fmt="auto",
                      names=["female", "male"], build="19")

fig = multi.plot_miami(
    build=None,             # genome build; the studies' build when omitted
    out="miami.png",        # write the figure (format from the extension)
    style_overrides=None,   # styling and per-panel options, see below
)
```

```bash
gwaslab viz plot-miami --in female.gsf --in male.gsf --out miami.png
gwaslab viz plot-miami --in pair.gsf --out miami.png          # one multi GSF from `io load-multi`
```

`plot_miami` needs exactly two studies; with any other number it raises `UsageError`. It returns the matplotlib figure.

## Styling and per-panel options

Styling is set through `style_overrides`. Plot styling is being rebuilt around themes; until then `style_overrides` takes the Manhattan-plot keyword arguments of `plot_mqq` (e.g. `sig_level`, `anno`, `highlight`, `pinpoint`, `skip`, `cut`):

- a key with suffix `1` applies to the top panel only (`anno1`, `highlight1`),
- a key with suffix `2` applies to the bottom panel only (`anno2`, `cut2`),
- a key without suffix applies to both panels.

```python
fig = multi.plot_miami(
    style_overrides={
        "anno1": True,                       # label top-panel leads with their ID
        "anno2": "GENENAME",                 # label bottom-panel leads with the nearest gene
        "highlight1": ["rs8098510"],         # highlight loci in the top panel
        "highlight2": ["rs8098510", "rs3798519"],
        "skip": 2,                           # skip variants with -log10(P) < 2 in both panels
    },
    out="miami_annotated.png",
)
```

```bash
gwaslab viz plot-miami --in pair.gsf --style-overrides '{"anno1": true, "anno2": "GENENAME"}' --out miami.png
```

The accepted keys and the op's own parameters are listed in the generated reference: [viz.plot_miami](reference/viz.md#vizplot_miami).

## Example

![Miami plot](images/notebooks/visualization_miami2_img_0.png)

A worked example with the BBJ female and male BMI GWAS is in the [Miami plot gallery](visualization_miami2.md).

# Comparing effect sizes

## Scatter plot: effect size comparison

`plot_compare_effect()` on a two-study `gl.SumstatsMulti` plots the effect sizes of the lead variants of study 1 against those of study 2. Lead variants are extracted from each study at `sig_level`; alleles are aligned to the effect alleles of study 1.

!!! info "Coming from GWASLab v4"
    `gl.compare_effect(path1=gl1, path2=gl2, ...)` is replaced by `gl.SumstatsMulti([gl1, gl2]).plot_compare_effect(...)`, which returns the `Figure` only (v4 returned `fig, log`). `save=` is now `out=`. The heterogeneity options `is_q`/`is_q_mc`/`q_level` became `het_test=` (`"none"`, `"q"`, `"fdr"`, `"bonferroni"`) and `het_level=`; `snplist` is `variant_ids`; `wc_correction` is a boolean (significant effects of both studies). `mode="OR"`, `maf_level`, `label`, `xylabel_prefix`, `r_se`, `anno_het`/`anno_diff`/`anno_min` and `save_merged` were dropped; legend labels are the study names. See [Meta-analysis](MetaAnalysis.md#overview) for the other v4 to v5 renames.

## `SumstatsMulti.plot_compare_effect()`

```python
import gwaslab as gl

gl1 = gl.Sumstats("bbj_bmi_female.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
gl2 = gl.Sumstats("bbj_bmi_male.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
multi = gl.SumstatsMulti([gl1, gl2], names=["female", "male"])

fig = multi.plot_compare_effect(
    sig_level=5e-8,        # threshold for the lead variants of each study (and the colours)
    variant_ids=None,      # compare these SNPIDs instead of the leads
    window_kb=500,         # lead clumping window
    het_test="none",       # "q", "fdr" or "bonferroni": Cochran's Q per variant
    het_level=0.05,        # level for the (corrected) heterogeneity P
    wc_correction=False,   # winner's-curse correction of significant effects
    anno=None,             # label column, e.g. "rsID" or "GENENAME"
    build=None,            # genome build for lead extraction; the studies' build when omitted
    style="academic",
    style_overrides=None,  # dotted style keys, see below
    out="effect.png",      # write the figure
)
```

```bash
gwaslab viz plot-compare-effect --in female.gsf --in male.gsf --sig-level 5e-8 --het-test fdr --out effect.png
```

The op needs exactly two studies with `MLOG10P` (significance is read from `MLOG10P`). Parameters: [viz.plot_compare_effect](reference/viz.md#vizplot_compare_effect).

Variants are coloured by where they are significant (study 1 only, study 2 only, both). The text in the corner gives the fitted line, Pearson r and its P. With a heterogeneity test, variants with a (corrected) P below `het_level` get a dark marker edge; with `anno` set, heterogeneous variants are labelled (without a het test, the variants whose effects differ most, up to `labels.max`). A lead missing from one study is left out of the scatter and of the multiple-testing correction.

The merged table behind the plot is `gwaslab.viz.prepare.compare.compare_effect_table(df1, df2, ...)`, with `BETA_1`, `SE_1`, `BETA_2`, `SE_2` aligned to the effect allele of study 1, `SIG` (0 none, 1 study 1, 2 study 2, 3 both) and, with a het test, `Q`, `I2`, `P_HET_RAW` and `P_HET`.

## Style keys

| Key | Used for |
|-----|----------|
| `palette` | Colours of the "study 1", "study 2" and "both" categories |
| `chromosome.colors` | Variants significant in neither study (second colour) |
| `scatter.size`, `scatter.alpha`, `scatter.marker` | Points |
| `errorbar.linewidth`, `errorbar.capsize` | SE bars |
| `regression.color`, `regression.linestyle`, `regression.linewidth` | Fitted regression line |
| `thresholds.*` | y = x and zero guides |
| `labels.fontsize`, `labels.fontstyle`, `labels.max` | Variant labels (`anno`) |
| `figure.width` | `single` (89 mm), `onehalf`, `double` (183 mm) or a width in mm |

## Examples

!!! example "Automatic lead extraction"
    ```python
    fig = multi.plot_compare_effect()
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/258d3316-7d73-408a-8e20-e560b831861c">

!!! example "Heterogeneity test with FDR correction"
    ```python
    fig = multi.plot_compare_effect(het_test="fdr", het_level=0.05, anno="rsID")
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/b9c4511c-c1eb-4c36-8b72-788d2b21b790">

!!! example "Restyled for a two-column figure"
    ```python
    fig = multi.plot_compare_effect(
        sig_level=5e-8,
        het_test="q",
        anno="rsID",
        style_overrides={
            "figure.width": "double",
            "regression.color": "#000000",
            "palette": ["#E69F00", "#56B4E9", "#009E73"],
            "labels.max": 20,
        },
        out="myplot.pdf",
    )
    ```

!!! example "Male- and female-specific BMI sumstats from JENGER"
    ```bash
    wget -O bbj_bmi_male.txt.gz http://jenger.riken.jp/2analysisresult_qtl_download/
    wget -O bbj_bmi_female.txt.gz http://jenger.riken.jp/4analysisresult_qtl_download/
    # Headers of the files: SNP CHR POS REF ALT Frq Rsq BETA SE P
    ```

    ```python
    gl1 = gl.Sumstats("bbj_bmi_female.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
    gl2 = gl.Sumstats("bbj_bmi_male.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
    for s in (gl1, gl2):
        s.fill_data(cols=["MLOG10P"])
    multi = gl.SumstatsMulti([gl1, gl2], names=["Female", "Male"])

    fig = multi.plot_compare_effect(sig_level=5e-8, het_test="fdr", anno="SNPID", out="myplot.png")
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/ed462a3d-64cf-4f06-bdb5-13294b4182c8">

    Reference: Akiyama, M., Okada, Y., Kanai, M., Takahashi, A., Momozawa, Y., Ikeda, M., ... & Kamatani, Y. (2017). Genome-wide association study identifies 112 new loci for body mass index in the Japanese population. Nature genetics, 49(10), 1458-1467.

## Allele-frequency comparison

`plot_compare_af()` plots the effect allele frequencies of the two studies against each other (EAF_2 against EAF_1, on the merged and allele-aligned table), with marginal histograms and a regression line, and marks variants whose frequencies differ by more than `daf_threshold` (in `highlight.colors`). It returns the `Figure` only.

```python
fig = multi.plot_compare_af(daf_threshold=0.16, out="af.png")
```

```bash
gwaslab viz plot-compare-af --in female.gsf --in male.gsf --daf-threshold 0.16 --out af.png
```

Parameters: [viz.plot_compare_af](reference/viz.md#vizplot_compare_af).

## Related

- [Variant set plot](VariantSetPlot.md) — effect sizes of chosen variants in two or more studies (`plot_effect_multi`)
- [Forest plot](ForestPlot.md) — meta-analysis forest plot with a combined estimate

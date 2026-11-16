# Comparing effect sizes

## Scatter plot: effect size comparison

`plot_compare_effect()` on a two-study `gl.SumstatsMulti` plots the effect sizes of the lead variants of study 1 against those of study 2. Lead variants are extracted from each study at `sig_level`; alleles are aligned to the effect alleles of study 1.

!!! info "Coming from GWASLab v4"
    `gl.compare_effect(path1=gl1, path2=gl2, ...)` is replaced by `gl.SumstatsMulti([gl1, gl2]).plot_compare_effect(...)`. The plot options of v4 (`is_q`, `anno`, `label`, ...) go into `style_overrides`; `save=` is now `out=`. See [Meta-analysis](MetaAnalysis.md#overview) for the other v4 to v5 renames.

## `SumstatsMulti.plot_compare_effect()`

```python
import gwaslab as gl

gl1 = gl.Sumstats("bbj_bmi_female.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
gl2 = gl.Sumstats("bbj_bmi_male.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
multi = gl.SumstatsMulti([gl1, gl2], names=["female", "male"])

fig = multi.plot_compare_effect(
    sig_level=5e-8,        # threshold for the lead variants of each study
    build=None,            # genome build (for gene annotation); the studies' build when omitted
    out="effect.png",      # write the figure
    style_overrides=None,  # plot options, see below
)
```

```bash
gwaslab viz plot-compare-effect --in female.gsf --in male.gsf --sig-level 5e-8 --out effect.png
```

The op needs exactly two studies. Its parameters are listed in [viz.plot_compare_effect](reference/viz.md#vizplot_compare_effect).

## Plot options

Styling and the analysis options of the plot are passed in `style_overrides`. Plot styling is being rebuilt around themes; until then the keys are the v4 keyword arguments, all listed under "Other Parameters" in `help(gl.SumstatsMulti.plot_compare_effect)`. The ones used most:

| Key | Description |
|-----|-------------|
| `mode` | `"beta"` or `"OR"` |
| `snplist` | Compare these variants instead of the automatically extracted leads |
| `maf_level` | Drop variants with MAF below this (needs EAF in both studies) |
| `label` | Legend labels, in the order `[study 1, study 2, both, none]` |
| `anno` | `True` (variant ID), `"GENENAME"` (nearest gene) or a dict `{SNPID: label}` |
| `anno_het`, `anno_diff`, `anno_min` | Annotate only heterogeneous variants / variants with an effect difference or effect size above a threshold |
| `is_q`, `is_q_mc`, `q_level` | Cochran's Q heterogeneity test, multiple-testing correction (`"fdr"`, `"bon"`), threshold |
| `r_se` | Jackknife standard error of the correlation |
| `wc_correction` | Winner's curse correction: `"all"`, `"sig"`, `"sumstats1"`, `"sumstats2"` |
| `xylabel_prefix` | Prefix of the axis labels |

The jackknife standard error of r (`r_se=True`):

$$ s.e.(\hat{r}_{jack}) = \sqrt{ {{n-1}\over{n}} \sum_{i=1}^n(\hat{r_i} -\bar{r}_{jack} )^2 } $$

## Examples

!!! example "Automatic lead extraction"
    ```python
    fig = multi.plot_compare_effect()
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/258d3316-7d73-408a-8e20-e560b831861c">

!!! example "Heterogeneity test"
    ```python
    fig = multi.plot_compare_effect(
        style_overrides={"is_q": True, "is_q_mc": "fdr", "q_level": 0.05, "legend_mode": "full"},
    )
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/b9c4511c-c1eb-4c36-8b72-788d2b21b790">

!!! example "Annotation"
    ```python
    fig = multi.plot_compare_effect(
        sig_level=5e-8,
        style_overrides={
            "label": ["Female", "Male", "Both", "None"],
            "xylabel_prefix": "Per-allele effect size for ",
            "r_se": True,
            "is_q": True,
            "anno": True,       # annotate with SNPID
            "anno_het": True,   # only variants with significant heterogeneity
            "anno_diff": 0.015, # only variants whose effects differ by more than 0.015
        },
        out="myplot.png",
    )
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/9e2ac224-63d6-44da-9dbc-1cd43596055f">

!!! example "Male- and female-specific BMI sumstats from JENGER"
    ```bash
    wget -O bbj_bmi_male.txt.gz http://jenger.riken.jp/2analysisresult_qtl_download/
    wget -O bbj_bmi_female.txt.gz http://jenger.riken.jp/4analysisresult_qtl_download/
    # Headers of the files: SNP CHR POS REF ALT Frq Rsq BETA SE P
    ```

    ```python
    gl1 = gl.Sumstats("bbj_bmi_female.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
    gl2 = gl.Sumstats("bbj_bmi_male.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT", sep="\t", build="19")
    multi = gl.SumstatsMulti([gl1, gl2], names=["female", "male"])

    fig = multi.plot_compare_effect(
        sig_level=5e-8,
        style_overrides={
            "label": ["Female", "Male", "Both", "None"],
            "xylabel_prefix": "Per-allele effect size for ",
            "anno": True,
            "anno_het": True,
            "anno_diff": 0.015,
        },
        out="myplot.png",
    )
    ```
    <img width="500" alt="image" src="https://github.com/Cloufield/gwaslab/assets/40289485/ed462a3d-64cf-4f06-bdb5-13294b4182c8">

    Reference: Akiyama, M., Okada, Y., Kanai, M., Takahashi, A., Momozawa, Y., Ikeda, M., ... & Kamatani, Y. (2017). Genome-wide association study identifies 112 new loci for body mass index in the Japanese population. Nature genetics, 49(10), 1458-1467.

## Allele-frequency comparison

`plot_compare_af()` plots the effect allele frequencies of the two studies against each other (EAF_2 against EAF_1, on the merged and allele-aligned table) and marks variants whose frequencies differ by more than `daf_threshold`.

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

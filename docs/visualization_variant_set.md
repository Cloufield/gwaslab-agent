# Variant set plot

!!! example
    ```python
    import gwaslab as gl
    import pandas as pd
    ```

This tutorial compares **effect sizes for a fixed set of variants** across several GWAS with `gl.SumstatsMulti` and `plot_effect_multi()`. For the options, see [Variant Set Plot](VariantSetPlot.md).

!!! note "In development"
    `plot_effect_multi()` is under active development.

## Basic variant set plot

Merge two or more `Sumstats` objects into a `SumstatsMulti`, then call `plot_effect_multi()` with the variants to show.

!!! example
    ```python
    rows_a = [
        {"CHR": 1, "POS": 100, "EA": "A", "NEA": "G", "BETA": 0.10, "SE": 0.02, "P": 1e-6, "EAF": 0.35, "SNPID": "1:100:A:G"},
        {"CHR": 2, "POS": 200, "EA": "C", "NEA": "T", "BETA": -0.05, "SE": 0.03, "P": 1e-4, "EAF": 0.22, "SNPID": "2:200:C:T"},
        {"CHR": 7, "POS": 500000, "EA": "G", "NEA": "A", "BETA": 0.15, "SE": 0.025, "P": 1e-8, "EAF": 0.18, "SNPID": "rs7890"},
    ]
    rows_b = [
        {"CHR": 1, "POS": 100, "EA": "A", "NEA": "G", "BETA": 0.08, "SE": 0.02, "P": 5e-8, "EAF": 0.33, "SNPID": "1:100:A:G"},
        {"CHR": 7, "POS": 500000, "EA": "G", "NEA": "A", "BETA": 0.12, "SE": 0.03, "P": 1e-6, "EAF": 0.20, "SNPID": "rs7890"},
    ]
    rows_c = [
        {"CHR": 1, "POS": 100, "EA": "A", "NEA": "G", "BETA": 0.06, "SE": 0.025, "P": 1e-4, "EAF": 0.30, "SNPID": "1:100:A:G"},
        {"CHR": 7, "POS": 500000, "EA": "G", "NEA": "A", "BETA": 0.09, "SE": 0.028, "P": 1e-5, "EAF": 0.16, "SNPID": "rs7890"},
    ]

    def make_sumstats(rows):
        return gl.Sumstats(pd.DataFrame(rows), fmt="gwaslab", verbose=False)

    multi = gl.SumstatsMulti(
        [make_sumstats(rows_a), make_sumstats(rows_b), make_sumstats(rows_c)],
        names=["StudyA", "StudyB", "StudyC"],
        verbose=False,
    )
    variant_ids = ["1:100", "2:200:C:T", "rs7890"]

    multi.to_long(variant_ids=variant_ids)[["STUDY", "SNPID", "BETA", "SE", "EAF"]]
    ```

| STUDY | SNPID | BETA | SE | EAF |
| --- | --- | --- | --- | --- |
| StudyA | 1:100:A:G | 0.10 | 0.020 | 0.35 |
| StudyA | 2:200:C:T | -0.05 | 0.030 | 0.22 |
| StudyA | rs7890 | 0.15 | 0.025 | 0.18 |
| StudyB | 1:100:A:G | 0.08 | 0.020 | 0.33 |
| StudyB | rs7890 | 0.12 | 0.030 | 0.20 |
| StudyC | 1:100:A:G | 0.06 | 0.025 | 0.30 |
| StudyC | rs7890 | 0.09 | 0.028 | 0.16 |

!!! example
    ```python
    fig = multi.plot_effect_multi(
        variant_ids=variant_ids,
        style_overrides={
            "y": "STUDY",
            "group": ["CHR", "POS"],
            "y_sort": ["CHR", "POS", "STUDY"],
            "gap": 1,
            "title": "Variant set: effect sizes across studies",
            "effect_label": "Per-allele effect size",
        },
        out="variant_set_basic.png",
        verbose=False,
    )
    ```

![Basic variant set plot](images/notebooks/visualization_variant_set_basic.png)

## Variant ID formats

`variant_ids` matches `SNPID` or `rsID` exactly; IDs of the form `chr:pos` or `chr:pos:ea:nea` also match by `CHR` and `POS`.

| Format | Example | Matches by |
|--------|---------|------------|
| rsID / SNPID | `"rs7890"` | Exact `SNPID` or `rsID` |
| CHR:POS | `"1:100"` | `CHR` and `POS` |
| Variant ID string | `"2:200:C:T"` | `SNPID`, or parsed `CHR` and `POS` |

## Load studies from a glob pattern

When many cohort files share the same column layout, pass a glob pattern to `gl.load_multi`. Study names are the file names without extensions (e.g. `cohort_EUR.txt` → `cohort_EUR`), in sorted order.

!!! example
    ```python
    multi = gl.load_multi(["./data/cohort_*.txt"], fmt="auto", build="19", verbose=False)
    fig = multi.plot_effect_multi(
        variant_ids=["rs7890", "1:100"],
        style_overrides={"y": "STUDY", "group": ["CHR", "POS"], "y_sort": ["CHR", "POS", "STUDY"], "eaf_panel": True},
        out="variant_set_glob.png",
        verbose=False,
    )
    ```

    ```bash
    gwaslab io load-multi --paths "./data/cohort_*.txt" --fmt auto --build 19 --out cohorts.gsf
    gwaslab viz plot-effect-multi --in cohorts.gsf --variant-ids rs7890 1:100 --out variant_set_glob.png
    ```

![Glob-loaded variant set plot](images/notebooks/visualization_variant_set_glob.png)

## Side panels: EAF and SNPR2

When **EAF** or **SNPR2** columns are present, `plot_effect_multi()` adds horizontal bar panels beside the main effect panel. Panels are skipped automatically if the column is missing.

| Panel | Column | Description |
|-------|--------|-------------|
| EAF | `EAF` | Effect-allele frequency |
| SNPR2 | `SNPR2` | Per-variant R² (see [Per-SNP R2 and F](PerSNPh2.md)) |

Disable a panel with `style_overrides={"eaf_panel": False}` or `{"snpvar_panel": False}`.

## Related plots

| Function | Use case |
|----------|----------|
| [`plot_compare_effect()`](EffectSize.md) | Scatter comparing **two** studies (automatic lead extraction) |
| [`plot_forest()`](ForestPlot.md) | Meta-analysis forest plot with combined estimate |
| [`plot_lead_overlap()`](LeadOverlapPlot.md) | Venn/UpSet of lead locus overlap across studies |

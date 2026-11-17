# Miami plot

!!! info "GWASLab 5 parameters"
    `plot_miami(sig_level, suggestive_level, anno, window_kb, highlight_by_study,
    highlight_window_kb, build, style, style_overrides, out)`; v4 per-panel keys such as
    `anno1`/`highlight2` are gone. See [Miami plot](MiamiPlot.md).

!!! info "Miami plot"
    A Miami plot is drawn from a two-study `gl.SumstatsMulti` with `.plot_miami()`. Load the two studies as `gl.Sumstats` objects (or let `gl.load_multi` load them) and merge them first. Parameters: [Miami plot](MiamiPlot.md) and [viz.plot_miami](reference/viz.md#vizplot_miami).

Sample data: male- and female-specific BMI GWAS from JENGER (BBJ).

```bash
wget -O ../0_sample_data/bbj_bmi_male.txt.gz http://jenger.riken.jp/2analysisresult_qtl_download/
wget -O ../0_sample_data/bbj_bmi_female.txt.gz http://jenger.riken.jp/4analysisresult_qtl_download/
```

## Load and merge the two studies

!!! example
    ```python
    import gwaslab as gl

    gl1 = gl.Sumstats("../0_sample_data/bbj_bmi_female.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT",
                      sep="\t", build="19", study="female", verbose=False)
    gl2 = gl.Sumstats("../0_sample_data/bbj_bmi_male.txt.gz", fmt="gwaslab", snpid="SNP", ea="REF", nea="ALT",
                      sep="\t", build="19", study="male", verbose=False)

    multi = gl.SumstatsMulti([gl1, gl2], names=["female", "male"])
    ```

Lead variants of the female study (`gl1.get_lead()`):

| SNPID | CHR | POS | EA | NEA | BETA | SE | P | STATUS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| rs860295 | 1 | 155767708 | A | G | 0.04005 | 0.006973 | 9.221000e-09 | 1999999 |
| rs532504 | 1 | 177878933 | G | A | 0.06024 | 0.006294 | 1.062000e-21 | 1999999 |
| rs939584 | 2 | 621558 | C | T | 0.05446 | 0.008828 | 6.897000e-10 | 1999999 |
| ... | ... | ... | ... | ... | ... | ... | ... | ... |
| rs8098510 | 18 | 40773435 | A | C | -0.03211 | 0.005647 | 1.296000e-08 | 1999999 |
| rs6567160 | 18 | 57829135 | T | C | 0.05420 | 0.006344 | 1.299000e-17 | 1999999 |
| rs35560038 | 19 | 46175046 | A | T | -0.05872 | 0.005473 | 7.421000e-27 | 1999999 |

## Basic Miami plot

!!! example
    ```python
    fig = multi.plot_miami(out="miami.png")
    ```

    ```bash
    gwaslab viz plot-miami --in female.gsf --in male.gsf --out miami.png
    ```

## Per-panel options

Options of the Manhattan plot go into `style_overrides`. Add `1` or `2` to a key to apply it to the top or bottom panel only; a key without a suffix applies to both.

!!! example
    ```python
    fig = multi.plot_miami(
        style_overrides={
            "skip": 2,
            "cut1": 20,
            "cut2": 15,
            "anno1": True,
            "anno2": "GENENAME",
            "anno_set1": ["rs3798519"],
            "pinpoint1": [["rs3798519", "rs35560038"], ["rs7933262", "rs8098510"]],
            "pinpoint_color1": ["purple", "black"],
            "highlight1": ["rs8098510"],
            "highlight2": [["rs8098510", "rs3798519"], ["rs1491850"]],
            "highlight_color2": ["red", "yellow"],
        },
        out="miami_annotated.png",
    )
    ```

![Output image](images/notebooks/visualization_miami2_img_0.png)

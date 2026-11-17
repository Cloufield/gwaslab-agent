# Correlation heatmap

!!! example
    ```python
    import gwaslab as gl
    import pandas as pd
    ```

!!! example
    ```python
    gl.show_version()
    ```

**stdout:**
```
2024/12/23 12:20:37 GWASLab v4.0.0 https://cloufield.github.io/gwaslab/
2024/12/23 12:20:37 (C) 2022-2026, Yunye He, Kamatani Lab, GPL-3.0 license, gwaslab@gmail.com
```

## Load sample data

Sample data source: 

- Kanai, M., Akiyama, M., Takahashi, A., Matoba, N., Momozawa, Y., Ikeda, M., ... & Kamatani, Y. (2018). Genetic analysis of quantitative traits in the Japanese population links cell types to complex human diseases. Nature genetics, 50(3), 390-400.

!!! example
    ```python
    ldsc = pd.read_csv("../0_sample_data/toy_data/input_rg.txt",sep="\t")
    ldsc
    ```

| p1_category | p1 | p2_category | p2 | rg | se | z | p | q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Anthropometric | Height | Anthropometric | BMI | -0.0587 | 0.0240 | -2.4421 | 0.014602 | 0.136798 |
| Anthropometric | Height | Metabolic | TC | -0.0778 | 0.0344 | -2.2634 | 0.023611 | 0.188695 |
| Anthropometric | Height | Metabolic | HDL-C | -0.0045 | 0.0364 | -0.1230 | 0.902080 | 0.971590 |
| Anthropometric | Height | Metabolic | LDL-C | -0.1245 | 0.0426 | -2.9228 | 0.003469 | 0.050126 |
| Anthropometric | Height | Metabolic | TG | -0.0426 | 0.0309 | -1.3792 | 0.167820 | 0.523652 |
| ... | ... | ... | ... | ... | ... | ... | ... | ... |
| Other | Pollinosis | Tumor | PrCa | 0.3250 | 0.1433 | 2.2683 | 0.023300 | 0.187944 |
| Other | Pollinosis | Tumor | UF | 0.2163 | 0.1756 | 1.2315 | 0.218100 | 0.596616 |
| Other | Pollinosis | Other | Urolithiasis | 0.0664 | 0.1794 | 0.3701 | 0.711300 | 0.903018 |
| Other | Urolithiasis | Allergic disease | AD | -0.0821 | 0.1592 | -0.5159 | 0.605890 | 0.863730 |
| Other | Urolithiasis | Tumor | UF | 0.1980 | 0.1292 | 1.5324 | 0.125410 | 0.456418 |

*[3916 rows x 9 columns]*

## Full heatmap

The table holds both raw P (`p`) and q values (`q`); plot the q values with the significance level applied as is, and put the `p2` traits on the rows.

!!! example
    ```python
    rg = ldsc.drop(columns="p").rename(columns={"q": "p", "p1": "p2", "p2": "p1"})
    fig = gl.plot_rg(
        rg,
        sig_level=0.05,
        correction="none",
        style_overrides={"figure.width": "double", "font.size": 5},
    )
    ```

![Output image](images/notebooks/visualization_plot_genetic_correlation_img_0.png)

## filter and order the data

!!! example
    ```python
    # trait order of the paper
    trait = pd.read_csv("../0_sample_data/toy_data/trait_list.txt", sep="\t")
    order = list(trait["TRAIT"])

    trait_set1, trait_set2 = order[59:], order[:59]
    ldsc = ldsc.loc[((ldsc["p1"].isin(trait_set1)) & (ldsc["p2"].isin(trait_set2)))
                    | ((ldsc["p1"].isin(trait_set2)) & (ldsc["p2"].isin(trait_set1)))]
    ```

## Replicate heatmap in paper

Rows are the disease traits (set 1) and columns the quantitative traits (set 2), both in the order of the paper.

!!! example
    ```python
    rg = ldsc.drop(columns="p").rename(columns={"q": "p"})
    swap = rg["p1"].isin(trait_set2)
    rg.loc[swap, ["p1", "p2"]] = rg.loc[swap, ["p2", "p1"]].to_numpy()

    fig = gl.plot_rg(
        rg,
        sig_level=0.05,
        correction="none",
        order=order,
        style_overrides={"figure.width": "double", "font.size": 6},
        out="rg_paper.pdf",
    )
    ```

![Output image](images/notebooks/visualization_plot_genetic_correlation_img_1.png)

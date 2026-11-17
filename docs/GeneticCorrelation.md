# Genetic correlation loading and plotting
## Heatmap: Genetic correlation matrix

Available since v3.4.15

```python
fig = gl.plot_rg(ldsc)          # a DataFrame from read_ldsc(mode="rg"), a .log file or a table path
```

```bash
gwaslab viz plot-rg --data ldscrg.log --out rg.png
```

Rows are the `p1` traits and columns the `p2` traits. Cell colour is rg on the theme's diverging scale (`diverging.colors`); a cell is full size when significant after `correction` and shrinks with -log10(P) otherwise; pairs that were not tested are crossed out. Stars mark P < `sig_level` raw (`*`), after FDR (`**`) and after Bonferroni (`***`) correction. Parameters: [viz.plot_rg](reference/viz.md#vizplot_rg).

!!! info "Coming from GWASLab v4"
    `gl.plot_rg` returns the `Figure` only (v4 returned `fig, ax, log, df`). `sig_levels`/`corrections`/`full_cell`/`panno_texts` are replaced by `sig_level`, `correction` (`"fdr"`, `"bonferroni"`, `"none"`) and the fixed star scheme above; `panno=False` is `show_rg=True` (write rg instead of the stars); `sort_key` is `order` (a list of traits); `save=`/`save_kwargs=` are `out=`. The `p1`/`p2`/`rg`/`p` column options, `cmap`, `fontsize`, `fig_kwargs`, `colorbar_kwargs` and the tick-label kwargs were dropped: rename columns in pandas first, and style the plot with `style_overrides` (below).

!!! example "Simple plot"
    ```python
    ldsc = gl.read_ldsc(["ldscrg.log"], mode="rg")
    fig = gl.plot_rg(ldsc)
    ```

    ![image](https://github.com/Cloufield/gwaslab/assets/40289485/46ea20c5-5e4d-4ad4-86ea-965f3a953518)

**Options:**

- `data`: results from ldsc-rg: a DataFrame with `p1`, `p2`, `rg` and `p` columns, an LDSC `.log` file, or a whitespace-delimited table.
- `sig_level`: `float`, default `0.05`; level for the stars and full-size cells.
- `correction`: `"fdr"` (default), `"bonferroni"` or `"none"`; correction deciding the cell size.
- `show_rg`: `bool`, default `False`; write the rg value in each cell instead of the stars.
- `order`: `list`, trait order of both axes (traits not listed are left out).
- `style`, `style_overrides`, `out`.

**Style keys:** `diverging.colors` (low, middle, high of the rg scale), `thresholds.color` (crosses of untested pairs), `font.size`, `figure.width` (`single`, `onehalf`, `double` or mm).

!!! example "Customized plot"
    ```python
    # or load from tabular files
    ldsc = pd.read_csv("toy_data/input_rg.txt", sep="\t")
    trait = pd.read_csv("toy_data/trait_list.txt", sep="\t")
    order = list(trait["TRAIT"])
    trait_set1, trait_set2 = order[59:], order[:59]
    ldsc = ldsc.loc[((ldsc["p1"].isin(trait_set1)) & (ldsc["p2"].isin(trait_set2)))
                    | ((ldsc["p1"].isin(trait_set2)) & (ldsc["p2"].isin(trait_set1)))]
    # traits of set 1 as rows; the published q values as P; swap p1/p2 where needed
    swap = ldsc["p1"].isin(trait_set2)
    ldsc.loc[swap, ["p1", "p2"]] = ldsc.loc[swap, ["p2", "p1"]].to_numpy()
    ldsc = ldsc.drop(columns="p").rename(columns={"q": "p"})

    fig = gl.plot_rg(
        ldsc,
        sig_level=0.05,
        correction="none",
        order=order,
        style_overrides={"figure.width": "double", "font.size": 6},
        out="rg_heatmap.pdf",
    )
    ```

    ![image](https://github.com/Cloufield/gwaslab/assets/40289485/4f6c7dd8-5047-435a-8b08-5346bc168052)

    sample data source: https://github.com/mkanai/ldsc-corrplot-rg , Kanai, M., Akiyama, M., Takahashi, A., Matoba, N., Momozawa, Y., Ikeda, M., ... & Kamatani, Y. (2018). Genetic analysis of quantitative traits in the     Japanese population links cell types to complex human diseases. Nature genetics, 50(3), 390-400.

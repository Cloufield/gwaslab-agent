# Miami and stacked plots

Two or more studies on one genomic x axis are plotted from a `SumstatsMulti`:

| Op | Studies | Figure |
|---|---|---|
| `plot_miami` | 2 | mirrored Manhattan plots: study 1 up, study 2 down |
| `plot_stacked` | ≥ 2 | one panel per study: genome-wide Manhattan panels, or regional panels with `region=` |

The examples use BBJ BMI and height (Sakaue et al. 2021, GRCh37) from the GWAS Catalog.
Download them with `bash examples/0_sample_data/download_sample_data.sh`; `BMI` and
`HEIGHT` are the paths of the two files.

```python
--8<-- "examples/7_visualization/two_studies.py:load"
```

The GWAS Catalog files carry no variant IDs, so `fix_id` builds `SNPID` from CHR, POS and
the alleles; variants with MAF < 1% are left out. `SumstatsMulti` aligns the studies on
CHR, POS and alleles; every study keeps its own columns (`BETA_1`, `BETA_2`, ...).
Loading both studies (13.5 million variants each) needs about 13 GB of memory.

## Miami plot

```python
--8<-- "examples/7_visualization/two_studies.py:miami"
```

![Miami plot](images/viz/miami.png)

Both halves share the x axis and one −log₁₀(P) scale. `anno`, `anno_set`, `anno_alias` and
`highlight` work as in [`plot_manhattan`](Visualization.md) for both panels; `per_study`
sets them for one study only (`per_study={"BMI": {"highlight": ["rs1"]}}`):

```python
--8<-- "examples/7_visualization/two_studies.py:miami_anno"
```

![Miami plot with gene labels](images/viz/miami_anno.png)

## Stacked Manhattan plots

Without `region`, `plot_stacked` stacks one Manhattan panel per study:

```python
--8<-- "examples/7_visualization/two_studies.py:stacked_gw"
```

![Stacked Manhattan plots](images/viz/stacked_genome.png)

`qq=True` draws each study's QQ plot beside its panel, on the same y range; the QQ panels
share one x axis. For some studies only, set it per study:
`per_study={"BMI": {"qq": True}}` (the other rows leave the space empty).

```python
--8<-- "examples/7_visualization/two_studies.py:stacked_qq"
```

![Stacked Manhattan and QQ plots](images/viz/stacked_genome_qq.png)

## Stacked regional plots

With `region`, every study gets a regional panel and one gene track is drawn at the
bottom. `STACKED_REGION` is `"18:57600000-58100000"`, the MC4R locus, significant for
both traits. `ld_vcf` (one panel for all studies) or `ld_vcfs` (per study name) adds LD
colouring as in [`plot_region`](guides/plot/regional-plot.md); `pipcs` adds a fine-mapping PIP panel.

```python
--8<-- "examples/7_visualization/two_studies.py:stacked"
```

![Stacked regional plots](images/viz/stacked_region.png)

## Command line

```bash
gwaslab viz plot-miami --in bmi.gsf --in height.gsf --out miami.png
gwaslab viz plot-stacked --in bmi.gsf --in height.gsf --region 18:57600000-58100000 --out stacked.pdf
```

Parameters: [plot_miami](reference/viz.md#vizplot_miami),
[plot_stacked](reference/viz.md#vizplot_stacked).

!!! note "Changes from v4"
    `gl.plot_miami2(path1=..., path2=...)`, `SumstatsPair.plot_miami` and
    `gl.plot_stacked_mqq(objects=..., mode="r")` are `SumstatsMulti.plot_miami` and
    `SumstatsMulti.plot_stacked`; `mode="mqq"` is `qq=True` (per study through
    `per_study`). `titles`, per-panel `*_kwargs` and chromatin tracks were dropped; use
    [Panels](PanelSystem.md) for extra tracks.

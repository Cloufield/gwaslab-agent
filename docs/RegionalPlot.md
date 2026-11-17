# Regional plot

`plot_region` draws the associations in one region with, from top to bottom, the
recombination rate (right axis), the variants coloured by LD r² with the lead variant,
and a gene track. It needs `MLOG10P` (`fill_data(cols=["MLOG10P"])` adds it from `P`).

The examples use the BBJ T2D sumstats loaded as in
[Manhattan and QQ plots](Visualization.md); `VCF` is the 1000 Genomes EAS reference panel
for chr7:126,253,550–128,253,550 that ships in `test/ref/`.

## Without LD

```python
--8<-- "examples/7_visualization/region.py:basic"
```

![Regional plot without LD](images/viz/region.png)

`region` is `CHR:START-END` (also `chr7:126,753,550-127,753,550`). Gene names come from
the built-in Ensembl annotation of the sumstats build (`gtf=` takes your own GTF);
the gene of the lead variant is highlighted. `show_genes=False` and
`show_recombination=False` drop the tracks.

## LD from a reference VCF

```python
--8<-- "examples/7_visualization/region.py:ld"
```

![Regional plot with LD](images/viz/region_ld.png)

r² is the squared correlation of alternative-allele counts in the VCF between each
variant and the lead. The lead is the most significant variant in the region unless
`lead=` names one. Variants missing from the VCF are grey (`NA`). The five r² bins and
their colours are the same in every plot (style section `ld`).

## Fixed lead, no recombination, double width

```python
--8<-- "examples/7_visualization/region.py:lead"
```

![Regional plot with a fixed lead variant](images/viz/region_lead.png)

## Command line

```bash
gwaslab viz plot-region --in t2d.gsf --region 7:126753550-127753550 \
    --ld-vcf 1kg_eas_hg19.chr7_126253550_128253550.vcf.gz --out region.pdf
```

Parameters: [plot_region](reference/viz.md#vizplot_region). Several studies over one
region: [`plot_stacked`](MiamiPlot.md#stacked-regional-plots). Extra tracks (signals,
chromatin states, contacts): [Panels](PanelSystem.md).

!!! note "Changes from v4"
    `plot_mqq(mode="r", region=(7, 126753550, 127753550), vcf_path=...)` is
    `plot_region(region="7:126753550-127753550", ld_vcf=...)`. `region_ref` is `lead`;
    `region_grid`, `region_title`, `region_ld_colors`, the `*_kwargs` and multiple
    reference variants were dropped; colours and sizes are style keys.
    `style="classic"` draws the v4 colours, colour bar and lead line ([Styles](Styles.md#classic)).

# Gallery

Every figure in the plotting guides, drawn with the default `academic` theme (two use
`presentation` or `style_overrides`, see [Styles](Styles.md)). Click a caption for the
code. All figures are rendered by `python examples/7_visualization/render_all.py`.

Data: BBJ type 2 diabetes (repository sample, GRCh37), BBJ BMI and height (GWAS Catalog
GCST90018727, GCST90018739), 1000 Genomes EAS genotypes for LD.

## Genome-wide

<div class="grid cards" markdown>

-   ![Manhattan and QQ plot](images/viz/mqq.png)

    [Manhattan + QQ](Visualization.md#manhattan-qq) · `plot_mqq`

-   ![Manhattan plot](images/viz/manhattan.png)

    [Manhattan plot](Visualization.md#manhattan-plot) · `plot_manhattan`

-   ![Manhattan plot with gene labels](images/viz/manhattan_anno.png)

    [Gene labels](Visualization.md#label-the-lead-variants) · `anno="GENENAME"`

-   ![Manhattan plot with highlighted loci](images/viz/manhattan_highlight.png)

    [Highlighted loci](Visualization.md#highlight-loci-and-add-a-suggestive-line) · `highlight`

-   ![QQ plot](images/viz/qq.png)

    [QQ plot](Visualization.md#qq-plot) · `plot_qq`

-   ![MAF-stratified QQ plot](images/viz/qq_stratified.png)

    [MAF-stratified QQ](Visualization.md#qq-plot) · `stratified=True`

-   ![SNP density plot](images/viz/snp_density.png)

    [SNP density (Brisbane)](BrisbanePlot.md) · `plot_snp_density`

-   ![Phenogram](images/viz/phenogram.png)

    [Phenogram](PhenogramPlot.md) · `plot_phenogram`

-   ![Phenogram with labels](images/viz/phenogram_anno.png)

    [Phenogram with labels](PhenogramPlot.md#labels-and-groups) · `anno`

</div>

## Several studies

<div class="grid cards" markdown>

-   ![Miami plot](images/viz/miami.png)

    [Miami plot](MiamiPlot.md#miami-plot) · `plot_miami`

-   ![Miami plot with gene labels](images/viz/miami_anno.png)

    [Miami plot with labels](MiamiPlot.md#miami-plot) · `anno="GENENAME"`

-   ![Stacked Manhattan plots](images/viz/stacked_genome.png)

    [Stacked Manhattan](MiamiPlot.md#stacked-manhattan-plots) · `plot_stacked`

-   ![Stacked regional plots](images/viz/stacked_region.png)

    [Stacked regional](MiamiPlot.md#stacked-regional-plots) · `plot_stacked(region=...)`

-   ![Effect size comparison](images/viz/compare_effect.png)

    [Effect size comparison](EffectSize.md#compare-two-studies) · `plot_compare_effect`

-   ![Effect size comparison with heterogeneity](images/viz/compare_effect_het.png)

    [With heterogeneity test](EffectSize.md#compare-two-studies) · `het_test="fdr"`

-   ![Effect sizes in two studies](images/viz/effect_multi.png)

    [Effect sizes per study](EffectSize.md#several-studies) · `plot_effect_multi`

-   ![Allele frequency comparison](images/viz/compare_af.png)

    [Allele frequency comparison](AlleleFrequency.md#two-studies) · `plot_compare_af`

</div>

## Regions and tracks

<div class="grid cards" markdown>

-   ![Regional plot with LD](images/viz/region_ld.png)

    [Regional plot with LD](RegionalPlot.md#ld-from-a-reference-vcf) · `plot_region`

-   ![Regional plot without LD](images/viz/region.png)

    [Regional plot](RegionalPlot.md#without-ld) · `plot_region`

-   ![Regional plot with a fixed lead](images/viz/region_lead.png)

    [Fixed lead, double width](RegionalPlot.md#fixed-lead-no-recombination-double-width) · `lead`

-   ![Gene track](images/viz/track.png)

    [Gene track](PanelSystem.md#gene-track) · `gl.plot_track`

-   ![LD block](images/viz/ld_block.png)

    [LD block](PanelSystem.md#ld-block) · `plot_ld_block`

-   ![Stacked panels](images/viz/panels.png)

    [Panels from a layout](PanelSystem.md#panels-from-a-layout) · `gl.plot_panels`

</div>

## Effects, power and summaries

<div class="grid cards" markdown>

-   ![Effect sizes of lead variants](images/viz/effect.png)

    [Effect sizes](EffectSize.md#one-study) · `plot_effect`

-   ![Forest plot](images/viz/forest.png)

    [Forest plot](ForestPlot.md) · `gl.plot_forest`

-   ![Trumpet plot](images/viz/trumpet.png)

    [Trumpet plot](TrumpetPlot.md#trumpet-plot) · `plot_trumpet`

-   ![Power curves](images/viz/power.png)

    [Power curves](TrumpetPlot.md#power-curves) · `gl.plot_power`

-   ![Power against sample size](images/viz/power_x.png)

    [Power against sample size](TrumpetPlot.md#power-curves) · `gl.plot_power_x`

-   ![Genetic correlation heatmap](images/viz/rg.png)

    [Genetic correlation](GeneticCorrelation.md) · `gl.plot_rg`

-   ![Genetic correlation with values](images/viz/rg_values.png)

    [Genetic correlation, values](GeneticCorrelation.md) · `show_rg="upper"`

-   ![Sankey plot](images/viz/sankey.png)

    [Sankey plot](SankeyPlot.md) · `plot_sankey`

-   ![Sankey plot with three stages](images/viz/sankey_three.png)

    [Three stages](SankeyPlot.md) · `color_by="source"`

</div>

## Styles

<div class="grid cards" markdown>

-   ![academic theme](images/viz/style_academic.png)

    [academic (default)](Styles.md#academic-default) · single column

-   ![presentation theme](images/viz/style_presentation.png)

    [presentation](Styles.md#presentation) · `style="presentation"`

-   ![classic theme](images/viz/style_classic_region.png)

    [classic](Styles.md#classic) · `style="classic"`

-   ![style overrides](images/viz/style_overrides.png)

    [Overrides](Styles.md#overriding-single-keys) · `style_overrides`

</div>

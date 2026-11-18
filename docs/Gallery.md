# Gallery

<!-- Written by examples/7_visualization/gallery.py from gallery.yaml; do not edit. -->

Every kind of figure GWASLab draws, with the default `academic` theme unless the card
says otherwise. Open **Code** under a figure for the call that drew it; the caption links
to the guide. All figures are rendered by `python examples/7_visualization/render_all.py`.

Data: BBJ type 2 diabetes (repository sample, GRCh37), BBJ BMI and height (GWAS Catalog
GCST90018727, GCST90018739), 1000 Genomes EAS genotypes for LD. Figures marked
*illustrative* use made-up fine-mapping, regulatory, eQTL or Catalog values.

## Genome-wide

<div class="grid cards" markdown>

-   ![Manhattan + QQ](images/viz/mqq.png)

    [Manhattan + QQ](Visualization.md#manhattan-qq) · `plot_mqq`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:mqq"
        ```

-   ![Manhattan plot](images/viz/manhattan.png)

    [Manhattan plot](Visualization.md#manhattan-plot) · `plot_manhattan`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:manhattan"
        ```

-   ![Gene labels](images/viz/manhattan_anno.png)

    [Gene labels](Visualization.md#label-the-lead-variants) · `plot_manhattan` · `anno="GENENAME"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:anno"
        ```

-   ![Highlighted loci](images/viz/manhattan_highlight.png)

    [Highlighted loci](Visualization.md#highlight-loci-and-add-a-suggestive-line) · `plot_manhattan` · `highlight`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:highlight"
        ```

-   ![QQ plot](images/viz/qq.png)

    [QQ plot](Visualization.md#qq-plot) · `plot_qq`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:qq"
        ```

-   ![MAF-stratified QQ](images/viz/qq_stratified.png)

    [MAF-stratified QQ](Visualization.md#qq-plot) · `plot_qq` · `stratified=True`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:stratified"
        ```

-   ![SNP density (Brisbane)](images/viz/snp_density.png)

    [SNP density (Brisbane)](BrisbanePlot.md) · `plot_snp_density`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:density"
        ```

-   ![Phenogram](images/viz/phenogram.png)

    [Phenogram](PhenogramPlot.md) · `plot_phenogram`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram"
        ```

-   ![Phenogram with labels](images/viz/phenogram_anno.png)

    [Phenogram with labels](PhenogramPlot.md#labels-and-groups) · `plot_phenogram` · `anno`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_anno"
        ```

-   ![Phenogram with groups](images/viz/phenogram_group.png)

    [Phenogram with groups](PhenogramPlot.md#labels-and-groups) · `plot_phenogram` · `group`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_group"
        ```

-   ![Phenogram](images/viz/phenogram_shape_color.png)

    [Phenogram](PhenogramPlot.md#labels-and-groups) · `plot_phenogram` · `shape, color`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_shape_color"
        ```

-   ![Variants against target genes](images/viz/gwheatmap.png)

    Variants against target genes · `plot_gwheatmap` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:gwheatmap"
        ```

</div>

## Regions

<div class="grid cards" markdown>

-   ![Regional plot with LD](images/viz/region_ld.png)

    [Regional plot with LD](guides/plot/regional-plot.md#colour-variants-by-ld) · `plot_region`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:ld"
        ```

-   ![Regional plot](images/viz/region.png)

    [Regional plot](guides/plot/regional-plot.md#quick-start) · `plot_region`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:basic"
        ```

-   ![Fixed lead](images/viz/region_lead.png)

    [Fixed lead](guides/plot/regional-plot.md#fix-the-lead-variant-drop-the-recombination-track) · `plot_region` · `lead`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:lead"
        ```

-   ![Two leads](images/viz/complex_publication.png)

    [Two leads](ComplexFigures.md#a-figure-for-a-slide) · `plot_region` · `lead=[a, b], style="presentation"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:publication"
        ```

-   ![LD block](images/viz/ld_block.png)

    [LD block](PanelSystem.md#ld-block) · `plot_ld_block`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:ld_block"
        ```

-   ![LD links to the lead](images/viz/ld_links.png)

    LD links to the lead · `plot_panels` · `layer: ld_links`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:ld_links"
        ```

-   ![Fine-mapping PIPs](images/viz/pipcs.png)

    Fine-mapping PIPs · `plot_pipcs` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:pipcs"
        ```

</div>

## Several studies

<div class="grid cards" markdown>

-   ![Miami plot](images/viz/miami.png)

    [Miami plot](MiamiPlot.md#miami-plot) · `plot_miami`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:miami"
        ```

-   ![Miami plot with labels](images/viz/miami_anno.png)

    [Miami plot with labels](MiamiPlot.md#miami-plot) · `plot_miami` · `anno="GENENAME"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:miami_anno"
        ```

-   ![Stacked Manhattan](images/viz/stacked_genome.png)

    [Stacked Manhattan](MiamiPlot.md#stacked-manhattan-plots) · `plot_stacked`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked_gw"
        ```

-   ![Stacked Manhattan + QQ](images/viz/stacked_genome_qq.png)

    [Stacked Manhattan + QQ](MiamiPlot.md#stacked-manhattan-plots) · `plot_stacked` · `qq=True`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked_qq"
        ```

-   ![Per-study options](images/viz/complex_stacked_genome.png)

    [Per-study options](ComplexFigures.md#genome-wide-per-study-options) · `plot_stacked` · `per_study`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:stacked_qq"
        ```

-   ![Stacked regional](images/viz/stacked_region.png)

    [Stacked regional](MiamiPlot.md#stacked-regional-plots) · `plot_stacked` · `region=...`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked"
        ```

-   ![Stacked regional with PIPs](images/viz/complex_stacked_region.png)

    [Stacked regional with PIPs](ComplexFigures.md#two-studies-with-fine-mapping) · `plot_stacked` · `pipcs` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:stacked_finemap"
        ```

-   ![Effect sizes per study](images/viz/effect_multi.png)

    [Effect sizes per study](EffectSize.md#several-studies) · `plot_effect_multi`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:effect_multi"
        ```

</div>

## Effects and comparisons

<div class="grid cards" markdown>

-   ![Effect sizes](images/viz/effect.png)

    [Effect sizes](EffectSize.md#one-study) · `plot_effect`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:effect"
        ```

-   ![Forest plot](images/viz/forest.png)

    [Forest plot](ForestPlot.md) · `plot_forest`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:forest"
        ```

-   ![Effect size comparison](images/viz/compare_effect.png)

    [Effect size comparison](EffectSize.md#compare-two-studies) · `plot_compare_effect`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_effect"
        ```

-   ![With heterogeneity test](images/viz/compare_effect_het.png)

    [With heterogeneity test](EffectSize.md#compare-two-studies) · `plot_compare_effect` · `het_test="fdr"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_effect_het"
        ```

-   ![Allele frequency comparison](images/viz/compare_af.png)

    [Allele frequency comparison](AlleleFrequency.md#two-studies) · `plot_compare_af`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_af"
        ```

-   ![Allele frequency against a reference](images/viz/daf.png)

    Allele frequency against a reference · `plot_daf`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:daf"
        ```

-   ![Trumpet plot](images/viz/trumpet.png)

    [Trumpet plot](TrumpetPlot.md#trumpet-plot) · `plot_trumpet`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:trumpet"
        ```

</div>

## Power, correlation and summaries

<div class="grid cards" markdown>

-   ![Power curves](images/viz/power.png)

    [Power curves](TrumpetPlot.md#power-curves) · `plot_power`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:power"
        ```

-   ![Power against sample size](images/viz/power_x.png)

    [Power against sample size](TrumpetPlot.md#power-curves) · `plot_power_x`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:power_x"
        ```

-   ![Genetic correlation](images/viz/rg.png)

    [Genetic correlation](GeneticCorrelation.md) · `plot_rg`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:rg"
        ```

-   ![Genetic correlation](images/viz/rg_values.png)

    [Genetic correlation](GeneticCorrelation.md) · `plot_rg` · `show_rg="upper"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:rg_values"
        ```

-   ![GWAS Catalog associations](images/viz/associations.png)

    GWAS Catalog associations · `plot_associations` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:associations"
        ```

-   ![Sankey plot](images/viz/sankey.png)

    [Sankey plot](SankeyPlot.md) · `plot_sankey`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:sankey"
        ```

-   ![Three stages](images/viz/sankey_three.png)

    [Three stages](SankeyPlot.md) · `plot_sankey` · `color_by="source"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:sankey3"
        ```

</div>

## Tracks and composite figures

<div class="grid cards" markdown>

-   ![Gene track](images/viz/track.png)

    [Gene track](PanelSystem.md#gene-track) · `plot_track`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:track"
        ```

-   ![Chromatin loops](images/viz/arc.png)

    Chromatin loops · `plot_arc` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:arc"
        ```

-   ![Panels from a layout](images/viz/panels.png)

    [Panels from a layout](PanelSystem.md#panels-from-a-layout) · `plot_panels`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:panels"
        ```

-   ![Two signals](images/viz/complex_finemap.png)

    [Two signals](ComplexFigures.md#two-signals-fine-mapped) · `plot_panels` · `regional + pip + genes` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:finemap"
        ```

-   ![Regulatory context](images/viz/complex_chromatin.png)

    [Regulatory context](ComplexFigures.md#regulatory-context) · `plot_panels` · `signal_track, chromatin, arcs` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:chromatin"
        ```

-   ![Predicted variant effect](images/viz/complex_alphagenome.png)

    [Predicted variant effect](ComplexFigures.md#predicted-variant-effect-alphagenome) · `plot_panels` · `alphagenome` · *illustrative*

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:alphagenome"
        ```

</div>

## Styles

<div class="grid cards" markdown>

-   ![academic (default)](images/viz/style_academic.png)

    [academic (default)](Styles.md#academic-default) · `plot_mqq` · `single column`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:academic"
        ```

-   ![presentation](images/viz/style_presentation.png)

    [presentation](Styles.md#presentation) · `plot_mqq` · `style="presentation"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:presentation"
        ```

-   ![classic](images/viz/style_classic.png)

    [classic](Styles.md#classic) · `plot_mqq` · `style="classic"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:classic"
        ```

-   ![classic](images/viz/style_classic_region.png)

    [classic](Styles.md#classic) · `plot_region` · `style="classic"`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:classic"
        ```

-   ![Overrides](images/viz/style_overrides.png)

    [Overrides](Styles.md#overriding-single-keys) · `plot_manhattan` · `style_overrides`

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:overrides"
        ```

</div>

# Gallery

<!-- Written by examples/7_visualization/gallery.py from gallery.yaml; do not edit. -->

Every kind of figure GWASLab draws, with the default `academic` theme unless the card
says otherwise. Each card says what the figure shows and how it is drawn; open **Code**
for the call that drew it, and follow the caption to the guide. All figures are rendered
by `python examples/7_visualization/render_all.py`.

Data: BBJ type 2 diabetes (repository sample, GRCh37), BBJ BMI and height (GWAS Catalog
GCST90018727, GCST90018739), 1000 Genomes EAS genotypes for LD. Figures marked
*illustrative* use made-up fine-mapping, regulatory, eQTL or Catalog values.

## Genome-wide

<div class="grid cards" markdown>

-   ![Manhattan + QQ](images/viz/mqq.png)

    **[Manhattan + QQ](Visualization.md#manhattan-qq)** · `plot_mqq`

    Genome-wide associations and their calibration in one figure.

    *How it is drawn.* Each variant is a point at its genome position and -log10(P), chromosomes in alternating colours; the QQ panel beside it plots observed against expected -log10(P) on the same y range, with λGC in the corner.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:mqq"
        ```

-   ![Manhattan plot](images/viz/manhattan.png)

    **[Manhattan plot](Visualization.md#manhattan-plot)** · `plot_manhattan`

    Where the significant signals are along the genome.

    *How it is drawn.* One point per variant at (chromosome offset + position, -log10(P)); a dashed line at the significance level (5e-8).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:manhattan"
        ```

-   ![Gene labels](images/viz/manhattan_anno.png)

    **[Gene labels](Visualization.md#label-the-lead-variants)** · `plot_manhattan` · `anno="GENENAME"`

    The lead variants named by their nearest gene.

    *How it is drawn.* Lead variants are found per window above the significance level; the nearest gene (Ensembl, the sumstats' build) labels each, placed above the peaks with leader lines so labels do not overlap.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:anno"
        ```

-   ![Highlighted loci](images/viz/manhattan_highlight.png)

    **[Highlighted loci](Visualization.md#highlight-loci-and-add-a-suggestive-line)** · `plot_manhattan` · `highlight`

    Chosen loci stand out, with a suggestive line.

    *How it is drawn.* Variants within a window of the listed IDs are drawn in the highlight colour; a second threshold line marks the suggestive level.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:highlight"
        ```

-   ![QQ plot](images/viz/qq.png)

    **[QQ plot](Visualization.md#qq-plot)** · `plot_qq`

    Whether the P values follow the null: inflation, or a clean tail of true signals.

    *How it is drawn.* Observed -log10(P) sorted against expected -log10 of uniform quantiles; the diagonal is the null, λGC (median χ² / 0.455) in the corner.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:qq"
        ```

-   ![MAF-stratified QQ](images/viz/qq_stratified.png)

    **[MAF-stratified QQ](Visualization.md#qq-plot)** · `plot_qq` · `stratified=True`

    Inflation by minor allele frequency: rare variants often behave differently.

    *How it is drawn.* One QQ curve per MAF bin, each against its own expected quantiles.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/manhattan_qq.py:stratified"
        ```

-   ![SNP density (Brisbane)](images/viz/snp_density.png)

    **[SNP density (Brisbane)](BrisbanePlot.md)** · `plot_snp_density`

    How densely the significant variants cluster (Brisbane plot): broad peaks are polygenic regions.

    *How it is drawn.* For each significant variant, the number of significant variants within 500 kb of it, along the genome.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:density"
        ```

-   ![Phenogram](images/viz/phenogram.png)

    **[Phenogram](PhenogramPlot.md)** · `plot_phenogram`

    Lead variants on a karyotype, to see them at a glance.

    *How it is drawn.* Chromosomes drawn from cytobands (ideogram); a mark at each lead variant's position.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram"
        ```

-   ![Phenogram with labels](images/viz/phenogram_anno.png)

    **[Phenogram with labels](PhenogramPlot.md#labels-and-groups)** · `plot_phenogram` · `anno`

    The phenogram with each lead named.

    *How it is drawn.* Labels stacked beside each chromosome, joined to their marks.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_anno"
        ```

-   ![Phenogram with groups](images/viz/phenogram_group.png)

    **[Phenogram with groups](PhenogramPlot.md#labels-and-groups)** · `plot_phenogram` · `group`

    Loci of several traits on one karyotype.

    *How it is drawn.* A table of loci (gene, position, trait) instead of sumstats; group colours the marks by trait.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_group"
        ```

-   ![Phenogram](images/viz/phenogram_shape_color.png)

    **[Phenogram](PhenogramPlot.md#labels-and-groups)** · `plot_phenogram` · `shape, color`

    Two attributes per locus: one by colour, one by marker shape.

    *How it is drawn.* shape and color name two columns (here the trait, and an illustrative known/novel flag).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/genome_layouts.py:phenogram_shape_color"
        ```

-   ![Variants against target genes](images/viz/gwheatmap.png)

    **Variants against target genes** · `plot_gwheatmap` · *illustrative*

    Variants against the genes they act on (eQTL, pQTL): cis signals on the diagonal, trans off it.

    *How it is drawn.* Each association at (variant genome position, target gene genome position), coloured cis or trans (within 500 kb of the gene), sized by -log10(P).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:gwheatmap"
        ```

</div>

## Regions

<div class="grid cards" markdown>

-   ![Regional plot with LD](images/viz/region_ld.png)

    **[Regional plot with LD](guides/plot/regional-plot.md#colour-variants-by-ld)** · `plot_region`

    A locus in detail: which variants travel with the lead, the genes and recombination around it.

    *How it is drawn.* -log10(P) against position; colour is r² with the lead from a reference VCF (5 bins); the lead is the red triangle; recombination rate on the right axis; genes underneath, the gene at the lead in red.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:ld"
        ```

-   ![Regional plot](images/viz/region.png)

    **[Regional plot](guides/plot/regional-plot.md#quick-start)** · `plot_region`

    A locus without an LD panel: positions, P values and genes only.

    *How it is drawn.* As with LD, but every variant in the missing-r² colour; the top variant is the lead.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:basic"
        ```

-   ![Fixed lead](images/viz/region_lead.png)

    **[Fixed lead](guides/plot/regional-plot.md#fix-the-lead-variant-drop-the-recombination-track)** · `plot_region` · `lead`

    A chosen lead variant, a wider figure, no recombination track.

    *How it is drawn.* r² is computed against the lead you give, not the top variant.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/region.py:lead"
        ```

-   ![Two leads](images/viz/complex_publication.png)

    **[Two leads](ComplexFigures.md#a-figure-for-a-slide)** · `plot_region` · `lead=[a, b], style="presentation"`

    Two independent signals in one regional plot, styled for a slide.

    *How it is drawn.* Each variant takes the colour and marker of the lead it is in highest LD with, lighter for lower r²; the key has one framed bar per lead; a gene holding a lead takes that lead's colour.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:publication"
        ```

-   ![LD block](images/viz/ld_block.png)

    **[LD block](PanelSystem.md#ld-block)** · `plot_ld_block`

    The LD structure of a region: haplotype blocks as dark triangles.

    *How it is drawn.* Pairwise r² of the variants from a reference VCF, drawn as a rotated triangle under the association panel; connectors join each variant's position to its column.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:ld_block"
        ```

-   ![LD links to the lead](images/viz/ld_links.png)

    **LD links to the lead** · `plot_panels` · `layer: ld_links`

    Which variants are linked to the lead, as lines.

    *How it is drawn.* A regional panel, then one line from the lead to each variant with r² ≥ 0.2, coloured and faded by r² (layer ld_links).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:ld_links"
        ```

-   ![Fine-mapping PIPs](images/viz/pipcs.png)

    **Fine-mapping PIPs** · `plot_pipcs` · *illustrative*

    Fine-mapping results: posterior inclusion probabilities and credible sets.

    *How it is drawn.* PIP against position; variants of each credible set in their own colour and marker, the rest grey.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:pipcs"
        ```

</div>

## Several studies

<div class="grid cards" markdown>

-   ![Miami plot](images/viz/miami.png)

    **[Miami plot](MiamiPlot.md#miami-plot)** · `plot_miami`

    Two studies mirrored: shared and study-specific peaks line up vertically.

    *How it is drawn.* Study 1 points upward, study 2 downward, on one chromosome axis.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:miami"
        ```

-   ![Miami plot with labels](images/viz/miami_anno.png)

    **[Miami plot with labels](MiamiPlot.md#miami-plot)** · `plot_miami` · `anno="GENENAME"`

    The Miami plot with lead genes named on both sides.

    *How it is drawn.* Lead variants of each study labelled with their nearest gene.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:miami_anno"
        ```

-   ![Stacked Manhattan](images/viz/stacked_genome.png)

    **[Stacked Manhattan](MiamiPlot.md#stacked-manhattan-plots)** · `plot_stacked`

    Several studies, one Manhattan panel each, on one genome axis.

    *How it is drawn.* One association panel per study (panel kind association); chromosome offsets computed over all studies.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked_gw"
        ```

-   ![Stacked Manhattan + QQ](images/viz/stacked_genome_qq.png)

    **[Stacked Manhattan + QQ](MiamiPlot.md#stacked-manhattan-plots)** · `plot_stacked` · `qq=True`

    Stacked Manhattan panels with each study's QQ plot beside it.

    *How it is drawn.* qq=True adds a QQ panel to the right of every row.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked_qq"
        ```

-   ![Per-study options](images/viz/complex_stacked_genome.png)

    **[Per-study options](ComplexFigures.md#genome-wide-per-study-options)** · `plot_stacked` · `per_study`

    Options for one study only, and a compressed y axis.

    *How it is drawn.* per_study sets a QQ panel for one study and gene labels for another; axes.cut compresses -log10(P) above 60 in every panel.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:stacked_qq"
        ```

-   ![Stacked regional](images/viz/stacked_region.png)

    **[Stacked regional](MiamiPlot.md#stacked-regional-plots)** · `plot_stacked` · `region=...`

    Several studies at one locus, with the genes once at the bottom.

    *How it is drawn.* One regional panel per study (r² with its own lead), then one gene track; a line at each lead on every panel.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:stacked"
        ```

-   ![Stacked regional with PIPs](images/viz/complex_stacked_region.png)

    **[Stacked regional with PIPs](ComplexFigures.md#two-studies-with-fine-mapping)** · `plot_stacked` · `pipcs` · *illustrative*

    Several studies at one locus, with fine-mapping.

    *How it is drawn.* Regional panels per study, a PIP panel (credible sets) and the genes.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:stacked_finemap"
        ```

-   ![Effect sizes per study](images/viz/effect_multi.png)

    **[Effect sizes per study](EffectSize.md#several-studies)** · `plot_effect_multi`

    The same variants across studies: are effects consistent?

    *How it is drawn.* Effect size and 95% CI of each variant, one colour per study, side by side.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:effect_multi"
        ```

</div>

## Effects and comparisons

<div class="grid cards" markdown>

-   ![Effect sizes](images/viz/effect.png)

    **[Effect sizes](EffectSize.md#one-study)** · `plot_effect`

    Effect sizes of the top variants, with their frequency and variance explained.

    *How it is drawn.* BETA ± 1.96 SE per variant (forest-style); side panels show EAF and SNP r² (variance explained).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:effect"
        ```

-   ![Forest plot](images/viz/forest.png)

    **[Forest plot](ForestPlot.md)** · `plot_forest`

    Study-level effects and their meta-analysis.

    *How it is drawn.* Effect and 95% CI per study, grouped (here by ancestry); a fixed-effect inverse-variance estimate per group as a diamond.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:forest"
        ```

-   ![Effect size comparison](images/viz/compare_effect.png)

    **[Effect size comparison](EffectSize.md#compare-two-studies)** · `plot_compare_effect`

    Do the lead variants replicate? Effects of study 1 against study 2.

    *How it is drawn.* Lead variants of both studies, aligned to study 1's effect allele; BETA of one against the other with SE bars, a fitted regression line and the y = x line.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_effect"
        ```

-   ![With heterogeneity test](images/viz/compare_effect_het.png)

    **[With heterogeneity test](EffectSize.md#compare-two-studies)** · `plot_compare_effect` · `het_test="fdr"`

    Which leads differ between the studies.

    *How it is drawn.* Cochran's Q per variant, FDR-corrected; variants with a significant difference are marked.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_effect_het"
        ```

-   ![Allele frequency comparison](images/viz/compare_af.png)

    **[Allele frequency comparison](AlleleFrequency.md#two-studies)** · `plot_compare_af`

    Allele frequencies of two studies: strand or allele mismatches show up off the diagonal.

    *How it is drawn.* EAF of study 2 against study 1 for shared variants, with a regression line.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/two_studies.py:compare_af"
        ```

-   ![Allele frequency against a reference](images/viz/daf.png)

    **Allele frequency against a reference** · `plot_daf`

    Frequencies against a reference panel, to catch flipped or mislabelled alleles.

    *How it is drawn.* EAF against the reference frequency of the effect allele (here 1000 Genomes EAS), lines at ± the threshold; a histogram compares the two distributions.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:daf"
        ```

-   ![Trumpet plot](images/viz/trumpet.png)

    **[Trumpet plot](TrumpetPlot.md#trumpet-plot)** · `plot_trumpet`

    Effect size against allele frequency: rare variants need large effects to be found.

    *How it is drawn.* Effect size (on the minor allele) of the significant variants against MAF; power curves for the design (here a binary trait: cases, controls, prevalence) at 20, 50 and 80% power.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:trumpet"
        ```

</div>

## Power, correlation and summaries

<div class="grid cards" markdown>

-   ![Power curves](images/viz/power.png)

    **[Power curves](TrumpetPlot.md#power-curves)** · `plot_power`

    The effect size needed to reach a given power, by allele frequency.

    *How it is drawn.* Power from the non-central χ² at the significance level; one curve per power or prevalence value.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:power"
        ```

-   ![Power against sample size](images/viz/power_x.png)

    **[Power against sample size](TrumpetPlot.md#power-curves)** · `plot_power_x`

    Power against sample size (or MAF, effect, prevalence) for study planning.

    *How it is drawn.* One curve per value of a second quantity (here MAF).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/effects.py:power_x"
        ```

-   ![Genetic correlation](images/viz/rg.png)

    **[Genetic correlation](GeneticCorrelation.md)** · `plot_rg`

    Genetic correlations between traits (LDSC rg).

    *How it is drawn.* Cells coloured by rg on a diverging scale; a cell is full size when significant after correction and shrinks with -log10(P) otherwise; stars mark significance levels.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:rg"
        ```

-   ![Genetic correlation](images/viz/rg_values.png)

    **[Genetic correlation](GeneticCorrelation.md)** · `plot_rg` · `show_rg="upper"`

    The same matrix with the numbers written in.

    *How it is drawn.* rg written in the upper triangle; colour and size as before.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:rg_values"
        ```

-   ![GWAS Catalog associations](images/viz/associations.png)

    **GWAS Catalog associations** · `plot_associations` · *illustrative*

    Known associations of the lead variants in the GWAS Catalog, across traits.

    *How it is drawn.* Variants by traits; a cell is coloured by the reported effect size and shows its value; empty where the Catalog has none.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:associations"
        ```

-   ![Sankey plot](images/viz/sankey.png)

    **[Sankey plot](SankeyPlot.md)** · `plot_sankey`

    How variants move between categories, e.g. MAF bins and P-value bins.

    *How it is drawn.* Each column is a categorical stage; band width is the number of variants going from one category to the next.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:sankey"
        ```

-   ![Three stages](images/viz/sankey_three.png)

    **[Three stages](SankeyPlot.md)** · `plot_sankey` · `color_by="source"`

    Three stages, coloured by where variants started.

    *How it is drawn.* color_by='source' keeps each band in the colour of its first-stage category.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/tables.py:sankey3"
        ```

</div>

## Tracks and composite figures

<div class="grid cards" markdown>

-   ![Gene track](images/viz/track.png)

    **[Gene track](PanelSystem.md#gene-track)** · `plot_track`

    Genes (or any BED, bigBed, bigWig file) in a region.

    *How it is drawn.* Genes as lines with exons as boxes, names with strand arrows; rows stacked so names do not overlap.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:track"
        ```

-   ![Chromatin loops](images/viz/arc.png)

    **Chromatin loops** · `plot_arc` · *illustrative*

    Chromatin contacts (loops, Hi-C, promoter capture) between two loci.

    *How it is drawn.* One arc per BEDPE contact joining its two ends, coloured by score with a colour bar; a line at the highlighted position.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/gallery_only.py:arc"
        ```

-   ![Panels from a layout](images/viz/panels.png)

    **[Panels from a layout](PanelSystem.md#panels-from-a-layout)** · `plot_panels`

    Any combination of tracks from a YAML layout.

    *How it is drawn.* Each panel lists its layers (here genes and an LD triangle) over the same region; a dashed line at the variants on every panel.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/panels.py:panels"
        ```

-   ![Two signals](images/viz/complex_finemap.png)

    **[Two signals](ComplexFigures.md#two-signals-fine-mapped)** · `plot_panels` · `regional + pip + genes` · *illustrative*

    A locus with two signals, fine-mapped: association, PIPs and genes.

    *How it is drawn.* Panel kinds regional, pip and genes; each credible set takes the colour and marker of the lead nearest its top variant, and each gene the colour of the lead it holds.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:finemap"
        ```

-   ![Regulatory context](images/viz/complex_chromatin.png)

    **[Regulatory context](ComplexFigures.md#regulatory-context)** · `plot_panels` · `signal_track, chromatin, arcs` · *illustrative*

    The regulatory context of a variant.

    *How it is drawn.* Genes, an ATAC-like signal (signal_track), chromatin states per sample (chromatin) and loops coloured by score (arcs), with a line at the variant.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:chromatin"
        ```

-   ![Predicted variant effect](images/viz/complex_alphagenome.png)

    **[Predicted variant effect](ComplexFigures.md#predicted-variant-effect-alphagenome)** · `plot_panels` · `alphagenome` · *illustrative*

    Predicted effect of a variant from AlphaGenome-style tracks.

    *How it is drawn.* REF and ALT RNA-seq on one axis, ALT − REF beneath, a DNase track, and a contact map with its colour bar (panel kind alphagenome).

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/complex.py:alphagenome"
        ```

</div>

## Styles

<div class="grid cards" markdown>

-   ![academic (default)](images/viz/style_academic.png)

    **[academic (default)](Styles.md#academic-default)** · `plot_mqq` · `single column`

    The default theme: journal figures without editing.

    *How it is drawn.* 89 / 120 / 183 mm widths, 7 pt Arial, Okabe–Ito colours, editable text in PDF and SVG.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:academic"
        ```

-   ![presentation](images/viz/style_presentation.png)

    **[presentation](Styles.md#presentation)** · `plot_mqq` · `style="presentation"`

    Larger fonts and markers for slides and posters.

    *How it is drawn.* Same colours and layout as academic; every size scaled up, double width.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:presentation"
        ```

-   ![classic](images/viz/style_classic.png)

    **[classic](Styles.md#classic)** · `plot_mqq` · `style="classic"`

    The GWASLab v4 look.

    *How it is drawn.* Blue chromosome pair, larger significant points, italic labels at 40°.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:classic"
        ```

-   ![classic](images/viz/style_classic_region.png)

    **[classic](Styles.md#classic)** · `plot_region` · `style="classic"`

    The v4 look for a regional plot.

    *How it is drawn.* Navy-to-red r² bins, colour bar inside the panel, red lead line, navy genes.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:classic"
        ```

-   ![Overrides](images/viz/style_overrides.png)

    **[Overrides](Styles.md#overriding-single-keys)** · `plot_manhattan` · `style_overrides`

    Single style keys changed without a new theme.

    *How it is drawn.* style_overrides sets dotted keys (colours, sizes, thresholds) on top of the theme.

    ??? example "Code"

        ```python
        --8<-- "examples/7_visualization/styles.py:overrides"
        ```

</div>

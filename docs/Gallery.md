# Gallery

<!-- Written by examples/7_visualization/gallery.py from gallery.yaml; do not edit. -->

Every kind of figure GWASLab draws, with the default `academic` theme unless the entry
says otherwise. Pick a thumbnail below to jump to its figure. Each entry says what the
figure shows and how it is drawn; open **Code** for the call that drew it, and follow
**Guide** for the page that explains it. All figures are rendered by
`python examples/7_visualization/render_all.py`.

Data: BBJ type 2 diabetes (repository sample, GRCh37), BBJ BMI and height (GWAS Catalog
GCST90018727, GCST90018739), 1000 Genomes EAS genotypes for LD. Figures marked
*illustrative* use made-up fine-mapping, regulatory, eQTL or Catalog values.

<div class="gl-overview" markdown>

<div class="gl-thumbs" markdown>

**Genome-wide**

[![Manhattan + QQ](images/viz/mqq.png){ loading=lazy }<span>Manhattan + QQ</span>](#mqq)
[![Manhattan plot](images/viz/manhattan.png){ loading=lazy }<span>Manhattan plot</span>](#manhattan)
[![Gene labels](images/viz/manhattan_anno.png){ loading=lazy }<span>Gene labels</span>](#manhattan_anno)
[![Highlighted loci](images/viz/manhattan_highlight.png){ loading=lazy }<span>Highlighted loci</span>](#manhattan_highlight)
[![QQ plot](images/viz/qq.png){ loading=lazy }<span>QQ plot</span>](#qq)
[![MAF-stratified QQ](images/viz/qq_stratified.png){ loading=lazy }<span>MAF-stratified QQ</span>](#qq_stratified)
[![SNP density (Brisbane)](images/viz/snp_density.png){ loading=lazy }<span>SNP density (Brisbane)</span>](#snp_density)
[![Phenogram](images/viz/phenogram.png){ loading=lazy }<span>Phenogram</span>](#phenogram)
[![Phenogram with labels](images/viz/phenogram_anno.png){ loading=lazy }<span>Phenogram with labels</span>](#phenogram_anno)
[![Phenogram with groups](images/viz/phenogram_group.png){ loading=lazy }<span>Phenogram with groups</span>](#phenogram_group)
[![Phenogram](images/viz/phenogram_shape_color.png){ loading=lazy }<span>Phenogram</span>](#phenogram_shape_color)
[![Variants against target genes](images/viz/gwheatmap.png){ loading=lazy }<span>Variants against target genes</span>](#gwheatmap)

</div>

<div class="gl-thumbs" markdown>

**Regions**

[![Regional plot with LD](images/viz/region_ld.png){ loading=lazy }<span>Regional plot with LD</span>](#region_ld)
[![Regional plot](images/viz/region.png){ loading=lazy }<span>Regional plot</span>](#region)
[![Fixed lead](images/viz/region_lead.png){ loading=lazy }<span>Fixed lead</span>](#region_lead)
[![Two leads](images/viz/complex_publication.png){ loading=lazy }<span>Two leads</span>](#complex_publication)
[![LD block](images/viz/ld_block.png){ loading=lazy }<span>LD block</span>](#ld_block)
[![LD links to the lead](images/viz/ld_links.png){ loading=lazy }<span>LD links to the lead</span>](#ld_links)
[![Fine-mapping PIPs](images/viz/pipcs.png){ loading=lazy }<span>Fine-mapping PIPs</span>](#pipcs)

</div>

<div class="gl-thumbs" markdown>

**Several studies**

[![Miami plot](images/viz/miami.png){ loading=lazy }<span>Miami plot</span>](#miami)
[![Miami plot with labels](images/viz/miami_anno.png){ loading=lazy }<span>Miami plot with labels</span>](#miami_anno)
[![Stacked Manhattan](images/viz/stacked_genome.png){ loading=lazy }<span>Stacked Manhattan</span>](#stacked_genome)
[![Stacked Manhattan + QQ](images/viz/stacked_genome_qq.png){ loading=lazy }<span>Stacked Manhattan + QQ</span>](#stacked_genome_qq)
[![Per-study options](images/viz/complex_stacked_genome.png){ loading=lazy }<span>Per-study options</span>](#complex_stacked_genome)
[![Stacked regional](images/viz/stacked_region.png){ loading=lazy }<span>Stacked regional</span>](#stacked_region)
[![Stacked regional with PIPs](images/viz/complex_stacked_region.png){ loading=lazy }<span>Stacked regional with PIPs</span>](#complex_stacked_region)
[![Effect sizes per study](images/viz/effect_multi.png){ loading=lazy }<span>Effect sizes per study</span>](#effect_multi)

</div>

<div class="gl-thumbs" markdown>

**Effects and comparisons**

[![Effect sizes](images/viz/effect.png){ loading=lazy }<span>Effect sizes</span>](#effect)
[![Forest plot](images/viz/forest.png){ loading=lazy }<span>Forest plot</span>](#forest)
[![Effect size comparison](images/viz/compare_effect.png){ loading=lazy }<span>Effect size comparison</span>](#compare_effect)
[![With heterogeneity test](images/viz/compare_effect_het.png){ loading=lazy }<span>With heterogeneity test</span>](#compare_effect_het)
[![Allele frequency comparison](images/viz/compare_af.png){ loading=lazy }<span>Allele frequency comparison</span>](#compare_af)
[![Allele frequency against a reference](images/viz/daf.png){ loading=lazy }<span>Allele frequency against a reference</span>](#daf)
[![Trumpet plot](images/viz/trumpet.png){ loading=lazy }<span>Trumpet plot</span>](#trumpet)

</div>

<div class="gl-thumbs" markdown>

**Power, correlation and summaries**

[![Power curves](images/viz/power.png){ loading=lazy }<span>Power curves</span>](#power)
[![Power against sample size](images/viz/power_x.png){ loading=lazy }<span>Power against sample size</span>](#power_x)
[![Genetic correlation](images/viz/rg.png){ loading=lazy }<span>Genetic correlation</span>](#rg)
[![Genetic correlation](images/viz/rg_values.png){ loading=lazy }<span>Genetic correlation</span>](#rg_values)
[![GWAS Catalog associations](images/viz/associations.png){ loading=lazy }<span>GWAS Catalog associations</span>](#associations)
[![Sankey plot](images/viz/sankey.png){ loading=lazy }<span>Sankey plot</span>](#sankey)
[![Three stages](images/viz/sankey_three.png){ loading=lazy }<span>Three stages</span>](#sankey_three)

</div>

<div class="gl-thumbs" markdown>

**Tracks and composite figures**

[![Gene track](images/viz/track.png){ loading=lazy }<span>Gene track</span>](#track)
[![Chromatin loops](images/viz/arc.png){ loading=lazy }<span>Chromatin loops</span>](#arc)
[![Panels from a layout](images/viz/panels.png){ loading=lazy }<span>Panels from a layout</span>](#panels)
[![Two signals](images/viz/complex_finemap.png){ loading=lazy }<span>Two signals</span>](#complex_finemap)
[![Regulatory context](images/viz/complex_chromatin.png){ loading=lazy }<span>Regulatory context</span>](#complex_chromatin)
[![Predicted variant effect](images/viz/complex_alphagenome.png){ loading=lazy }<span>Predicted variant effect</span>](#complex_alphagenome)

</div>

<div class="gl-thumbs" markdown>

**Styles**

[![academic (default)](images/viz/style_academic.png){ loading=lazy }<span>academic (default)</span>](#style_academic)
[![presentation](images/viz/style_presentation.png){ loading=lazy }<span>presentation</span>](#style_presentation)
[![classic](images/viz/style_classic.png){ loading=lazy }<span>classic</span>](#style_classic)
[![classic](images/viz/style_classic_region.png){ loading=lazy }<span>classic</span>](#style_classic_region)
[![Overrides](images/viz/style_overrides.png){ loading=lazy }<span>Overrides</span>](#style_overrides)

</div>

</div>

## Genome-wide

### Manhattan + QQ { #mqq }

<p class="gl-meta" markdown>`plot_mqq` · [Guide](Visualization.md#manhattan-qq)</p>

Genome-wide associations and their calibration in one figure.

![Manhattan + QQ](images/viz/mqq.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Each variant is a point at its genome position and -log10(P), chromosomes in alternating colours; the QQ panel beside it plots observed against expected -log10(P) on the same y range, with λGC in the corner.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:mqq"
    ```

### Manhattan plot { #manhattan }

<p class="gl-meta" markdown>`plot_manhattan` · [Guide](Visualization.md#manhattan-plot)</p>

Where the significant signals are along the genome.

![Manhattan plot](images/viz/manhattan.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* One point per variant at (chromosome offset + position, -log10(P)); a dashed line at the significance level (5e-8).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:manhattan"
    ```

### Gene labels { #manhattan_anno }

<p class="gl-meta" markdown>`plot_manhattan` · `anno="GENENAME"` · [Guide](Visualization.md#label-the-lead-variants)</p>

The lead variants named by their nearest gene.

![Gene labels](images/viz/manhattan_anno.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Lead variants are found per window above the significance level; the nearest gene (Ensembl, the sumstats' build) labels each, placed above the peaks with leader lines so labels do not overlap.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:anno"
    ```

### Highlighted loci { #manhattan_highlight }

<p class="gl-meta" markdown>`plot_manhattan` · `highlight` · [Guide](Visualization.md#highlight-loci-and-add-a-suggestive-line)</p>

Chosen loci stand out, with a suggestive line.

![Highlighted loci](images/viz/manhattan_highlight.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Variants within a window of the listed IDs are drawn in the highlight colour; a second threshold line marks the suggestive level.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:highlight"
    ```

### QQ plot { #qq }

<p class="gl-meta" markdown>`plot_qq` · [Guide](Visualization.md#qq-plot)</p>

Whether the P values follow the null: inflation, or a clean tail of true signals.

![QQ plot](images/viz/qq.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Observed -log10(P) sorted against expected -log10 of uniform quantiles; the diagonal is the null, λGC (median χ² / 0.455) in the corner.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:qq"
    ```

### MAF-stratified QQ { #qq_stratified }

<p class="gl-meta" markdown>`plot_qq` · `stratified=True` · [Guide](Visualization.md#qq-plot)</p>

Inflation by minor allele frequency: rare variants often behave differently.

![MAF-stratified QQ](images/viz/qq_stratified.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* One QQ curve per MAF bin, each against its own expected quantiles.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:stratified"
    ```

### SNP density (Brisbane) { #snp_density }

<p class="gl-meta" markdown>`plot_snp_density` · [Guide](BrisbanePlot.md)</p>

How densely the significant variants cluster (Brisbane plot): broad peaks are polygenic regions.

![SNP density (Brisbane)](images/viz/snp_density.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* For each significant variant, the number of significant variants within 500 kb of it, along the genome.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:density"
    ```

### Phenogram { #phenogram }

<p class="gl-meta" markdown>`plot_phenogram` · [Guide](PhenogramPlot.md)</p>

Lead variants on a karyotype, to see them at a glance.

![Phenogram](images/viz/phenogram.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Chromosomes drawn from cytobands (ideogram); a mark at each lead variant's position.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/genome_layouts.py:phenogram"
    ```

### Phenogram with labels { #phenogram_anno }

<p class="gl-meta" markdown>`plot_phenogram` · `anno` · [Guide](PhenogramPlot.md#labels-and-groups)</p>

The phenogram with each lead named.

![Phenogram with labels](images/viz/phenogram_anno.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Labels stacked beside each chromosome, joined to their marks.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/genome_layouts.py:phenogram_anno"
    ```

### Phenogram with groups { #phenogram_group }

<p class="gl-meta" markdown>`plot_phenogram` · `group` · [Guide](PhenogramPlot.md#labels-and-groups)</p>

Loci of several traits on one karyotype.

![Phenogram with groups](images/viz/phenogram_group.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* A table of loci (gene, position, trait) instead of sumstats; group colours the marks by trait.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/genome_layouts.py:phenogram_group"
    ```

### Phenogram { #phenogram_shape_color }

<p class="gl-meta" markdown>`plot_phenogram` · `shape, color` · [Guide](PhenogramPlot.md#labels-and-groups)</p>

Two attributes per locus: one by colour, one by marker shape.

![Phenogram](images/viz/phenogram_shape_color.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* shape and color name two columns (here the trait, and an illustrative known/novel flag).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/genome_layouts.py:phenogram_shape_color"
    ```

### Variants against target genes { #gwheatmap }

<p class="gl-meta" markdown>`plot_gwheatmap` · *illustrative data*</p>

Variants against the genes they act on (eQTL, pQTL): cis signals on the diagonal, trans off it.

![Variants against target genes](images/viz/gwheatmap.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Each association at (variant genome position, target gene genome position), coloured cis or trans (within 500 kb of the gene), sized by -log10(P).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:gwheatmap"
    ```

## Regions

### Regional plot with LD { #region_ld }

<p class="gl-meta" markdown>`plot_region` · [Guide](guides/plot/regional-plot.md#colour-variants-by-ld)</p>

A locus in detail: which variants travel with the lead, the genes and recombination around it.

![Regional plot with LD](images/viz/region_ld.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* -log10(P) against position; colour is r² with the lead from a reference VCF (5 bins); the lead is the red triangle; recombination rate on the right axis; genes underneath, the gene at the lead in red.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/region.py:ld"
    ```

### Regional plot { #region }

<p class="gl-meta" markdown>`plot_region` · [Guide](guides/plot/regional-plot.md#quick-start)</p>

A locus without an LD panel: positions, P values and genes only.

![Regional plot](images/viz/region.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* As with LD, but every variant in the missing-r² colour; the top variant is the lead.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/region.py:basic"
    ```

### Fixed lead { #region_lead }

<p class="gl-meta" markdown>`plot_region` · `lead` · [Guide](guides/plot/regional-plot.md#fix-the-lead-variant-drop-the-recombination-track)</p>

A chosen lead variant, a wider figure, no recombination track.

![Fixed lead](images/viz/region_lead.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* r² is computed against the lead you give, not the top variant.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/region.py:lead"
    ```

### Two leads { #complex_publication }

<p class="gl-meta" markdown>`plot_region` · `lead=[a, b], style="presentation"` · [Guide](ComplexFigures.md#a-figure-for-a-slide)</p>

Two independent signals in one regional plot, styled for a slide.

![Two leads](images/viz/complex_publication.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Each variant takes the colour and marker of the lead it is in highest LD with, lighter for lower r²; the key has one framed bar per lead; a gene holding a lead takes that lead's colour.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:publication"
    ```

### LD block { #ld_block }

<p class="gl-meta" markdown>`plot_ld_block` · [Guide](PanelSystem.md#ld-block)</p>

The LD structure of a region: haplotype blocks as dark triangles.

![LD block](images/viz/ld_block.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Pairwise r² of the variants from a reference VCF, drawn as a rotated triangle under the association panel; connectors join each variant's position to its column.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/panels.py:ld_block"
    ```

### LD links to the lead { #ld_links }

<p class="gl-meta" markdown>`plot_panels` · `layer: ld_links`</p>

Which variants are linked to the lead, as lines.

![LD links to the lead](images/viz/ld_links.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* A regional panel, then one line from the lead to each variant with r² ≥ 0.2, coloured and faded by r² (layer ld_links).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:ld_links"
    ```

### Fine-mapping PIPs { #pipcs }

<p class="gl-meta" markdown>`plot_pipcs` · *illustrative data*</p>

Fine-mapping results: posterior inclusion probabilities and credible sets.

![Fine-mapping PIPs](images/viz/pipcs.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* PIP against position; variants of each credible set in their own colour and marker, the rest grey.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:pipcs"
    ```

## Several studies

### Miami plot { #miami }

<p class="gl-meta" markdown>`plot_miami` · [Guide](MiamiPlot.md#miami-plot)</p>

Two studies mirrored: shared and study-specific peaks line up vertically.

![Miami plot](images/viz/miami.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Study 1 points upward, study 2 downward, on one chromosome axis.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:miami"
    ```

### Miami plot with labels { #miami_anno }

<p class="gl-meta" markdown>`plot_miami` · `anno="GENENAME"` · [Guide](MiamiPlot.md#miami-plot)</p>

The Miami plot with lead genes named on both sides.

![Miami plot with labels](images/viz/miami_anno.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Lead variants of each study labelled with their nearest gene.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:miami_anno"
    ```

### Stacked Manhattan { #stacked_genome }

<p class="gl-meta" markdown>`plot_stacked` · [Guide](MiamiPlot.md#stacked-manhattan-plots)</p>

Several studies, one Manhattan panel each, on one genome axis.

![Stacked Manhattan](images/viz/stacked_genome.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* One association panel per study (panel kind association); chromosome offsets computed over all studies.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:stacked_gw"
    ```

### Stacked Manhattan + QQ { #stacked_genome_qq }

<p class="gl-meta" markdown>`plot_stacked` · `qq=True` · [Guide](MiamiPlot.md#stacked-manhattan-plots)</p>

Stacked Manhattan panels with each study's QQ plot beside it.

![Stacked Manhattan + QQ](images/viz/stacked_genome_qq.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* qq=True adds a QQ panel to the right of every row.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:stacked_qq"
    ```

### Per-study options { #complex_stacked_genome }

<p class="gl-meta" markdown>`plot_stacked` · `per_study` · [Guide](ComplexFigures.md#genome-wide-per-study-options)</p>

Options for one study only, and a compressed y axis.

![Per-study options](images/viz/complex_stacked_genome.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* per_study sets a QQ panel for one study and gene labels for another; axes.cut compresses -log10(P) above 60 in every panel.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:stacked_qq"
    ```

### Stacked regional { #stacked_region }

<p class="gl-meta" markdown>`plot_stacked` · `region=...` · [Guide](MiamiPlot.md#stacked-regional-plots)</p>

Several studies at one locus, with the genes once at the bottom.

![Stacked regional](images/viz/stacked_region.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* One regional panel per study (r² with its own lead), then one gene track; a line at each lead on every panel.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:stacked"
    ```

### Stacked regional with PIPs { #complex_stacked_region }

<p class="gl-meta" markdown>`plot_stacked` · `pipcs` · [Guide](ComplexFigures.md#two-studies-with-fine-mapping) · *illustrative data*</p>

Several studies at one locus, with fine-mapping.

![Stacked regional with PIPs](images/viz/complex_stacked_region.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Regional panels per study, a PIP panel (credible sets) and the genes.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:stacked_finemap"
    ```

### Effect sizes per study { #effect_multi }

<p class="gl-meta" markdown>`plot_effect_multi` · [Guide](EffectSize.md#several-studies)</p>

The same variants across studies: are effects consistent?

![Effect sizes per study](images/viz/effect_multi.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Effect size and 95% CI of each variant, one colour per study, side by side.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:effect_multi"
    ```

## Effects and comparisons

### Effect sizes { #effect }

<p class="gl-meta" markdown>`plot_effect` · [Guide](EffectSize.md#one-study)</p>

Effect sizes of the top variants, with their frequency and variance explained.

![Effect sizes](images/viz/effect.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* BETA ± 1.96 SE per variant (forest-style); side panels show EAF and SNP r² (variance explained).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:effect"
    ```

### Forest plot { #forest }

<p class="gl-meta" markdown>`plot_forest` · [Guide](ForestPlot.md)</p>

Study-level effects and their meta-analysis.

![Forest plot](images/viz/forest.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Effect and 95% CI per study, grouped (here by ancestry); a fixed-effect inverse-variance estimate per group as a diamond.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:forest"
    ```

### Effect size comparison { #compare_effect }

<p class="gl-meta" markdown>`plot_compare_effect` · [Guide](EffectSize.md#compare-two-studies)</p>

Do the lead variants replicate? Effects of study 1 against study 2.

![Effect size comparison](images/viz/compare_effect.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Lead variants of both studies, aligned to study 1's effect allele; BETA of one against the other with SE bars, a fitted regression line and the y = x line.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_effect"
    ```

### With heterogeneity test { #compare_effect_het }

<p class="gl-meta" markdown>`plot_compare_effect` · `het_test="fdr"` · [Guide](EffectSize.md#compare-two-studies)</p>

Which leads differ between the studies.

![With heterogeneity test](images/viz/compare_effect_het.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Cochran's Q per variant, FDR-corrected; variants with a significant difference are marked.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_effect_het"
    ```

### Allele frequency comparison { #compare_af }

<p class="gl-meta" markdown>`plot_compare_af` · [Guide](AlleleFrequency.md#two-studies)</p>

Allele frequencies of two studies: strand or allele mismatches show up off the diagonal.

![Allele frequency comparison](images/viz/compare_af.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* EAF of study 2 against study 1 for shared variants, with a regression line.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_af"
    ```

### Allele frequency against a reference { #daf }

<p class="gl-meta" markdown>`plot_daf`</p>

Frequencies against a reference panel, to catch flipped or mislabelled alleles.

![Allele frequency against a reference](images/viz/daf.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* EAF against the reference frequency of the effect allele (here 1000 Genomes EAS), lines at ± the threshold; a histogram compares the two distributions.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:daf"
    ```

### Trumpet plot { #trumpet }

<p class="gl-meta" markdown>`plot_trumpet` · [Guide](TrumpetPlot.md#trumpet-plot)</p>

Effect size against allele frequency: rare variants need large effects to be found.

![Trumpet plot](images/viz/trumpet.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Effect size (on the minor allele) of the significant variants against MAF; power curves for the design (here a binary trait: cases, controls, prevalence) at 20, 50 and 80% power.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:trumpet"
    ```

## Power, correlation and summaries

### Power curves { #power }

<p class="gl-meta" markdown>`plot_power` · [Guide](TrumpetPlot.md#power-curves)</p>

The effect size needed to reach a given power, by allele frequency.

![Power curves](images/viz/power.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Power from the non-central χ² at the significance level; one curve per power or prevalence value.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:power"
    ```

### Power against sample size { #power_x }

<p class="gl-meta" markdown>`plot_power_x` · [Guide](TrumpetPlot.md#power-curves)</p>

Power against sample size (or MAF, effect, prevalence) for study planning.

![Power against sample size](images/viz/power_x.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* One curve per value of a second quantity (here MAF).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:power_x"
    ```

### Genetic correlation { #rg }

<p class="gl-meta" markdown>`plot_rg` · [Guide](GeneticCorrelation.md)</p>

Genetic correlations between traits (LDSC rg).

![Genetic correlation](images/viz/rg.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Cells coloured by rg on a diverging scale; a cell is full size when significant after correction and shrinks with -log10(P) otherwise; stars mark significance levels.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/tables.py:rg"
    ```

### Genetic correlation { #rg_values }

<p class="gl-meta" markdown>`plot_rg` · `show_rg="upper"` · [Guide](GeneticCorrelation.md)</p>

The same matrix with the numbers written in.

![Genetic correlation](images/viz/rg_values.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* rg written in the upper triangle; colour and size as before.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/tables.py:rg_values"
    ```

### GWAS Catalog associations { #associations }

<p class="gl-meta" markdown>`plot_associations` · *illustrative data*</p>

Known associations of the lead variants in the GWAS Catalog, across traits.

![GWAS Catalog associations](images/viz/associations.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Variants by traits; a cell is coloured by the reported effect size and shows its value; empty where the Catalog has none.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:associations"
    ```

### Sankey plot { #sankey }

<p class="gl-meta" markdown>`plot_sankey` · [Guide](SankeyPlot.md)</p>

How variants move between categories, e.g. MAF bins and P-value bins.

![Sankey plot](images/viz/sankey.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Each column is a categorical stage; band width is the number of variants going from one category to the next.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/tables.py:sankey"
    ```

### Three stages { #sankey_three }

<p class="gl-meta" markdown>`plot_sankey` · `color_by="source"` · [Guide](SankeyPlot.md)</p>

Three stages, coloured by where variants started.

![Three stages](images/viz/sankey_three.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* color_by='source' keeps each band in the colour of its first-stage category.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/tables.py:sankey3"
    ```

## Tracks and composite figures

### Gene track { #track }

<p class="gl-meta" markdown>`plot_track` · [Guide](PanelSystem.md#gene-track)</p>

Genes (or any BED, bigBed, bigWig file) in a region.

![Gene track](images/viz/track.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Genes as lines with exons as boxes, names with strand arrows; rows stacked so names do not overlap.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/panels.py:track"
    ```

### Chromatin loops { #arc }

<p class="gl-meta" markdown>`plot_arc` · *illustrative data*</p>

Chromatin contacts (loops, Hi-C, promoter capture) between two loci.

![Chromatin loops](images/viz/arc.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* One arc per BEDPE contact joining its two ends, coloured by score with a colour bar; a line at the highlighted position.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:arc"
    ```

### Panels from a layout { #panels }

<p class="gl-meta" markdown>`plot_panels` · [Guide](PanelSystem.md#panels-from-a-layout)</p>

Any combination of tracks from a YAML layout.

![Panels from a layout](images/viz/panels.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Each panel lists its layers (here genes and an LD triangle) over the same region; a dashed line at the variants on every panel.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/panels.py:panels"
    ```

### Two signals { #complex_finemap }

<p class="gl-meta" markdown>`plot_panels` · `regional + pip + genes` · [Guide](ComplexFigures.md#two-signals-fine-mapped) · *illustrative data*</p>

A locus with two signals, fine-mapped: association, PIPs and genes.

![Two signals](images/viz/complex_finemap.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Panel kinds regional, pip and genes; each credible set takes the colour and marker of the lead nearest its top variant, and each gene the colour of the lead it holds.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:finemap"
    ```

### Regulatory context { #complex_chromatin }

<p class="gl-meta" markdown>`plot_panels` · `signal_track, chromatin, arcs` · [Guide](ComplexFigures.md#regulatory-context) · *illustrative data*</p>

The regulatory context of a variant.

![Regulatory context](images/viz/complex_chromatin.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Genes, an ATAC-like signal (signal_track), chromatin states per sample (chromatin) and loops coloured by score (arcs), with a line at the variant.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:chromatin"
    ```

### Predicted variant effect { #complex_alphagenome }

<p class="gl-meta" markdown>`plot_panels` · `alphagenome` · [Guide](ComplexFigures.md#predicted-variant-effect-alphagenome) · *illustrative data*</p>

Predicted effect of a variant from AlphaGenome-style tracks.

![Predicted variant effect](images/viz/complex_alphagenome.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* REF and ALT RNA-seq on one axis, ALT − REF beneath, a DNase track, and a contact map with its colour bar (panel kind alphagenome).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:alphagenome"
    ```

## Styles

### academic (default) { #style_academic }

<p class="gl-meta" markdown>`plot_mqq` · `single column` · [Guide](Styles.md#academic-default)</p>

The default theme: journal figures without editing.

![academic (default)](images/viz/style_academic.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* 89 / 120 / 183 mm widths, 7 pt Arial, GWASLab v4 colours, editable text in PDF and SVG.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:academic"
    ```

### presentation { #style_presentation }

<p class="gl-meta" markdown>`plot_mqq` · `style="presentation"` · [Guide](Styles.md#presentation)</p>

Larger fonts and markers for slides and posters.

![presentation](images/viz/style_presentation.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Same colours and layout as academic; every size scaled up, double width.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:presentation"
    ```

### classic { #style_classic }

<p class="gl-meta" markdown>`plot_mqq` · `style="classic"` · [Guide](Styles.md#classic)</p>

The GWASLab v4 look.

![classic](images/viz/style_classic.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Larger significant points, italic labels at 40°, light grey label arrows.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:classic"
    ```

### classic { #style_classic_region }

<p class="gl-meta" markdown>`plot_region` · `style="classic"` · [Guide](Styles.md#classic)</p>

The v4 look for a regional plot.

![classic](images/viz/style_classic_region.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Navy-to-red r² bins, colour bar inside the panel, dashed red lead line, gene names above the genes.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:classic"
    ```

### Overrides { #style_overrides }

<p class="gl-meta" markdown>`plot_manhattan` · `style_overrides` · [Guide](Styles.md#overriding-single-keys)</p>

Single style keys changed without a new theme.

![Overrides](images/viz/style_overrides.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* style_overrides sets dotted keys (colours, sizes, thresholds) on top of the theme.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:overrides"
    ```

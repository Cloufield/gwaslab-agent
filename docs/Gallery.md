# Gallery

<!-- Written by examples/7_visualization/gallery.py from gallery.yaml; do not edit. -->

Every kind of figure GWASLab draws, with the `gwaslab` theme unless the entry
says otherwise. Pick a thumbnail below to jump to its figure. Each entry says what the
figure shows and how it is drawn; open **Code** for the call that drew it, and follow
**Guide** for the page that explains it. All figures are rendered by
`python examples/7_visualization/render_all.py` or the linked phenotype example scripts.

Data: BBJ type 2 diabetes (repository sample, GRCh37), BBJ BMI and height (GWAS Catalog
GCST90018727, GCST90018739), 1000 Genomes EAS genotypes for LD. Figures marked
*illustrative* use made-up fine-mapping, regulatory, eQTL or Catalog values.

[Study citations](PaperReference.md#sample-studies) ·
[Reference data citations](PaperReference.md#reference-data-and-regions) ·
[Data terms](LICENSE.md#data-and-reference-terms)

## Full examples

Each example combines compatible options in one figure. The guides show how to prepare the inputs.

| Category | Plot |
| --- | --- |
| Genome-wide | [Manhattan and stratified QQ](#mqq_full) · [Manhattan with labels and highlights](#manhattan_full) · [MAF-stratified QQ](#qq_stratified) · [SNP density (Brisbane)](#snp_density) · [Phenogram by ancestry and subtype](#phenogram_ancestry_subtype) · [Genome-wide cis and trans associations](#gwheatmap_full) |
| Regions | [Two LD leads at PAX4](#region_full) · [LD block](#ld_block) · [Fine-mapping PIPs](#pipcs) |
| Several studies | [Miami with study-specific highlights](#miami_full) · [Per-study options](#complex_stacked_genome) · [Multiple-study effects with EAF and R²](#effect_multi_full) · [Shared lead loci](#lead_overlap) |
| Effects and comparisons | [Single-study effects with EAF and R²](#effect_full) · [Forest plot](#forest) · [Any two columns](#scatter) · [Effect comparison with heterogeneity](#compare_effect_full) · [Allele-frequency comparison with outliers](#compare_af_full) · [Allele frequencies against a reference](#daf_full) · [Trumpet with power, frequency and significance](#trumpet_full) |
| Power, correlation and summaries | [Power curves](#power) · [Power by sample size with reference lines](#power_x_full) · [Genetic correlation](#rg_values) · [GWAS Catalog associations](#associations) · [Weighted three-stage Sankey](#sankey_full) |
| Tracks and composite figures | [Gene track with PAX4 highlighted](#track_full) · [Filtered BEDPE contacts with scores](#arc_full) · [Two signals](#complex_finemap) |
| Polygenic score evaluation | [Score distribution by case status](#prs_distribution) · [In-sample ROC curves](#prs_roc) · [Odds ratios by score quintile](#prs_quantiles) · [Adjusted score effects](#prs_comparison) |
| Individual-level phenotypes | [Genetic PCs in the cohort and GWAS sample](#ancestry) · [Principal components of blood pressure](#blood_pressure_pcs) · [Age distributions by population](#age) |

<div class="gl-overview" markdown>

<div class="gl-thumbs" markdown>

**Genome-wide**

[![Manhattan + QQ](images/viz/mqq.png){ loading=lazy }<span>Manhattan + QQ</span>](#mqq)
[![Manhattan and stratified QQ](images/viz/mqq_full.png){ loading=lazy }<span>Manhattan and stratified QQ</span>](#mqq_full)
[![Manhattan plot](images/viz/manhattan.png){ loading=lazy }<span>Manhattan plot</span>](#manhattan)
[![Manhattan with labels and highlights](images/viz/manhattan_full.png){ loading=lazy }<span>Manhattan with labels and highlights</span>](#manhattan_full)
[![Gene labels](images/viz/manhattan_anno.png){ loading=lazy }<span>Gene labels</span>](#manhattan_anno)
[![Highlighted loci](images/viz/manhattan_highlight.png){ loading=lazy }<span>Highlighted loci</span>](#manhattan_highlight)
[![QQ plot](images/viz/qq.png){ loading=lazy }<span>QQ plot</span>](#qq)
[![MAF-stratified QQ](images/viz/qq_stratified.png){ loading=lazy }<span>MAF-stratified QQ</span>](#qq_stratified)
[![SNP density (Brisbane)](images/viz/snp_density.png){ loading=lazy }<span>SNP density (Brisbane)</span>](#snp_density)
[![Phenogram](images/viz/phenogram.png){ loading=lazy }<span>Phenogram</span>](#phenogram)
[![Phenogram with labels](images/viz/phenogram_anno.png){ loading=lazy }<span>Phenogram with labels</span>](#phenogram_anno)
[![Phenogram with groups](images/viz/phenogram_group.png){ loading=lazy }<span>Phenogram with groups</span>](#phenogram_group)
[![Phenogram](images/viz/phenogram_shape_color.png){ loading=lazy }<span>Phenogram</span>](#phenogram_shape_color)
[![Phenogram by ancestry and subtype](images/viz/phenogram_ancestry_subtype.png){ loading=lazy }<span>Phenogram by ancestry and subtype</span>](#phenogram_ancestry_subtype)
[![Variants against target genes](images/viz/gwheatmap.png){ loading=lazy }<span>Variants against target genes</span>](#gwheatmap)
[![Genome-wide cis and trans associations](images/viz/gwheatmap_full.png){ loading=lazy }<span>Genome-wide cis and trans associations</span>](#gwheatmap_full)

</div>

<div class="gl-thumbs" markdown>

**Regions**

[![Regional plot with LD](images/viz/region_ld.png){ loading=lazy }<span>Regional plot with LD</span>](#region_ld)
[![Regional plot](images/viz/region.png){ loading=lazy }<span>Regional plot</span>](#region)
[![Fixed lead](images/viz/region_lead.png){ loading=lazy }<span>Fixed lead</span>](#region_lead)
[![Two leads](images/viz/complex_publication.png){ loading=lazy }<span>Two leads</span>](#complex_publication)
[![Two LD leads at PAX4](images/viz/region_full.png){ loading=lazy }<span>Two LD leads at PAX4</span>](#region_full)
[![LD block](images/viz/ld_block.png){ loading=lazy }<span>LD block</span>](#ld_block)
[![LD links to the lead](images/viz/ld_links.png){ loading=lazy }<span>LD links to the lead</span>](#ld_links)
[![Fine-mapping PIPs](images/viz/pipcs.png){ loading=lazy }<span>Fine-mapping PIPs</span>](#pipcs)

</div>

<div class="gl-thumbs" markdown>

**Several studies**

[![Miami plot](images/viz/miami.png){ loading=lazy }<span>Miami plot</span>](#miami)
[![Miami plot with labels](images/viz/miami_anno.png){ loading=lazy }<span>Miami plot with labels</span>](#miami_anno)
[![Miami with study-specific highlights](images/viz/miami_full.png){ loading=lazy }<span>Miami with study-specific highlights</span>](#miami_full)
[![Stacked Manhattan](images/viz/stacked_genome.png){ loading=lazy }<span>Stacked Manhattan</span>](#stacked_genome)
[![Three BioBank Japan traits](images/viz/bbj_three_traits_stacked.png){ loading=lazy }<span>Three BioBank Japan traits</span>](#bbj_three_traits_stacked)
[![Stacked Manhattan + QQ](images/viz/stacked_genome_qq.png){ loading=lazy }<span>Stacked Manhattan + QQ</span>](#stacked_genome_qq)
[![Per-study options](images/viz/complex_stacked_genome.png){ loading=lazy }<span>Per-study options</span>](#complex_stacked_genome)
[![Stacked regional](images/viz/stacked_region.png){ loading=lazy }<span>Stacked regional</span>](#stacked_region)
[![Stacked regional with two LD references](images/viz/stacked_region_two_refs.png){ loading=lazy }<span>Stacked regional with two LD references</span>](#stacked_region_two_refs)
[![Stacked regional with PIPs](images/viz/complex_stacked_region.png){ loading=lazy }<span>Stacked regional with PIPs</span>](#complex_stacked_region)
[![Effect sizes per study](images/viz/effect_multi.png){ loading=lazy }<span>Effect sizes per study</span>](#effect_multi)
[![Multiple-study effects with EAF and R²](images/viz/effect_multi_full.png){ loading=lazy }<span>Multiple-study effects with EAF and R²</span>](#effect_multi_full)
[![Shared lead loci](images/viz/lead_overlap.png){ loading=lazy }<span>Shared lead loci</span>](#lead_overlap)

</div>

<div class="gl-thumbs" markdown>

**Effects and comparisons**

[![Effect sizes](images/viz/effect.png){ loading=lazy }<span>Effect sizes</span>](#effect)
[![Single-study effects with EAF and R²](images/viz/effect_full.png){ loading=lazy }<span>Single-study effects with EAF and R²</span>](#effect_full)
[![Forest plot](images/viz/forest.png){ loading=lazy }<span>Forest plot</span>](#forest)
[![Effect size comparison](images/viz/compare_effect.png){ loading=lazy }<span>Effect size comparison</span>](#compare_effect)
[![With heterogeneity test](images/viz/compare_effect_het.png){ loading=lazy }<span>With heterogeneity test</span>](#compare_effect_het)
[![Any two columns](images/viz/scatter.png){ loading=lazy }<span>Any two columns</span>](#scatter)
[![Effect comparison with heterogeneity](images/viz/compare_effect_full.png){ loading=lazy }<span>Effect comparison with heterogeneity</span>](#compare_effect_full)
[![Allele frequency comparison](images/viz/compare_af.png){ loading=lazy }<span>Allele frequency comparison</span>](#compare_af)
[![Allele-frequency comparison with outliers](images/viz/compare_af_full.png){ loading=lazy }<span>Allele-frequency comparison with outliers</span>](#compare_af_full)
[![Allele frequency against a reference](images/viz/daf.png){ loading=lazy }<span>Allele frequency against a reference</span>](#daf)
[![Allele frequencies against a reference](images/viz/daf_full.png){ loading=lazy }<span>Allele frequencies against a reference</span>](#daf_full)
[![Trumpet plot](images/viz/trumpet.png){ loading=lazy }<span>Trumpet plot</span>](#trumpet)
[![Trumpet with power, frequency and significance](images/viz/trumpet_full.png){ loading=lazy }<span>Trumpet with power, frequency and significance</span>](#trumpet_full)

</div>

<div class="gl-thumbs" markdown>

**Power, correlation and summaries**

[![Power curves](images/viz/power.png){ loading=lazy }<span>Power curves</span>](#power)
[![Power against sample size](images/viz/power_x.png){ loading=lazy }<span>Power against sample size</span>](#power_x)
[![Power by sample size with reference lines](images/viz/power_x_full.png){ loading=lazy }<span>Power by sample size with reference lines</span>](#power_x_full)
[![Genetic correlation](images/viz/rg.png){ loading=lazy }<span>Genetic correlation</span>](#rg)
[![Genetic correlation](images/viz/rg_values.png){ loading=lazy }<span>Genetic correlation</span>](#rg_values)
[![GWAS Catalog associations](images/viz/associations.png){ loading=lazy }<span>GWAS Catalog associations</span>](#associations)
[![Sankey plot](images/viz/sankey.png){ loading=lazy }<span>Sankey plot</span>](#sankey)
[![Three stages](images/viz/sankey_three.png){ loading=lazy }<span>Three stages</span>](#sankey_three)
[![Weighted three-stage Sankey](images/viz/sankey_full.png){ loading=lazy }<span>Weighted three-stage Sankey</span>](#sankey_full)

</div>

<div class="gl-thumbs" markdown>

**Tracks and composite figures**

[![Gene track](images/viz/track.png){ loading=lazy }<span>Gene track</span>](#track)
[![Gene track with PAX4 highlighted](images/viz/track_full.png){ loading=lazy }<span>Gene track with PAX4 highlighted</span>](#track_full)
[![Chromatin loops](images/viz/arc.png){ loading=lazy }<span>Chromatin loops</span>](#arc)
[![Filtered BEDPE contacts with scores](images/viz/arc_full.png){ loading=lazy }<span>Filtered BEDPE contacts with scores</span>](#arc_full)
[![Panels from a layout](images/viz/panels.png){ loading=lazy }<span>Panels from a layout</span>](#panels)
[![Two signals](images/viz/complex_finemap.png){ loading=lazy }<span>Two signals</span>](#complex_finemap)
[![Regulatory context](images/viz/complex_chromatin.png){ loading=lazy }<span>Regulatory context</span>](#complex_chromatin)
[![Predicted variant effect](images/viz/complex_alphagenome.png){ loading=lazy }<span>Predicted variant effect</span>](#complex_alphagenome)

</div>

<div class="gl-thumbs" markdown>

**Styles**

[![gwaslab (default)](images/viz/style_gwaslab.png){ loading=lazy }<span>gwaslab (default)</span>](#style_gwaslab)

</div>

<div class="gl-thumbs" markdown>

**Polygenic score evaluation**

[![Score distribution by case status](images/viz/prs_distribution.png){ loading=lazy }<span>Score distribution by case status</span>](#prs_distribution)
[![In-sample ROC curves](images/viz/prs_roc.png){ loading=lazy }<span>In-sample ROC curves</span>](#prs_roc)
[![Odds ratios by score quintile](images/viz/prs_quantiles.png){ loading=lazy }<span>Odds ratios by score quintile</span>](#prs_quantiles)
[![Adjusted score effects](images/viz/prs_comparison.png){ loading=lazy }<span>Adjusted score effects</span>](#prs_comparison)

</div>

<div class="gl-thumbs" markdown>

**Individual-level phenotypes**

[![Center MRI measurements within scan batches](phenotype/example/mri_batch_centering.png){ loading=lazy }<span>Center MRI measurements within scan batches</span>](#mri_batch_centering)
[![Genetic PCs in the cohort and GWAS sample](phenotype/example/ancestry.png){ loading=lazy }<span>Genetic PCs in the cohort and GWAS sample</span>](#ancestry)
[![Principal components of blood pressure](phenotype/example/blood_pressure_pcs.png){ loading=lazy }<span>Principal components of blood pressure</span>](#blood_pressure_pcs)
[![Age distributions by population](phenotype/example/age.png){ loading=lazy }<span>Age distributions by population</span>](#age)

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

### Manhattan and stratified QQ { #mqq_full }

<p class="gl-meta" markdown>`plot_mqq` · [Guide](Visualization.md#full-manhattan-and-mqq-examples)</p>

Genome-wide association and a frequency-stratified QQ plot for the same BBJ study.

![Manhattan and stratified QQ](images/viz/mqq_full.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* The Manhattan panel uses the same thresholds and highlights as the full Manhattan example. The QQ panel compares P values by MAF bin.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:genome_highlights"
    --8<-- "examples/7_visualization/manhattan_qq.py:mqq_full"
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

### Manhattan with labels and highlights { #manhattan_full }

<p class="gl-meta" markdown>`plot_manhattan` · [Guide](Visualization.md#full-manhattan-and-mqq-examples)</p>

Two type 2 diabetes loci highlighted on the genome-wide Manhattan plot.

![Manhattan with labels and highlights](images/viz/manhattan_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* The PAX4 and TCF7L2 labels use aliases. Dashed and dotted lines mark genome-wide and suggestive significance.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/manhattan_qq.py:genome_highlights"
    --8<-- "examples/7_visualization/manhattan_qq.py:manhattan_full"
    ```

### Gene labels { #manhattan_anno }

<p class="gl-meta" markdown>`plot_manhattan` · `anno="GENENAME"` · [Guide](Visualization.md#label-the-lead-variants)</p>

The lead variants named by their nearest gene.

![Gene labels](images/viz/manhattan_anno.png){ .gl-fig .gl-wide loading=lazy }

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

### Phenogram by ancestry and subtype { #phenogram_ancestry_subtype }

<p class="gl-meta" markdown>`plot_phenogram` · [Guide](PhenogramPlot.md#ancestry-and-subtype) · *illustrative data*</p>

Loci reported in several ancestries and subtypes on one ideogram grid.

![Phenogram by ancestry and subtype](images/viz/phenogram_ancestry_subtype.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Colour encodes ancestry, shape encodes subtype and a shared locus has one label and one marker per distinct pair.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/genome_layouts.py:phenogram_ancestry_subtype"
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

### Genome-wide cis and trans associations { #gwheatmap_full }

<p class="gl-meta" markdown>`plot_gwheatmap` · [Guide](Visualization.md#genome-wide-cis-and-trans-associations) · *illustrative data*</p>

Example variants and their target genes shown on shared chromosome scales.

![Genome-wide cis and trans associations](images/viz/gwheatmap_full.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* The target table supplies gene positions. Colour maps to cis/trans and marker size to significance.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:gwheatmap_full"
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

<p class="gl-meta" markdown>`plot_region` · `lead=[a, b], larger fonts` · [Guide](ComplexFigures.md#a-figure-for-a-slide)</p>

Two independent signals in one regional plot, styled for a slide.

![Two leads](images/viz/complex_publication.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Each variant takes the colour and marker of the lead it is in highest LD with, lighter for lower r²; the key has one framed bar per lead; a gene holding a lead takes that lead's colour.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/complex.py:publication"
    ```

### Two LD leads at PAX4 { #region_full }

<p class="gl-meta" markdown>`plot_region` · [Guide](guides/plot/regional-plot.md#two-ld-leads-genes-and-recombination)</p>

Two association signals with separate LD keys, gene models and a recombination track.

![Two LD leads at PAX4](images/viz/region_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Red circles and blue triangles group variants by the reference with the higher r². Grey X markers indicate missing LD with both references.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/region.py:region_full"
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

LD links from the PAX4 lead marker to other markers in the regional plot, switched on with the `ld.links` style key.

![LD links to the lead](images/viz/ld_links.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* A line joins the marker centres at their genomic positions and −log₁₀(P) values for each variant with r² ≥ 0.2 to the lead. Lines sit behind the markers and use the r² colour bins and opacity.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:ld_links"
    ```

### Fine-mapping PIPs { #pipcs }

<p class="gl-meta" markdown>`plot_pipcs` · [Guide](PanelSystem.md#posterior-inclusion-probabilities-and-credible-sets) · *illustrative data*</p>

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

![Miami plot with labels](images/viz/miami_anno.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Lead variants of each study labelled with their nearest gene.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:miami_anno"
    ```

### Miami with study-specific highlights { #miami_full }

<p class="gl-meta" markdown>`plot_miami` · [Guide](MiamiPlot.md#miami-with-study-specific-highlights)</p>

BBJ BMI and height with the MC4R window highlighted in each study.

![Miami with study-specific highlights](images/viz/miami_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Each panel uses its own lead. Genome-wide and suggestive thresholds share the same scale, with one row of chromosome labels between the panels.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:miami_full"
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

### Three BioBank Japan traits { #bbj_three_traits_stacked }

<p class="gl-meta" markdown>`plot_stacked` · [Guide](MiamiPlot.md#three-bbj-studies)</p>

Compare genome-wide signals for type 2 diabetes, BMI and height.

![Three BioBank Japan traits](images/viz/bbj_three_traits_stacked.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Each study contributes a Manhattan panel of GRCh37 HapMap3 variants. Chromosomes share the same positions in all three panels.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/three_studies.py:stacked_three"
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

<p class="gl-meta" markdown>`plot_stacked` · `ld_vcf` · [Guide](MiamiPlot.md#stacked-regional-plots)</p>

BioBank Japan BMI and height at MC4R, with one shared gene track.

![Stacked regional](images/viz/stacked_region.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Both panels colour variants by r² with rs17782313 in the same 1000 Genomes East Asian reference panel.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:mc4r_vcf"
    --8<-- "examples/7_visualization/two_studies.py:stacked"
    ```

### Stacked regional with two LD references { #stacked_region_two_refs }

<p class="gl-meta" markdown>`plot_stacked` · [Guide](MiamiPlot.md#two-ld-reference-variants)</p>

Compare LD with rs17782313 and rs1457487 in BBJ BMI and height at MC4R.

![Stacked regional with two LD references](images/viz/stacked_region_two_refs.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Each variant takes the colour of the reference with the higher r². Both panels use the same two references and the same 1000 Genomes EAS genotypes.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:mc4r_vcf"
    --8<-- "examples/7_visualization/two_studies.py:stacked_two_refs"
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

### Multiple-study effects with EAF and R² { #effect_multi_full }

<p class="gl-meta" markdown>`plot_effect_multi` · [Guide](EffectSize.md#full-multiple-study-example)</p>

Six BBJ BMI lead variants with effects in both BMI and height.

![Multiple-study effects with EAF and R²](images/viz/effect_multi_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Study colours separate effect estimates and 95% confidence intervals. EAF and per-variant R² are drawn in side panels.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:effect_multi_full"
    ```

### Shared lead loci { #lead_overlap }

<p class="gl-meta" markdown>`plot_lead_overlap` · [Guide](MiamiPlot.md#shared-lead-loci)</p>

Which studies share genome-wide significant loci (an UpSet plot).

![Shared lead loci](images/viz/lead_overlap.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Leads of all studies within window_kb on one chromosome are one locus; bars count the loci of each combination of studies, dots mark the studies in it.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:lead_overlap"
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

### Single-study effects with EAF and R² { #effect_full }

<p class="gl-meta" markdown>`plot_effect` · [Guide](EffectSize.md#full-single-study-example)</p>

Selected lead variants from the BBJ type 2 diabetes GWAS.

![Single-study effects with EAF and R²](images/viz/effect_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Use rsID row labels, effects with 95% confidence intervals, EAF and liability-scale per-variant R².

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:effect_full"
    ```

### Forest plot { #forest }

<p class="gl-meta" markdown>`plot_forest` · [Guide](ForestPlot.md) · *illustrative data*</p>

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

![Effect size comparison](images/viz/compare_effect.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Lead variants of both studies, aligned to study 1's effect allele; BETA of one against the other with SE bars, a fitted regression line and the y = x line.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_effect"
    ```

### With heterogeneity test { #compare_effect_het }

<p class="gl-meta" markdown>`plot_compare_effect` · `het_test="fdr"` · [Guide](EffectSize.md#compare-two-studies)</p>

Which leads differ between the studies.

![With heterogeneity test](images/viz/compare_effect_het.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Cochran's Q per variant, FDR-corrected; variants with a significant difference are marked.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_effect_het"
    ```

### Any two columns { #scatter }

<p class="gl-meta" markdown>`plot_scatter` · [Guide](EffectSize.md#any-two-columns)</p>

A scatter of two numeric columns of any table, with optional error bars, fit and y = x line.

![Any two columns](images/viz/scatter.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Least-squares fit of y on x with its equation, r and P; error bars are 1.96 × SE.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:scatter"
    ```

### Effect comparison with heterogeneity { #compare_effect_full }

<p class="gl-meta" markdown>`plot_compare_effect` · [Guide](EffectSize.md#full-effect-comparison)</p>

Compare BMI and height effects after winner’s curse correction.

![Effect comparison with heterogeneity](images/viz/compare_effect_full.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* FDR controls the Cochran’s Q tests. The largest effect differences among heterogeneous variants get labels.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_effect_full"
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

### Allele-frequency comparison with outliers { #compare_af_full }

<p class="gl-meta" markdown>`plot_compare_af` · [Guide](AlleleFrequency.md#two-studies-with-frequency-outliers) · *illustrative data*</p>

Two illustrative studies with known differences at two variants.

![Allele-frequency comparison with outliers](images/viz/compare_af_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* A 0.16 threshold marks outliers in the scatter. The histogram compares the two EAF distributions.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/two_studies.py:compare_af_full"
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

### Allele frequencies against a reference { #daf_full }

<p class="gl-meta" markdown>`plot_daf` · [Guide](AlleleFrequency.md#bbj-against-1000-genomes-eas)</p>

BBJ and 1000 Genomes EAS allele frequencies in the same chromosome 7 region.

![Allele frequencies against a reference](images/viz/daf_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Reference frequencies are oriented to the study effect allele before marking differences greater than 0.08.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:daf_input"
    --8<-- "examples/7_visualization/gallery_only.py:daf_full"
    ```

### Trumpet plot { #trumpet }

<p class="gl-meta" markdown>`plot_trumpet` · [Guide](TrumpetPlot.md#trumpet-plot)</p>

Effect size against allele frequency: rare variants need large effects to be found.

![Trumpet plot](images/viz/trumpet.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Effect size (on the minor allele) of the significant variants against MAF; power curves for the design (here a binary trait: cases, controls, prevalence) at 20, 50 and 80% power.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:trumpet"
    ```

### Trumpet with power, frequency and significance { #trumpet_full }

<p class="gl-meta" markdown>`plot_trumpet` · [Guide](TrumpetPlot.md#full-trumpet-example)</p>

T2D lead variants and expected power at the BBJ case and control counts.

![Trumpet with power, frequency and significance](images/viz/trumpet_full.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Colour shows frequency category, size shows significance and the highlighted PAX4 locus is labelled.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:trumpet_full"
    ```

## Power, correlation and summaries

### Power curves { #power }

<p class="gl-meta" markdown>`plot_power` · [Guide](TrumpetPlot.md#power-curves)</p>

The effect size needed to reach a given power, by allele frequency.

![Power curves](images/viz/power.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Power from the non-central χ² at the significance level; one curve per power or prevalence value.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:power"
    ```

### Power against sample size { #power_x }

<p class="gl-meta" markdown>`plot_power_x` · [Guide](TrumpetPlot.md#power-curves)</p>

Power against sample size (or MAF, effect, prevalence) for study planning.

![Power against sample size](images/viz/power_x.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* One curve per value of a second quantity (here MAF).

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:power_x"
    ```

### Power by sample size with reference lines { #power_x_full }

<p class="gl-meta" markdown>`plot_power_x` · [Guide](TrumpetPlot.md#full-sample-size-example)</p>

Power as sample size increases for variants at three allele frequencies.

![Power by sample size with reference lines](images/viz/power_x_full.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Each curve fixes the effect and varies sample size. The horizontal guides mark 50% and 80% power.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/effects.py:power_x_full"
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

<p class="gl-meta" markdown>`plot_associations` · [Guide](GWASCatalogAPI.md#plot-associations-by-trait) · *illustrative data*</p>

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

### Weighted three-stage Sankey { #sankey_full }

<p class="gl-meta" markdown>`plot_sankey` · [Guide](SankeyPlot.md#weighted-three-stage-example) · *illustrative data*</p>

Illustrative variants flowing through frequency, effect and significance categories.

![Weighted three-stage Sankey](images/viz/sankey_full.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* The weight records how many variants each row represents. Colours follow each source node.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/tables.py:sankey_full"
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

### Gene track with PAX4 highlighted { #track_full }

<p class="gl-meta" markdown>`plot_track` · [Guide](PanelSystem.md#gene-track-with-feature-names-and-highlight)</p>

Ensembl gene models in the PAX4 window.

![Gene track with PAX4 highlighted](images/viz/track_full.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* The track uses gene names from the GTF and highlights the T2D lead position.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/panels.py:track_full"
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

### Filtered BEDPE contacts with scores { #arc_full }

<p class="gl-meta" markdown>`plot_arc` · [Guide](PanelSystem.md#scored-and-filtered-arcs) · *illustrative data*</p>

Illustrative scored contacts around PAX4.

![Filtered BEDPE contacts with scores](images/viz/arc_full.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* BEDPE scores determine which arcs are shown and their colours. A vertical line marks the lead position.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/gallery_only.py:arc_input"
    --8<-- "examples/7_visualization/gallery_only.py:arc_full"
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

### gwaslab (default) { #style_gwaslab }

<p class="gl-meta" markdown>`plot_mqq` · `single column` · [Guide](Styles.md#the-gwaslab-theme)</p>

The one theme: GWASLab v4 colours on journal sizes, ready for a paper without editing.

![gwaslab (default)](images/viz/style_gwaslab.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* 89 / 120 / 183 mm widths, 7 pt Arial, editable text in PDF and SVG; every plot draws from the same 18 GWASLab v4 colours.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/styles.py:gwaslab"
    ```

## Polygenic score evaluation

### Score distribution by case status { #prs_distribution }

<p class="gl-meta" markdown>`plot_prs_distribution` · [Guide](guides/analysis/prs.md#figures-from-a-simulated-cohort) · *illustrative data*</p>

Score counts in cases and controls.

![Score distribution by case status](images/viz/prs_distribution.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* The histograms use common bin boundaries.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/prs_evaluation.py:cohort"
    --8<-- "examples/7_visualization/prs_evaluation.py:distribution"
    ```

### In-sample ROC curves { #prs_roc }

<p class="gl-meta" markdown>`plot_prs_roc` · [Guide](guides/analysis/prs.md#figures-from-a-simulated-cohort) · *illustrative data*</p>

Discrimination from age alone and age with each score.

![In-sample ROC curves](images/viz/prs_roc.png){ .gl-fig .gl-tall loading=lazy }

*How it is drawn.* Each curve uses the probabilities from its fitted logistic model.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/prs_evaluation.py:cohort"
    --8<-- "examples/7_visualization/prs_evaluation.py:roc"
    ```

### Odds ratios by score quintile { #prs_quantiles }

<p class="gl-meta" markdown>`plot_prs_quantiles` · [Guide](guides/analysis/prs.md#figures-from-a-simulated-cohort) · *illustrative data*</p>

Adjusted odds in each quintile relative to the lowest quintile.

![Odds ratios by score quintile](images/viz/prs_quantiles.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Dots and intervals show estimates from one age-adjusted categorical model.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/prs_evaluation.py:cohort"
    --8<-- "examples/7_visualization/prs_evaluation.py:quantiles"
    ```

### Adjusted score effects { #prs_comparison }

<p class="gl-meta" markdown>`plot_prs_comparison` · [Guide](guides/analysis/prs.md#figures-from-a-simulated-cohort) · *illustrative data*</p>

Odds ratios per standard deviation for two scores.

![Adjusted score effects](images/viz/prs_comparison.png){ .gl-fig .gl-wide loading=lazy }

*How it is drawn.* Each estimate and its 95% interval use the same analysis sample.

??? example "Code"

    ```python
    --8<-- "examples/7_visualization/prs_evaluation.py:cohort"
    --8<-- "examples/7_visualization/prs_evaluation.py:comparison"
    ```

## Individual-level phenotypes

### Center MRI measurements within scan batches { #mri_batch_centering }

<p class="gl-meta" markdown>`boxplot` · [Guide](phenotype/index.md#center-mri-traits-within-scan-batches) · *illustrative data*</p>

Left and right hippocampal volumes before and after batch centering.

![Center MRI measurements within scan batches](phenotype/example/mri_batch_centering.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Each box uses the observed values for one region in one scan batch. The batch keeps its colour across panels.

??? example "Code"

    ```python
    --8<-- "docs/phenotype/example/preprocessing_figures.py:mri_boxes"
    ```

### Genetic PCs in the cohort and GWAS sample { #ancestry }

<p class="gl-meta" markdown>`plot_ancestry_pcs` · [Guide](phenotype/worked-example.md#export-and-visualize-the-gwas-sample)</p>

Genetic PCs in the cohort and GWAS sample in the longitudinal worked example.

![Genetic PCs in the cohort and GWAS sample](phenotype/example/ancestry.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* The panels use shared coordinates and the same colour for each population.

??? example "Code"

    ```python
    --8<-- "docs/phenotype/example/longitudinal/analyze.py:ancestry"
    ```

### Principal components of blood pressure { #blood_pressure_pcs }

<p class="gl-meta" markdown>`plot_phenotype_pcs` · [Guide](phenotype/worked-example.md#export-and-visualize-the-gwas-sample)</p>

Principal components of blood pressure in the longitudinal worked example.

![Principal components of blood pressure](phenotype/example/blood_pressure_pcs.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Points show scores from the two standardized blood pressure traits on their jointly observed sample.

??? example "Code"

    ```python
    --8<-- "docs/phenotype/example/longitudinal/analyze.py:pcs"
    ```

### Age distributions by population { #age }

<p class="gl-meta" markdown>`plot_covariates` · [Guide](phenotype/worked-example.md#export-and-visualize-the-gwas-sample)</p>

Age distributions by population in the longitudinal worked example.

![Age distributions by population](phenotype/example/age.png){ .gl-fig .gl-mid loading=lazy }

*How it is drawn.* Outline histograms use common age bins across populations.

??? example "Code"

    ```python
    --8<-- "docs/phenotype/example/longitudinal/analyze.py:age"
    ```

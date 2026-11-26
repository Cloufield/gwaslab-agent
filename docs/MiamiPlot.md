# Miami and stacked plots

Two or more studies on one genomic x axis are plotted from a `SumstatsMulti`:

| Op | Studies | Figure |
|---|---|---|
| `plot_miami` | 2 | mirrored Manhattan plots: study 1 up, study 2 down |
| `plot_stacked` | ≥ 2 | one panel per study: genome-wide Manhattan panels, or regional panels with `region=` |
| `plot_lead_overlap` | ≥ 2 | which studies share lead loci (an UpSet plot) |

The examples use BBJ BMI and height (Sakaue et al. 2021, GRCh37) from the GWAS Catalog.
Download them with `bash examples/0_sample_data/download_sample_data.sh`; `BMI` and
`HEIGHT` are the paths of the two files.
[Study citations](PaperReference.md#sample-studies) · [Data terms](LICENSE.md#data-and-reference-terms)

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

### Three BBJ studies

Read the panels from top to bottom for type 2 diabetes, BMI and height. Each row shows
one study’s association P values. Peaks at the same horizontal position fall in the same
genomic region. All three inputs use GRCh37 and are filtered to HapMap3 variants.

[![Three stacked Manhattan panels for type 2 diabetes, BMI and height](images/viz/bbj_three_traits_stacked.png)](images/viz/bbj_three_traits_stacked.png)

From the repository root, run `bash examples/0_sample_data/download_sample_data.sh` for
the BMI and height files. The diabetes sample is bundled with the checkout.
Run `python examples/7_visualization/three_studies.py` to reproduce the figure.
[Sample study citations](PaperReference.md#sample-studies)

```python
--8<-- "examples/7_visualization/three_studies.py:stacked_three"
```

## Shared lead loci

`plot_lead_overlap` finds the leads of every study (`sig_level`, `window_kb`, as
`get_lead`) and merges leads of different studies within `window_kb` on one chromosome
into one locus. The bars count the loci of each combination of studies; the dots below
mark the studies in it, and each study's total is in its label.

```python
--8<-- "examples/7_visualization/two_studies.py:lead_overlap"
```

![Lead loci shared by BMI and height](images/viz/lead_overlap.png)

## Stacked regional plots

### One LD reference variant

At the MC4R locus, the upper panel shows BMI and the lower panel shows height.
Point height gives the strength of association in that study. Point colour gives
LD (r²) with the same reference variant in both panels, **rs17782313**
(`18:57851097:T:C`, GRCh37). Both panels share the legend above the plot.
The legend gives the reference ID beside the r² scale. In each scatter plot, a red
triangle marks rs17782313 and a grey X marks a variant with no r² estimate (NA).

`REPO` is the path to the GWASLab checkout. The bundled `ld_vcf` contains
polymorphic biallelic variants from 504 East Asian participants in 1000 Genomes
Phase 3 across the plotted window. Use `ld_vcfs` for study-specific reference panels.
[Reference data and citations](PaperReference.md#reference-data-and-regions)

```python
--8<-- "examples/7_visualization/two_studies.py:mc4r_vcf"
--8<-- "examples/7_visualization/two_studies.py:stacked"
```

[![Stacked BMI and height plots at MC4R. Red triangles mark rs17782313 and grey X markers indicate missing LD.](images/viz/stacked_region.png)](images/viz/stacked_region.png)

### Two LD reference variants

Pass both variant IDs in `lead` to compare LD with **rs17782313** and **rs1457487**
in each study. The two markers have low LD with each other (r² ≈ 0.005 in the
same East Asian panel).

[![Stacked BMI and height plots at MC4R with two marked reference variants and an LD colour scale for each](images/viz/stacked_region_two_refs.png)](images/viz/stacked_region_two_refs.png)

Red circles mark variants with higher r² to rs17782313 (57,851,097). Blue triangles
mark those with higher r² to rs1457487 (57,961,874). Darker shades indicate stronger
LD within each group. A grey X marks a variant with no r² estimate for either reference.

```python
--8<-- "examples/7_visualization/two_studies.py:stacked_two_refs"
```

## Miami with study-specific highlights { #miami-with-study-specific-highlights }

Use `bmi`, `height` and `multi` from the loading example above. Pick the most significant
variant in the MC4R window separately in each study. Each panel labels and highlights its own
lead and uses the same genome-wide and suggestive significance thresholds.

```python
--8<-- "examples/7_visualization/two_studies.py:miami_full"

miami_full(bmi, height, multi)
```

![Miami with study-specific highlights](images/viz/miami_full.png)

The [full stacked example](ComplexFigures.md#genome-wide-per-study-options) adds gene
labels for BMI and a QQ panel for height. The [regional example with PIPs](ComplexFigures.md#two-studies-with-fine-mapping)
uses the same studies in the MC4R window.

[Gallery figure](Gallery.md#miami_full) · Rebuild with
`python examples/7_visualization/render_all.py two_studies` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-miami --in bmi.gsf --in height.gsf --out miami.png
gwaslab-agent viz plot-stacked --in bmi.gsf --in height.gsf --region 18:57600000-58100000 \
  --ld-vcf test/ref/1kg_eas_hg19.chr18_57600000_58100000.vcf.gz \
  --lead 18:57851097:T:C --out stacked.pdf
```

Parameters: [plot_miami](reference/viz.md#vizplot_miami),
[plot_stacked](reference/viz.md#vizplot_stacked).

!!! note "Changes from v4"
    `gl.plot_miami2(path1=..., path2=...)`, `SumstatsPair.plot_miami` and
    `gl.plot_stacked_mqq(objects=..., mode="r")` are `SumstatsMulti.plot_miami` and
    `SumstatsMulti.plot_stacked`; `mode="mqq"` is `qq=True` (per study through
    `per_study`). `titles`, per-panel `*_kwargs` and chromatin tracks were dropped; use
    [Panels](PanelSystem.md) for extra tracks.

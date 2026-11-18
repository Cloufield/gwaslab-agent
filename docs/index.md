---
hide:
  - navigation
  - toc
---

<div class="gl-hero" markdown>

# GWASLab

<p class="gl-hero__tagline">Load, check, harmonize, analyse and plot GWAS summary statistics,
from Python or the command line, with one set of ops.</p>

[Get started](get-started/install.md){ .md-button .md-button--primary }
[Tutorial](tutorial_v4.md){ .md-button }
[Use with agents](get-started/agents.md){ .md-button }

</div>

```bash
pip install -U gwaslab
gwaslab io load --path sumstats.tsv.gz --fmt auto --build 19 --out s.gsf
gwaslab qc basic-check --in s.gsf --remove --out s.gsf
gwaslab viz plot-mqq --in s.gsf --out mqq.png
```

## What do you want to do?

<div class="grid cards" markdown>

-   :material-file-import-outline:{ .lg } **Load and save**

    ---

    Read any common format by name (`plink2`, `regenie`, `ssf`, …) and write LDSC, METAL,
    VCF and more.

    [Formats and saving](Format.md)

-   :material-check-decagram-outline:{ .lg } **Quality control**

    ---

    Standardize IDs, chromosomes, positions and alleles; remove bad and duplicated variants.

    [Basic check](guides/qc/basic-check.md)

-   :material-swap-horizontal:{ .lg } **Harmonize**

    ---

    Align alleles to a reference genome, assign rsIDs, infer strand, lift over builds.

    [Harmonization](Harmonization.md)

-   :material-map-marker-radius-outline:{ .lg } **Find loci**

    ---

    Lead variants, novel loci against the GWAS Catalog, clumping and LD proxies.

    [Lead variants](guides/loci/lead-variants.md)

-   :material-function-variant:{ .lg } **Analyse**

    ---

    LDSC heritability and genetic correlation, meta-analysis, fine-mapping, MR.

    [LDSC](LDSCinGWASLab.md)

-   :material-chart-scatter-plot:{ .lg } **Plot**

    ---

    Manhattan, QQ, regional, Miami and forest plots in one journal-ready style.

    [Regional plot](guides/plot/regional-plot.md) · [Gallery](Gallery.md)

</div>

## Figures

<div class="grid cards" markdown>

-   ![Manhattan and QQ plot](images/viz/mqq.png)

    [Manhattan + QQ](Visualization.md)

-   ![Regional plot with LD](images/viz/region_ld.png)

    [Regional plot](guides/plot/regional-plot.md)

-   ![Miami plot](images/viz/miami.png)

    [Miami plot](MiamiPlot.md)

</div>

## Python or command line

Every op has the same name and parameters in both. The CLI prints one JSON result per
command, so it fits shell scripts, workflow managers and [agents](get-started/agents.md).

=== "Python"

    ```python
    import gwaslab as gl

    s = gl.load("sumstats.tsv.gz", fmt="auto", build="19")
    s.basic_check(remove=True)
    leads = s.get_lead()
    s.plot_mqq(out="mqq.png")
    ```

=== "CLI"

    ```bash
    gwaslab io load --path sumstats.tsv.gz --fmt auto --build 19 --out s.gsf
    gwaslab qc basic-check --in s.gsf --remove --out s.gsf
    gwaslab ops get-lead --in s.gsf --out leads.tsv
    gwaslab viz plot-mqq --in s.gsf --out mqq.png
    ```

## Project

- **Cite**: He, Y., Koido, M., Shimmori, Y., Kamatani, Y. (2023). GWASLab: a Python package
  for processing and visualizing GWAS summary statistics. *Jxiv* 2023-5.
  [doi:10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370). More in [Citing](PaperReference.md).
- **Changes**: [Update logs](UpdateLogs.md) · [Known issues](KnownIssues.md)
- **Contact**: [GitHub](https://github.com/Cloufield/gwaslab) ·
  [Blog (Chinese)](https://gwaslab.com/) · gwaslab@gmail.com
- **Sample data**: BBJ type 2 diabetes, [JENGER](http://jenger.riken.jp/) (Suzuki et al.
  2019, *Nat Genet* 51:379–386).
- **Thanks** to @sup3rgiu, @soumickmj, @gmauro, @jhchung, @sroener, @bwaxse, @joshchiou and
  @laleoarrow for code contributions, and @wangyiyisheng for feedback.

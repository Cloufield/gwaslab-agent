---
hide:
  - navigation
---

!!! info "Continuously developed, no stable release"

    GWASLab v5 changes in short, frequent cycles. There is no stable or long-term-support
    version: each release is the current state of the code, and operations, options and
    defaults can change from one release to the next. Changes that alter calculated
    results are listed in the [update log](UpdateLogs.md).

    **How GWASLab is built.** GWASLab v5 is an experiment in a new division of labour
    between a maintainer and AI coding agents. The agents handle the volume: they write the
    code and the tests, run the checks and find inconsistencies. The maintainer decides how
    correctness is judged: chooses the independent references, sets the tolerances, approves
    every change to a calculated result and makes the scientific trade-offs.

    **How quality is checked.** Not every line of GWASLab is reviewed by a person. Each
    calculation is judged by what it produces instead: tests run it on fixed inputs and
    compare the output with an independent result, either the original tool on the same data
    (LDSC, SMR, MR-MEGA, TwoSampleMR and others) or a value derived by hand, and a [method
    page](methods/index.md) states its formula and sources. Each step records its inputs,
    parameters and version, so you can see how a result was made.

    To reproduce an analysis, pin the exact version (`pip install gwaslab-agent==<version>`)
    or commit and keep it with your results. GWASLab records its version in study metadata
    and reports; `gwaslab-agent version` prints it. GWASLab 4.x stays available as
    [`pip install gwaslab`](https://cloufield.github.io/gwaslab/).

<div class="gl-home-intro" markdown>

# GWASLab v5

Published as `gwaslab-agent`: install with `pip install gwaslab-agent`, import with
`import gwaslab_agent as gl` and run `gwaslab-agent` on the command line. It is a separate
package from GWASLab 4.x ([details](get-started/install.md#coming-from-gwaslab-4x)).

Prepare individual phenotypes for GWAS, find loci in summary statistics and compare results across studies. Researchers and coding agents can run the same analyses and draw figures in Python or from the command line.

![Animated overview of GWASLab v5: let agents write the code while you think about the science; one plain-language request to a coding agent installs GWASLab and runs an 18-step type 2 diabetes study with replayable results; a mosaic of figures with the number of operations, plot types and formats; the maintainer and agent roles and the self-update loop](assets/gwaslab-agent-demo.gif){ width="760" loading=lazy }

[Run the quick start](#quick-start){ .md-button .md-button--primary }
[Set up an agent](get-started/agents.md){ .md-button }

[Install GWASLab](get-started/install.md#v5-development-checkout) · [Follow the tutorial](tutorial/index.md) · [Explore by task](#explore-by-task)

</div>

!!! note "A note from the maintainer"

    GWASLab v5 builds on v4 and was developed through vibe coding. I designed the architecture and planned the features. AI generated all the code for v5, using Claude, ChatGPT, Cursor and DeepSeek.

## GWASLab v5 architecture

Arrows point toward lower-level dependencies.

<ol class="gl-diagram-flow gl-home-architecture" aria-label="GWASLab v5 architecture layers" role="list">
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L5</span>
    <span>
      <strong class="gl-diagram-title">Entry points</strong>
      The Python entry point, command-line interface and operation catalog used by coding agents.
    </span>
  </li>
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L4</span>
    <span>
      <strong class="gl-diagram-title">Analysis objects and pipelines</strong>
      <code>Sumstats</code>, <code>SumstatsMulti</code> and <code>Phenotype</code> expose operations. The pipeline runner executes workflows defined in YAML.
    </span>
  </li>
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L3</span>
    <span>
      <strong class="gl-diagram-title">Analysis and visualization</strong>
      Implements statistical methods such as fine-mapping and meta-analysis, integrates external tools and builds figures.
    </span>
  </li>
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L2</span>
    <span>
      <strong class="gl-diagram-title">Table operations</strong>
      Standardizes tables, aligns alleles, filters variants and merges studies.
    </span>
  </li>
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L1</span>
    <span>
      <strong class="gl-diagram-title">I/O and references</strong>
      Reads and writes summary statistics, genotypes and LD data. Provides reference panels and annotations.
    </span>
  </li>
  <li class="gl-diagram-card">
    <span class="gl-diagram-label" data-tone="info">L0</span>
    <span>
      <strong class="gl-diagram-title">Algorithms and shared foundations</strong>
      Provides numerical algorithms, shared data schemas, operation registration and logging.
    </span>
  </li>
</ol>

[Explore the package architecture](reference/architecture.md#package-dependencies)

## How the data fit together

### Examples with one or more studies

<figure class="gl-study-map" aria-label="Single-study and multi-study analyses and their results" markdown>
<div class="gl-study-origin gl-diagram-card" markdown>

**One [`Sumstats`](SumstatsObject.md) per study**<br>
Load each file to map its columns. Run [QC](guides/qc/basic-check.md) and [reference harmonization](examples/harmonization-liftover.md) as needed.

</div>
<div class="gl-study-children gl-study-groups" markdown>
<div class="gl-study-group" markdown>
<div class="gl-study-junction gl-diagram-card" markdown>

**Use one `Sumstats` directly**

</div>
<div class="gl-study-children" markdown>
<div class="gl-study-path" markdown>

#### 1 study

Which loci are associated with type 2 diabetes?

[![BioBank Japan type 2 diabetes Manhattan and QQ plots](images/tutorial/mqq.png)](tutorial/04-genome-wide.md)

[`get_lead()`](examples/lead-variants-plots.md) finds **75 lead variants**. [`plot_mqq()`](tutorial/04-genome-wide.md) draws the genome-wide scan and QQ plot.

</div>
</div>
</div>
<div class="gl-study-group" markdown>
<div class="gl-study-junction gl-diagram-card" markdown>

**Merge two or more `Sumstats` into [`SumstatsMulti`](guides/load-save/multiple-studies.md)**<br>
Match variants on the same genome build and align effect alleles.

</div>
<div class="gl-study-children" markdown>
<div class="gl-study-path" markdown>

#### 2 studies

Where do BMI and height show association peaks?

[![Mirrored BioBank Japan BMI and height association scans](images/tutorial/bmi_height_miami.png)](tutorial/09-several-studies.md#compare-significance-and-effects)

[`plot_miami()`](tutorial/09-several-studies.md#compare-significance-and-effects) mirrors the two scans. For one trait across two simulated cohorts, [`run_meta_analysis()`](examples/meta-analysis.md) gives β = 0.1082 per G allele at `1:100`.

</div>
<div class="gl-study-path" markdown>

#### 3+ studies

Where do peaks line up across type 2 diabetes, BMI and height?

[![Enlarge the stacked Manhattan plots for BioBank Japan type 2 diabetes, BMI and height](images/viz/bbj_three_traits_stacked.png)](images/viz/bbj_three_traits_stacked.png)

[`plot_stacked()` example](MiamiPlot.md#three-bbj-studies) draws one panel per study on a shared chromosome axis.

</div>
</div>
</div>
</div>
</figure>

When starting with several raw files, `gl.load_multi()` loads each study before merging them.

### Individual-level phenotypes

<figure class="gl-study-map" aria-label="Preparing one trait or a matrix of traits" markdown>
<div class="gl-study-origin gl-diagram-card" markdown>

**One [`Phenotype`](phenotype/index.md) for the cohort**<br>
Store traits and covariates in one row per person. For repeated visits, first summarize measurements with [`PhenotypeStudy`](phenotype/worked-example.md#choose-one-phenotype-per-person).

</div>
<div class="gl-study-children" markdown>
<div class="gl-study-path" markdown>

#### One trait

**QC and normalization**

[![Systolic blood pressure in the same people before and after Z-score standardization](phenotype/example/sbp_normalization.png)](phenotype/index.md#check-and-normalize-one-trait)

Check missingness and the observed range of systolic blood pressure with [`qc()` and `outliers()`](phenotype/index.md#check-and-normalize-one-trait). Use [`transform()`](phenotype/index.md#check-and-normalize-one-trait) to create a Z-score or rank-based inverse normal score.

</div>
<div class="gl-study-path" markdown>

#### Multiple traits

**Normalize across batches**

[![Simulated left and right hippocampal volumes in three scan batches before and after median centering](phenotype/example/mri_batch_centering.png)](phenotype/index.md#center-mri-traits-within-scan-batches)

In this simulated MRI cohort, inspect missing measurements by brain region and scan batch. Then use [`median_center()`](phenotype/index.md#center-mri-traits-within-scan-batches) to subtract each region’s within-batch median. The centered columns retain their volume units and can be used for [phenotype PCA](phenotype/index.md#compute-phenotype-pcs-or-evaluate-a-score).

</div>
</div>
</figure>

## Explore by task

<div class="gl-home-tasks" markdown>
<section class="gl-diagram-card" markdown>

### Load data and references

Read [summary statistics](guides/load-save/load.md) and [genotype files](GenomicIO.md), prepare [reference panels](Download.md) and [gene annotations](GTF.md), and [export results](guides/load-save/save.md) as GSF checkpoints or exchange formats.

</section>
<section class="gl-diagram-card" markdown>

### Check and harmonize variants

[Filter variants](QC&Filtering.md), [convert statistics](Conversion.md) and inspect the [QC report](QC_Report.md). [Align alleles to a reference](Harmonization.md), [assign rsIDs](AssignrsID.md), [infer the genome build](InferBuild.md) or [lift coordinates between builds](LiftOver.md).

</section>
<section class="gl-diagram-card" markdown>

### Find and interpret loci

[Find lead variants and nearby genes](tutorial/05-loci.md), check [known loci](ExtractNovel.md) or [clump variants](Clumping.md). Select independent signals with [conditional and joint analysis (COJO)](guides/loci/cojo.md). Use [LD proxies](LDProxy.md) and [LD matrices](tutorial/06-locus.md) to investigate a signal, then [fine-map a credible set](tutorial/07-finemap.md) with [ABF](methods/abf-finemapping.md) or [SuSiE](methods/susie-finemapping.md).

</section>
<section class="gl-diagram-card" markdown>

### Estimate effects and compare studies

Estimate [heritability and genetic correlation](examples/ldsc.md), calculate [power](tutorial/08-heritability.md) or [simulate summary statistics](methods/summary-statistics-simulation.md). Compare traits and cohorts with [meta-analysis](examples/meta-analysis.md), [colocalization](methods/colocalization.md), [Mendelian randomization](guides/analysis/mendelian-randomization.md), [SMR and HEIDI](guides/analysis/smr.md), [MTAG](methods/mtag.md), [CC-GWAS](methods/cc-gwas.md) or [Genomic SEM](guides/analysis/genomic-sem.md). Test genes and cell types with [MAGMA](methods/magma.md) and [scDRS](methods/scdrs.md).

</section>
<section class="gl-diagram-card" markdown>

### Prepare phenotypes and evaluate scores

[Process repeat visits](phenotype/worked-example.md), [adjust traits for medication or covariates](phenotype/adjustment.md) and [select GWAS samples](phenotype/index.md). For polygenic scores, [estimate weights and score genotypes](guides/analysis/prs.md) or [evaluate scores against observed traits](guides/analysis/prs.md#evaluate-individual-scores).

</section>
<section class="gl-diagram-card" markdown>

### Plot and assemble figures

Draw [genome-wide](Visualization.md), [regional](guides/plot/regional-plot.md) or [cross-study plots](MiamiPlot.md). Add [tracks and panels](PanelSystem.md) and [assemble a composite figure](ComplexFigures.md) for export.

</section>
</div>

<div class="gl-thumbs gl-home-figures" markdown>

[![Genome-wide association signals and a QQ plot](images/viz/mqq.png) Manhattan and QQ](Gallery.md#mqq)
[![Regional association signal colored by LD](images/viz/region_ld.png) Regional LD](Gallery.md#region_ld)
[![Two studies plotted on opposite sides of a Miami plot](images/viz/miami.png) Cross-study Miami](Gallery.md#miami)

</div>

[Search all operations](reference/explorer.md) · [Browse workflow examples](examples/index.md) · [Open the figure gallery](Gallery.md)

## Quick start

From the root of the [v5 checkout](get-started/install.md#v5-development-checkout), install the plotting extra with `python -m pip install -e ".[viz]"`. Both examples read the bundled Biobank Japan type 2 diabetes summary statistics on GRCh37. They write a QC checkpoint (`checked.gsf`), a lead-variant table (`leads.tsv`) and a Manhattan and QQ figure (`mqq.png`) to `examples/workflows/output/quickstart/`.

=== "Python"

    ```python
    from pathlib import Path

    import gwaslab_agent as gl

    output = Path("examples/workflows/output/quickstart")
    output.mkdir(parents=True, exist_ok=True)
    s = gl.load("test/ref/bbj_t2d_hm3_chr7_variants.txt.gz", fmt="gwaslab", build="19")
    s.basic_check(remove=True)
    s.save(fmt="gsf", out=output / "checked.gsf")
    s.get_lead(out=output / "leads.tsv")
    s.plot_mqq(out=output / "mqq.png")
    ```

=== "CLI"

    ```bash
    OUT=examples/workflows/output/quickstart
    mkdir -p "$OUT"

    gwaslab-agent io load --path test/ref/bbj_t2d_hm3_chr7_variants.txt.gz \
      --fmt gwaslab --build 19 --out "$OUT/checked.gsf"
    gwaslab-agent qc basic-check --in "$OUT/checked.gsf" --remove --out "$OUT/checked.gsf"
    gwaslab-agent ops get-lead --in "$OUT/checked.gsf" --out "$OUT/leads.tsv"
    gwaslab-agent viz plot-mqq --in "$OUT/checked.gsf" --out "$OUT/mqq.png"
    ```

### Run with a coding agent

After the [agent setup](get-started/agents.md), try this prompt with the checkpoint from the quick start.

> List available operations with `gwaslab-agent list ops` and inspect the QC parameters with `gwaslab-agent describe qc.basic_check`. Export the history of `examples/workflows/output/quickstart/checked.gsf` to YAML. Replay its QC steps on the original BBJ file in a new output directory and report the run status.

[Export and replay a pipeline](CLI.md#from-a-chain-of-commands-to-a-pipeline) · [CLI results and errors](CLI.md#machine-contract) · [More agent prompts](get-started/agents/examples.md)

## Project

- **Upgrading from v4** · [CLI migration](CLI.md#migrating-from-the-v4-cli) · [Convert pickle checkpoints to GSF](GSF_Format.md#from-pickle-to-gsf)
- **Cite GWASLab** · [Citation and BibTeX](PaperReference.md) · [Sample studies](PaperReference.md#sample-studies) · [License and data terms](LICENSE.md)
- **Releases and development** · [Update logs](UpdateLogs.md) · [Development](dev/index.md)
- **Contact** · [GitHub](https://github.com/Cloufield/gwaslab-agent) · [Blog (Chinese)](https://gwaslab.com/) · [gwaslab@gmail.com](mailto:gwaslab@gmail.com)

Thanks to @sup3rgiu, @soumickmj, @gmauro, @jhchung, @sroener, @bwaxse, @joshchiou and
  @laleoarrow for code contributions, and @wangyiyisheng for feedback.

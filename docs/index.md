<div class="gl-hero" markdown>

# GWASLab v5 for agents

<p class="gl-hero__tagline"><strong>Rebuilt from the ground up for AI agents.</strong>
Coding agents can discover available operations, check what each step requires, and run
reproducible workflows for GWAS summary statistics.</p>

[Ask your agent to install GWASLab](get-started/agents.md){ .md-button .md-button--primary }
[Install GWASLab v5](get-started/install.md#v5-development-checkout){ .md-button }
[Run the quick start](#quick-start){ .md-button }

</div>

## How agents work with GWASLab

- **Discover operations.** `gwaslab list ops` lists what GWASLab can do.
  `gwaslab describe qc.basic_check` shows the parameters and requirements for a specific operation.
- **Read results and errors.** Each invocation returns one JSON object with a status and,
  as applicable, output paths, warnings, or an error. See the [CLI output format](CLI.md#machine-contract).
- **Reproduce a workflow.** [GSF checkpoints](GSF_Format.md) record the steps applied to the data.
  Export that history as a [YAML pipeline](CLI.md#from-a-chain-of-commands-to-a-pipeline) to rerun it.

## What do you want to do?

Follow the [v5 tutorial](tutorial/index.md), browse the [task guides](guides/index.md),
or [run a complete workflow](examples/index.md).

<div class="grid cards" markdown>

-   :material-file-import-outline:{ .lg } **Load and export**

    ---

    Read any common format by name (`plink2`, `regenie`, `ssf`, …) and write LDSC, METAL,
    VCF and more.

    [Load sumstats](guides/load-save/load.md) · [Save and export](guides/load-save/save.md)

-   :material-check-decagram-outline:{ .lg } **Quality control**

    ---

    Standardize IDs, chromosomes, positions and alleles; remove bad and duplicated variants.

    [Basic check](guides/qc/basic-check.md)

-   :material-swap-horizontal:{ .lg } **Harmonize**

    ---

    Align alleles to a reference genome, assign rsIDs, infer strand, lift over builds.

    [Harmonization and liftover workflow](examples/harmonization-liftover.md)

-   :material-map-marker-radius-outline:{ .lg } **Find loci**

    ---

    Lead variants, novel loci against the GWAS Catalog, clumping and LD proxies.

    [Lead variants](guides/loci/lead-variants.md)

-   :material-function-variant:{ .lg } **Analyse**

    ---

    LDSC heritability and genetic correlation, meta-analysis, fine-mapping, MR.

    [LDSC workflow](examples/ldsc.md) · [Meta-analysis workflow](examples/meta-analysis.md)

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

## Quick start

Run either example from the root of the [v5 checkout](get-started/install.md#v5-development-checkout)
with the `viz` extra installed. Both use the bundled Biobank Japan type 2 diabetes
summary statistics in GRCh37 and write `checked.gsf`, `leads.tsv` and `mqq.png` under
`examples/workflows/output/quickstart/`.

=== "Python"

    ```python
    from pathlib import Path

    import gwaslab as gl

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

    gwaslab io load --path test/ref/bbj_t2d_hm3_chr7_variants.txt.gz \
      --fmt gwaslab --build 19 --out "$OUT/checked.gsf"
    gwaslab qc basic-check --in "$OUT/checked.gsf" --remove --out "$OUT/checked.gsf"
    gwaslab ops get-lead --in "$OUT/checked.gsf" --out "$OUT/leads.tsv"
    gwaslab viz plot-mqq --in "$OUT/checked.gsf" --out "$OUT/mqq.png"
    ```

[Command-line reference](CLI.md) · [Find an operation](reference/explorer.md)

## Upgrading from v4

[Migrating from the v4 CLI](CLI.md#migrating-from-the-v4-cli) ·
[Moving old pickle checkpoints to GSF](GSF_Format.md#from-pickle-to-gsf)

## Project

- **Cite**: He, Y., Koido, M., Shimmori, Y., Kamatani, Y. (2023). GWASLab: a Python package
  for processing and visualizing GWAS summary statistics. *Jxiv* 2023-5.
  [doi:10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370). More in [Citing](PaperReference.md).
- **Changes**: [Update logs](UpdateLogs.md) · [Known issues](KnownIssues.md)
- **Development**: [Architecture](reference/architecture.md) · [Module tree](reference/modules.md) ·
  [How the docs are built](dev/docs-architecture.md)
- **License**: [GPL-3.0-only](LICENSE.md)
- **Contact**: [GitHub](https://github.com/Cloufield/gwaslab-v5) ·
  [Blog (Chinese)](https://gwaslab.com/) · gwaslab@gmail.com
- **Sample data**: BBJ type 2 diabetes, [JENGER](http://jenger.riken.jp/) (Suzuki et al.
  2019, *Nat Genet* 51:379–386).
- **Thanks** to @sup3rgiu, @soumickmj, @gmauro, @jhchung, @sroener, @bwaxse, @joshchiou and
  @laleoarrow for code contributions, and @wangyiyisheng for feedback.

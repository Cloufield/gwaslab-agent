<p align="center">
  <img src="docs/assets/gwaslab-agent-hero.png" width="760" alt="GWASLab Agent: a robot pours data points from a flask over a city skyline of GWAS association peaks">
</p>

<p align="center">
  <a href="https://cloufield.github.io/gwaslab-agent/">Documentation</a> ·
  <a href="https://cloufield.github.io/gwaslab-agent/tutorial/">Tutorial</a> ·
  <a href="https://cloufield.github.io/gwaslab-agent/guides/">Guides</a> ·
  <a href="https://cloufield.github.io/gwaslab-agent/CLI/">Command line</a> ·
  <a href="https://cloufield.github.io/gwaslab-agent/get-started/agents/">Agent setup</a>
</p>

<p align="center">
  <a href="https://pypi.org/project/gwaslab-agent/"><img src="https://img.shields.io/pypi/v/gwaslab-agent" alt="PyPI version"></a>
  <a href="https://pypi.org/project/gwaslab-agent/"><img src="https://img.shields.io/pypi/pyversions/gwaslab-agent" alt="Python versions"></a>
  <a href="https://github.com/Cloufield/gwaslab-agent/actions/workflows/tests.yml"><img src="https://github.com/Cloufield/gwaslab-agent/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="https://cloufield.github.io/gwaslab-agent/"><img src="https://img.shields.io/badge/docs-online-blue" alt="Documentation"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0-green" alt="License: GPL-3.0"></a>
</p>

# GWASLab Agent

GWASLab v5, published as **`gwaslab-agent`**. It checks and harmonizes GWAS summary
statistics, finds and interprets loci, compares studies, prepares individual-level
phenotypes and draws publication figures. Researchers and coding agents run the same
operations from Python or from the command line, and every step is recorded so a session
can be replayed as a pipeline.

<p align="center">
  <img src="docs/assets/gwaslab-agent-demo.gif" width="760" alt="Animated overview of GWASLab v5: let agents write the code while you think about the science; one plain-language request to a coding agent installs GWASLab and runs an 18-step type 2 diabetes study, from QC, fine-mapping and LDSC to meta-analysis, Mendelian randomization and colocalization, with replayable results; a mosaic of figures from the documentation with the number of operations, plot types and formats; why the results can be trusted, with the maintainer and agent roles and the self-update loop">
</p>

> [!IMPORTANT]
> **Continuously developed, no stable release.** GWASLab v5 changes in short, frequent
> cycles. There is no stable or long-term-support version: each release is the current
> state of the code, and operations, options and defaults can change from one release to
> the next. Changes that alter calculated results are listed in the
> [update log](https://cloufield.github.io/gwaslab-agent/UpdateLogs/).
>
> **How GWASLab is built.** GWASLab v5 is an experiment in a new division of labour between
> a maintainer and AI coding agents. The agents handle the volume: they write the code and
> the tests, run the checks and find inconsistencies. The maintainer decides how correctness
> is judged: chooses the independent references, sets the tolerances, approves every change
> to a calculated result and makes the scientific trade-offs.
>
> **How quality is checked.** Not every line of GWASLab is reviewed by a person. Each
> calculation is judged by what it produces instead: tests run it on fixed inputs and
> compare the output with an independent result, either the original tool on the same data
> (LDSC, SMR, MR-MEGA, TwoSampleMR and others) or a value derived by hand, and a [method
> page](https://cloufield.github.io/gwaslab-agent/methods/) states its formula and sources.
> Each step records its inputs, parameters and version, so you can see how a result was
> made.
>
> To reproduce an analysis, pin the exact version (`pip install gwaslab-agent==<version>`)
> or commit and keep it with your results. GWASLab records its version in study metadata
> and reports; `gwaslab-agent version` prints it. GWASLab 4.x stays available as
> [`pip install gwaslab`](https://github.com/Cloufield/gwaslab).

## What it does

- **Load and save**: read summary statistics from most GWAS software by format name,
  read PLINK, VCF/BCF and BGEN genotypes, and save GSF checkpoints or exchange formats
  (LDSC, GWAS-SSF, VCF, PLINK and others).
- **Check and harmonize**: QC and filtering, statistic conversion, allele alignment to a
  reference, rsID assignment, genome build inference and liftover.
- **Find and interpret loci**: lead variants and nearby genes, known-locus checks,
  clumping, COJO, LD proxies and matrices, and fine-mapping with ABF or SuSiE.
- **Compare traits and studies**: LDSC heritability and genetic correlation,
  meta-analysis, colocalization, Mendelian randomization, SMR/HEIDI, MTAG, CC-GWAS,
  Genomic SEM, MAGMA and scDRS.
- **Phenotypes and scores**: individual-level trait QC, normalization and adjustment, and
  polygenic score calculation and evaluation.
- **Figures**: Manhattan/QQ, regional, Miami, stacked and many more plots, with tracks and
  panels for composite figures.

<p align="center">
  <img src="docs/images/viz/mqq.png" width="32%" alt="Manhattan and QQ plot">
  <img src="docs/images/viz/region_ld.png" width="32%" alt="Regional plot colored by LD">
  <img src="docs/images/viz/miami.png" width="32%" alt="Miami plot of two studies">
</p>

## Install

GWASLab v5 needs Python 3.12 or newer. Until the first release is on PyPI, install the
development checkout in a separate environment.

```bash
git clone https://github.com/Cloufield/gwaslab-agent.git
cd gwaslab-agent
python -m pip install -e ".[viz]"
gwaslab-agent version
```

Extras add optional features: `viz` (plots), `ref` (VCF/FASTA references, rsIDs,
liftover, downloads), `plink` (PLINK genotype IO), `prs` and `bgen`; `all` installs every
extra. See [Install](https://cloufield.github.io/gwaslab-agent/get-started/install/).

## Quick start

Both examples read the BioBank Japan type 2 diabetes summary statistics (GRCh37) that ship
with the repository; run them from the root of your clone. They write a QC checkpoint, a
lead-variant table and a Manhattan/QQ figure.

**Python**

```python
import gwaslab_agent as gl

s = gl.load("test/ref/bbj_t2d_hm3_chr7_variants.txt.gz", fmt="gwaslab", build="19")
s.basic_check(remove=True)
s.save(fmt="gsf", out="checked.gsf")
s.get_lead(out="leads.tsv")
s.plot_mqq(out="mqq.png")
```

**Command line**

```bash
gwaslab-agent io load --path test/ref/bbj_t2d_hm3_chr7_variants.txt.gz \
  --fmt gwaslab --build 19 --out checked.gsf
gwaslab-agent qc basic-check --in checked.gsf --remove --out checked.gsf
gwaslab-agent ops get-lead --in checked.gsf --out leads.tsv
gwaslab-agent viz plot-mqq --in checked.gsf --out mqq.png
```

Each command prints one JSON result. Use `gwaslab-agent list ops` to see every operation
and `gwaslab-agent describe <op>` for its parameters.

## Use with a coding agent

The `gwaslab` skill teaches coding agents to run analyses through the CLI. In Claude Code:

```text
/plugin marketplace add Cloufield/gwaslab-agent
/plugin install gwaslab-agent@gwaslab-agent
```

Codex, Cursor and other agents load the same skill folder; see
[Agent setup](https://cloufield.github.io/gwaslab-agent/get-started/agents/) and
[example prompts](https://cloufield.github.io/gwaslab-agent/get-started/agents/examples/).

## Coming from GWASLab 4.x

v5 is a separate package, not an upgrade of `gwaslab`, and both can be installed in the
same environment.

| | GWASLab 4.x | GWASLab v5 |
|---|---|---|
| PyPI | `pip install gwaslab` | `pip install gwaslab-agent` |
| Import | `import gwaslab as gl` | `import gwaslab_agent as gl` |
| Command line | `gwaslab --input ...` | `gwaslab-agent <group> <op>` |
| Data directory | `~/.gwaslab/` | `~/.gwaslab_agent/` |

Text files written with `fmt="gwaslab"` load in v5 unchanged. To reuse references that
4.x already downloaded, run
`gwaslab-agent reference scan-downloaded-files --directory ~/.gwaslab`. See
[Coming from GWASLab 4.x](https://cloufield.github.io/gwaslab-agent/get-started/install/#coming-from-gwaslab-4x).

## Cite

He, Y., Koido, M., Shimmori, Y., Kamatani, Y. (2023). GWASLab: a Python package for
processing and visualizing GWAS summary statistics. Preprint at Jxiv, 2023-5.
https://doi.org/10.51094/jxiv.370

See [Citation and BibTeX](https://cloufield.github.io/gwaslab-agent/PaperReference/) for the
methods and tools GWASLab wraps.

The sample data come from BioBank Japan ([JENGER](https://www.ims.riken.jp/english/databases/ims_db_ct/Case-control_GWAS.php)): Suzuki, K. et al.
Identification of 28 new susceptibility loci for type 2 diabetes in the Japanese
population. *Nature Genetics* 51, 379–386 (2019).

## Acknowledgements

Thanks to @sup3rgiu, @soumickmj, @gmauro, @jhchung, @sroener, @bwaxse, @joshchiou and
@laleoarrow for code contributions, and @wangyiyisheng for feedback.

## Contact

- Issues: [GitHub issues](https://github.com/Cloufield/gwaslab-agent/issues)
- Blog (Chinese): https://gwaslab.com/
- Email: gwaslab@gmail.com

GWASLab source code is licensed under GPL-3.0-only.

# Install

GWASLab v5 requires Python 3.12 or newer.

## Published release

The package-index commands below install the latest published release. The v5
examples on this site require GWASLab 5.0.0 or newer. While the v5 release is
pending on the index, use the development checkout below.

=== "pip"

    ```bash
    pip install -U gwaslab-agent
    ```

=== "uv"

    ```bash
    uv pip install -U gwaslab-agent
    ```

=== "conda"

    ```bash
    conda create -n gwaslab-agent -c conda-forge python=3.12
    conda activate gwaslab-agent
    pip install -U gwaslab-agent
    ```

    Or from the repository's
    [environment.yml](https://github.com/Cloufield/gwaslab-v5/blob/main/environment.yml):
    `conda env create -n gwaslab-agent -f environment.yml -c conda-forge`.

## v5 development checkout

The v5 tutorial, task guides and API references use the op-based development
version. Install the v5 repository in a separate environment.

```bash
git clone https://github.com/Cloufield/gwaslab-v5.git
cd gwaslab-v5
python -m pip install -e .
```

Use `gwaslab-agent version` and `gwaslab-agent list ops` to verify the installed version and
that the op-based CLI is available in your environment.

## Optional extras

The core install reads, checks and writes sumstats. Plots and reference-based steps need
extras; an op that needs a missing package exits with code 4 and names the extra.

| Extra | For | Install |
|---|---|---|
| `viz` | all plots | `pip install "gwaslab-agent[viz]"` |
| `ref` | VCF/FASTA references, rsID assignment, liftover, downloads | `pip install "gwaslab-agent[ref]"` |
| `plink` | PLINK BED/PGEN genotype IO | `pip install "gwaslab-agent[plink]"` |
| `prs` | individual PRS regression and discrimination metrics | `pip install "gwaslab-agent[prs]"` |
| `bgen` | BGEN genotype IO | `pip install "gwaslab-agent[bgen]"` |

Install `gwaslab-agent[all]` for the tutorial. Chapter 3 uses `bcftools` and `tabix`
for VCF access. Chapter 7 uses PLINK 1.9 and PLINK 2 for LD-based fine-mapping.
The optional comparison with the R backend requires `Rscript` and `susieR`.
The sample download script for chapter 9 uses `curl`.

For MultiSuSiE fine-mapping, install the optional official Python package in the
same environment as GWASLab. This command pins the tested commit.

```bash
python -m pip install "MultiSuSiE @ git+https://github.com/jordanero/MultiSuSiE.git@a89e091d45297d983118438f116c3eb5bc1219ed"
```

[Prepare LD and run MultiSuSiE](../GenomicIO.md#prepare-ld-for-multisusie)

[Python dependency licenses](../LICENSE.md#direct-python-dependencies) ·
[External tool licenses](../LICENSE.md#external-programs-and-r-packages) ·
[How to cite GWASLab](../PaperReference.md#gwaslab)

## Check the install

```bash
gwaslab-agent version
gwaslab-agent list ops
gwaslab-agent config get-default-directory
```

The default directory is where downloaded reference data is stored.

## Next

- [v5 tutorial](../tutorial/index.md): a full session on sample data.
- [Guides](../guides/index.md): find instructions for a specific task.
- [Command line](../CLI.md): ops, pipelines and the JSON output.
- [Agent setup](agents.md#ask-your-agent-to-install-gwaslab): ask your coding agent to install and configure GWASLab.

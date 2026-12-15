# Install

GWASLab v5 requires Python 3.12 or newer. It is published on PyPI as `gwaslab-agent`,
imported as `gwaslab_agent` and run as `gwaslab-agent` on the command line. The `gwaslab`
package on PyPI is GWASLab 4.x, which v5 does not replace; see
[Coming from GWASLab 4.x](#coming-from-gwaslab-4x).

## Published release

The package-index commands below install the latest published release. The v5
examples on this site require GWASLab 5.0.0 or newer; releases before 5.0.0 on the
index are an unrelated prototype. The tutorial and examples read data from the
repository, so run them from the development checkout below.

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

## v5 development checkout

The v5 tutorial, task guides and API references use the op-based development
version. Install the v5 repository in a Python 3.12 environment of its own. If you
already have a v5 checkout and an environment for it, reuse them and run only the
install command from the checkout root.

```bash
git clone https://github.com/Cloufield/gwaslab-agent.git
cd gwaslab-agent
python -m pip install -e .
```

Add the plotting extra with `python -m pip install -e '.[viz]'`. With conda, the
checkout's [environment.yml](https://github.com/Cloufield/gwaslab-agent/blob/main/environment.yml)
creates a Python 3.12 environment named `gwaslab-agent` and installs the checkout with
`viz`: run `conda env create -f environment.yml -c conda-forge` from the checkout root.

Check that the command line works and that Python imports the package from your
checkout, not from another install.

```bash
gwaslab-agent version
gwaslab-agent list topics
python -c "import gwaslab_agent; print(gwaslab_agent.__file__)"
```

The last command should print a path under `src/gwaslab_agent/` in your checkout.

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

## Data directory and registry

GWASLab stores downloaded reference files in its data directory (`~/.gwaslab_agent/` by
default) and records them in a registry, `config.json`. Creating or updating the
registry also creates `config.json.lock` next to it, so its directory must be writable. When your home directory is read-only, or to keep
one project's references apart from another's, point both at a writable absolute path
before starting Python or the command line.

```bash
export GWASLAB_AGENT_DATA_DIR=/scratch/me/gwaslab_agent_data
export GWASLAB_AGENT_CONFIG="$GWASLAB_AGENT_DATA_DIR/config.json"
gwaslab-agent config get-default-directory
```

The variables take precedence over `config set-default-directory`. Set them in every
shell or job script that runs GWASLab.

## Coming from GWASLab 4.x

GWASLab v5 is a separate package, not an upgrade of `gwaslab`. Installing
`gwaslab-agent` leaves an existing GWASLab 4.x install, its `gwaslab` command and its
`~/.gwaslab/` directory untouched, so both versions can share an environment.

| | GWASLab 4.x | GWASLab v5 |
|---|---|---|
| Install | `pip install gwaslab` | `pip install gwaslab-agent` |
| Import | `import gwaslab as gl` | `import gwaslab_agent as gl` |
| Command line | `gwaslab --input ... --qc` | `gwaslab-agent <group> <op>` ([CLI](../CLI.md#migrating-from-the-v4-cli)) |
| Extras | `gwaslab[viz]` | `gwaslab-agent[viz]` |
| Data directory | `~/.gwaslab/` | `~/.gwaslab_agent/` |
| Environment variables | — | `GWASLAB_AGENT_DATA_DIR`, `GWASLAB_AGENT_CONFIG` |

Scripts that use the `gl.` alias only need the import line changed, then the v5 API
changes described in the [tutorial](../tutorial/index.md) and the [guides](../guides/index.md).

**Files.** Text files written with `fmt="gwaslab"` keep that format name, so
`gl.load(path, fmt="gwaslab")` reads 4.x output. Pickles saved by 4.x do not load in v5.

**Downloaded references.** v5 starts with an empty `~/.gwaslab_agent/`. To use the
reference files that GWASLab 4.x already downloaded without copying them, register them
in the v5 registry; the files stay in `~/.gwaslab/`.

```bash
gwaslab-agent reference scan-downloaded-files --directory ~/.gwaslab
```

To keep all v5 downloads somewhere else, set the directory once with
`gwaslab-agent config set-default-directory --dir-path DIR`. Avoid pointing v5 at
`~/.gwaslab/` itself, so that the two versions keep separate settings and registries.

## Next

- [v5 tutorial](../tutorial/index.md): a full session on sample data.
- [Guides](../guides/index.md): find instructions for a specific task.
- [Command line](../CLI.md): ops, pipelines and the JSON output.
- [Agent setup](agents.md#ask-your-agent-to-install-gwaslab): ask your coding agent to install and configure GWASLab.

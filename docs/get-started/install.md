# Install

GWASLab supports Python 3.9–3.12; 3.12 is recommended.

## Published release

The package-index commands below install a published release. For a 4.x release,
see the [published GWASLab documentation](https://cloufield.github.io/gwaslab/).

=== "pip"

    ```bash
    pip install -U gwaslab
    ```

=== "uv"

    ```bash
    uv pip install -U gwaslab
    ```

=== "conda"

    ```bash
    conda create -n gwaslab -c conda-forge python=3.12
    conda activate gwaslab
    pip install -U gwaslab
    ```

    Or from the repository's
    [environment.yml](https://github.com/Cloufield/gwaslab-v5/blob/main/environment.yml):
    `conda env create -n gwaslab -f environment.yml -c conda-forge`.

## v5 development checkout

The v5 tutorial, task guides and API references use the op-based development
version. Install the v5 repository in a separate environment.

```bash
git clone https://github.com/Cloufield/gwaslab-v5.git
cd gwaslab-v5
python -m pip install -e .
```

Development builds can still report a 4.x version while release metadata is being
prepared. Use `gwaslab list ops` to verify that the op-based CLI is available in
your environment.

## Optional extras

The core install reads, checks and writes sumstats. Plots and reference-based steps need
extras; an op that needs a missing package exits with code 4 and names the extra.

| Extra | For | Install |
|---|---|---|
| `viz` | all plots | `pip install "gwaslab[viz]"` |
| `ref` | VCF/FASTA references, rsID assignment, liftover, downloads | `pip install "gwaslab[ref]"` |
| `analysis` | fine-mapping and other numerical analyses | `pip install "gwaslab[analysis]"` |

## Check the install

```bash
gwaslab version
gwaslab config get-default-directory
```

The default directory is where downloaded reference data is stored.

## Next

- [v5 tutorial](../tutorial/index.md): a full session on sample data.
- [Guides](../guides/index.md): find instructions for a specific task.
- [Command line](../CLI.md): ops, pipelines and the JSON output.
- [Agent setup](agents.md#ask-your-agent-to-install-gwaslab): ask your coding agent to install and configure GWASLab.

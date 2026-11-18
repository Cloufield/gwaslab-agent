# Install

GWASLab supports Python 3.9–3.12; 3.12 is recommended.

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
    [environment.yml](https://github.com/Cloufield/gwaslab/blob/main/environment.yml):
    `conda env create -n gwaslab -f environment.yml -c conda-forge`.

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

- [Tutorial](../tutorial_v4.md): a full session on sample data.
- [Command line](../CLI.md): ops, pipelines and the JSON output.
- [Use with agents](agents.md): let a coding agent run GWASLab for you.

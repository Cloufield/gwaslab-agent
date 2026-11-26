# CLI tests

All CLI tests live under `test/cli/`. The implementation is `src/gwaslab_agent_cli/` (v5 grammar,
ARCHITECTURE.md §4.3); the v4 flag CLI was removed.

- **v5 CLI** (`test_cli_v5.py`): `list` / `describe` / `version` without importing `gwaslab`,
  usage and exit codes (v4 flags exit 2), `config` and `reference` groups, ops on a GSF
  (filters, fill, liftover, format conversion, plots, lead/novel, report), built-in pipelines,
  `io history` replay, `dev manifest --check` and `dev docs --check`. Commands run in a
  subprocess; stdout must be exactly one JSON object.
- **Bash examples** (`test_cli_bash_examples.py`): check shell syntax and v5 grammar automatically.
  Run complete examples locally in a temporary tree with links to reference inputs and a local
  `test/output` directory. The wrapper on `PATH` runs the checkout's CLI.

Run (from repo root):

```bash
python -m pytest test/cli -m "not network and not manual_io"
```

`02_harmonize.sh` and `07_pipeline.sh` need `bcftools` (`@pytest.mark.tool("bcftools")`).
`06_extract.sh` runs offline with `OFFLINE=1`; its GWAS Catalog steps are marked `network`.
`08_utility.sh` downloads summary statistics from GWAS Catalog.

```bash
python -m pytest test/cli -m "manual_io and not network"
python -m pytest test/cli -m "manual_io and network"
```

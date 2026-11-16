# CLI tests

All CLI tests live under `test/cli/`. The implementation is `src/gwaslab_cli/` (v5 grammar,
ARCHITECTURE.md §4.3); the v4 flag CLI was removed.

- **v5 CLI** (`test_cli_v5.py`): `list` / `describe` / `version` without importing `gwaslab`,
  usage and exit codes (v4 flags exit 2), `config` and `reference` groups, ops on a GSF
  (filters, fill, liftover, format conversion, plots, lead/novel, report), built-in pipelines,
  `io history` replay, `dev manifest --check` and `dev docs --check`. Commands run in a
  subprocess; stdout must be exactly one JSON object.
- **Bash examples** (`test_cli_bash_examples.py`): run `examples/10_cli/*.sh` in an isolated
  temp tree with `../../test/...` paths preserved, and check that the example scripts use only
  the v5 grammar. The wrapper on `PATH` runs `python -m gwaslab_cli.main`, and `PYTHONPATH`
  includes this repo's `src/`.

Run (from repo root):

```bash
PYTHONPATH=src pytest test/cli/ -m "not network"
```

`02_harmonize.sh` and `07_pipeline.sh` need `bcftools` (`@pytest.mark.tool("bcftools")`).
`06_extract.sh` runs offline with `OFFLINE=1`; its GWAS Catalog steps are marked `network`.
`08_utility.sh` is skipped in automated runs (GWAS Catalog download is slow); run it manually.

```bash
PYTHONPATH=src pytest test/cli/ -m network
```

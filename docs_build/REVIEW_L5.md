# L5 review record (2026-11-26)

L5 of the layer-by-layer review (plan deleted, see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `gwaslab_agent/__init__.py`, `gwaslab_agent_cli/`, `_gwaslab_agent_catalog/`, the manifest and generated files, and the skill pack, to show that the public entry points (Python namespace, CLI JSON contract, dev tools, skills for agents) match the code.
Four read-only reviews (CLI runtime and JSON contract, dev tools and manifest, startup and public API, skills and generated docs). Fixes were split by file across three agents (CLI runtime; dev tools, registry and skills; startup, imports and the remaining sections of ARCHITECTURE); shared files (remaining sentences of ARCHITECTURE §4.1/§4.5, `docs/get-started/agents/reference.md`, the hint in `viz/prepare/variants.py`, `ops/filter.py`, `extension/ldsc/ldsc_irwls.py`, baselines, generated files) were edited by the coordinating reviewer. Each item states its handling:

- **Fixed**: fixed in this layer, with tests.
- **Maintainer decision**: would change existing behavior or a machine contract; the maintainer was asked.
- **To do**: left for later.

## Maintainer decisions (2026-11-26)

| Issue | Decision |
|---|---|
| Result JSON can contain `NaN`/`Infinity` (e.g. `h2-se-to-p --h2-se 0`), which strict JSON parsers cannot read; array values crash on `.item()` | Write non-finite numbers and pd.NA/NaT as `null`, output with `allow_nan=False`; use `tolist()` for arrays |
| Ctrl-C prints a Python traceback and no JSON on stdout | One-line JSON error `{"type": "Interrupted"}`, exit code 130; `sys.exit(n≠0)` inside an op is also a JSON error (exit code 1). Docs state that `gwaslab` and `--help` print help only on stderr |
| Repeated list arguments (`--cols P --cols MAF`) keep only the last one | Accumulate (`action="extend"`) |
| `dev manifest --check` drift exits 5 (OpError), `dev docs`/`skill-ref` exit 2; manifest rule problems are only warnings | Drift always exits 2; rule problems make `dev check` fail |
| The boolean `plot_forest(meta=...)` parameter is treated as a metadata dict and dropped from the manifest, so the CLI cannot turn it off | Expose it as `--meta/--no-meta`; `meta` counts as an implementation parameter only when its type is not bool/numeric/string |
| When `--out` cannot be written (parent path is a file, read-only directory) the op runs to completion and then raises OSError, exit code 1 | Check before running, UsageError (exit code 2); an OSError while writing is also UsageError |
| `get_novel` (queries the GWAS Catalog without `known_path`), `liftover` (uncached chain) and `plot_region` (gene track download) go online, but `requires` does not declare it | Add `network:optional`, shown in the manifest, `describe`, guide cards and pipelines.md |
| ARCHITECTURE documents `gl.run` and `gl.version`, which the code does not have | Do not export; fix the docs: pipelines use `gwaslab-agent run` or `gwaslab_agent.pipeline.runner.run` |
| ARCHITECTURE promises JSON progress lines on stderr when it is not a TTY, which the code does not do | Do not implement; remove the promise: logs are always plain text, the machine-readable output is the result JSON on stdout |

## CLI runtime (`gwaslab_agent_cli/`, `pipeline/outputs.py`, `pipeline/runner.py`)

- Fixed (maintainer decision): strict JSON, Ctrl-C, `SystemExit`, accumulating list arguments, `--out` check; see the table above. Tests parse strictly with `json.loads(parse_constant=…)`; the h2 from `h2-obs-to-liab --se-obs inf` is compared with the closed-form formula written with scipy.
- Fixed: `--in` pointing to a corrupt GSF, a directory or an unreadable file gave exit code 1 → InputError (3), consistent between the CLI and the pipeline runner.
- Fixed: `--log` was not written when an op failed; it is now written in try/finally, and a missing directory gives UsageError before running. Tests check that `--log` content equals stderr, and `--quiet` with `--log`.
- Fixed: arguments of `gwaslab-agent dev <cmd>` were parsed by hand; unknown arguments (`--chek`) were ignored and `--root` without a value crashed; it now uses argparse and both are UsageError. Writing generated files to a root without `docs/` is refused. USAGE lists `--check`, `--write-baseline`, `--root`, `dev check/structure/audit`. `version extra`, `describe X --quiet` → UsageError.
- Fixed: `gwaslab-agent version` failed without distribution metadata; it now falls back to the manifest's `gwaslab_version`. The version test used to be a circular comparison; it now compares four sources: CLI, `gl.__version__`, manifest, pyproject.
- Fixed: `list formats` imported all of gwaslab (violating §7.2); `_gwaslab_agent_catalog` now reads `data/formatbook.json` directly, an import-budget test was added, and the result is compared with the formatbook keys.
- Fixed: on failure, the `gwaslab-agent run` result did not include completed steps; it now includes `pipeline`, `steps` and `failed_step` (an existing promise in §4.5). `--out-dir out/` no longer produces `out//x`.
- Fixed: the `io history --as-pipeline` result did not report the written file, and with no replayable steps it wrote an empty pipeline (which `run` rejects); it now reports `outputs.as_pipeline`, and with no replayable steps gives UsageError and writes no file.
- Fixed: `summary.rows_out` for table-output ops was the input row count; it is now the output table row count; the metavar of `--threads` is `N`; `<group> --help` marks aliases.
- Tests added: exit code 5 (OpError) through the CLI; exit code 4 from a real DependencyError (bcftools missing when `PATH` is an empty directory); missing input prints only one line; error types.
- Deviation: `--out` with a missing parent directory is not an error, because the writer creates directories and existing chained calls rely on this; `--log` and `--as-pipeline` require the parent directory to exist.

## dev tools, registry and manifest

- Fixed (maintainer decision): drift exit codes, manifest rule problems, `--meta`, `network:optional`; see the table above.
- Fixed: `--root` had no effect for manifest and structure (they read the installed package); they now read and write under the given root, and `dev structure` measures `root/src`. Tests create drift in a temporary copy; `--check --root` exits 2 (one each for manifest, docs, skill-ref).
- Fixed: `structure --write-baseline` would write growth into the baseline, violating "the baseline only shrinks"; it now refuses when there are new or grown entries (exit code 2), and suggests write-baseline only when there are stale entries.
- Fixed: a malformed test catalog made `dev check` raise an unhandled ValueError; it now reports "stopped at docs" with file and line number.
- Fixed: the hint command in `check_needs` was built from the op id (`gwaslab-agent ops get-ess`, an old alias); it now uses the manifest's `command`. When P/MLOG10P is missing, `plot mqq` hinted `fill-data --cols MLOG10P` (which needs P); changed to `--cols P` (`fill_data` can derive P from Z or CHISQ, checked by reading the code).
- Tests added: every parameter in the signature other than `log`/`self`/sumstats is in the manifest.
- Fixed: `test_generated_files_in_sync[manifest|skill-ref]` takes under 1 second; removed from slow_tests.txt.

## Startup and public API

- Fixed: `import gwaslab_agent` exceeded the 0.5 s budget (0.59–0.73 s) because the module imported `analysis.r.susie`, `qc.fill`, `viz.report`, `analysis.phenotype_pca`, `pyarrow.dataset` and `analysis.pipcs` at top level. All are now imported on use; `gl.run_susie_rss` and `gl.rank_based_int` are lazy-loaded through the module `__getattr__`, with unchanged signatures and docs. About 0.26 s when idle (pandas about 0.22 s).
- Tests added (always run, not gated by `GWASLAB_AGENT_PERF`): after `import gwaslab_agent` there are no `gwaslab_agent.analysis*` or `gwaslab_agent.viz*` modules; every name in `__all__` is accessible and in `dir(gl)`.
- Fixed: `gl.pd` and `gl.Any` leaked into the namespace; removed.
- Fixed (docs): ARCHITECTURE §2 L5 row, the public API section (listing the real `__all__`), the §4.6 example (`runner.run`, run successfully on test/raw), §5.4, §7.2/§7.4 (only `list refs` imports gwaslab), principle 7 (120 lines allowed, 121 lines fail), `network:optional` in §4.1/§4.5, `describe` does not output style keys (use `gwaslab-agent list styles` and `style_schema.yaml` instead). In README, `gl.read_plink` → `gl.io.open_genotypes`, `fmt=` → `format=` (the old form raised TypeError).

## Skills and generated docs

- Fixed: `check_skills` did not check `gwaslab-agent list|dev` subcommands and did not require every `references/tasks/*.md` to be reachable from SKILL.md; it now checks both. The SKILL.md task table gained smr, prs, genomic-sem and the task index; the site page `docs/get-started/agents/reference.md` gained the corresponding links.
- Fixed: workflow snippets used old aliases (forms other than `harmonize infer-build`, `plot plot-mqq`); changed to the commands given by `describe`. The generation route in docs-architecture.md, `hint_op`/`hint_command` and `dev check`, `dev structure --check` in the gwaslab-dev SKILL.md; the handbook states that the baseline only shrinks.
- Fixed (in passing): when `filter-value` references a missing column, polars reported "valid columns: [SNPID]" (only the referenced columns were passed); it is now an InputError listing all columns, with a test. The debug `print` in `extension/ldsc/ldsc_irwls.py` was folded into the exception message.

## Checks

- All offline tests (`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`): 5601 passed, 110 skipped, 0 failed.
- Slow tests (`-m 'slow and not network'`): 228 passed. After the last two small changes (`ops/filter.py`, `ldsc_irwls.py`), reran `test/ops test/extension test/contract`: 1490 passed, 21 skipped.
- Regenerated `gwaslab-agent dev manifest`, `dev docs`, `dev skill-ref`; `gwaslab-agent dev check`: manifest, docs, skill-ref and skills all pass.
- `gwaslab-agent dev structure --check`: ok (0 duplicates, 0 dead code).
- `lint-imports`: 8 kept, 0 broken.
- `python test/contract/test_module_map.py --write`: baseline updated.
- Import budget (`GWASLAB_AGENT_PERF=1 pytest test/contract/test_budgets.py`, 3 consecutive runs on an idle machine): 12 passed each time.
- Not run: zensical build, network tests, end-to-end full mode. The L5 row of AUDIT.md was not filled in item by item.

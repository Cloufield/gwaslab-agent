# GWASLab v5 implementation plan

Executes [ARCHITECTURE.md §8](ARCHITECTURE.md#8-migration-order) on branch `version5`.
Each item is one commit (or a short commit series) that leaves the suite at or above the
current baseline. Tick items as they land; record the baseline after each step.

Verification for every item:

```bash
pytest test -n 8 -q -p no:cacheprovider        # compare with the baseline below
```

Baseline history:

| Date | After | Passed | Failed | Errors | Skipped |
|---|---|---|---|---|---|
| 2026-11-17 | v4.2.3 (`main`) | 2043 | 33 | 22 | 95 |
| 2026-11-17 | step 0 | 2060 | 0 | 0 | 133 |
| 2026-11-17 | steps 1–2 | 2095 | 0 | 0 | 133 |
| 2026-11-17 | step 3 | 2113 | 0 | 0 | 133 |

## Step 0 — test markers and environment skips

Every baseline failure is environmental (no `plink2`, `bcftools`, `tabix`/`bgzip`,
`matplotlib-venn`, `griffe`), plus one fixture that reads a `.bim` produced only when
plink2 has run.

- [x] Register markers `network`, `tool`, `extra`, `reference`, `slow`, `snapshot`; `--strict-markers`.
- [x] `conftest.py`: `@pytest.mark.tool("plink2", ...)` skips when a binary is missing.
- [x] Mark plink2 tests (`test_clumping`, `test_process_plink_input_files`), bcftools and
      tabix tests (`test_qc_and_harmonize`), CLI examples needing bgzip/tabix.
- [x] `@pytest.mark.extra(...)` for optional Python packages (`matplotlib_venn`, `griffe`).
- [x] Panel demo fixture reads variants from the committed VCF instead of the generated
      `.bim` (removes a hidden test-order dependency on plink2).
- [x] CLI example reference builder bgzips and indexes with pysam, so only `--sweep-mode`
      (bcftools) still needs a binary.
- [x] Target: 0 failed, 0 errors on a machine without the tools. Record baseline.

## Step 1 — file moves (mechanical)

- [x] Regenerate `map.json` from the appendix (includes `schema/` targets) and re-run the
      move script from a clean tree; the earlier draft in `stash@{0}` predates the
      `schema/` layering and is only a reference.
- [x] `git mv` per the appendix; rewrite imports; empty sub-`__init__.py`.
- [x] `common/package_data.py` (`DATA_DIR`); replace `parents[n]` data paths.
- [x] `sumstats/pickle.py` with `Unpickler.find_class` + `data/legacy_module_map.json`;
      test: `test/test_pickle_legacy.py`.
- [x] Polars twins → `gwaslab/_retired/`.
- [x] Update `pyproject.toml` package data. Baseline unchanged.

## Step 2 — import-linter in report mode

- [x] Contracts for §2 in `pyproject.toml`; `lint-imports` output saved as the violation
      list for step 3.
- [x] `scripts/layer_violations.py` lists direct violating imports (130 after step 1:
      61 are `Sumstats`/`SumstatsPair`/`SumstatsMulti` imports and 15 are meta helpers,
      which go away with the §5.3 function shape in step 5; the other 54 are step 3).

## Step 3 — remove layer violations

Done by three parallel agents (one per layer group), merged into `version5`.

- [x] 3A L0/L1 + extension: build codes → `schema/build`; chromosome tables →
      `schema/chromosomes`; `ChromosomeMapper` → `io/formats/chromosome_mapper`; formatbook
      readers → `reference/tabular`; `get_gtf` → `reference/gene_annotation`; HapMap3 split
      (`reference/hapmap3` loaders, `ops/hapmap3` selection); `with_logging` split into
      `common/decorators` (logging only) and interim `qc/decorators`; formatters →
      `common/formatting`; `extension/gwascatalog` imports only L0.
- [x] 3B L2: `ops/reference_run` → `harmonize/run_plan`; `get_novel` → `analysis/novel`;
      SSF validation → `analysis/validate_ssf`, called from `Sumstats.to_format`;
      `io/sumstats/gsf.read_gsf` returns DataFrame + meta, object built in L4.
- [x] 3C L3: regional-plot LD loading → `ops/ld`; unused upward imports removed.
- [x] Violations 130 → 82; all 82 are `Sumstats`/meta imports handled in step 5.

Carried into later steps:
- `analysis/gwascatalog.gwascatalog_trait` builds a `Sumstats` (the one `import gwaslab`
  left below L5); cycle `sumstats → analysis.novel → analysis.gwascatalog → sumstats`.
  Step 5: return a DataFrame; the `Sumstats`-building wrapper becomes an `api/` function.
- `qc/decorators.with_logging` shares its name with `common/decorators.with_logging`;
  removed when `@op` records steps (steps 4–5).
- `io/sumstats/pickle.py` → `sumstats/pickle.py` with the object split in step 5.
- Pre-existing v4 bug: `viz/plots/mqq.py:408` uses undefined `_mlog10p_series`
  (fixed by the viz rebuild in 8b, or earlier if a test hits it).

## Step 4 — registry, errors, generated CLI

- [ ] `common/errors.py`, `common/registry.py` (`@op` with `needs`, `produces`, `requires`,
      step records), manifest generation, `gwaslab_cli/` generated from the manifest.
- [ ] Decorate existing ops as they are; registry checks in report mode.
- [ ] Generate the v4 manifest once and commit it for the changelog diff.

## Step 5 — copy-on-write, frames, function shape

- [ ] pandas ≥ 2.2, copy-on-write, `common/frames.py`, conversion benchmark.
- [ ] Per group (`io`, `qc`, `harmonize`, `ops`, `viz`, `analysis`): §5.3 shape, §4.1
      parameters, §4.8 consolidation, SQL filter syntax.

## Step 6 — mixins and duplicate removal

## Step 7 — one multi-study class

## Step 8 — polars accelerators; 8a parameter cleanup; 8b viz rebuild with the academic theme

## Step 9 — pipelines, provenance, resume, docs from manifest

## Step 10 — delete dead modules

## Step 11 — split large modules, packaging extras, budget tests

## Step 12 — all checks blocking

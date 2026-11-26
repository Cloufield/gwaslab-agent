# L4 review record (2026-11-26)

L4 of the layer-by-layer review (plan deleted, see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `sumstats/`, `phenotype/`, `api/`, `pipeline/`, to show that workflows are stable.
Four read-only reviews (Sumstats/SumstatsMulti objects, Python API vs. CLI, pipeline and replay, phenotype and tutorials), plus items carried over from L0 and L1. Fixes were split by file across four agents; shared files (remaining sections of `ARCHITECTURE.md`, two places in `docs/CLI.md`, `DataValidationChecklist.md`, logging in `io/sumstats/load.py`, docs in `mixins/io.py`, `viz/plots/power.py`, baselines, generated files, pipeline goldens) were edited by the coordinating reviewer. Each item states its handling:

- **Fixed**: fixed in this layer, with tests (expected values written directly from formulas or inputs, not computed by the code under test).
- **Maintainer decision**: would change existing behavior or a machine contract; the maintainer was asked.
- **To do**: left for later.

## Maintainer decisions (2026-11-26, all as recommended)

| Issue | Decision |
|---|---|
| SumstatsMulti merging studies with different builds (e.g. hg19 and hg38) or different species mismatches on CHR/POS, and build becomes 99 | Raise InputError when known builds differ or species differ (99 is not compared) |
| The output path in the CLI and pipeline JSON reports is `--out` verbatim; `--out fixed.tsv` actually writes `fixed.gsf` | Report the file actually written |
| replay records relative paths, so it fails from another directory; the recorded `out` is replayed verbatim and written into the current directory | Record path arguments as absolute paths; `as_pipeline` rewrites `out` to `${out_dir}/<filename>` |
| `save(fmt="vcf", tabix=True)` after liftover raises OSError because the data is unsorted (the CLIWorkflowExamples workflow also fails) | With tabix, first sort a copy by CHR/POS (bed types then by START), without changing the caller's object |
| After `filter_value_multi` → `to_gsf` → `load_multi`, `merge()` keeps the filter (2 rows); in memory it drops the filter (6 rows) | Keep the behavior; document it in the `merge()` docstring, SumstatsObject.md and multiple-studies.md, and pin it with a test |
| In a pipeline, every multi-study step rebuilds SumstatsMulti from the original inputs, so `run_meta_analysis` after `filter_value_multi` uses unfiltered data | Later steps on the same `on:` set reuse the previous step's multi-study result (consistent with single-input steps modifying in place); checkpoints save it too, so resume can restore it |
| `export_gwas` writes numerically coded categorical covariates (site 1/2/10) as is, PLINK treats them as continuous, inconsistent with the categorical model in `residualize` | Write 0/1 indicator columns `<field>_<level>`, with the same reference level as `residualize` (first after sorting); matches the design columns of patsy `C(site)` |

## sumstats/: objects

- Fixed: a `copy()` shared its `id` and offload file with the original, so `offload`/`reload` read back the other object's data. The copy now has its own `id` and `tmp_path`.
- Fixed: objects read from GSF (and rebuilt from multi-study GSF) did not record manual edits (`_tracking=False`) and had no `mapper`/`chromosomes`, so `liftover` raised AttributeError. Now `sumstats_from_frame` builds these helper objects uniformly and turns recording on.
- Fixed: `gl.load(..., species=X)` reading GSF still built helper objects for human; a multi-study GSF was read by `gl.load` as a single study (columns with `_1` suffix); it now raises InputError and points to `io.load_multi`.
- Fixed: `run_meta_analysis` results lost the species (always homo sapiens) and history; they now carry the species and record this step and its log on the result object (the meta GSF written by the CLI has history). After `merge()` the multi-study meta (build, species, traits, etc.) is refreshed.
- Fixed: `generate_qc_report(verbose=False)` still printed about 61 lines; it is now passed to each step; `test_report.py` was always skipped for a missing data file and now uses `test/raw`.
- Fixed (from L1): GSF `nrows` read the whole file and then truncated; it now reads row groups until it has enough.
- Fixed: every `load_gsf` logged "Path component detected… Creating path" without creating a directory; the log line was removed.
- Fixed: `filelist` for `read_ldsc`/`read_popcorn`/`read_greml` could be empty, giving a header-only table; an empty list now raises UsageError. `read_bed`/`read_bedpe` respect `verbose`.
- Fixed (docs): ARCHITECTURE §7.3 and the anti-pattern table said `copy()` is a shallow copy, but it is a deep copy; §3 said `is_harmonised`/`is_sorted` are computed from step records, but they are stored values (written by harmonize/qc, read by no code); docstrings of `reload`, `offload`, `to_pickle`, `build`, `SumstatsMulti.__init__`, `Sumstats.__init__`, `check_id` (no-op); SumstatsObject.md now states that `history()` appends an `io.history` entry and that `SumstatsMulti.copy()` shares the per-study objects.
- Tests added (from L0): `Sumstats.get_ess(value=...)` and the zero-count case tested through the wrapper, expected values computed by hand (3000, 1000, 0); copy independence, single-study pickle round trip, per-study meta in a multi-study GSF round trip.

## api/ and CLI

- Verified correct: io load/save, qc, set-build, liftover, ops (get-ess, filter-*, hapmap3, lead, top, gc, power, etc.), native clump, multi-study meta and lead, plotting (byte-identical PNGs), raw table input, replay; the two routes give identical results; manifest parameter names, types and defaults match the signatures.
- Fixed: the global `--threads` was never passed to ops with a `threads` parameter (17 of them, e.g. basic_check, harmonize, clump); `gwaslab-agent run --threads` now also fills the pipeline's `threads` parameter (`--set` takes precedence).
- Fixed (error classes): reading a missing file → InputError (was FileNotFoundError, CLI exit code 1 vs. 3 inconsistent); unknown format → UsageError (was KeyError); `save(fmt='nonsense')`, invalid `mode`/`keep` for `remove_dup`, `get_density(window_kb<=0)`, `liftover` with an unknown target build (previously silently became 99 and then tried to download "19to99") → UsageError; `--dry-run` with missing input is InputError (exit code 3), same as a real run.
- Fixed: the CLI could not pass None to optional parameters with non-None defaults (`remove_dup.keep_col` and 5 others); now `none`/`null` means None; choices are case-insensitive (`--mode z` → `Z`). Three functions in `api/reference.py` and `process_vcf_to_hfd5` respect `verbose`.
- Fixed: `plot_power_x` with no swept quantity (default arguments, or only one value per quantity) raised `Categorical categories cannot be null` (`viz/plots/power.py`).
- Fixed: the "Reading columns" log on load was printed in set order, different on every run; it is now in header order. The `save()` docs said `.gsf` is "appended when missing", but the suffix is actually replaced; corrected.
- Fixed (docs): `--style-overrides '{"ylim": ...}'` in CLI.md changed to `axes.ylim`; documented the suffix replacement for sumstats output and `outputs.out`, `none`/`null` and case-insensitive choices, and the error for `--dry-run` with missing input; the `save(out=...)` example in ARCHITECTURE changed to a prefix.
- Tests added: `test_api_cli_parity.py` used to compare only checksums; it now compares column order, build, species and step parameters, and adds tables, values, ops without input, plotting, raw table input and `--threads`; the CLI result of multi-study meta is compared with `SumstatsMulti(...).run_meta_analysis()`.
- To do: `io.read_ldsc` and similar are under the `heritability` group in the CLI, with parameter names inconsistent with the Python route (naming issue, not changed).

## pipeline/ and replay

- Fixed: an unquoted `on:` in hand-written YAML is read by PyYAML as True, so multi-input steps always failed; it is now mapped back to `on`.
- Fixed (validation): a multi-input op without `on` in a multi-input pipeline failed only when reaching that step; it is now rejected before the first step; `version: one`, `params: [a]`, `inputs: [x]`, `op: [a]` used to give ValueError/AttributeError/TypeError, and `checkpoint: "false"` was treated as True; all are now UsageError; input and `io.save` formats are also checked before starting. `needs` is still checked after loading; the doc wording was relaxed.
- Fixed (replay): numpy scalars, Series, ndarray and Index were recorded as placeholders like `'<Series>'` yet marked replayable; they are now converted to values, values that still cannot be recorded are marked non-replayable, and `as_pipeline` stops there with the reason. `params` in `run.json` used to hold only the `--set` values; it now holds all resolved parameters and is written atomically.
- Fixed (tests): golden comparison used to compare only counts of STATUS values, so swaps between rows went undetected; STATUS is now compared row by row. The `qc-standard` and `qc-standard-keep` goldens were regenerated; only the STATUS column was added, all other values are identical to before (checked column by column). Added a liftover pipeline golden (40 positions match direct conversion with the chain file), and corrected the comment "liftover needs a reference file". Replay tests also compare build and meta; in-place `.loc` edits are not recorded (cannot be recorded reliably); the docs state that only `s[...] = …` and assignment to `.data` are recorded, and a test pins this behavior. Added a contract test: swapping STATUS between rows must make the golden fail.
- Fixed: when `infer_build` could not infer (equal match counts for both builds, e.g. no HapMap3 variants) it changed a known build (e.g. 19) to 99 while STATUS still said 19; re-reading the GSF restored 19 from STATUS, so Python and CLI results differed (found by the strengthened API/CLI parity test). Now when inference fails it keeps the original build and warns, consistent with "stays" in the docstring; there is also a separate test.
- To do: `SumstatsMulti` has no `history()`, so multi-study sessions cannot be replayed; chain/reference files picked automatically by liftover and reference ops are not fingerprinted; replay does not check input blake2b or the gwaslab version.

## phenotype/ and tutorials

- Verified correct: rank-based inverse normal transform (including 14 ties and missing values), sex-stratified transform, z-scores, residualization (differs from statsmodels by ≤ 6e-15), median centering, case/control coding, sample alignment, examples on the calculation pages.
- Fixed (tutorial pages; code correct, pages outdated): 01-load format scores (41.839/17.322/15.936), removed the column-name line with nondeterministic order; 02-qc insertion/deletion counts were swapped (checked with `decode_status` and allele lengths: insertions 313+2, deletions 695+1), λ log wording, the STATUS table for the messy file and "19 rows remain"; 03-harmonize changed to 9,816 without rsID after QC; multiple-studies merge gives 13,479,295 rows (13,479,178 shared by all studies, checked independently with pandas), with the example script's assertions changed to match.
- Tests added: the default tests compare the page log block and STATUS table for the messy file (2.7 s); slow tests compare page output for chapters 1 and 2; the full-chapter test compares every digit of the chapter 3 and chapter 8 h2 tables; the MR chapter asserts IVW SE 0.0429, Egger 0.2952/0.1437/0.109. When `GWASLAB_AGENT_TUTORIAL_DATA_DIR` has the GTF, the full-chapter test no longer needs the network marker. Two tests that timed out under load were relaxed to 600 s.
- Kept: the `Catagories` column name in the LDSC result table (the code notes it is a historical column name; renaming would change the output table).
- To do: code blocks in `SumstatsObject.md` have no dedicated doc test (all ran during review).

## Checks

- All offline tests (`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`): 5546 passed, 109 skipped, 0 failed. An earlier run had 1 failure (see the infer_build item above); it passes after the fix.
- L4 slow tests (`-m 'slow and not network and not manual_io'`, sumstats, api, pipeline, phenotype, cli, test_docs_guides): 88 passed; `test/contract -m slow`: 14 passed.
- `gwaslab-agent dev manifest`, `dev docs`, `dev skill-ref`, `dev check`: ok.
- `gwaslab-agent dev structure --check`: ok; the baseline only shrank (`paths:_path` 182→178, `export:_to_format` 182→179, `pipeline.runner:run` dropped below 120 lines and was removed).
- `lint-imports`: 8 kept, 0 broken.
- `test/contract/module_map_baseline.json`: removed `api/reference.py` and `pipeline/spec.py`, which now have tests.
- Separately run by the fix agents: full tutorial chapter (offline, cached GTF) 1 passed; `test/pipeline -m ""` 74 passed.
- Not run: zensical build, network tests, end-to-end full mode (needs data downloads). The L4 row of AUDIT.md was not filled in item by item.

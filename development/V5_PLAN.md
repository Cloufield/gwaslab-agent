# GWASLab v5 implementation plan

Executes [ARCHITECTURE.md §8](../ARCHITECTURE.md#8-migration-order) on branch `version5`.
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
| 2026-11-17 | step 4 | 2147 | 0 | 0 | 133 |
| 2026-11-17 | step 5 | 2138 | 0 | 0 | 129 |
| 2026-11-17 | step 6 | 2146 | 0 | 0 | 129 |
| 2026-11-17 | step 7 | 2091 | 0 | 0 | 129 |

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
      test: `test/compat/test_pickle_legacy.py`.
- [x] Polars twins → `gwaslab_agent/_retired/`.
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
- `analysis/gwascatalog.gwascatalog_trait` builds a `Sumstats` (the one `import gwaslab_agent`
  left below L5); cycle `sumstats → analysis.novel → analysis.gwascatalog → sumstats`.
  Step 5: return a DataFrame; the `Sumstats`-building wrapper becomes an `api/` function.
- `qc/decorators.with_logging` shares its name with `common/decorators.with_logging`;
  removed when `@op` records steps (steps 4–5).
- `io/sumstats/pickle.py` → `sumstats/pickle.py` with the object split in step 5.
- Pre-existing v4 bug: `viz/plots/mqq.py:408` uses undefined `_mlog10p_series`
  (fixed by the viz rebuild in 8b, or earlier if a test hits it).

## Step 4 — registry, errors, generated CLI

Framework first, then three parallel agents registered ops (R1 QC/harmonize/filter,
R2 viz/analysis/io, R3 Pair/Multi + `api/` functions), merged into `version5`.

- [x] `common/errors.py` (exit codes 2–5), `common/registry.py` (`@op` with `needs`,
      `produces`, `requires`, `params_from`), manifest `data/ops_manifest.json`,
      `gwaslab_agent_cli/` generated from it (`gwaslab <group> <op>`, `list`, `describe`, `dev`).
      Step records move to step 9 with provenance.
- [x] 152 ops registered as they are (Sumstats 101, Pair 13, Multi 5, `api/` 33);
      registry checks in report mode (2201 issues, mostly undocumented params, `**kwargs`,
      unsupported types, v4 parameter names).
- [x] v4 manifest committed as `docs/v5/v4_ops_manifest.json` for the changelog diff.
- [x] `gwaslab-agent dev skill-ref` writes `plugins/gwaslab-agent/skills/gwaslab/references/ops.md`.
- [x] The v4 flag CLI keeps `version`, `config` and flag commands until step 9.

Decisions carried into step 5 (from the registration reports):
- `params_from` (transitional bridge for `**kwargs` methods) leaks parameters the method
  fills itself (`assign_rsid.path`, `plot_sankey.data`, `read_pipcs.output_prefix`,
  `run_susie_rss*.filepath/study`); R3 hides them with a `_params_without` stand-in in
  `sumstats/pair.py`. Replace both with explicit signatures, or a `params_exclude=` field.
- Ops that store results on the object and return None (`stacked_mqq`, `clump_pair`,
  `run_*`, `read_pipcs*`, `plot_miami` without `save`) must return their table, figure or
  files. Tuple returns (`simulate_*`, `compare_effect`, `plot_track`, `plot_arc`,
  tuple-returning tables) get one convention. Ops that need earlier in-memory state
  (`to_coloc`/`to_mesusie`, pipcs, associations, finemapping) need a file handoff.
- `to_format`/`to_gsf` take `path`, not `out`, so `outputs` comes back empty.
- `config` ops (`set/get_default_directory`) are unreachable from the v5 CLI because
  `config` still routes to v4; move them to `reference` or route `config <op>` to v5.
- API functions keep positional first parameters for compatibility; §4.1 keyword-only
  breaks `get_path("x")` etc. — decide with the 5.0 compatibility notes.
- Naming: `check_format(path)` takes a format name (`fmt`); `download_*` output
  value vs files; group placement of `infer_build` (ops) and `lookup_status` (qc);
  `check_sumstats_qc_status`/`validate_meta` become value ops or leave the registry.
- Consolidation for step 6: `plot_miami` (Pair) vs `plot_miami2`; `compare_af` vs `plot_daf`.
- v4 bugs found: `get_top` calls `_get_signal_density2(insumstats=)`;
  `SumstatsMulti.get_lead` passes `id=` (takes `variant_id`); Pair/Multi merge fails on NA
  alleles ("boolean value of NA is ambiguous"); GSF round-trip makes EA/NEA
  `string[python]`, breaking `normalize_allele`; `strip_snpid` KeyError on `NEA`;
  `filter_flanking_by_id` with a missing id raises `KeyError(None)`; `get_density` drops
  `**kwargs`.

## Step 5 — copy-on-write, frames, function shape

- [x] pandas ≥ 2.2, copy-on-write, `common/frames.py`, conversion benchmark
      (`benchmarks/bench_frames_conversion.py`). Result on 10M rows: object strings
      to_polars 0.86 s + to_pandas 2.63 s, 0.8 GB peak; `string[pyarrow]` 0.15 s + 0.37 s,
      no extra allocation; frame 2.04 GB vs 0.81 GB. Decision: SNPID and rsID become
      `string[pyarrow]` (with the `load` accelerator, step 8); EA/NEA stay categorical.
- [x] Per group (`io`, `qc`, `harmonize`, `ops`, `viz`, `analysis`): §5.3 shape, §4.1
      parameters, §4.8 consolidation, SQL filter syntax. Five parallel agents, one per
      group (io+harmonize together), merged into `version5`.
      - Layer violations 82 → 8; the 8 left are `SumstatsPair`/`SumstatsMulti` imports in
        `analysis/` (mtag, multisusie, r/coloc, r/hyprcoloc, r/twosample_mr, r/ccgwas) and
        `viz/` (stacked_regional, lead_overlap), removed by step 7.
      - Ops 152 → 133; manifest issues 2201 → 164, all on Pair/Multi ops (step 7).
      - Consolidated: filters (`filter_value` SQL, `filter_region`, `filter_flanking`,
        `filter_variants`); `x`/`x2` harmonize pairs (newer bcftools-sweep implementation
        kept); `infer_eaf_from_maf*` → `qc.fill_data(cols=["EAF"])`; `to_format`/`to_gsf` →
        `io.save` (plain wrappers kept); `run_susie_rss2` → `run_susie_rss`;
        `align_with_template` → `align_to_template`; `anno_gene` → `annotate_genes`;
        `abf_finemapping` → `run_abf_finemapping`.
      - Filters and every `sumstats` op mutate and return `self`; `inplace` is gone.
      - Viz ops take `out` and `style_overrides` (transitional pass-through until 8b) and
        return a `Figure`; table ops take `out` and return a DataFrame.
      - Bugs fixed on the way: `strip_snpid` KeyError, GSF EA/NEA dtype and numpy-scalar
        meta serialisation, `get_top` call, `get_density` kwargs, `SumstatsMulti.get_lead`
        `id=`, PRS indentation and allele match, scdrs/magma names, gwascatalog distance
        check, `_assign_rsid` lookup mode, infer_build NaN handling.
      - Behaviour changes for the 5.0 notes: harmonize always uses the bcftools sweep;
        `assign_rsid` matches by position and alleles, not SNPID; region bounds inclusive;
        HLA is chr6:25–34 Mb; `ADJUESTED_SNPR2` → `ADJUSTED_SNPR2`; `simulate_*` return a
        Sumstats with causal ids in meta; `plot_daf`, `plot_sankey`, `compare_effect` return
        only the figure.
      - Left for later: hidden-fix sites in viz (`_quick_fix*`, 8b); `qc/decorators.py`
        interim module still imported by 29 modules (step 6); `how` argument ignored by the
        hapmap3 selection in ldsc/prscs ops (8a); docs/*.md still show v4 calls (step 9);
        pre-existing undefined names in `viz/components/phenogram.py` (`top`, `bottom`) and
        `viz/plots/mqq.py` (`_mlog10p_series`) (8b).

## Step 6 — mixins and duplicate removal

- [x] `Sumstats` split into `sumstats/mixins/{io,qc,harmonize,ops,analysis,viz}.py` by
      `@op` group (AST split; viz plot helpers and `to_format`/`to_gsf` follow their
      group). `sumstats.py` 4495 → ~620 lines: construction, properties, meta, copy,
      pickling. Op discovery walks the MRO, so qualnames stay `Sumstats.<op>`.
- [x] Duplicates: harmonize `x2` pairs and `run_susie_rss2` were done in step 5;
      `mesusie2` → `analysis/r/mesusie` (older one deleted); PRS-CS keeps
      `prscs_mcmc_gtb` + `prscs_gigrnd` (the default path) and drops the `mcmc2`/`debug`
      switch with `prscs_mcmc_gtb2`/`prscs_gigrnd2`.
- Moved to 8a: `qc/decorators.with_logging` (column, dtype, species checks plus meta
  steps) is still used by 14 analysis/viz modules; each package switches to
  `common/decorators.with_logging` + op `needs` in its 8a parameter-cleanup commit.

## Step 7 — one multi-study class

- [x] `ops/merge.merge_studies(frames, *, names, keep_all_variants)`: key union (or
      intersection) built once in polars (CHR, POS, sorted allele set; rows with NA
      alleles/positions never match), studies aligned to the first study carrying each
      variant with `harmonize/casting` + `flip_allele_stats`, one lazy polars join on the
      key index, suffixes `_1`…`_N`. N = 2 reproduces the v4 Pair merge column for column on
      the test fixtures (only difference: `STATUS_1` is NA for variants absent from study 1,
      v4 copied study 2's STATUS); `test/raw/target_sumstats.tsv` (NA alleles) now merges
      (v4: `TypeError: boolean value of NA is ambiguous`).
- [x] `SumstatsMulti(studies, *, names=None, keep_all_variants=True)` from
      `sumstats/multi_mixins/{multi,ops,analysis,viz}.py`; `.data` wide table, `.studies`
      component `Sumstats`. Pairwise ops (`n_inputs=2`) raise `UsageError` for N ≠ 2.
      Every op has a keyword-only signature, NumPy docstring, `out` for outputs; no
      `params_from`/`name=`/`**kwargs`. coloc-SuSiE computes its LD itself; MESuSiE and
      MultiSuSiE take the `filelist` of `analysis.calculate_ld_matrix_multi`; the stacked
      plot takes a `pipcs` table path; `read_pipcs_pair` is gone.
- [x] `to_long`, `gl.load_multi` (`io.load_multi`, globs, single multi GSF), multi GSF
      (ARCHITECTURE §3), CLI `--in` with one multi GSF or N GSFs, `save_output` for
      `output="multi"`.
- [x] Deleted `SumstatsPair`, `SumstatsSet`, `SumstatsT`, `Sumstatsp`, `_retired/`,
      `engine=`; pickles of the removed classes raise `InputError` with a rebuild hint.
      `api.viz.compare_effect` / `plot_miami2` (path inputs) replaced by multi ops.
      - Layer violations 8 → 0; manifest issues 0; ops 133 → 135.
      - Op ids: `analysis.clump_pair` → `analysis.clump_multi`; `ops.filter_value_pair` →
        `ops.filter_value_multi`; `ops.run_meta_analysis_pair`/`_multi` →
        `ops.run_meta_analysis`; `analysis.run_multisusie_rss_pair`/`_multi` →
        `analysis.run_multisusie_rss`; `viz.compare_af` → `viz.plot_compare_af`;
        `viz.compare_effect` (api) → `viz.plot_compare_effect`; `viz.plot_miami2` (api) →
        `viz.plot_miami`; `viz.stacked_mqq` → `viz.plot_stacked`; `analysis.read_pipcs_pair`
        removed. New: `multi.merge`, `multi.to_long`, `io.load_multi`,
        `analysis.calculate_ld_matrix_multi`, `analysis.run_meta_regression`,
        `viz.plot_effect_multi`.
      - Behaviour changes for the 5.0 notes: every study column is suffixed (v4 left some
        unsuffixed); `STATUS_i` NA where study `i` lacks the variant; rows sorted by CHR, POS;
        `N_i`/`STATUS_i` Int64; duplicate study names get `_<i>`; group name is the names
        joined by `_`; `filter_value_multi` mutates and returns `self`; meta `objects` →
        `studies`; MR takes an `instruments` table instead of `clump=True`; CC-GWAS takes
        explicit case/control counts (prevalences and LDSC values default from the studies).
      - Done at merge: `pipeline/runner.py` builds `SumstatsMulti` from `on:` (or takes one
        multi GSF input) — test `test_pipeline_multi_steps`; `gwaslab_agent_cli/cli.py` went with
        step 9. Left: `plot_stacked_mqq` treats keys ending in a digit as per-panel keys (the op drops the
        `ytick3` default; 8b); docs/*.md still show Pair/Set calls (step 9).
      - Tests: Pair/Set tests ported to `test/sumstats/test_multi_pairwise.py` (N = 2, N = 3,
        `to_long`, multi GSF round trip, wrong-N `UsageError`, removed-class pickle) and
        `test/sumstats/test_multi_cli.py` (2 and 3 GSF inputs, multi GSF); polars-only tests
        (`test_meta_analyze_polars`, `test_meta_analyze_consistency`, `preformatp` cases)
        deleted with `_retired/`. Suite 2146 → 2091 passed, 0 failed.

## Step 8 — polars accelerators; 8a parameter cleanup; 8b viz rebuild with the academic theme

### 8 polars accelerators (§7.1 rows)

Gate per function: ≥ 2× end-to-end (both conversions included), peak memory ≤ 1.5× the
input, identical output. Benchmark: `benchmarks/bench_polars_accelerators.py` (synthetic
sumstats from `benchmarks/_synthetic.py`: realistic SNPID/rsID/allele/CHR strings, random
row order, ~30% `chr` prefixes, X/Y/MT labels, junk contigs, `_` separators, NA strings,
lowercase and non-ACGT alleles, 5% indels, 1% duplicated CHR/POS). Each run is a fresh
process; time is best of 3 at 1M, one run at 10M, after a warm-up call; peak memory is the
increase of the process footprint (`phys_footprint`, sampled every 1 ms) over the input
frame size (`memory_usage(deep=True)`; for `load`, the loaded frame). Output equality:
`test/qc/test_fix_sumstats_polars.py` against the frozen pandas
copy `test/qc/_fix_sumstats_pandas_ref.py` (rows, index,
dtypes, values and log messages; categorical columns compared by value, since the pandas
code builds categories from a Python set). Machine: Apple silicon, 10 cores, 32 GB.

| Function | Rows | pandas | polars | Speedup | Peak pandas / polars (× input) | Decision |
|---|---|---|---|---|---|---|
| `schema/dtypes` `quick_convert_datatype` + `check_datatype` | 1M | 0.13 s | 0.11 s | 1.2× | 0.00 / 0.54 | stays pandas |
| | 10M | 1.23 s | 2.00 s | 0.6× | 0.00 / 0.48 | |
| `qc/fix_sumstats` `fix_chr(remove=True)`, dirty CHR | 1M | 0.60 s | 0.14 s | 4.3× | 1.16 / 1.18 | polars |
| | 10M | 16.3 s | 2.55 s | 6.4× | 1.56 / 0.95 | |
| `fix_chr`, clean Int64 CHR | 1M | 0.14 s | 0.03 s | 4.5× | 0.45 / 0.48 | |
| | 10M | 2.43 s | 0.42 s | 5.8× | 0.43 / 0.29 | |
| `sort_coordinate` | 1M | 0.29 s | 0.10 s | 2.9× | 0.70 / 1.00 | polars |
| | 10M | 5.94 s | 2.30 s | 2.6× | 0.53 / 0.55 | |
| `fix_allele` | 1M | 0.25 s | 0.08 s | 3.1× | 0.18 / 0.99 | polars |
| | 10M | 2.58 s | 0.91 s | 2.8× | 0.17 / 0.56 | |
| `remove_dup` (default `dm`, keep first by P) | 1M | 1.38 s | 0.63 s | 2.2× | 2.73 / 4.26 | stays pandas |
| | 10M | 17.5 s | 9.44 s | 1.9× | 3.19 / 3.78 | |
| `fix_id` (checks only, default) | 1M | 0.92 s | 0.14 s | 6.7× | 1.31 / 0.92 | polars |
| | 10M | 9.28 s | 1.35 s | 6.9× | 1.39 / 0.80 | |
| `fix_id(fixchrpos, fixeanea, fixsep, fixprefix, fixid)` | 1M | 1.54 s | 0.24 s | 6.5× | 1.42 / 1.15 | |
| | 10M | 17.1 s | 2.17 s | 7.9× | 1.65 / 0.97 | |
| `normalize_allele` (after `fix_chr` + `fix_allele`) | 1M | 0.041 s | 0.040 s | 1.0× | 0.00 / 0.17 | stays pandas |
| | 10M | 1.00 s | 0.72 s | 1.4× | 0.00 / 0.20 | |
| `io/sumstats/load` `_preformat`, plain TSV (× loaded frame) | 1M | 1.29 s | 0.29 s | 4.5× | 2.78 / 3.04 | stays pandas |
| | 10M | 9.07 s | 2.45 s | 3.7× | 2.18 / 2.61 | |
| `load`, gzip TSV | 1M | 1.57 s | 0.61 s | 2.6× | 2.74 / 2.99 | |
| | 10M | 26.0 s | 13.6 s | 1.9× | 1.97 / 2.54 | |

- `schema/dtypes`: the checks read only `df.dtypes`; the casts are one `astype` per column
  (object → `string[pyarrow]`, text → `Int64`) that pandas runs in C, so the conversion to
  polars and back costs as much as the cast. The rejected candidate stays in the benchmark
  (`_quick_convert_polars`). Canonical dtype switch done here: SNPID and rsID are
  `string[pyarrow]` (`Datatype` and `ValidDtypes` in `reserved_headers.json`); EA/NEA stay
  categorical. `dtypes.dtype_names`/`is_valid_dtype` match storage-qualified names, so
  `"string"` still accepts both storages for the other text columns. `load` (from text or
  a DataFrame), `fix_id` and the GSF reader return the canonical dtype; other producers of
  SNPID (harmonize, merge) are unchanged and only trigger the `check_datatype` warning.
- `remove_dup`: the pandas version logs the shape and memory of every intermediate table
  (sorted by P, then after each duplicate rule), so the candidate computes the duplicate
  masks with polars and still takes the rows in pandas; those takes dominate in both, and
  the polars key frames push peak memory over the gate. It keeps its pandas body and now
  re-sorts through the polars `sort_coordinate`. Candidate: `benchmarks/_rejected.py`.
- `fix_id`: SNPID, rsID and STATUS go to polars (NA strings, format checks, extraction of
  CHR/POS/NEA/EA, separators, prefix, allele swap, STATUS digit 3); CHR/POS/EA/NEA are still
  written by pandas `.loc` so their dtypes behave as before, and the `fixid` branch (building
  SNPIDs from CHR/POS/NEA/EA) stays pandas. The first version used `(?i)` patterns and a
  nested `when/then` STATUS chain and missed the gate (1.7×, peak 2.9×); spelling the
  case-insensitive classes out (`[cC][hH][rR]`, `[ACGTacgt]`, `^[rR][sS]`) and applying the
  STATUS steps one at a time (`_pl_status_steps`) brought it to the numbers above.
- `normalize_allele`: only variants whose STATUS digit 5 is 4 or 5 (indels not yet
  normalized; 2 116 of 1M synthetic rows) are trimmed, so the pandas function is a STATUS
  mask plus a small subset write-back. The candidate (`benchmarks/_rejected.py`: mask and
  trimming in polars, same write-back) returns the same frame on the fixtures and synthetic
  data but has nothing to win. Peak "0.00" means the footprint did not grow measurably
  (the allocator reused freed pages), here and in the other rows.
- `io/sumstats/load` (stays pandas): the candidate (`benchmarks/_rejected.py`,
  `_read_table` + `preformat_polars`) parses with `pl.read_csv` (column projection,
  multithreaded, gzip) and hands pandas the columns `pd.read_table` would have built
  (pandas' int64/float64/object inference incl. numbers with spaces, sorted string
  categories for EA/NEA, python `string` CHR, `Int64` STATUS; SNPID/rsID straight to
  `string[pyarrow]`), with `pd.read_table` for options it cannot express (regex
  separators, `comment`, non-leading skiprows, numeric `na_values`, non-gzip compression,
  non-UTF-8, booleans, blank lines, empty results) and on any polars error. It passed 41
  equality cases (test/raw, synthetic tsv/gz, edge files) against pandas with
  `float_precision="round_trip"`, but fails the gate three ways: (1) gzip at 10M is 1.9×
  (single-threaded decompression of the whole file dominates); (2) peak memory is 2.5–3.0×
  the loaded frame, ~10–20% above pandas' own 2.0–2.8× (the polars frame and the pandas
  columns built from it coexist), and above the 1.5× bound (which pandas' reader does not
  meet either); (3) output is not identical: polars parses floats exactly, while pandas'
  default parser keeps ~17 digits after the decimal point, so values below 1 differ by up
  to ~1e-12 relative (2.3503449140926946e-04 is read as 2.350344914092e-04). Plain-text
  loading was 3.7–4.5× faster, so this is worth revisiting if the memory rule for readers
  is relative to pandas and the round-trip float change is accepted (the in-module version
  also kept the load log identical through a `quick_convert_datatype(logged_as=...)` hook,
  since SNPID/rsID no longer arrive as object).
- Deferred (user decision 2026-11-17): the polars `load` candidate is kept in
  `benchmarks/load_candidate/` and not pursued further until the rest of v5 is done.

### 8a parameter cleanup

Scope of this pass: `analysis`, `harmonize`, `ops`, `extension`, `common` (without
`registry.py`), `sumstats` (without the two viz mixins), `pipeline`, `api`, `gwaslab_agent_cli`
(`qc`, `io`, `schema`, `viz` are done in their own passes). One commit per package.
ruff `B006,B008,E722,BLE001,T201,TID252,F403,F821,F401`, before → after:

| Package | Before | After | Main changes |
|---|---|---|---|
| `ops` | 5 | 0 | unused imports; `merge._key_frame` annotated `pl.DataFrame` with polars out of scope |
| `pipeline` | 1 | 0 | step validation catches `DependencyError` |
| `gwaslab_agent_cli` | 1 | 0 | top-level guard kept (`noqa`, every failure is one JSON result) |
| `sumstats` | 12 | 0 | `_update_meta` requires `log`; `summarize` lost its column-name parameters; specific excepts |
| `harmonize` | 24 | 0 | column-name parameters removed from 15 internal functions; HDF5 rsID→CHR:POS merge no longer swallows every error |
| `common` | 28 | 0 | tool helpers require `log`; `_path(log=None)`; stray/debug prints removed; `Log` prints `noqa` |
| `analysis` | 132 | 0 | `common.decorators.with_logging`; required `log`; `windowsizekb` → `window_kb`; runner excepts narrowed |
| `extension` | 41 | 0 | vendored `ldsc/*`, `multisusie/susiepy*` get per-file ignores; LDSC rg error-handler bug fixed |
| `api` | 0 | 0 | — |

- Blind excepts that remain are top-level guards (subprocess runners, tool probes, network
  fallbacks, per-locus loops, validators) and carry `# noqa: BLE001 — <reason>`.
- `analysis` no longer imports `qc/decorators.py`; columns are the ops' `needs` (already
  declared), `_get_novel`/`_infer_ancestry` normalise `build` themselves. The qc decorator's
  hidden dtype fixing no longer runs inside analysis. Remaining importers of
  `qc/decorators.py` are inside `qc/`.
- Ops: `how` removed from `run_prscs` and the four `estimate_*_by_ldsc` ops — it was
  ignored; HapMap3 selection always keeps the matched rows (tests added).
- Column-name parameters kept because a caller renames: `_clump(p, mlog10p)` (multi clump
  passes `P_1`), `ops.signals.get_lead(p_col, mlog10p_col)` (suffixed and viz callers);
  `id_use`/`id_to_use`/`keep_col` select a column, they do not rename one. The worker
  `harmonize.merge_chrpos` still takes `status, chrom, pos` positionally from its task tuple.
- No P-cutoff `threshold` left in these packages (remaining `*_threshold` are LD r² or MAF).
- Bugs fixed: LDSC rg `traceback.format_exc(ex)` (TypeError in the handler aborted the run);
  `log=Log()` defaults shared one `Log` across calls (`_path`, tool checks, SSF validation).

### 8c test speed (inserted 2026-11-17, before merging the 8b.2 branches)

- [x] Profiled the suite: the long tail was integration tests, and `viz report` alone took
      55 s on 13 rows because every regional plot re-read the 2.6M-row Ensembl GTF and
      converted each row's chromosome with a Python call (30M calls).
- [x] `ChromosomeMapper` Series conversions run once per distinct value (`_map_unique`).
- [x] GTF attribute parsing is vectorised in polars (identical output; full file 93 → 61 s).
- [x] Default Ensembl gene table: a `<gtf>.genes.parquet` sidecar written once (6.7 s,
      10 MB, file order kept) and read per chromosome with predicate pushdown
      (1.5–2.5 s → < 15 ms per chromosome; identical rows). `viz report`: 55 → 7 s.
- [x] `--dist worksteal`; `slow` marker from `test/slow_tests.txt` (98 tests ≥ 2 s);
      `scripts/update_slow_tests.py`; timing log no longer flushes per test; polygenic
      simulation test 15 → 5 seeds (each seed re-reads the VCF).
- Result on an idle machine: full run 2564 passed in 174 s (was 625 s under load, ~10 min
  typical); quick run `-m "not slow"` 2467 passed in 40 s.
- Left: CLI integration tests pay ~1.5 s interpreter + `import gwaslab_agent` per command
  (lazy imports in `gwaslab/__init__` and the viz mixins after the 8b.2 merges, step 11).

### 8d design goal 12 audit (2026-11-17)

Places that assume human, one build, one ancestry or GWAS-only data
([ARCHITECTURE §1](../ARCHITECTURE.md#1-design-goals) goal 12). Done so far:
`Chromosomes.xymt_numbers()` (sex/MT numbered after the last autosome), and species-aware
λGC, `exclude_sexchr`, `chrom_as_number` and QQ λ (c15ccb4f).

**Species: wrong results for non-human data** (human stays the default)

- [x] `parse_region(region, species)` reads the species' names (`Z:1-100` -> 29 for
      chicken; an unknown name is an `InputError`); `filter_region`, `search_variants`,
      `get_ld_matrix_from_vcf`, `_normalize_region` take `species`. `Sumstats.species` and
      `SumstatsMulti.species` (human when unset) feed every facade call.
- [x] Number -> name uses the species in `auto_check_vcf_chr_dict`, `read_track`,
      `read_gene_table`, `read_vcf_region`, `track_features`/`arcs_table`
      (`_region_chrom`), `plot_gwheatmap`; layouts pass the species of their first
      `Sumstats`.
- [x] `read_gtf(species=)` maps seqnames with the species' `ChromosomeMapper`.
- [x] `schema.chromosomes.require_human(species, op)`: HapMap3/LDSC, PRS-CS,
      `infer_build`, `infer_ancestry`, MR-MEGA and `annotate_genes` without `gtf_path`
      raise for non-human studies; the default Ensembl gene track is skipped with a warning.
- [x] `reserved_headers` and viz docs say the 23/24/25 numbering is human.
- Left on purpose (human references by definition): `reference/gene_annotation`,
  `reference/common_data` recombination maps, `ops/signals` RefSeq lookup,
  `harmonize/liftover` chains, `process_h5`, `validate_ssf`, `gwascatalog`.
- [x] Unknown species names raise (2026-11-19): `schema.chromosomes.canonical_species` reads
      `Mouse`, `gallus_gallus` and `None` (human) and raises `InputError` with the known
      names otherwise; `Sumstats(species=)` checks it before reading the file and stores the
      canonical name.
- [x] Bundled human data per option (2026-11-19): `require_human(species, op, **options)`
      raises only for the options that are on. `get_novel(efo=)` (GWAS Catalog) and
      `get_novel(anno=True)`; `filter_variants(kind="hla"|"hapmap3")`; `save(hapmap3=,
      exclude_hla=)`; `calculate_ld_matrix`, `extract_ld_matrix`,
      `calculate_ld_matrix_multi` with `exclude_hla`; `plot_phenogram` without
      `cytoband_path`. `get_novel(known_path=)` works for any species. `run_magma` has
      `exclude_hla=True` by default, so for other species it skips the chr6 HLA region with
      a warning.
- [x] Phenogram (2026-11-19): `chrom_name`, `chromosome_table`, `chromosome_bands`,
      `phenogram_hits` and `plot_phenogram` take `species` (autosomes, sex chromosomes and
      their numbers from `Chromosomes`: chicken draws 1-28 and Z/W, with Z = 29); the facade
      passes the study's species.

**Build: unknown build silently becomes hg19**

- [x] Facade fallbacks removed (`_plot_build` returns None for an unknown build; multi
      `get_lead`, hyprcoloc and `plot_panels` pass the study build as it is). Only the
      steps that need a build fail: `annotate_genes` (gene labels, `anno=True`) raises
      "needs the genome build"; phenogram cytobands and bundled PAR/high-LD regions raise
      for builds other than 19/38; VCF export raises without contig headers; AlphaGenome
      layout entries need `build:`.
- [x] Core defaults: viz plots, panels, `get_lead`/`get_top`/`annotate_genes` and
      `compare_effect_table` take `build=None`; `get_high_ld`, `get_par`,
      `get_recombination_rate`, `get_chain`, `get_gtf`, `_get_novel`, `_run_magma` require
      it; export defaults to unknown.
- [x] Simulations default to build `99` (unknown) instead of 38 (region) / 19 (genome).

**Ancestry: recorded, never used**

- [x] Declared ancestry: `gl.load(ancestry=)` / `Sumstats(ancestry=)` store
      `meta["gwaslab"]["ancestry"]`; `Sumstats.ancestry` is the declared superpopulation,
      else the inferred one (`infer_ancestry` writes a population code, mapped through
      `schema/ancestry`), else None. Population codes live in `schema/ancestry` only.
- [x] `"auto"` reference panels: `harmonize(ref_infer=)`, `infer_strand`/`check_af`/
      `infer_af(ref_name=)`, `plot_region(ld_vcf=)`, `plot_ld_block(vcf_path=)`,
      `get_ld_matrix_from_vcf`, `calculate_ld_matrix(vcf=)`, `clump(vcf=)` and
      `plot_stacked(ld_vcf=)` (per study) resolve `"auto"` to the downloaded
      `1kg_<anc>_hg<build>` panel (`reference.ancestry.population_panel`); unknown ancestry,
      unknown build or a missing download raise. Explicit paths work as before; nothing
      downloads on its own.
- [x] Multi-study `"auto"` (2026-11-19): `clump_multi`, `extract_with_ld_proxy` and
      `run_coloc_susie` take `vcf="auto"`, the panel all studies share (one ancestry and build,
      else `InputError`); `calculate_ld_matrix_multi(vcf=["auto"])` gives each study its own
      panel, and an `"auto"` entry next to paths resolves only that study. MR-MEGA PCs come
      from the studies' EAF, not a VCF: nothing to resolve.
- [x] LD scores `"auto"` (2026-11-19): the original Alkes Group 1000 Genomes sets, EUR and EAS
      only (`reference.ancestry.ld_score_panel`). `estimate_h2_by_ldsc` and
      `estimate_rg_by_ldsc` take `ref_ld_chr="auto"` / `w_ld_chr="auto"` (rg: all traits of
      one known ancestry); partitioned and CTS h2 take `w_ld_chr="auto"` (their `ref_ld_chr`
      are annotation sets). gwaslab does not download LD scores: users download them (EUR:
      `eur_w_ld_chr`, e.g. Zenodo 8182036; EAS: `eas_ldscores`) and register the extracted
      folder with `gl.add_local_data("1kg_eur_ldscores" | "1kg_eas_ldscores", "<folder>/")`.
      `download_ref` still extracts archives (`common.download.unpack`, members outside the
      folder refused) and records the folder. MTAG `ld_ref_panel` stays a path.

**Trait**

- [x] `trait=` of `gl.load` / `Sumstats` was dropped (the loader read it as an unused
      column name); it is now `meta["gwaslab"]["trait"]` (and the SSF `trait_description`),
      read through `Sumstats.trait`. `SumstatsMulti` names studies by trait when every
      study has a distinct known trait, else by study name (`multi.study_labels`, also the
      default LDSC rg names); its meta lists `traits`.

**Modality: GWAS only**

- [x] One column for the molecular phenotype: `TRAIT` (the tensorQTL formats already map
      `phenotype_id` to it); no second `PHENO_ID`. With a `TRAIT` column, `remove_dup`
      keys on (variant, TRAIT) and `get_lead` clusters per TRAIT.
- [x] `SumstatsMulti` raises for a study with several TRAIT values (one phenotype per
      study; `filter_value(expr="TRAIT == '...'")` first) instead of a many-to-many merge.
- [x] Tissue / cell type is per-study metadata (2026-11-19), not a column: eQTL Catalogue files
      (formats `eqtl_catalogue`, `eqtl_catalogue_permuted`, `eqtl_catalogue_susie`, added from
      its `tabix/Columns.md`) and GTEx files hold one tissue each, which only the dataset
      metadata names. `gl.load(tissue=)` / `Sumstats(tissue=)` -> `meta["gwaslab"]["tissue"]`,
      `Sumstats.tissue`; `SumstatsMulti` meta lists `tissues`, and study labels are
      `trait_tissue` when one trait (gene) is in several tissues.
- [x] `study_type` (2026-11-19): `study_type=` or the format's `meta_data.study_type` (`QTL`
      for the tensorQTL and eQTL Catalogue formats), `Sumstats.study_type`; `SumstatsMulti`
      meta lists `study_types`. No default reads it yet: where QTL and GWAS differ (grouping),
      the ops key on the TRAIT column the QTL formats carry.
- [x] Grouping by TRAIT (2026-11-19): `get_top` clusters per TRAIT like `get_lead`;
      clumping runs PLINK once per TRAIT (`_clump` around `_clump_one`; raw results get
      TRAIT). Novelty compares each lead row with the known loci, so leads per TRAIT stay
      apart already; coloc helpers run on `SumstatsMulti`, which takes one phenotype per study.

### 8b viz rebuild

Audit of `viz/` on 2026-11-17 (after step 3): 50 modules, ~25 700 lines, still v4
structure under `plots/` and `components/`; none of `prepare/`, `layers/`, `layout/`,
`themes/` exists yet.
- `_mqqplot` 196 parameters; `_plot_trumpet` 68, `_plot_phenogram` 64, `set_plot_style` 60,
  `_plot_regional` 59. `mode` branches: mqq 23, manhattan_like 22, trumpet 19,
  compare_effect 18, stacked_regional 15.
- 98 distinct `*_kwargs` names (`fig_kwargs` ×253, `save_kwargs` ×207,
  `scatter_kwargs` ×170); `params.txt` 6 055 + `params_registry.txt` 2 415 lines + 
  `components/params.py` 1 221 lines.
- `_quick_fix*` called from 5 plots (mutates input); colour hex and `fontsize=` literals in
  ~15 modules; `style_options.py` sets global `rcParams`.
- `plots/mqq.py` is the hub: imports regional, qq, density, manhattan_like,
  manhattan_mode, and re-exports 15 `manhattan_like` helpers; trumpet, miami,
  credible_sets, phe_heatmap, stacked_regional and `components/panel.py` import from it.
- `components/panel.py` imports `plots.*` (components ↔ plots cycle with `stacked_panel`).
- 10 imports of L4 `Sumstats` (only `isinstance` / `.data`); `stacked_regional` loads
  pickles; regional, track, arc, ld_block read gtf/bed/bigwig/bedpe inside the plot.
- Dead: `plots/template.py`, `components/property.py`.

8b.0 — mechanical cleanup, no visual change (may land before step 8):
- [x] Delete `plots/template.py`, `components/property.py` (step 10).
- [x] Plot functions take DataFrames; L4 mixins unwrap `Sumstats`; drop `viz → sumstats`
      imports. No viz → sumstats import was left after step 3; the remaining duck-typed
      `.data` unwraps (ld_block, stacked_panel pipcs, lead_overlap) moved out:
      `Sumstats.Panel` unwraps `pipcs_raw`/`sumstats`, `gl.plot_lead_overlap` passes
      `.data` plus per-study build and study names. `layer_violations.py` total 0.
- [x] File reading moves to the op layer; plots receive loaded data. Finished in 8b.2/8b.3
      (`cecb4aee`, `55d762ce`, `8ddeb92b`): no file reading is left under `viz/plots`,
      `layers`, `panels` or `prepare`, and no `TODO(8b.2)` remains. Earlier notes: done for track
      (GTF/BED/bigBed/bigWig) and arc (BEDPE): readers in `io/formats/tracks.py`
      (`read_track` → `TrackData`, `read_arcs`); `plot_panels` loads each panel's file
      (`_load_panel_file`) and passes `track=`/`bedpe=`; `plot_track(track_path=...)` /
      `plot_arc(bedpe_path=...)` still accept a path (TODO 8b.2). Left with `TODO(8b.2)`:
      regional GTF + recombination map (`plots/regional.py`, reached only through
      `_mqqplot`'s registry-filtered params), chromatin files
      (`components/chromatin.py`), phenogram cytobands (`plots/phenogram.py`). The
      stacked_regional pickle loading was already gone; its unused `get_gtf`/`allel`
      imports are removed.
- [x] `manhattan_like` helpers to a neutral module: `components/manhattan_helpers.py`
      (legacy map updated); mqq no longer re-exports them; credible_sets, phe_heatmap,
      trumpet import from there. Plots still importing `_mqqplot` itself (miami,
      stacked_regional, phe_heatmap, stacked_panel) are 8b.2 work.
- [x] Break `components/panel.py → plots.*`: `components/panel.py` holds a
      `register_panel_type` registry, filled by `plots/stacked_panel.py`; no
      `components → plots` import is left.

8b.1 — foundation, before migrating any plot (needs `@op`/`needs` from steps 4–5):
- [x] `themes/academic.yaml` (every key), `presentation.yaml` (size keys only, checked),
      `style_schema.yaml` (dotted keys, types); `themes.resolve_style(style, overrides)
      -> Style` (UsageError on unknown theme/key/type with closest keys);
      `themes.style_context()` = `plt.rc_context` (test: rcParams unchanged after).
      `gwaslab-agent list styles` lists themes (read without importing gwaslab).
      `viz/themes/*.yaml` is package data.
- [x] `layout/figure.py` (`figure_size`, `make_figure` → `Figure` + gridspec, mm, no
      pyplot state; `add_panel_labels`), `layout/save.py` (`save_figure(fig, out, style)`),
      `layout/panel.py` (`Panel`, `LayerCall`, `draw_panels`, `plot_panel_layout`),
      `layers/__init__.py` (layer contract, `register_layer`/`get_layer`). The v4
      `components/save_figure.py`, `fig_kwargs`, `save_kwargs` stay until each plot
      migrates.
- [x] `prepare/genome.py` (`chromosome_offsets`, `genome_x`, `chromosome_ticks`,
      `chromosome_spans`). Finished in 8b.3 (`8ddeb92b`): `_get_chrom_dic` was deleted with
      stacked_regional; `plot_stacked` uses the shared offsets. `components/quickfix._quick_assign_i_with_rank` is now a
      wrapper over it, so mqq/manhattan, miami, credible_sets and phe_heatmap use it
      (output identical to v4, tested against a frozen copy). Left: stacked_regional's
      `_get_chrom_dic` (its own buggy copy: pad from the wrong max, last study's max CHR)
      → `chromosome_offsets(frames)` in 8b.2 with `plot_stacked`. Phenogram has no
      cumulative-x copy (karyotype layout), nothing to replace.
- [x] `prepare/significance.py` (`thin`, `thin_mask`: deterministic pixel-bin thinning,
      style section `thinning.*`).
- [x] Tests: `test/viz/test_prepare_genome.py`, `test_prepare_significance.py`,
      `test_style.py` (also: no hex colours or `fontsize=` literals in
      `layout/`/`layers/`/`prepare/`). v4 image snapshots are not a baseline.

8b.2 — migrate plot by plot in dependency order; each new op deletes its v4 code:
- [x] `layers/scatter`, `thresholds`, `labels` (merge `reposition_text` +
      `annotate_plot`) → `plot_manhattan`, `plot_qq` → `plot_mqq`. Also `plot_snp_density`.
      Built: `layers/{scatter,thresholds(+diagonal),highlight,labels(+corner_text)}.py`,
      `layout/genome_axis.py` (chromosome ticks, overlapping tick labels blanked, the one
      `-log10(P)` label), `prepare/{manhattan,qq,density}.py`, L3
      `plots/{manhattan,qqplot,manhattan_qq,snp_density}.py`. y from MLOG10P, else
      -log10(P) in prepare (no QC, `self.data` untouched); InputError → `qc.fill_data`
      when neither exists. Thinning on, scatter rasterised. `anno` = label column of the
      lead variants (`GENENAME`: nearest gene of the leads only). New style keys
      `axes.ylim`, `labels.rotation`, `highlight.marker`. v4 `plots/{mqq,qq,density,
      density_mode,manhattan_mode}.py` stay: `_mqqplot` is still used by plot_region,
      stacked_regional, phe_heatmap (`mode="b"`), stacked_panel; delete in 8b.3.
- [x] `plot_miami` as a fixed two-panel layout (`plots/miami.py` rewritten; v4
      `plot_miami2` deleted). `plot_stacked` (8b.3): `plots/stacked.py`, fixed layout of
      N ≥ 2 panels on one x axis; `plot_stacked(region, sig_level, anno,
      highlight_by_study, lead, ld_vcf, ld_vcfs, gtf, build, show_genes, pipcs, style,
      style_overrides, out)`. Genome-wide: Manhattan panels, offsets from
      `chromosome_offsets(frames)` (replaces the buggy `_get_chrom_dic`), ticks/tones from
      the new `prepare.genome.merge_spans`, gap between panels from the longest label.
      Regional: `prepare.region.region_panel` per study, one r² legend, PIP panel
      (`plots.credible_sets.draw_pipcs`, now bp + Mb ticks), one gene track; `plot_region`
      refactored onto the same helpers (`draw_region_panel`, `gene_track`,
      `region_xaxis`) and the shared `MLOG10P_LABEL`. Dropped from v4: chromatin tracks
      (use `plot_panels`), per-panel digit keys, lead grid lines, recombination in stacks.
- [x] `prepare/region` + `layers/ld`, `genes`, `recombination` → `plot_region`.
      `plot_region(region, ld_vcf, lead, sig_level, gtf, build, show_genes,
      show_recombination, anno, highlight, style, style_overrides, out)`; loaders in
      `io/formats/regional.py` (`read_vcf_region` via scikit-allel, tabix optional;
      `read_gene_table`/`gene_table`; `read_recombination_map`/`recombination_table`); the op
      reads the default Ensembl GTF / HapMap map through `reference`. LD r² = squared Pearson
      correlation of alt-allele counts (`prepare.region.ld_r2`). Layers `ld`, `ld_legend`,
      `lead_labels`, `genes`, `recombination`; new style section `recombination.*`. `viz
      report` / `report` pipeline pass `regional_plot_kwargs` (`ld_vcf`, dotted style keys).
      Left for 8b.3: `plots/regional.py` (`_plot_regional`, `regional_mode_setup`, still
      imported by `plots/mqq.py` for `plot_mqq(mode="r")` and stacked regional panels).
- [x] track, arc, ld_block, alphagenome as layers → `plot_panels`. Layers `signal_track`,
      `feature_track`, `variant_lines`, `arcs`, `ld_links`, `ld_block`, `ld_block_positions`,
      `contact_map`, `chromatin`; `plot_panels(layout: Path)` reads a YAML layout
      (`api/panels.py`, loaders via `register_panel_loader`); ops `plot_track`, `plot_arc`,
      `plot_ld_block`. `gl.Panel`/`Sumstats.Panel` removed. Left for the regional rebuild:
      `plots/ld_block.py` (mqq, ld_link), `plots/ld_link.py` (regional), `components/chromatin.py`
      (stacked_regional), track.py label helpers (regional); `components/track_bundle.py` is a
      re-export shim of `prepare/bundles.py` for gwaslab-alphagenome.
- [x] Standalone: forest, rg, sankey, effect, compare_effect, compare_af, trumpet (also
      power, power_x, daf, associations, pipcs, gwheatmap, effect_multi). Layers
      `errorbar`, `regression`/`reference_lines`, `heatmap` (diverging scale); style
      keys `regression.*`; prepare modules forest/power/rg/compare/effect/sankey (moved
      from `components/`)/trumpet/associations/credible_sets/gwheatmap. compare_effect:
      `het_test` replaces `is_q`/`is_q_mc` and NaN P_HET rows are left out of the FDR
      (was a crash). daf/sankey/compare_effect return the Figure only. Left for 8b.3:
      `credible_sets._plot_cs` (imported by `stacked_panel`/`stacked_regional`),
      `scatter_with_reg.py` (`gl.scatter`), the params.txt entries of these plots.
- [x] Phenogram last, rewritten whole (`components/phenogram.py` 3 682 lines, isolated):
      `prepare/phenogram.py` + layers `ideogram`, `phenogram_marks`; cytobands read in
      `io/formats/tracks.py`; groups by colour only.

8b.3 — finish:
- [x] Delete `components/`, both params text files, `quickfix.py`. Deleted after grepping
      src/ and test/ for importers: all of `viz/components/` (incl. the `track_bundle`
      shim — gwaslab-alphagenome imports the v4 path anyway and must move to
      `prepare.bundles`), `plots/{mqq,qq,density,density_mode,manhattan_mode,regional,
      stacked_regional,ld_block,ld_link,lead_overlap,scatter_with_reg}.py`,
      `credible_sets._plot_cs`; `gl.plot_stacked_mqq`, `gl.plot_lead_overlap` and
      `gl.scatter` (not rebuilt: overlap of leads is `ops.get_lead_multi`; a scatter of two
      columns has no op), `VizParamsManager`/`load_viz_config`/`Sumstats.viz_params`,
      `_mqq_figure`, `_fill_build`, `_apply_viz_params`, `viz_support.{style_params,
      save_if_missing,viz_op_doc}` (only `split_plot_kwargs` is left), `doc_helpers.
      {add_viz_doc,suppress_display}`, the package-data line in `pyproject.toml`. v4-only
      tests deleted (params manager, adjust_positions, ld_link, ld_block, lead_overlap;
      v4 parts of viz_related_plots/viz_docstring/plot_mqq_build). Pickles: the v4
      `VizParamsManager` attribute is dropped on load. Legacy map + appendix point deleted
      modules at their v5 replacement or mark them deleted. `viz/` Python 19 500 → 8 379
      lines (plus 8 470 lines of params text files).
- [x] Test: no colour, font-size or line-width literals outside `themes/`
      (`test/viz/test_style.py::test_no_visual_literals_in_viz_code`: hex, named colours,
      non-zero `fontsize`/`linewidth`/`markersize` in layers/layout/plots/prepare) and
      `test_style_keys_read_by_viz_code_exist` (schema keys and sections).
- [x] Plotting docs (2026-11-17): one page per op group (Plotting nav: 14 pages incl. new
      `Styles.md`), code included from `examples/7_visualization/*.py` with
      pymdownx.snippets sections (`dedent_subsections`), figures rendered by
      `examples/7_visualization/render_all.py` into `docs/images/viz/` (35 PNGs, academic
      theme, downscaled to 1600 px). Data: BBJ T2D + 1kg EAS chr7 VCF from `test/ref`;
      BBJ BMI/height (GCST90018727/GCST90018739, GRCh37) from the GWAS Catalog via
      `examples/0_sample_data/download_sample_data.sh` (jenger.riken.jp no longer
      answers). Deleted: the 11 v4 viz notebooks, `visualization_*.md` (10),
      `LeadOverlapPlot.md`, `VariantSetPlot.md`, `LD_block.md`, 73 notebook images.
      `test/viz/test_docs_examples.py`: shown images exist, snippet sections exist, no
      unused images, scripts on repo data run (slow). Fixed on the way: `save_figure`
      tight bbox cut x labels wider than their Axes (QQ panel, effect side panel).
- Viz issues found while rendering the docs (not fixed):
  - `anno="GENENAME"` is special-cased only in manhattan/mqq/miami/stacked; phenogram and
    compare_effect need a real column, and their hint "add it with ops.annotate_genes" is
    wrong (`annotate_genes` returns a table with `GENE` and does not change the sumstats).
    `plot_compare_effect(anno=<missing column>)` raises pandas "No objects to
    concatenate" instead of InputError.
  - `plot_compare_af`: the legend overlaps the right panel, which also shows a "1e6"
    offset label.
  - `plot_track`: labels of genes that start left of the region are clipped at the axes.
  - `plot_phenogram(anno=...)`: labels of nearby leads overlap at single and double width.
  - `labels.fontstyle` is `normal`, so Manhattan gene labels are not italic (theme rule).
  - `SumstatsMulti` drops `SNPID` when every input SNPID is NA (GWAS Catalog files), and
    `plot_effect_multi` then fails on `needs SNPID`; the docs run `fix_id` first.
  - `gl.plot_power` sweeps one quantity only; `n_case` + `n_control` lists raise.
- [x] `classic` theme (2026-11-17): v4 colours at academic sizes; new keys `ld.edgecolor`,
      `ld.edgewidth`, `ld.legend` (markers | colorbar), `ld.lead_line*`,
      `genes.label_position`, `genes.label_color`, `recombination.ylim` (academic output
      unchanged, pixel-checked).
- [x] One theme, `gwaslab` (2026-11-18): `academic`, `presentation` and `classic` removed.
      `gwaslab.yaml` is the v4 look (classic) at academic sizes, and every plot, including
      the v5-only ones (tracks, arcs, contact, sankey, phenogram, credible sets), draws from
      18 v4 colours (listed at the top of the file). `size: true` schema marks and
      `size_keys()` removed; slides use `style_overrides`.

8b.4 — one composition path for genomic figures (2026-11-17). Stress run of the 9
Manhattan-type plot calls on 15 kinds of input: no crashes, but (1) `plot_miami` takes the x
range and ticks from study 1 only (study 2 points/labels off-axis, a 35 266 px figure);
(2) `P = 0` (MLOG10P = inf) rows are dropped silently (`prepare/manhattan.py`,
`prepare/region.py`, `prepare/qq.py`); (3) the regional path needs MLOG10P and compares CHR
raw (`chr7` fails with a wrong message); (4) duplicate variants are drawn twice and a
duplicate of the lead sits under the lead marker. Cause: `layout/panel.py` says MQQ/Miami/
stacked are lists of `Panel`, but only `plot_panels` uses `Panel`; each multi-panel plot
builds its own figure, x axis (`genome_axis`, `merge_spans`, `region_xaxis`,
`prepare.tracks.region_ticks`) and input clean-up (`genome_points`, `region_window`).
Import direction: prepare → (none); layers → themes; coords → prepare; panels → prepare +
layers + coords; layout → panels; plots → all.
- [x] Step 1 — `prepare/variants.py`: `plottable(df)` = numeric CHR (species chromosome
      map, not hard-coded 23/24/25) and POS, y = MLOG10P else −log10 P, P = 0 rows kept at
      the axis top and logged (hint `qc.fill_data`), one row per CHR/POS/EA/NEA (logged).
      Used by `genome_points`, `region_window`, `qq`. Stress cases become a quick test.
- [x] Step 2 — `coords/`: `Coordinate` protocol (`x(chr, pos)`, `xlim`, `decorate(ax)`);
      `GenomeCoord.from_frames(*dfs)` (union of studies, tones, chromosome ticks; replaces
      `genome_axis` ticks + `merge_spans`), `RegionCoord` (Mb ticks, chromosome label;
      replaces `region_xaxis` + `region_ticks`). Panels never compute x themselves.
- [x] Step 3 — `panels/` (builders: prepared data → `Panel`; `register_panel(kind,
      params=...)` with a parameter spec for YAML checks, `describe` and docs) and
      `layout/compose.py` (one vertical stack: shared x, bottom ticks only, gap from
      labels, figure-wide lead/variant lines, aligned y labels, panel letters; a stack can
      be placed in any GridSpec cell). `themes.register_style_section(name, schema,
      defaults)` so plugin layers get style keys. Port `plot_region`, stacked regional,
      `plot_panels`.
- [x] Step 4 — Manhattan, Miami (fix 1) and stacked genome-wide on `compose`.
- [x] Step 5 — YAML panel kinds `association` and `regional`; `plot_stacked` becomes a
      generated layout.
- Later, when needed: grid of stacks (many loci), entry-point discovery of plugins.
- Result (2026-11-17): every Manhattan-type, regional, stacked, PIP and `plot_panels`
  figure goes through `plottable` → coordinate → panel builders → `compose`;
  `plot_stacked` builds kind entries (`viz/panels/kinds.py`) like a YAML layout. Removed:
  `genome_points`, `merge_spans`, `layout.genome_axis.genome_axis`, `region_xaxis`,
  `plot_panel_layout`/`draw_panels`, `stacked.label_hspace`/`panel_ratios`. Stress run:
  all 15 inputs × 9 plots draw (empty input: clean errors); Miami single-chromosome case
  2048 px wide (was 35 266). Docs figures: 19 identical; Manhattan/QQ/region/stacked
  differ by < 0.4 % of pixels (the T2D sample has 770 duplicated variants, now drawn
  once); track/panels/LD-block use `plot_region`'s Mb ticks. `prepare.tracks.region_ticks`
  is unused but kept until the tracks tests drop it. Species chromosome numbers come from
  `schema.chromosomes`, which gives Z/W = 23/24 even for chicken (28 autosomes) — a
  schema bug, not fixed here.
- Check for steps 2–4: the 35 docs figures re-rendered and diffed against a baseline
  render; only the bug fixes may change pixels.

## Step 9 — pipelines, provenance, resume, docs from manifest

- [x] `@op` writes §4.9 step records (outermost call only; input fingerprint, bound params,
      version, times, rows) to `meta["gwaslab"]["steps"]`.
- [x] `gwaslab_agent.pipeline` (`spec`, `runner`, `outputs`): YAML params/inputs/steps with
      `${var}`, validation against the manifest, `run.json` after each step, GSF checkpoints,
      `--resume` with a fingerprint check, content checksum. Built-ins in
      `data/pipelines/`: qc-standard, harmonize-standard, liftover, format-convert,
      ldsc-munge, plot-standard, lead-and-novel, report.
- [x] `io.history(as_pipeline=)` (`common/history.py`, moved from `pipeline/` to keep L3
      free of upward imports); replaying the history reproduces the checksum.
- [x] v4 flag CLI deleted (`cli.py`, `handlers.py`, `pair.py`, `cli_banner.py`);
      `main.py` routes everything to v5; old flags exit 2 with a `list pipelines` hint;
      `version` prints JSON without importing gwaslab; missing external tools exit 4.
- [x] `gwaslab-agent dev docs [--check]` writes `docs/reference/*.md` from the manifest and the
      built-in pipelines; examples `10_cli/*` and `11_report` ported and run by tests.
- Fixed on the way: `load_gsf` did not set `mapper`/`chromosomes`/`verbose`;
  `set_option(persist=True)` wrote settings into the data directory.
- Fixed later: GSF round-trip reordered columns, widened float32 EAF/INFO and gave EA/NEA
  string categories; it now returns the same table (`test_round_trip_keeps_column_order_and_dtypes`).
- Left: `io.history` keeps only `fmt` from `io.load`; user guides under
  `docs/*.md` (MetaAnalysis, MiamiPlot, EffectSize, VariantSetPlot) still show Pair/Set.
- Suite: 2093 passed after merging step 9, 2040 after step 7 (deleted Pair/Set/retired
  tests); 0 failed.

## Step 10 — delete dead modules

- [x] Deleted after checking module and symbol references: `extension/ldsc/ldsc_ldscore.py`,
      `analysis/process_ref.py` (duplicate of `io/formats/plink`), `ops/hwe.py`,
      `viz/components/property.py`, `viz/plots/template.py`; legacy map and appendix updated.

## Step 11 — split large modules, packaging extras, budget tests

Non-viz part (viz rebuilt separately). Priorities after the 2026-11-17 instruction update:
extras + lazy imports, then budgets, then mechanical splits; quick runs only.

- [x] Packaging extras (`pyproject.toml`, mapping in `common/extras.py`):
      core = pandas, numpy, scipy, pyarrow, polars, pyyaml (bitarray and platformdirs had no
      imports and were dropped); `viz` = matplotlib, seaborn, adjustText, matplotlib-venn;
      `ref` = pysam, scikit-allel, h5py, tables (pandas HDFStore for HDF5 rsID tables; was
      missing), requests, sumstats-liftover; `analysis` = numba, tqdm (MultiSuSiE); `all`.
      scipy stays core (qc/fill, algorithm conversions, meta) but is imported lazily.
- [x] `@op` turns `ModuleNotFoundError` for an optional package into `DependencyError` (exit 4,
      "pip install 'gwaslab-agent[<extra>]'"); `check_requires` names the extra. Declared
      requirements: every `output="figure"` op gets `extra:matplotlib` (registry, 26 ops);
      `harmonize.liftover` `extra:sumstats_liftover`; `analysis.get_proxy`,
      `multi extract_with_ld_proxy` `extra:allel`; `analysis.run_prscs` `extra:h5py`.
      Conditional users (VCF/FASTA via pysam in check_af/infer_af/check_ref, HDF5 via
      tables, VCF simulation via allel, downloads via requests) rely on the wrapper.
      Manifest diff of this commit: only these `requires` entries.
- [x] Lazy imports: scipy, scikit-allel, pysam, h5py, requests and polars are imported inside
      functions in every non-viz, non-vendored module (26 files; `Z_CRITICAL_95` is now a
      literal); `analysis/runners/result_manager` imports matplotlib inside `show_image`.
      `import gwaslab_agent.sumstats.sumstats` now loads none of them except through `viz/`.
- [x] Budget tests `test/contract/test_budgets.py` (quick run; `GWASLAB_AGENT_BUDGET_FACTOR` scales budgets).
      Medians of 5 fresh processes on this machine (Apple silicon, 10 cores), wall time
      including interpreter start: `version` 0.039 s, `list ops` 0.019 s, `describe
      qc.fix_chr` 0.019 s, none imports a `gwaslab` module (pass, also under the -n 8 quick
      run). `import gwaslab_agent` 1.20 s with matplotlib, seaborn, scipy, h5py, allel loaded, all
      through `viz/` and `sumstats/doc_helpers` on this branch (xfail, "step 11b").
- [x] Fast tier: quick run `-m "not slow"` 2579 passed, 127 skipped, 1 xfailed in 37 s
      (budget 90 s). One accidental full run after the last split: 2674 passed, 128 skipped,
      1 xfailed, 0 failed in 176 s.
- [x] Splits (no re-exports; importers in src/test/benchmarks rewritten; manifest unchanged):

| Module (lines) | Now |
|---|---|
| `qc/fix_sumstats` (1816) | `fix_sumstats` (fix_id, strip/flip_snpid, remove_dup; 638), `fix_helpers` (97), `fix_chr_pos` (335), `fix_allele` (400), `flip` (307), `sort` (103) |
| `harmonize/assign_rsid` (1857) | `assign_rsid` (578), `lookup_table` (686), `assign_lookup` (603) |
| `analysis/match_ldmatrix` (1648) | `match_ldmatrix` (843), `ld_sources` (562); unused `_get_ld_matrix_and_map_from_source` (258 lines) deleted |
| `analysis/phewas` (1161) | `phewas` (553), `gwascatalog_api` (616) |
| `io/sumstats/load` (1149) | `load` (499), `read_table` (344), `format_config` (320) |
| `harmonize/harmonize` (1147) | `harmonize` (162), `rsid_to_chrpos` (410), `check_ref` (603) |
| `sumstats/mixins/analysis` (1185) | `AnalysisMixin` (`analysis`) composing `analysis_variants`, `analysis_ldsc`, `analysis_finemap`, `analysis_gene_score` mixins; qualnames stay `Sumstats.<op>` |
| `io/formats/chromosome_mapper` (1898) | `ChromosomeMapper` (998; stays here, pickles unchanged) composing `chromosome_detect` and `chromosome_layers` mixins |

- No pickled class moved, so `legacy_module_map.json` is unchanged. Test patch targets follow
  the defining module (`lookup_table.subprocess`, `requests.get`); allow-lists keyed on file
  names follow `check_ref.py`.
- Left: vendored `extension/gwascatalog/gwascatalog.py` (1311), `multisusie/susiepy_ss.py`
  (1279), `mrmega/mrmega.py` (1256) stay whole (kept close to upstream, §2); viz modules and
  `sumstats/mixins/viz.py` belong to the viz rebuild; `gwaslab_agent/__init__.py` lazy imports
  (step 11b) unblock the `import gwaslab_agent` budget.

## Step T — layered test framework (ARCHITECTURE §5.7, planned 2026-11-19)

State on 2026-11-19: 104 test files flat in `test/`, ~1680 tests; ~36 files assert values
with a tolerance; golden data only for v4 STATUS; polars ↔ pandas parity only for
`fix_sumstats`; 15 module caches in `src/` with no reset between tests; no test workflow in CI.

- [x] T1 infrastructure (2026-11-19): `test/_support/compare.py` (tolerance per header kind,
      `assert_stats_close`, `unchanged`), `golden.py` (`assert_matches_golden`, written only
      via `scripts/update_golden.py`), `edge_cases.py` (34 named cases from
      `test/common_cases.txt`); autouse state reset in `test/conftest.py`;
      `scripts/coverage_by_layer.py` (report only); `pytest-cov`, `hypothesis` in `dev`.
      Helpers tested in `test/contract/test_support_helpers.py` (49 tests). Fast tier:
      2788 passed, 5 failed — all five in other sessions' in-flight `src/` changes.
- [x] T2 L0 correctness (2026-11-19): `test/algorithm/core/test_conversions.py`,
      `core/test_genomic_control.py`, `allele/test_allele_rules.py`,
      `leads/test_window_density.py`, `test_effect_statistics.py` (F_ST, fixed-effect meta,
      Cochran's Q, ABF/PIP, winner's curse, ESS): 67 tests. Oracles avoid scipy (`math.erfc`,
      `NormalDist`, closed forms, naive loops, Mills-ratio tail series); hypothesis
      properties for round trips, allele flip, symmetry. Deviations documented in
      `docs_build/STATISTICS_AUDIT.md` are `xfail(strict=True)` so a fix must flip them: SE ≤ 0
      gives a Z; λGC P route for even lengths, MLOG10P tail lost, `quantile` only on the null.
      Fixed: Q = 0 divide warning in `cochran_q_from_studies`. Replaced the three smoke files
      (`test_core`, `test_phase4`, `test_allele_density`). Left: `core/h2.py`, `core/power.py`
      (h2 findings are in the audit, pending decisions).
- [x] T3 L4 workflows (2026-11-19):
      - `test/pipeline/test_runner_builtin_golden.py`: goldens in `test/golden/pipeline/` for
        `qc-standard` (remove on/off), `format-convert` (ldsc, ssf), `ldsc-munge`,
        `lead-and-novel`; a second run gives the same checksum. New fixture
        `test/fixtures/hm3_small.tsv` (40 variants, 30 HapMap3, 3 planted hits), since no
        `test/raw` file has HapMap3 SNPs. Left for T6: `harmonize-standard`, `liftover`
        (references); `plot-standard`, `report` belong to snapshots.
      - `test/contract/test_api_cli_parity.py`: 29 sumstats → sumstats op cases give the same
        table checksum through `load_gsf` + method and in-process `gwaslab_agent_cli.v5.main`; every
        such op is listed or excluded with a reason (10 harmonize ops need references).
      - `test/pipeline/test_runner_replay.py`: three exploratory chains (QC, filters, seeded sample)
        replay to the same checksum twice; records hold exactly the passed parameters; seed
        recorded and decisive.
      - Fixed after T3: `history.as_pipeline` kept only `fmt` from `io.load`, so `build` and
        every other load parameter was lost on replay. Pipeline inputs now take a `load`
        mapping of `io.load` parameters (§4.4: validated against the manifest, substituted,
        rejected for GSF/multi, part of the resume fingerprint); `as_pipeline` writes it.
      - Findings: `qc-standard` with `remove: false` still drops 30 of 63
        dirty rows (check_sanity, fix_chr, fix_pos remove regardless). `fmt="auto"` drops the
        reserved columns CHISQ and N_CONTROL. Golden reader parsed "False" as True (fixed).
- [x] T4 accelerator parity for every §7.1 op; dtype and error-path rules.
      - `_support/op_cases.py` holds the op cases shared by the CLI parity, dtype and error
        tests. Polars SQL (`filter_value`) is checked against a pandas three-valued-logic
        oracle on random expressions; `merge_studies` against a dictionary oracle on random
        studies with allele swaps. dtype rules: canonical input keeps dtypes, fixing ops make
        columns canonical, float32 stays float32 except through check_sanity/basic_check
        (documented in §5.7), nullable integers stay Int64. Error paths: invalid parameters
        raise `GwaslabError` and leave table and step records unchanged; a missing `needs`
        column never surfaces as `KeyError`.
      - Fixed: `random_variants(n_variants=-1)` raised a pandas `ValueError` (now
        `UsageError`); `resolve_reference` raised `ValueError` (now `UsageError`);
        `io.history` recorded itself and was replayed (now skipped by `as_pipeline`).
      - Findings (strict xfails): `fill_data` with an unsupported column only warns;
        `set_build` with an invalid build warns and sets 99; a seed drawn when none is given
        is logged but not recorded, so the sample cannot be replayed. Failed calls write no
        step record (by design: `record_step` runs after the op returns).
- [x] T5 move flat tests into `test/<package>/` module by module; delete tests of v4
      behaviour instead of moving them; `test/compat/` for what §9 keeps.
      - 97 flat files moved to the package of the module they test (map in the commit);
        `__file__` paths rewritten for the new depth; references in ARCHITECTURE, this plan,
        `slow_tests.txt`, `schema/status/doc.py` and examples updated. Basenames stay
        unique across `test/` (no `__init__.py`, rootdir imports).
      - `test/compat/`: legacy pickles (`test_pickle_legacy.py`) and 7-digit STATUS at the
        boundaries (`test_legacy_status.py`). No file tested v4 behaviour: the "v4" names
        (`test_tutorial_v4`, `test_status_v4_fixes`) run v5 code and were renamed
        (`api/test_tutorial.py`, `schema/test_status_writer_fixes.py`).
      - Left at top level: three files other sessions are editing (`test_docs_guides.py`,
        `test_calculations_docs.py`, `test_get_lead_audit.py`) and the runner helpers.
        Many moved L2/L3 files still build `Sumstats` objects (§5.7 layout rule); rewriting
        them to DataFrames is per-module work for T6's module ↔ test map.
- [x] T6 `test/ref/` miniature reference set; contract test mapping modules ↔ tests with a
      ratchet baseline; coverage floors for L0–L2.
      - `test/ref/README.md` documents each file (hg19 chr7 FASTA, 1000G EAS VCF slice,
        dbSNP b157 subset, HapMap3 tables, EAS LD scores, LDSC logs); `SHA256SUMS` pins
        them (`test/contract/test_ref_set.py`). PLINK `.bim/.fam/.pvar/.psam` for the VCF
        slice are derived by `scripts/make_test_ref.py` (pure Python): 7 skipped read
        tests now run. Most remaining skips are missing tools (bcftools, plink2) or
        packages (pyBigWig, tables, pgenlib), not missing files.
      - `test/contract/test_module_map.py`: `test/<dir>/test_<stem>.py` covers
        `<dir>/<module>.py` (or a subpackage); vendored `extension/` internals excluded.
        Baseline: 210 modules without a test file (viz 71, analysis 21, sumstats 20, cli 16,
        io 15), 40 test files without a module (mostly viz `test_plot_*` against
        `viz/plots/`, `sexchr/`, top-level docs tests). 14 moved files renamed to their
        module (`pipeline/test_runner*.py`, `sumstats/test_sumstats_*.py`, ...).
      - `test/coverage_floors.json`: L0 83, L1 39, L2 62 (fast tier: 84.6, 40.7, 63.4;
        floors are the run rounded down minus 1 point); `coverage_by_layer.py --check`,
        `--raise-floors`. L1 (io/formats, reference) is the weakest layer.
- [x] T7 nightly: random order, `network`, performance budgets, `mutmut` on L0; CI test
      workflow (committed, not pushed until v5 is finished).
      - `.github/workflows/tests.yml`: `fast` on push/PR (fast tier with coverage floors,
        `-m "not network"`); `nightly` on schedule (full tier with network in random order
        via pytest-randomly, `test/perf` with `GWASLAB_AGENT_PERF=1`, mutmut report). bcftools
        and tabix from apt; plink2 and R are not installed, so those tests skip.
      - `test/perf/test_op_budgets.py` (`perf` marker): every `op_cases` case on 1M seeded
        synthetic rows (`_support/synthetic.py`; `ops.simulate_*` need a genotype VCF), each
        in a fresh interpreter; budgets in `test/perf/budgets.json` (time × 3, added RSS
        × 1.5 + 100 MB). Heaviest: basic_check 2.2 s / +440 MB (+640 MB with remove),
        infer_build 1.5 s, flip_snpid 1.3 s / +250 MB, strip_snpid 1.2 s / +360 MB.
      - `[tool.mutmut]` in pyproject: `algorithm/` and `schema/` against their tests. Trial on
        `algorithm/core/conversions.py`: 58 surviving mutants, all in input coercion
        (`np.asarray(x, dtype=np.float64)` → no dtype): L0 tests feed only float64.
      - Random-order run of the fast tier (pytest-randomly): no order dependence found.
      - Follow-up: `test_conversions.py` now feeds int64, float32, object, unsigned and list
        inputs and checks float64 output, `errstate` silence and the P-format helpers;
        surviving mutants in `conversions.py` 58 → 7. The 7 are equivalent (the `fmt`
        default is read only for its precision; a later cast makes an earlier one redundant)
        and can take `# pragma: no mutate` when `conversions.py` is next edited.
- Fixed after Step T (2026-11-19), the strict xfails of T4:
  - `random_variants` without `seed` records the drawn seed in its step record, so the
    sample replays. Generic hook: `common.registry.record_resolved(**params)` lets the
    outermost op add values it chose itself to its record.
  - `fill_data` with an unsupported column raises `UsageError` (was: warn, fill the rest).
  - `set_build` with a build its species does not define raises `UsageError` (was: warn
    and set 99); "99"/"unknown" and species without a build table are accepted as before.
  - `pipeline.runner.run` back to its structure-baseline length (136 → 135 lines).
- L1 coverage 40.7 → 76.4 % (floor 39 → 75), 2026-11-19: new offline tests for
  `io/formats/{fasta,chromosome_detect,ldsc_results,plink}.py`, `reference/download.py`
  and `reference/gwascatalog/client.py` (HTTP faked), 89–98 % each. 23 bugs found, kept as
  strict xfails in those files; the ones that change results:
  - LDSC: a constrained-intercept log gives an all-NA row, h2 included (`read_ldsc`,
    `parse_ldsc_summary`); a liability-scale h2 log gives all NA; partitioned
    `Categories` are dropped; popcorn `--sfile2` as last argument is skipped (`[ /n]`).
  - FASTA: the pure-Python fallback names records by the whole header line, so
    `chr1 desc` records are dropped; an empty sequence adds one element and shifts later
    chromosome offsets (`load_and_build_fasta_records`); lowercase `chrx` is dropped there.
  - PLINK: `_load_pvar_single` looks for `<prefix>.zst`, not `.pvar.zst` (PRS-CS);
    `--threads 1--memory 8000` without a space; `@` pfile prefix with `load_bim` crashes;
    CHR 7.0 maps to None.
  - GWAS Catalog: list-valued genes/traits cut to the first element; a failed cache write
    discards the results; cached CHR/PUBMEDID come back as int; a DataFrame from
    `legacy_fallback` is lost on the error path.
  - Download registry: invalid `config.json` gives `UnboundLocalError`; Dropbox links
    with `rlkey`/`st` parameters raise `AttributeError`.
  - Chromosome detection: numeric-only VCF header without records reads as string;
    corrupt `.pvar.zst` raises; BED `track`/`browser` lines break `read_bed`.
  - Fixed (2026-11-19): FASTA, PLINK, GWAS Catalog and chromosome detection/BED, 15 xfails
    removed. FASTA reading has one header/key/encoding path (`_read_fasta_entries`,
    `_record_chrom`, `_sequence_codes`) instead of six copies; the pysam fallback rereads
    from the start. GWAS Catalog cache writes go through `_write_v2_cache` (never fatal,
    a half-written file is removed) and the cache is read without dtype inference.
    `read_bed` skips leading `browser`/`track`/comment lines. Not fixed by decision: LDSC
    and popcorn log parsing (LDSC is built in, logs are no longer read) and the download
    registry (moved to HuggingFace); their xfails stay as records.
  - Note: `pytest --cov=<submodule>` imports the module before `conftest` puts `src/` first,
    mixing in an installed v4 gwaslab (`read_csv` dtype errors); use `--cov=gwaslab`.

T2 and T3 are independent and can run in parallel after T1.

## Step 12 — all checks blocking

Done 2026-11-17. There is no test workflow in CI (only docs deployment), so the blocking checks are
quick-tier tests in `test/contract/test_checks.py`, each one subprocess under a second:

- `lint-imports`: all six contracts kept (layers L0–L5, extension → L0 only, viz ↛ extension,
  algorithm self-contained, common without GWAS knowledge, matplotlib only in viz). The stale
  `_retired` ignores were dropped. `ResultManager.show_image` no longer plots with matplotlib: it
  shows the tool's image through IPython when available and otherwise logs the path.
- `ruff check src/gwaslab_agent src/gwaslab_agent_cli --select B006,B008,E722,BLE001,T201,TID252,F403,F821,F401`:
  197 → 0. `log=Log()` defaults became `Optional[Log] = None`; excepts were narrowed to the exceptions
  raised (two blind guards remain with `noqa` reasons); prints go through `Log`; package re-exports are
  listed in `__all__`. Bugs surfaced by narrowing: GTF contig detection always returned nothing (polars
  1.x rejected `comment_char`); `read_greml` looped forever without a "Sum of" line; `download_ref`
  used an undefined `tbi_url`; the PLINK `.zst` probe read an undefined `open_func`.
- `dev manifest --check`: 0 issues.

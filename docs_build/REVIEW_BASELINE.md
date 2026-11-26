# Step 0: baseline (2026-11-26)

Results of step 0 of the layer-by-layer review (plan deleted, see [REVIEW_OPEN.md](REVIEW_OPEN.md)). Branch `viz-gaps-stage7`, commit `341b67cc`; the only uncommitted changes in the working tree are two recompiled `.so` files (plus changes from this baseline: `pyproject.toml`, `scripts/coverage_by_layer.py`).

## 1. Coverage (CI selection: `-m "not network and not manual_io"`)

`python scripts/coverage_by_layer.py --check -- -m "not network and not manual_io"`, with the environment's `bin` on PATH. All three layers are above their floors (`test/coverage_floors.json`).

| Layer | Coverage | Floor | Weakest package |
|---|---|---|---|
| L0 | 90.1% | 83 | common 85.7% (algorithm 93.3, schema 88.6) |
| L1 | 84.3% | 75 | io 82.0% (io/sumstats 87.7, reference 86.1) |
| L2 | 82.3% | 62 | ops 79.5%, harmonize 80.0% (qc 89.8) |
| L3 | 79.1% | — | extension 35.5% (vendored, only interfaces tested), analysis 74.4% (viz 93.1) |
| L4 | 81.8% | — | sumstats 78.1% |
| L5 | 71.5% | — | gwaslab_agent_cli 70.6% |

Fixed package assignment in `scripts/coverage_by_layer.py`: top-level `io/*.py` (bgen, plink, prs, tracks, etc.) and `phenotype/` used to fall into "other" and were not counted in any layer; `io/sumstats/` used to count as L2 and was changed to L1 per ARCHITECTURE.md §3. The L2 figure therefore excludes io/sumstats.

## 2. Layer dependencies

- `lint-imports`: all 8 contracts kept.
- `scripts/layer_violations.py`: no direct imports violating §2; matplotlib is only in `viz/`.

## 3. xfail (11, all known, unfixed bugs)

| Layer | Test | Issue |
|---|---|---|
| L0 | `algorithm/core/test_conversions.py::test_non_positive_se_gives_missing_z` | With SE ≤ 0, Z is finite or infinite instead of missing; ownership of SE validation is undecided |
| L0 | `algorithm/core/test_genomic_control.py::test_p_route_matches_chisq_route_for_even_lengths` | For even lengths the P route averages the middle two P values, not the middle two χ² values (4.339 vs. 10.99) |
| L0 | `…::test_mlog10p_route_keeps_the_log_tail` | MLOG10P beyond floating-point range is converted back to P = 0, and λ becomes infinite |
| L0 | `…::test_quantile_applies_to_observed_and_null` | A non-default quantile only changes the null value; the observed statistic still uses the median |
| L1 | `io/formats/test_ldsc_results_parsing.py::TestReadLdscH2::test_constrained_intercept_keeps_h2` | A log with the intercept constrained to 1 has no Ratio line; IndexError turns the whole row (including h2) into NA |
| L1 | `…::TestReadLdscH2::test_liability_scale_log` | Only 'Total Observed scale h2' is searched for, so liability-scale logs are all NA |
| L1 | `…::TestReadPopcorn::test_sfile2_at_end_of_line` | `_SFILE_RE` ends with `[ /n]` (should be `\n`); when `--sfile2` is at the end of a line the file is silently skipped |
| L1 | `…::TestParseLdscSummary::test_constrained_intercept_keeps_h2` | Same as above; the whole row becomes NA in `parse_ldsc_summary` |
| L1 | `…::TestParsePartitionedLdscSummary::test_categories_kept` | Categories are parsed, but the fixed output column list drops them |
| L1 | `reference/test_download_registry.py::test_update_config_recovers_from_corrupt_file` | When config.json is not valid JSON, `dicts` is unbound (UnboundLocalError) |
| L1 | `…::test_url_to_local_file_name_dropbox_st_param` | New Dropbox links with `?rlkey=..&st=..` fail to match and raise AttributeError |

## 4. Documentation checks

- `gwaslab-agent dev check`: manifest, docs, skill-ref and skills all in sync.
- `scripts/run_docs_tests.py`: 22 passed, 2 skipped. The doc test catalog selects only 24 cases, so coverage is narrow.
- Decision-tree branches: 90, all linked to tests.
- Gallery and doc image tests (`test/viz/test_gallery.py`, `test_docs_examples.py`): passed.
- Docstring contract: `docstring_parser` was not installed and not declared in `pyproject.toml`, so `test/contract/test_docstring_style.py` and `test_sumstats_doc_adapt.py` could not be imported. Installed it into the `gwaslab-v5` environment and added it to the `dev` extra; all 796 cases in the two files pass.

## 5. op mapping (167 ops: Tier A 61, B 82, C 24)

- AUDIT.md: every op is attached to a page; only 1 has been fully audited.
- **Ops whose entry point no test calls (5)**: `analysis.run_hyprcoloc` (needs R hyprcoloc), `analysis.run_scdrs` (needs scdrs), `io.read_pipcs` (only the internal `_read_pipcs` is tested), `ops.check_cs_overlap`, `ops.h2_se_to_p`.
- **Tier A ops without a calculation page (28)**: mostly rule-based QC and harmonize ops whose specs live on decision-tree pages; they do not need calculation pages and can be checked against the decision trees in L2:
  - qc: `basic_check`, `fix_allele`, `fix_chr`, `fix_id`, `fix_pos`, `flip_snpid`, `normalize_allele`, `remove_dup`, `strip_snpid`
  - harmonize: `align_to_template`, `annotate_sumstats`, `assign_rsid`, `check_ref`, `harmonize`, `infer_strand`, `liftover`, `rsid_to_chrpos`
  - other: `multi.merge`, `ops.annotate_genes`, `ops.check_cis`, `ops.check_cs_overlap`, `ops.check_novel_set`, `ops.infer_build`, `phenotype.assemble`, `phenotype.qc`
  - Possibly misclassified: `phenotype.plot_ancestry_pcs`, `plot_covariates`, `plot_pcs` are plotting ops and should be Tier B by the AUDIT definition.

## 6. Full test run

With the environment's `bin` on PATH: 4827 passed, 116 skipped, 11 xfail, no failures.

bcftools, plink, plink2, tabix and bgzip are all installed in the `gwaslab-v5` environment. The earlier 8 "missing bcftools / plink2" failures came from calling the environment's python by full path without putting the environment's `bin` on PATH. Activate the environment before running tests, or `export PATH=~/miniconda3/envs/gwaslab-v5/bin:$PATH`.

## Next step (L0)

Following the L0 section of the review plan: first handle the 4 statistical xfails (ask the maintainer to confirm any that change public results), then check the 31 calculation pages one by one against the `algorithm/` docstrings and tests.

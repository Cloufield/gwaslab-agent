# L3 review record (2026-11-26)

L3 of the layer-by-layer review (plan deleted, see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `analysis/`, `extension/`, `viz/`, cross-checking code, docs and tests.
Five read-only reviews (LD/clumping/fine-mapping, MR/PRS/other analyses, extension, viz data, viz appearance), plus two items forwarded from L1 and L2. Fixes were split across four agents by file; shared files (`api/panels.py`, `qc/normalize_args.py`, the `get_proxy` docs in `analysis_variants.py`, the `run_mtag` docs in `multi_mixins/analysis.py`, `docs/CLI.md`, baselines, generated files, gallery images) were edited by the coordinating reviewer. Each item states its handling:

- **Fixed**: fixed in this layer, with tests (expected values written directly from formulas or inputs, not computed by the code under test).
- **Maintainer decision**: changes existing results; the maintainer was asked.
- **TODO**: deferred.

## Maintainer decisions (2026-11-26, all changes approved)

| Issue | Decision |
|---|---|
| MAGMA runs `dropna` on the whole table, so any missing value in a sparse column (INFO, EAF...) drops the row | Drop missing values only in the columns written out |
| LDSC truncates N to an integer (12345.7 → 12345) and fills missing N with the median; h2, partitioned h2, cts and the rg main trait do not remove duplicate SNPs | N stays float64; rows missing N are dropped and counted; each input is deduplicated by SNP (keeping the first row), as in upstream LDSC. The comparison against `test/golden/ldsc_v101.tsv` is still within tolerance |
| clumping: MT (CHR 25) is passed to PLINK as `--chr 25`, i.e. XY, giving 0 leads with only a log entry | Pass X/Y/MT; a PLINK failure on one chromosome logs a warning, failure on all raises OpError |
| The clumping plink2 backend prefilter uses a strict inequality, dropping variants with P = clump_p1 (the native backend and PLINK itself include them) | Both backends use P ≤ p1 |
| MR with a single instrument and the default methods gives an empty `mr` table | Add the Wald ratio by default (as in TwoSampleMR) |
| `extract_with_ld_proxy` never looks for proxies by default (after the outer merge every variant is "in the table"); when found it takes the first by position, not the highest r² | Look for a proxy when study 2 lacks the variant or its BETA/SE is invalid; the proxy must have valid statistics in both studies; take the highest r², breaking ties by smaller distance, then smaller position |
| The Sankey MAF preset bins overlap at 0.05, so EAF 0.05 and 0.95 fall into different bins | Bins are (lower, upper], label "Common (MAF>0.05)"; MAF rounded to 12 decimal places, independent of direction |
| compare_effect and trumpet use P < sig_level, inconsistent with `get_lead` (P ≤) and Manhattan | Unified as P ≤ sig_level, legend "P ≤ ..." |
| Variants with CHR 0 or negative get x NaN, are not drawn and not reported, and push chr1 to the right | Removed and counted in the notice like invalid CHR/POS; chr1 offset is 0 |
| QQ plot λGC label: the docs say it equals `get_gc`, but it actually excludes X/Y/MT, deduplicates, and drops invalid CHR/POS | Maintainer chose: change docs only. The label equals `get_gc(mode="MLOG10P", include_xymt=False)` after deduplication and removal of invalid positions |
| The returned Figure uses DejaVu Sans, not the theme font, when displayed in Jupyter or saved with `fig.savefig` (files written with `out=` are correct) | rc `font.family` changed to `[theme fonts..., "sans-serif"]` |
| Colorbars for arcs, contact and LD triangle use fixed sizes and do not read `colorbar.length/thickness/position` | Read these keys (length caps: 0.6 of panel width for arcs, 0.36 for corner colorbars); default size changes from about 12–14 × 1.2–1.8 mm to 25 × 2 mm |
| phenogram and phenotype plots bypass the panel core (`make_figure`+`subplots_adjust`, switching to the constrained engine); `Phenotype.plot_*` lacks `style_overrides`, `out`, `title` and other parameters | Go through `compose_grid` (added `Grid.margins`); legends and the QC colorbar are panel-core Keys; parameters added. phenogram gallery images unchanged |

## analysis/: LD, clumping, fine-mapping

- Fixed (forwarded from L2): `clumping.py` did `astype(int)` on `CHR_bim`, crashing on X. The line was removed (L2's `_match_sumstats_with_ref_bim` already maps CHR); both bfile and pfile have chr1+chrX tests. The PLINK loop was split out into `_run_plink_clumps`, reducing `_clump_one` from 332 to 246 lines.
- Fixed (forwarded from L1, partly valid): `ld_sources.open_panel` reads .bim through io and already includes L1's 25/26 fix. LD bundles and the legacy `ld_map` use GWASLab numbering (25 = MT), not PLINK remapping; unrecognized CHR values are now counted with a warning instead of silently dropping rows. The convention is documented in `docs/concepts/intermediate-files.md`.
- Fixed: SuSiE single-study export did not remove missing BETA/SE, so the Python backend got `ValueError: could not convert string to float: ''`; without an N column and no `sample_size` it raised KeyError, and all-missing N raised TypeError. Now non-finite BETA/SE are removed; N is the floor of the mean of non-missing N (consistent with the docstring); no N raises InputError.
- Fixed: coloc (Python), when sdY must be estimated, had one missing EAF turn all five PPs into NaN while `SNP_PP_H4` reported the first SNP. Now rows with missing EAF are dropped and logged, InputError if none remain; `SNP_PP_H4` is empty when there are NaNs. Tests compare against the ABF formula written in the test (rtol 1e-9).
- Fixed: `read_pipcs(group=...)` without a PIP column: KeyError None → InputError; `get_cs_lead` uses a stable sort (ties keep table order).
- Fixed (docs): the window in `extract_variants_in_locus` (fine-mapping, coloc) is the half-open interval `[POS−w, POS+w)`, while `get_proxy` includes both ends; documented in the calculation page and docstring; assertions in `TestGetProxyBasic` are no longer wrapped in `if len(...)`.
- Verified correct: signed LD after allele flipping (bfile, pfile and VCF paths) agrees with `np.corrcoef` times the outer product of signs (≤4e-7); the SMR example agrees with T = z1²z2²/(z1²+z2²).
- TODO: `ld_sources.open_panel` uses `CHR == int(region.contig)`, which fails for non-numeric contigs.

## analysis/: MR, PRS, external tool wrappers

- Verified correct: IVW, Egger (slope, intercept, SE, P), Cochran Q and weighted median agree with statsmodels WLS and the Bowden 2015/2016 formulas to 1e-12; PRS allele matching and sign, and GWAS Catalog effects and CIs after swapping, are correct; PRS-CS output labels match upstream.
- Fixed: failures of the external programs MAGMA, CC-GWAS, scDRS and MTAG were only logged and the path was returned as usual. Now failures raise OpError; bash scripts add `set -e`; temporary files are kept when MAGMA fails; the CC-GWAS .R script is written to the output directory and deleted on success. scDRS conda activation changed to `eval "$(conda shell.bash hook)"` (`conda init` has no effect in a non-interactive shell).
- Fixed: the MTAG script ended with `&`, so the exit code was always 0; `--foo` and `--perfect_gencov` were stuck together; the .sh was left in the current directory; missing `Z_i/P_i/EAF_i/N_i` raised KeyError. Now it runs directly from an argv list, writes no script, and missing columns raise InputError.
- Fixed: the scDRS score file path ignored `out_folder` and the trait name used the study name. It is now `<out_folder>/<trait>.full_score.gz`, with the trait taken from the TRAIT column of the gene set file (multiple traits use scDRS's `@`); reading goes through `io.formats.tabular.read_delimited`.
- Fixed (error classes): ValueError in `ldsc.py`, `r/ccgwas.py` and `novel.py` changed to InputError/UsageError; `process_h5` raises DependencyError when bcftools is missing and InputError for a VCF without an index; LDSC raises InputError on missing N or rsID; giving only one of `samp_prev` and `pop_prev` raises UsageError (previously it silently stayed on the observed scale).
- Fixed (docs): the `phewas` default for `fetch_metadata` was documented as True but is False; the LDSC munge log said "MAF >= maf" but it is `>`, and the "strand-unambiguous" claim was removed; the CC-GWAS page states the prevalence bounds default to 1.1·K and K/1.1; the MR page states the single-instrument behavior.
- Tests added: MAGMA, MTAG, scDRS, CC-GWAS and process_h5 had no tests; they are now tested for arguments and failure handling with fake executables.

## extension/

- Verified correct: simulation (EAS LD scores, 1.2 million SNPs, true h2 = 0.3, rg = 0.5) gives h2 0.302, rg 0.487; liability-scale conversion agrees with Lee 2011; rg is unchanged after flipping alleles and Z for trait 2; `np.geterr()` is restored after running; L2's `_ldsc_errstate` covers all paths that depend on raise. MR-MEGA agrees with the v0.2 golden; no interface problems found.
- Fixed: in rg, when one phenotype fails and all traits have prevalences, `'NA' * c` raised TypeError and the whole rg was lost. Now NA is written (upstream py2 has the same bug).
- Fixed: the argument length check used a lazy `map` that never ran under py3, so with wrong lengths rg was all NA with no error; now raises UsageError. Numeric or list intercepts are converted to strings in the wrapper layer.
- Fixed (docs): "Comparison with LDSC 1.0.1" in ld-score-regression.md now lists the retained upstream behavior (rg does not use two-step by default, the condition-number check has no effect in practice, overlap_matrix is not shrunk, missing chromosomes are simply skipped, cts P is one-sided) and GWASLab's changes (`lstsq(rcond=None)`, errstate limited to entry points, default `munge=False`, extra filters with `munge=True`, rg prevalence required for all traits, rg column names switching between h2_obs/h2_liab with metadata), as well as the new N and deduplication behavior.
- Tests added: `scripts/ldsc_agreement.compare()` is now in the regular tests (about 3 seconds, no external data needed); `np.geterr()` unchanged; duplicate-row and deduplicated inputs give the same h2 and rg; N×1.25 gives h2/1.25.

## viz/: data

- Verified correct: QQ expected quantiles and λ label (Z=[1,3] → 10.991); points and ticks of y-axis truncation (including the inverted lower half of Miami); power for quantitative and binary traits (including the documented 15.20% example); trumpet contours differ from β = √(ncp/(2Np(1−p))) by < 2e-4; regional plot r² when VCF REF/ALT are swapped; compare_effect flipping BETA and EAF; X/Y/MT numbering and positions.
- Fixed: forest accepted SE ≤ 0 (inverted CI that entered the meta), SE = 0 made the fixed effect NaN, and missing groups raised `zero-size array`. Now non-finite BETA and non-finite or ≤ 0 SE are removed and logged, missing groups are shown as "NA"; the pooled estimate uses `fixed_effect_meta` from `algorithm` (Q is still computed locally, because algorithm only has the two-study `cochran_q_from_studies`).
- Fixed (docs): the QQ reference quantiles cited R `ppoints` (a = 3/8 for n ≤ 10, which did not match the example); changed to "(i−0.5)/n for all n", with the example changed to 0.60206, 0.12494; TrumpetPlot.md states that P alone is enough and that the quantitative-trait curves assume a phenotype variance of 1.
- Fixed: variants dropped by compare_effect because of case differences get a separate warning pointing to `qc.fix_allele` (behavior unchanged).
- Tests added: `test_prepare_qq.py` (λ against the scipy median to 1e-10, grouped expected values, label text, equal to the deduplicated autosomal value with duplicates and chrX present); `test_prepare_power.py` (`ncx2` closed form, the documented binary example 0.1520, trumpet contours); the regional r² assertion is the exact value 8/11, plus a `region_panel` test with VCF REF/ALT swapped; the original Sankey test called the function under test in a loop, now replaced by written-out expected bins.

## viz/: appearance

- Fixed: the regional plot r² legends of both `colorbar` and `bars` types ignored `legend.hide: [r2]` and `legend.position: none`, and `find_keys` could not find them.
- Fixed: `distribution.box_fraction` was documented but never read by the code. Now `boxplot` uses it when `width` is not given (all callers give width, so default plots are unchanged).
- Fixed (error classes): non-mapping `style_overrides` (AttributeError), `style=None` (TypeError, now treated as `gwaslab`), empty palette (ZeroDivisionError), unsorted `ld.bins`, reversed or equal `axes.ylim`, non-positive height ratios → UsageError. The schema adds `min_length` and `increasing`. Panel kinds `association` and `regional` without `data:`, and `pip` without `pipcs:` → UsageError (`api/panels.py` also adds the pip check). A wrong `figure.width` in a layout now reports "in layout figure". `region: "chr1:abc"` used to report "'snpid:flanking' requires sumstats" and now lists the valid formats (`qc/normalize_args.py`).
- Fixed: a warning is logged when `save.format` disagrees with the `out` extension (e.g. pdf written to b.png), and Styles.md states that `save.format` takes precedence.
- Fixed (docs): Styles.md said the r² colorbar is inside the panel, but by default it is above; regional-plot.md said "multiple reference variants removed", contradicting the same page, and the CLI usage is unified as `gwaslab-agent plot region`; `plot-manhattan` etc. in the v4 comparison table of `docs/CLI.md` changed to `plot manhattan`; PanelSystem.md adds `aspect`, and `height_ratios` is a layout field, not a style key; V5_VIZ_GAPS.md:544 notes that the single-lead default has been changed back to `colorbar`.
- Verified: a spot check of the 26 items marked "fixed" in development/V5_VIZ_GAPS.md confirmed they are all actually fixed.
- Tests added: a reverse check that every style key is read by viz code (allowlist of 2, read via f-strings); number and colors of power plot curves; rg heatmap stars, values and NaN cells; PNG/PDF/SVG file headers and PNG dpi.
- TODO: the line styles in `prs.py`, the categorical markers in compare_effect, and the markers and bold in forest are still literals (low priority); `legend.hide` gives no notice for unknown names; `sankey.separator_*` and `scatter.dense_alpha` have no property tests yet.

## Gallery images

All redrawn with `examples/7_visualization/render_all.py`; 45 changed. To separate the sources, they were also redrawn in a temporary worktree at HEAD (ea7c7ce7) for comparison:

- Caused by this layer's changes (about 26): three compare_effect ("P ≤"); three sankey (labels and bins); ld_block, panels, arc_full, complex_alphagenome/chromatin/publication/finemap (colorbar size); the remaining `*_full` and others differ in height by 1–16 pixels (the theme font affects titles and text metrics).
- Already inconsistent with the code at HEAD (about 20): mqq, manhattan, manhattan_anno/highlight, region, snp_density, stacked_genome(_qq), style_gwaslab, qq_stratified, effect*, prs_*, trumpet*, etc. Redrawing with HEAD code gives the same result as now, different from the committed images (smaller points, regional plot points missing r² changed to ×, some images previously not downscaled to 1600 px). Updated together so the images match the code.

`gallery.py page --check` passes.

## Checks

- All offline tests (`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`): 5426 passed, 116 skipped, 0 failed. One run midway through the fixes had 1 failure (`test_business_io`: scDRS used `pd.read_csv` directly), now routed through io.
- L3 slow tests (`-m 'slow and not network'`, analysis, viz, extension): 51 passed.
- `test/contract`, `test/schema`: pass (midway, `test_generated_files_in_sync[docs]` failed once because generated files were stale; passed after regeneration).
- `pytest -m manual_io test/analysis/test_ldsc.py` (real EAS LD scores): 5 passed (run by the fix agent).
- `gwaslab-agent dev manifest`, `dev docs`, `dev skill-ref`, `dev check`: ok.
- `gwaslab-agent dev structure --check`: ok; the baseline only shrinks (`_clump_one` 332→246, `process_vcf_to_hfd5` 190→184, `_run_ccgwas` 197→188, `_run_scdrs` 148→145).
- `lint-imports`: 8 kept, 0 broken.
- `test/contract/module_map_baseline.json`: removed 7 modules that now have tests (magma, mtag, process_h5, r/ccgwas, scdrs, viz/prepare/power, viz/prepare/qq).
- Not run: zensical build, network tests. The L3 row in AUDIT.md was not filled in item by item.

# L0 review record (2026-11-26)

L0 of the layer-by-layer review (the plan has been deleted; see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `algorithm/`, `schema/`, `common/` cross-checked against the 31 calculation pages, ARCHITECTURE.md and the tests.
Five read-only reviews (calculation pages in four groups, schema/common in one) plus 4 known xfails. Each item is marked with its handling:

- **Fixed**: fixed in this layer, with tests.
- **Needs confirmation**: would change existing public results; awaiting the maintainer's decision.
- **To Lx**: the problem is in higher-layer code; handled at that layer.

## Confirmed and fixed (maintainer decision)

| Issue | Handling |
|---|---|
| The three λGC implementations disagree: for Z=[1,3] the P route gives 4.339 and the QQ label 10.445, while the correct value is 10.99; `level=0.9` changes only the denominator; MLOG10P=400 gives ∞ | Fixed. All routes first convert to χ², take the `level` quantile of the observed χ² and divide by the same quantile of the null distribution; MLOG10P uses the log tail; the QQ label calls the same function; the log now says "at quantile {level}" |
| When SE ≤ 0, Z is +∞ or has its sign flipped | Fixed. When SE is not a finite positive number, Z, P and MLOG10P are missing |

## Calculation pages

### z-p-chi-square
- To L2: `betap_to_se` gives SE=0 when P=0 (needs confirmation: change to missing).
- To L2: `fill_data(cols=["MLOG10P"])` also writes an unrequested Z column (qc/fill.py:404).
- To L2: `fill_p` applies `astype(int)` to DOF, so missing DOF raises and DOF=1.5 is truncated to 1; the MLOG10P route does not truncate (qc/fill.py:241, 461).
- To L2: `test/qc/test_fill.py` often checks only range or sign; DOF≠1 is untested.
- Missing tests: `CHISQ=1600, DOF=2` gives ∞ MLOG10P; `check_data_consistency` reports an underflowed P=0 as inconsistent.

### genomic-inflation
- Fixed: see above.
- To L4: `test/sumstats/test_sumstats.py:108/130` has two tests both named `test_get_gc_lambda_value`; the latter shadows the former and only checks the type.
- Missing tests (L2): `get_gc` automatic column-selection order, `include_xymt`.

### effective-sample-size
- To L4: `test_sumstats.py:119` only checks that the column exists; `get_ess(value=...)` and zero counts are untested.

### allele-frequency
- To L2: `fill_eaf` (qc/fill.py:115-155) has no tests; `check_af` only checks that the column exists.
- Needs confirmation: `eaf_to_maf` does not validate the range; EAF=1.2 gives MAF=−0.2 (change to missing?).

### hardy-weinberg
- Missing tests (L1/L2): reading `HWE_P`, `check_sanity` and the filtering behavior have no tests at all; the page's claims were confirmed with a script.

### statistical-power
- Weak tests: the genotype-RR and Zhang–Yu routes in `test_power.py` are compared only against their own stored baselines; the page example RR=1.2 → 0.809320 is untested. The reviewer reproduced 0.80932, 0.86553 and 0.11521 with independent formulas.
- Doc mismatch: `power.py:241` cites Skol et al. (2006) (a two-stage case-control design) for the quantitative-trait NCP.

### heritability-scale
- Doc mismatch: `api/ops.py:204` says "One-sided P", but the code uses |z| (two-sided); the page and the core docstring are correct.
- Defect: `h2_obs_to_liab` returns NaN instead of raising when only one prevalence is NaN; `h2_se_to_p(0.2, 0.0)` raises ZeroDivisionError.
- Missing tests: `h2_se_to_p`, the SE output of `h2_obs_to_liab`, returning a scalar when both are NaN, the `ValueError` branch.

### per-snp-r2
- Wrong module tested: `test_two_sample_mr_core.py:32-40` tests `mr_r2_from_bsen` (N−2), not `per_snp_r2_from_se` (N). `per_snp_r2_*`, mode "b", adjusted, F, and returning NaN for monomorphic variants are all untested.
- Needs confirmation: the binary-trait R² card is attached to `population_allele_frequency`, but `ops/h2.py:112-113` actually uses V_G=β²p(1−p) (the TwoSampleMR convention, no factor of 2) while citing Lee et al. (2012) (2p(1−p)β²).
- To L2: `adjusted=True` with N missing raises a bare `KeyError` rather than `InputError`.

### meta-analysis
- To L2 (crash): `ops/meta.py:137-138` casts N to Int64, so a non-integer N (common for effective sample size) makes the whole meta-analysis raise TypeError.
- Weak tests: the page example is verified only on `algorithm.heterogeneity.meta`, not `meta_analyze_multi`; most assertions in `TestMetaAnalyzeMulti` sit behind `if len(...)>0` and only check ranges; the METAL comparison only runs a local binary and has no archived output.

### mr-mega
- Doc mismatch: coefficient SEs are scaled by the weighted residual sum of squares/(K−p) with no floor of 1, which the page does not say; with a perfect fit the intercept SE≈4.8e-17 and `Z=BETA/SE` is about 1e15, while `P` is a joint test, so the two columns disagree.
- Doc mismatch: inputs are stored as float32 (to match v0.2), with precision about 1e-7; the page does not say so.
- Missing tests: the page example (intercept 0.20, slope 0.10).

### two-sample-mr
- Missing tests: the page example (−0.40, 0.08, 5.7330e-7), invariance under flipping all alleles; the two paths that return empty results when MR-Egger exposure has no variance and when the median/mode methods have fewer than 3 instruments.

### smr-heidi
- Doc mismatch: the final normal tail in `heidi_p` uses the Abramowitz–Stegun 26.2.17 approximation (consistent with SMR 1.4.3), which the docstring does not mention; relative error is 2% at z=10.
- Missing tests: the saddle-point branch of `_weighted_chi2_sf` is covered only indirectly via the SMR golden output.

### winners-curse
- Defect: an array `beta` with a scalar `se` raises IndexError, though the docstring allows each argument to be a scalar or an array.
- Missing tests: page example 0.228284; the error for `sig_level=1e-20`. To L2: when the selected lead has NaN SE, `get_lead(wc_correction=True)` aborts entirely.

### cojo
- Doc mismatch: it keeps GCTA's pivot rule (Cholesky diagonal max > 30×min, on the frequency-scaled covariance), which rejects unrelated conditioning sets when allele frequencies differ widely; the page only mentions singularity or collinearity.
- Missing tests: the `phenotype_variance` median formula; the GCTA comparison only runs a local binary and has no archived output.

### lead-variants-and-density
- To L2 (defect): `ops/density.py:40-41` sorts by POS before converting to numeric, so string positions sort lexicographically and counts are wrong.
- Defect: `density_summary.max_index` indexes into the array with NaN removed ([nan,1,5] gives 1 instead of 2); the tests only place NaN after the maximum; there are no callers in src.
- Doc mismatch: `window.py` says `window_bp` is the "maximum distance within a cluster", but it is actually the maximum gap between neighbors; the `window.py` and `signal.py` docstrings cite v4 paths.
- To L2: invalid positions give DENSITY 0 in signal mode and NA in default mode, with no docs or tests.

### abf-finemapping
- Missing tests: `make_credible_set` and `run_abf_finemapping` have only smoke calls; the page example, 0.8/0.95 credible-set sizes and the strict-crossing rule are untested.
- To L2: when SE=0 or BETA is NaN, PIP silently becomes NaN and the remaining variants are renormalized, with no error or log.

### colocalization
- To L3: `run_hyprcoloc` has no tests; the `run_coloc_abf` window is the half-open interval `[POS−w, POS+w)`, neither documented nor tested; the page implies `run_coloc_abf` has a backend option, but only `run_coloc_susie` does; the hard-coded probabilities in `test_finemapping_coloc.py:57-58` have no stated source.

### susie-finemapping
- Missing tests: purity filtering (`min_abs_corr`), deduplication, `n_purity` sampling; the no-N fit checks only PIP, not credible sets.
- To L3: tests for `get_cs_lead` only cover single-variant credible sets; the `sort_values` used to pick the lead is not stable.

### linkage-disequilibrium
- Doc mismatch: the card "Signed dosage correlation and squared LD" points to `ld_r2`, which returns only r²; signed r is in `ops/ld.py:_dosage_r`.
- To L3: equality in `RSQ > ld_threshold`, the window lower bound of 1, monomorphic NaN in the VCF matrix, negative r after flipping and the page example are all untested; the assertions in `TestGetProxy*` all sit behind `if len(result)`.

### ld-clumping
- Doc mismatch: the page example says that with variants 1 kb apart and a 1 kb radius the second variant goes into SP2; the code uses `radius = ceil(kb*1000) − 1`, so 1000 bp is outside the window (999 bp is inside). The code agrees with the PLINK 2 comparison test; fix the docs.
- Weak tests: the PLINK 2 comparison is generated on the fly with the local `plink2`, without recording the version or storing output.

### fst-and-ancestry
- Doc mismatch: the summary says "Wright's F_ST", but the formula and reference are Nei's G_ST (algebraically equal to (H_T−H_S)/H_T).
- Weak tests: the expected values in `test_ancestry_infer.py:71-81` are built with the same convention as the code; the reviewer independently confirmed the code is correct using the 1kg EAS panel. NaN when both frequencies are 1 is untested.

### ld-score-regression
- To L3: `test/golden/ldsc_v101.tsv` is used only by `scripts/ldsc_agreement.py`; no pytest checks the agreement the page claims; `test_ldsc.py` is marked `manual_io` and only checks non-emptiness; Z=BETA/SE and the errors in `_to_ldsc_columns` are untested.

### cc-gwas, mtag, magma, scdrs (external tool wrappers, to L3)
- cc-gwas: an R failure is only logged and results are still returned; the `.R` file is written to the current directory; the prevalence bounds K·1.1 and K/1.1 are not explained; only callability tests exist.
- mtag: the generated script ends with `&`, so the exit code is always 0 and failures go undetected; `extra_args` concatenation is missing a space; no tests.
- magma: `sumstats.dropna()` drops rows on all columns (variants with missing EAF are silently dropped); on failure it only warns and still returns a nonexistent path; the `build` parameter is unused; the note about deleting temporary files is wrong; no tests.
- scdrs: the page says the input is a MAGMA gene z file, but the code passes it unchanged to `munge-gs`, does no conversion and does not read sumstats (medium confidence); failures are only logged; no tests.
- Also: `analysis/genomicsem.py:326,421` and `analysis/ldsc.py:314,773` compute `BETA / SE` directly, bypassing L0's SE validation.

### genomic-sem, polygenic-scores
- No issues. One wording issue in genomic-sem: `ldsc_multi.py:203` says the liability factor is used only when both prevalences are given, but actually a trait without a prevalence gets a factor of 1, so a mixed covariance is still scaled.

### prs-evaluation
- Missing tests: values for the default `standardize=True` (population SD, ddof=0); `R2_LIAB_*` and `DELTA_R2_LIAB` at the entry point.

### phenotype-processing
- Missing tests: PCA error branches (fewer than 2 samples or traits, constant columns, exceeding the numerical rank); the denominator of the explained-variance ratio when `components` is less than the rank.

### summary-statistics-simulation (to L2)
- Needs confirmation (suspected defect): `ops/simulate_ld.py:28-38` scales binary-trait liability by √(K(1−K)/φ(t)); the standard liability→observed scale factor is φ(t)/√(K(1−K)), and the two are close only when K≈0.5 (0.61 vs 0.27 at K=0.01).
- Weak tests: `test_global_h2_near_target` never computes h2; `lambda_gc=1.1` only checks >1.05; the formulas for E[Z], Cov(Z), SE and BETA are all untested.

## schema / common

### schema/status
- Defect: bit-field writes do not check range and overflow into the next field (`set(strand="forward")` then `set(fixed=0x100)` gives strand='reverse').
- Defect: reserved bits can be written but not read: after storing `fixed=0x40`, `get` returns 'none', yet `is_(fixed='none')` is False.
- Defect: `is_(s, fixed=0)` is always False, while `fixed="none"` is True.
- Doc mismatch: `to_legacy` returns any number below 10⁷ unchanged, while `from_legacy` raises on the same input; `to_legacy` turns align `no_ref` into v4's "unchecked"; the information lost in v5→v4 (no_ref, panel/dup/stats/filled) is undocumented.
- Doc mismatch: hm_code 15 is also produced when `strand == 5`, but the docs mention only panel 4; the reset is not triggered on the first check (unchecked→value), while the docs say only "when the value changes"; the align owner list does not match the code; `from_hm_code` drops the input index.
- Missing tests: the hypothesis property tests required by §5.7 (`get(set(s,f=v),f)==v`, `from_legacy(to_legacy(v))==v`, `from_hm_code(to_hm_code(v))`); overflow, reserved bits, `version` limited to 1–7 (`new_status(version=8)` raises OverflowError rather than ValueError).
- Weak tests: `set(changed) <= set(range(3,8))` in `test_status.py:130-139` is always true; the STATUS golden output is a snapshot generated by the code itself.

### schema/headers
- Doc mismatch: the kind table at ARCHITECTURE.md:276 lists `minor_freq`, `id`, `pos` and `enum`, which do not exist; the actual kinds are `frequency`, `variant_id`, `position`, `integer`, `real`, `allele_freq_difference`, `status`.
- Defect (test support): `KIND_TOLERANCE` in `test/_support/compare.py` lacks `allele_freq_difference`, so DAF is compared exactly; no test ensures every floating-point kind has a tolerance.
- Doc mismatch: `cast_frame` modifies its input in place (§5.3 says layers below L4 do not modify inputs).
- Weak tests: `canonical_dtype(header) == h.dtype` is true by definition.

### Other schema
- Doc mismatch: ARCHITECTURE.md:220 lists `patterns.py` under schema/, but it is actually in common/; §5.3 says schema does not log and `log` has no default, but several functions have a `log=None` parameter, and `ensure_status_int` and `write_status` modify in place.

### common
- Doc mismatch: `check_requires` accepts `ref:` and `network` but never checks them (§5.4 step 1 says they are checked at the entry point); `@op` still accepts `name=` and `params_from=`, which the docs say are no longer used; the error classes' `hint_op`/`hint_command` differ from the docs' `hint` naming.
- Missing tests: the mapping from each error class to an exit code; only the outermost `@op` records a step.
- Log: consistent with §5.4, fully tested.

## Handling status (2026-11-26)

**Result-changing modifications confirmed by the maintainer**
- λGC unified on the χ² scale (see above).
- When SE is not a finite positive number, Z, P and MLOG10P are missing.
- `betap_to_se`: SE is missing when P=0, or when BETA=0 and P<1.
- `eaf_to_maf`: MAF is missing when EAF is outside [0,1].

**Fixes that do not change valid results**
- schema/status: undefined field values (including overflow and reserved bits) and versions outside 1–7 raise `ValueError`; `is_(fixed=0)` is equivalent to `"none"`; `from_hm_code` keeps the index; `to_legacy` and `from_legacy` share input checks (v4 seven-digit codes still pass). Added hypothesis property tests (`test/schema/test_status_properties.py`) and fixed the always-true assertion.
- `test/_support/compare.py`: added an absolute tolerance for DAF (`allele_freq_difference`), and a test that every floating-point kind has a tolerance.
- `winners_curse_correct` supports mixing scalars and arrays; `density_summary.max_index` indexes into the original array; `h2_obs_to_liab` raises when only one prevalence is given; `h2_se_to_p` returns missing when SE is not a finite positive number.
- Docs: the kind table in ARCHITECTURE.md, the location of `patterns.py`, align/source owners, the reset rule, information lost in v5→v4, hm_code 15; `docs/StatusCode.md`; removed the wrong citation for the power quantitative NCP and rewrote the derivation; fst now states Nei's G_ST; the LD card is attached to `ops.ld._dosage_r`; v4 paths in window/density; the HEIDI normal-tail approximation; MR-MEGA SE scaling and float32; the COJO pivot rule; the clumping window |Δx| < 1000·kb and its example; coloc backend notes; the ldsc_multi liability factor; `api/ops.h2_se_to_p` now states that it actually computes 1−Φ(|h2/SE|).
- New tests (independent expected values): h2 and per-SNP R² (including adjusted and F), the three power routes (independent formulas, replacing self-stored baselines), the winners' curse page example and errors, the two-sample MR page example and allele flipping, the MR-MEGA page example and statsmodels WLS, the ABF page example, PCA error branches, NaN positions in density.

**Maintainer decision (2026-11-26)**
- `h2_se_to_p` changed to a one-sided test H₁: h2>0, P = 1−Φ(h2/SE): h2=−0.2, SE=0.05 changes from 3.2e-5 to 0.99997; positive estimates are unchanged.

**Not done in this layer, left for later**
- schema: `cast_frame`, `ensure_status_int` and `write_status` modify their inputs in place; several schema functions take `log=None` (§5.3 says no logging); the STATUS golden output is a snapshot generated by the code itself.
- common: `check_requires` does not check `ref:` or `network`; `@op` still accepts `name=` and `params_from=`; `hint` naming; the mapping from error classes to exit codes and "only the outermost op records a step" lack direct tests.
- Missing tests: the SMR `_weighted_chi2_sf` saddle-point branch, COJO `phenotype_variance`, SuSiE purity filtering, F_ST with both frequencies equal to 1, `CHISQ=1600, DOF=2`.
- Binary-trait per-SNP R²: the code matches TwoSampleMR `get_r_from_lor` (V_G=β²p(1−p), no factor of 2); only the citation and the page description need to change to the TwoSampleMR convention.
- Items marked "to L2/L3/L4" are handled at the corresponding layer.

# Genomic SEM in GWASLab — plan

Goal: a built-in NumPy version of the core of
[GenomicSEM](https://github.com/GenomicSEM/GenomicSEM) (Grotzinger et al. 2019,
*Nat Hum Behav*), working on `SumstatsMulti`, with no R and no lavaan. Same approach as the
SuSiE and coloc ports: rewrite (not copy) into `algorithm/`, check against the original's
numbers, keep those numbers in the tests so they run without R.

Source studied: GenomicSEM 0.0.5 (master, `R/ldsc.R`, `usermodel.R`, `commonfactor.R`,
`sumstats*.R`, `commonfactorGWAS*.R`, `userGWAS*.R`, `utils.R`). Licence GPL-3.0, the
same as GWASLab; module docstrings name the source, version and licence.

Status: ⬜ to do · 🟡 in progress · ✅ done.

| | Part | Result | Depends on |
|---|---|---|---|
| ✅ | 0 Reference environment | R + lavaan + GenomicSEM; reference outputs | — |
| ✅ | 1 Multi-trait LDSC | `S`, `V`, `I`, `N`, `m` (+ standardised) | 0 |
| ✅ | 2 SEM fitting | `usermodel`, `commonfactor`: estimates, sandwich SE, model fit | 1 |
| ✅ | 3 Multivariate GWAS | `sumstats` conversion, `commonfactorGWAS`, `userGWAS` → a `Sumstats` | 2 |
| ✅ | 4 Docs | calculation page, guide, tutorial use | 1–3 |
| ✅ | 5 Q_Factor, QTrait | `fit_sem` Q_Factor, `estimate_qtrait` | 2 |

Each part is its own commit and is useful on its own (part 1 gives the full rg matrix).

## Progress

**Part 0 (2026-11-19).** `gwaslab-r` env: lavaan 0.6.19, Matrix 1.6.5, GenomicSEM 0.0.5
(GitHub commit da95d43; `mgsub`/`simsalapar` from conda-forge, the env has no C++
compiler), jsonlite. Reference script and outputs are scratch files; the reference
numbers live in `test/_support/genomicsem_case.py`.

**Part 1 (2026-11-19).** `algorithm/sem/ldsc_multi.py` (`ldsc_multi`, `liability_factor`,
`block_bounds`, `vech`), `analysis/genomicsem.py` (`read_ld_scores`, wide table → arrays),
op `SumstatsMulti.estimate_gcov_by_ldsc` (`multi_mixins/analysis_sem.py`; result in
`multi.gcov`, table of h2 / gcov / rg / intercepts). Simulated case (4 traits, 6,000 SNPs,
overlap, a binary trait, missing SNPs, filtered SNPs, swapped alleles in the R input):
S within 7e-16, V within 4e-18 (relative 3e-13), I, N, S_Stand, V_Stand likewise; 0.02 s.
Confirmed on the R run: cross-trait regressions use `weights_cov` (partial match of
`merged$weights`); `merge(sort = FALSE)` keeps the first table's (genome) order.
Decisions: prevalences as lists with NaN for continuous traits (the CLI cannot pass None
in a list), defaults from each study's metadata; `get_hm3=True` by default; fewer SNPs
than blocks raises instead of reproducing R's `1:0` (a reversed range).
Not done in part 1: saving / loading `gcov` as a file (with part 2, when `fit_sem` reads it).

**Part 2 (2026-11-19).** `algorithm/sem/model.py` (lavaan syntax → parameter table, `:=`
compiler), `nearpd.py` (`Matrix::nearPD`), `fit.py` (RAM Σ and analytic Jacobian, DWLS by
`scipy.optimize.least_squares` with bounds, sandwich SE, Q, CFI, Bentler SRMR, standardised
refit, lavaan `std.all`, delta-method `:=`), `analysis/genomicsem.py` (`_fit_sem`,
`write_gcov` / `read_gcov` JSON), op `SumstatsMulti.fit_sem(model=None, gcov=...)` (result
table LHS OP RHS EST SE STD_GENOTYPE STD_GENOTYPE_SE STD_ALL P; fit in `multi.sem_fit`) and
`estimate_gcov_by_ldsc(save_gcov=...)`.
Checks: 19 lavaan `sem()` parameter tables reproduced row for row (order, auto rows, swaps,
fixed values, df) and their DWLS estimates and `std.all` (1e-5); GenomicSEM `usermodel()`
models one / reg / ghost and `commonfactor()`: estimates, SEs, STD_Genotype(_SE), STD_All,
chisq, p, AIC, CFI, SRMR within 2e-6 relative (GenomicSEM's own two fits of one model
differ by 6e-7 in chisq); nearPD within 1e-14; a fit takes 2-15 ms.
Facts confirmed: lavaan SRMR here is Bentler's (sqrt mean of vech((S − Σ)/sd sdᵀ)²); sem()
puts residual and exogenous rows in data order but orders a user covariance by first
appearance in the model; a label shared with a fixed loading fixes all its rows; `std.all`
of a residual covariance divides by |residual variances|; a fixed `:=` value comes from
the standardised parameters.
Decisions: (1) a shared label (or `==`) is one parameter, so its SE accounts for the
constraint; GenomicSEM 0.0.5 uses lavaan's unconstrained Jacobian (separate columns tied by
an equality) and reports wider SEs — the test reproduces GenomicSEM's SEs from the
unconstrained sandwich to show the cause. (2) Latent correlations outside [−1, 1]: GenomicSEM
prints and returns NULL; here the unstandardised estimates come back with a warning and NaN
fit. (3) `fix_resid` refits with a 1e-4 lower bound on the residual variances when the fit
does not converge (lavaan with `optim.force.converged` rarely triggers it in R).
(4) gcov file: JSON (`gwaslab-gcov-1`: names, S, V, I, N, m, S_std, V_std), small and readable.
Not done in part 2: ML estimation (Q_Factor added in part 5), `imp_cov` output, start values like lavaan's
(own heuristics; all checks converge to lavaan's optimum).

**Part 5 (2026-11-25).** `fit.q_factor` (`usermodel(Q_Factor = TRUE)`: pairs of correlated
factors, residual block between their indicators, only for an admissible fit) in
`sem_fit["Q_Factor"]`; `algorithm/sem/qtrait.py` and op `SumstatsMulti.estimate_qtrait`
(`QTrait()` without plots). Checks against GenomicSEM 0.0.5 on synthetic S/V
(`genomicsem_case.qfactor_case`, `qtrait_case`): Q_Factor of four models (three factors, a
single-indicator factor, a correlation fixed to 0) within 5e-6 relative; QTrait CPM and
follow-up RG/SE/lSRMR within 2e-6 relative, Q within 1e-5, same heterogeneity flags and freed
paths (one and two). `QTrait()` in this build needs ggrepel, corrplot, tidyr and ggpubr for
its plots only; the reference ran a copy without the package check and plots.
Decisions: fractions instead of GenomicSEM's percent strings (LSRMR_REDUCTION) and booleans
instead of `*`/`NS`; P values are not capped at 5e-300.

## What GenomicSEM does (facts the port must reproduce)

### ldsc()
- One pass, **no IRWLS iteration** (unlike Python LDSC). Per trait:
  `tot.agg = M·(mean χ² − 1)/mean(L2·N)` clamped to [0, 1]; `c = tot.agg·N/M`;
  weights `w = 1/(2(1 + c·max(L2,1))²) · 1/max(wLD,1)`; regression weights
  `sqrt(w)/Σ sqrt(w)`; design `[L2, 1]`; free intercept.
- `sep_weights=FALSE` (default): the weight LD score **is the L2 column itself**.
- χ² filter per trait: `chisq.max = max(0.001·max(N), 80)`.
- Cross-trait: Z of trait x sign-flipped when A1 differs; weights
  `(w_x^½ + w_y^½)/Σ(...)`; `N̄ = sqrt(mean N_x · mean N_y)`; free intercept. (The R code
  reads `merged$weights`, which partial-matches `weights_cov`; verify on the reference run.)
- Jackknife: `n.blocks = 200` contiguous blocks in CHR/BP order
  (`floor(seq(1, n, length.out = 201))`); more blocks when k > 18. Pseudo-values of the
  slope; `V = cov(pseudo) · m² / (N_s·N_t·n.blocks)`.
- Liability: `(K²(1−K)²)/(P(1−P)·φ(Φ⁻¹(1−K))²)` per trait; `S ∘ √f√fᵀ`, `V` scaled by
  the vech of the same ratio; `I` not rescaled.
- Returns `S`, `V`, `I`, `N`, `m`; `S_Stand`, `V_Stand` when every h² > 0.

### usermodel() / commonfactor()
- lavaan `sem()` on `sample.cov = S`, `sample.nobs = 2`, **DWLS with W = diag(1/diag V)**
  (ML: `sample.nobs = 200`, `sample.cov.rescale = FALSE`); `optim.dx.tol = 0.01`.
- Sandwich SE: `bread = (ΔᵀWΔ)⁻¹`, `Ω = bread·ΔᵀW·V·WΔ·bread` with the **full V**.
- Model χ²: `Q = ηᵀV⁻¹η`, η = vech(S − Σ̂), full V through its eigendecomposition;
  df from lavaan; `AIC = Q + 2·npar`; CFI against the independence model
  (usermodel: closed form with off-diagonals as residuals, df = k(k+1)/2 − k;
  commonfactor: fits the independence model); SRMR from lavaan.
- Smoothing: if the smallest eigenvalue of S or V is ≤ 0, `Matrix::nearPD(corr = FALSE)`
  with default arguments; warn when S moves > 0.025 or a Z moves > 0.025.
- On failure: lower bound `> .0001` on every residual variance, refit.
- Standardised estimates from a second fit on `S_Stand` with the rescaled V.
- `commonfactor`: `F1 =~ NA*t1 + … ; F1 ~~ 1*F1`.

### sumstats()
- Merge with the reference (MAF ≥ 0.01, optional ambiguous-SNP removal), INFO ≥ 0.6,
  Z = sign(effect)·√χ²₁(P) (high precision below 1e-307), OR → log OR when the median
  rounds to 1.
- Scale per trait: continuous (`OLS`) `β = Z/√(N·varSNP)`; binary (default logistic,
  `se.logit`, `linprob`) divided by `√(β²·varSNP + π²/3)`; `varSNP = 2·MAF(1−MAF)`.
- Align to the reference A1 (sign flip only).

### commonfactorGWAS() / userGWAS()
- Per SNP, S grows by one row: `S[SNP,SNP] = varSNP`, `S[SNP,t] = varSNP·β_t`.
- V grows by `V_SNP` (from SE, the LDSC intercepts I and `varSNP²`; `GC = "standard"`
  uses `√I_xx·√I_yy`, `"conserv"` `I_xx·I_yy`, `"none"` no intercept) and
  `SNPSE² = 0.0005²`; diagonal of I floored at 1.
- Per-SNP DWLS fit with diagonal W, sandwich SE with the full V.
- `commonfactorGWAS`: `F1 =~ t1 + …; F1 ~ SNP; t ~ 0*SNP`, **all parameters free per SNP**;
  Q_SNP heterogeneity (df k − 1).
- `userGWAS(fix_measurement = TRUE)`: fit the model without SNP once, fix every
  non-variance parameter, then fit only the SNP paths and variances per SNP; per-SNP χ²,
  AIC, optional Q_SNP per factor.

**Part 3 (2026-11-20).** `algorithm/sem/gwas.py` (`convert_effects` = `sumstats()` scaling,
`snp_v_block` / `snp_s` / `snp_v` = `.get_V_SNP` / `.get_S_Full` / `.get_V_full` with GC
`standard` / `conserv` / `none`, `BatchRam` + `fit_batch` = batched Levenberg-Marquardt over
(n_snp, n_par) with per-SNP fixed values, batched sandwich and delta method, `user_gwas`,
`commonfactor_gwas`), `analysis/genomicsem.py` (`_gwas_inputs`, `_run_sem_gwas`), op
`SumstatsMulti.run_sem_gwas(model=None, parameter=..., gcov=..., trait_types=...)` → a
`Sumstats` (SNPID rsID CHR POS EA NEA EAF BETA SE Z P Q_SNP Q_SNP_DF P_Q_SNP CONVERGED, plus
CHISQ_MODEL DF_MODEL P_MODEL AIC_MODEL for a user model). `model.renumber` is public; `abs()`
in `:=` is elementwise.
Checks (300 simulated SNPs, 4 traits: continuous, binary with se.logit, continuous, linprob;
30 SNPs compared): conversion within 1e-13; `commonfactorGWAS` estimates within 2e-8, SEs
2e-7, Q 5e-6; `userGWAS` (fix_measurement TRUE and FALSE, a model with Q_SNP) estimates within
3e-7, SEs 2e-8, chisq / AIC / Q_SNP 1e-6. Speed on one core: 285 SNPs commonfactorGWAS 0.43 s
(R 9.5 s), userGWAS 0.09 s (R 4.4 s); 100k SNPs userGWAS 6.2 s (≈250×), commonfactorGWAS 31 s
(≈100×; the Q refit is a second batched fit). All 100k SNPs converged in the batch.
Decisions: (1) MAF from the studies' EAF (mean across traits, folded), not a reference file;
GenomicSEM uses the reference panel's MAF unless the sumstats carry one. (2) `trait_types`
(continuous / binary / linprob) replaces `OLS` / `se.logit` / `linprob`; binary is the
default for a study with a sample prevalence. (3) Z from P as GenomicSEM does (sign from
BETA), P from Z or BETA/SE when there is no P. (4) The conversion lives in `gwas.py`, not a
separate `scale.py`. (5) One reported parameter per run (`parameter=`, default the first
`X ~ SNP` with X not a trait) instead of `sub` lists; the full table stays in the algorithm
result. Not done in part 3: ML estimation, `smooth_check` output, TWAS, `parallel`/MPI
(not needed at this speed).
Real-data check (2026-11-20): BBJ T2D (binary, sample / population prevalence 0.19 / 0.1),
BMI and height (continuous, N 158,284 / 159,095), HapMap3 SNPs (~1.06 M), EAS LD scores from
`test/ref`; GWAS on 4,867 chr7 SNPs (4,000 random + P < 1e-5). LDSC S/V/I within 1e-12
relative (R 11.3 s, gwaslab 2.3 s); usermodel `T2D ~ BMI + HEIGHT` identical to 6 digits;
userGWAS (T2D ~ SNP with BMI and height, fix_measurement) on all 4,867 SNPs: estimates within
1.3e-4 SE, SEs within 8e-7 relative, model chisq within 1e-6 relative; R 115 s, gwaslab 0.8 s.
commonfactor of these traits is not identified (rg −0.28, −0.02, −0.04): R `commonfactor()` and
`commonfactorGWAS()` stop with a singular matrix. Here it exposed two problems, both fixed:
SNPs the batch misses were refitted alone with up to 5,000 evaluations each (minutes for a few
thousand SNPs; now capped at 300, `_REFIT_NFEV`), and a negative factor variance went
unreported (now a warning naming the variance, `_heywood`).
GWAS Catalog check (2026-11-20): BBJ asthma, atopic dermatitis and allergic rhinitis (Sakaue
2021; GCST90018575 / 564 / 572, GRCh37 submitted files) fetched with `gl.download_sumstats`
(~10 min and MD5 checked each), QC'd with `basic_check`, `filter_variants(kind="hapmap3")` and
`assign_rsid` (1.06 M SNPs each). Liability rg 0.29 / 0.51 / 0.25; the common factor fits
(standardised loadings 0.75, 0.38, 0.67). LDSC within 5e-12 relative (R 14.4 s, gwaslab 2.1 s);
`commonfactor` identical to 6 digits. Genome-wide in gwaslab (1.03 M SNPs): commonfactorGWAS
276 s (200 SNPs, 19 loci at P < 5e-8: HLA-DQB1, GATA3, TSLP, IL4R, RORA, IKZF3, …; 18 of them
are GWS in a single trait within 500 kb, mostly asthma, and only ID2 is new; the factor tracks
asthma, which has the most cases, while AR has no GWS SNP. Q_SNP flags only IL1RL1/IL18R1:
the AD effect there is opposite to asthma and AR), userGWAS 176 s. R on 3,498 SNPs (3,000 random, the
P < 5e-8 SNPs, 300 that gwaslab could not fit): commonfactorGWAS 728 s, userGWAS 73 s
(≈ 6 h and 60 h genome-wide). Agreement: userGWAS all SNPs within 2.3e-5 SE (SE 2e-8, Q_SNP
1e-6); commonfactorGWAS 3,019 regular SNPs within 4e-6 SE (SE 1.4e-6, Q 9e-6); 178 SNPs where
a variance goes negative (lavaan warns) within 0.02 SE, Q up to 97 % apart (both optima are
flat). Of the 301 SNPs gwaslab leaves unconverged, R stops with a singular matrix on 282 (it
aborts the whole call; the R script retried them one by one) and returns a result for 19
(13 with a negative-variance warning). Added: per-SNP `NEGATIVE_VARIANCE` column (lavaan's
warning), and the Heywood warning only says "not identified" when most SNPs are affected.

**Closed-form GWAS (2026-11-25).** `run_sem_gwas(analytic=True)` implements the fixed-loading
estimator from de la Fuente et al. (2026). It supports the common factor and first-order user
models with free latent SNP effects. The no-SNP measurement fit runs once, and weighted
regression, sandwich SEs and omnibus Q are computed in batches. BETA, SE and Q were checked
against R `userGWAS(analytic=TRUE)` on a four-trait simulation.
[Estimator and benchmark](../docs/guides/analysis/genomic-sem.md#closed-form-estimation-on-simulated-traits)

## Design in GWASLab

```
algorithm/sem/                 L0, pure numpy (new subpackage)
  ldsc_multi.py               multivariable LDSC → SemCov (S, V, I, N, m, S_std, V_std)
  nearpd.py                   Higham nearPD, same defaults as Matrix::nearPD
  model.py                    lavaan-syntax subset → parameter table → RAM matrices
  fit.py                      DWLS / ML fit, sandwich SE, Q, CFI, SRMR, standardisation
  gwas.py                     sumstats() β/SE conversion, SNP-augmented S/V, batched fits, Q_SNP
analysis/genomicsem.py         L3: reads LD scores, builds arrays from the merged table, runs
sumstats/multi_mixins/analysis_sem.py   L4 ops (analysis.py is at 906 of 1000 lines)
```

Ops (names to settle; follow `estimate_rg_by_ldsc`):

| Op | Input → output | Notes |
|---|---|---|
| `estimate_gcov_by_ldsc` | multi → covstruc file | S, V, I, N, m; liability with `sample_prevalences`, `population_prevalences`; LD scores as in `estimate_h2_by_ldsc` (registered `ref_ld_chr`) |
| `fit_sem` | covstruc → table | `model` (lavaan syntax) or `model=None` for the common factor; results + `modelfit` |
| `run_sem_gwas` | multi + covstruc → `Sumstats` | `model=None` = commonfactorGWAS; output BETA, SE, Z, P, Q_SNP… ready for QC, leads and plots |
| (`plot_rg` exists) | covstruc → figure | `S_Stand` as the rg heatmap |

covstruc file: one `.npz` (S, V, I, N, m, trait names, settings) plus a readable TSV of
S/rg; read back by `fit_sem` and `run_sem_gwas`. Optional: read a GenomicSEM `ldsc()`
result saved with `saveRDS` (needs `rdata`/`pyreadr`, extra dependency).

### Part 2 details: the SEM engine
- Model syntax subset: `=~`, `~`, `~~`, fixed values `1*`, free `NA*`, labels `a*`,
  bounds `a > .0001`, defined parameters `:=` (delta method). Reject other syntax with
  a clear error.
- lavaan `sem()` defaults to reproduce (check each against lavaan on the reference
  models): first loading fixed to 1 (unless `NA*` or `std.lv`), residual variances of
  observed and latent variables added, exogenous latent covariances added, no mean
  structure.
- Implied covariance `Σ(θ) = F(I−A)⁻¹P(I−A)⁻ᵀFᵀ`, analytic Jacobian Δ = ∂vech Σ/∂θ.
- Optimiser: scipy (bounded quasi-Newton or trust region) with analytic gradient; start
  values like lavaan's (to check: only affects convergence, not the optimum, unless there
  are local optima).
- vech ordering: lavaan reorders variables; with a diagonal W and the sandwich, any fixed
  order gives the same numbers, so use our own order and reorder V once.

### Part 3 details: speed
- R fits one lavaan model per SNP (hours for millions of SNPs, needs parallel cores).
- All SNPs share the model structure; only S's SNP row and V's SNP block change. Fit SNPs in
  batches with a vectorised Gauss-Newton on (n_snp, n_par) arrays, starting from the fit
  without SNP; fall back to the scalar fit for SNPs that do not converge.
- Target: ≥ 10× faster than GenomicSEM on one core, same estimates to optimiser
  tolerance.

## Checks against GenomicSEM (part 0)

1. `gwaslab-r` env: `conda install -c conda-forge r-lavaan r-matrix r-data.table …`, then
   `remotes::install_github("GenomicSEM/GenomicSEM")` (downloads from GitHub: ask first).
2. Data:
   - Tests: simulated Z for 4–5 traits from a known factor model on the EAS chr22 LD
     scores in `test/ref` (small, deterministic).
   - Scratch check on real data: 3–5 public traits (for example the BBJ traits chapter 9
     of the tutorial downloads), not in the repository.
3. Targets:

| Quantity | Expected agreement |
|---|---|
| ldsc S, V, I | ~1e-12 (deterministic) |
| nearPD output | ~1e-10 |
| usermodel / commonfactor estimates | optimiser tolerance (~1e-6) |
| sandwich SE, Q, CFI | same formula given the estimates (~1e-6) |
| sumstats β, SE | ~1e-12 |
| GWAS est, SE, Q_SNP | ~1e-6; same failed / warned SNPs |

4. Reference values go into `test/_support/genomicsem_case.py`; tests mirror the
   module paths (`test/algorithm/test_sem_*.py`, `test/analysis/test_genomicsem.py`).

## Not in scope (for now)
HDL instead of LDSC (`hdl()`), stratified enrichment (`enrich`, `s_ldsc`), `paLDSC`,
TWAS mode, MPI, multiple groups.

## Open questions
1. ~~Op names and the gcov file format~~ (part 2: `fit_sem`, JSON).
2. Is reading a saved GenomicSEM `ldsc()` result worth an extra dependency?
3. Which real traits for the scratch check (and later a tutorial example)?
4. ~~Start values in the GWAS loop~~ (part 3: the batched fit starts from the fit without
   SNP and reaches lavaan's per-SNP optimum to 3e-7; start values do not matter here).
5. Equality-constrained SEs differ from GenomicSEM by design (part 2, decision 1): keep, or
   add a GenomicSEM-compatible option?

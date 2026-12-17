# MR-MEGA clean-room specification

Status: specification for the clean-room rewrite. Written 2026-12-17 from the published paper,
the MR-MEGA user documentation on the University of Tartu web page and general statistical
literature only. The interface (names, columns, dtypes, `Comments` values) is fixed by
`INTERFACE.md` in this folder; this file fixes the method.

## 1. Provenance

### Sources read (all accessed 2026-12-17)

| Id | Source | URL | What was used |
| --- | --- | --- | --- |
| [P] | Mägi R, Horikoshi M, Sofer T, Mahajan A, Kitajima H, Franceschini N, McCarthy MI, COGENT-Kidney Consortium, T2D-GENES Consortium, Morris AP. Trans-ethnic meta-regression of genome-wide association studies accounting for ancestry increases power for discovery and improves fine-mapping resolution. *Hum Mol Genet* 2017;26(18):3639–3650. doi:10.1093/hmg/ddx280. PMCID PMC5755684 (verified: the PMC page title is the paper title). | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5755684/ | Full text: Introduction, Results, Discussion, Materials and Methods (distance equation, model (1), the three deviance tests, the Bayes factor equation, Software paragraph, kidney and T2D application methods). Equations were read from the page's MathML. |
| [M] | University of Tartu, Institute of Genomics, "Tools" page, MR-MEGA section (Introduction, Citation, Download notes, "Some additional tools" text, Input files, Running MR-MEGA option list, Output files). | https://genomics.ut.ee/en/tools (the old URL http://www.geenivaramu.ee/en/tools/mr-mega cited in [P] redirects here) | Option descriptions (`--pc`, `--gc`, `--gco`, `-t`, `--qt`), the output column descriptions, the p-value precision note about `fixP.r`. Only the web text was read; `fixP.r`, `manh.r`, `qq.r` were not opened. |
| [C] | MR-MEGA changelog (plain-text release notes, 249 bytes, no code). | https://tools.gi.ut.ee/tools/mrmega_log.txt | v0.2: precalculated PCs (or other variables) may be supplied; v0.1.6: debug output moved to log, a fix to lambda calculation for cohorts when OR/CI input is used. |
| [DR] | Devlin B, Roeder K. Genomic control for association studies. *Biometrics* 1999;55:997–1004. | (general literature; cited by [P] ref. 43) | Definition of the genomic-control inflation factor from the median 1-df chi-square, and its use only for inflation. |
| [S] | Schwarz G. Estimating the dimension of a model. *Ann Stat* 1978;6:461–464. | (general literature; cited by [P] ref. 33 for the Bayes factor) | BIC approximation behind the paper's Bayes factor. |
| [G] | Classical (Torgerson–Gower) multidimensional scaling; Gower JC, *Biometrika* 1966;53:325–338. Purcell S et al., PLINK, *AJHG* 2007;81:559–575 (cited by [M] for MDS). | (general literature) | Double-centring and eigen-decomposition. |
| [W] | Standard weighted least squares with known variances (e.g. McCullagh & Nelder, *Generalized Linear Models*, 2nd ed., deviance of a Gaussian model with known dispersion). | (general literature) | Coefficients, covariance, deviance differences. |

### Sources that could not be accessed

- Supplementary Material of [P] (`supplementary_material_ddx280.pdf`): PMC served a
  proof-of-work bot challenge and the OUP site a Cloudflare challenge. Neither was bypassed.
  Nothing in this spec depends on the supplement; items that the supplement might settle are
  flagged in Section 5.
- Europe PMC REST API returned HTTP 503.

### Statement on source code

No MR-MEGA source code was opened, fetched, downloaded, unpacked or searched (the
`MR-MEGA_v0.2.zip` and `MR-MEGA_v0.1.6.zip` archives were not downloaded; the R helper scripts
were not opened). No GWASLab implementation of MR-MEGA (v4 or v5) and no gwaslab-agent
documentation was read. The only file read inside the repository was `INTERFACE.md` in this
folder. No recollection of MR-MEGA's code was used. Numerical values in Section 4 were computed
with independent scratch Python (NumPy/SciPy) written for this spec.

## 2. Notation

- Studies `k = 1..K` (all studies in the input, in increasing study number). For variant `j`,
  `S_j` is the set of contributing studies and `K_j = |S_j|` (= `Ncohort`).
- `b_kj`, `s_kj` (`SE`), `v_kj = s_kj^2`, `w_kj = 1/v_kj`, `p_kj` (EAF), `n_k` (N, optional).
- `T` = `num_pcs`, the number of ancestry axes; `x_k = (x_k1..x_kT)` the axis coordinates of
  study `k`.
- `A_j` is the `K_j x (T+1)` design for variant `j`: rows `(1, x_k1, ..., x_kT)` for `k in S_j`.

## 3. Specification

### 3a. Study eligibility and minimum number of studies

1. **Contributing study** (INTERFACE.md): `BETA_k`, `SE_k`, `EAF_k` finite, `SE_k > 0`,
   `0 <= EAF_k <= 1`. Only contributing studies enter the variant's fit, `Ncohort`,
   `Nsample`, `EAF` and `Effects`. [P] Software paragraph: MR-MEGA works per variant across
   the studies in which it is present; the `?` code in `Effects` ([M]) means "marker was not
   available in cohort".
2. **Global constraint on axes.** [P] Methods: "the choice of the number of axes ... is
   restricted to T ≤ K−2". [M] `--pc`: "the PC count must be < cohort count - 2. Therefore,
   if five cohorts have been used in the analyse, then the maximum number of PC-s can be
   two!" The two statements differ by one (the manual's example is `T <= K-3`).
   **Rule (follows [M], the program documentation):** require `T <= K - 3`.
   If `num_pcs > K - 3`, log a warning naming `K` and `num_pcs`; do not run MDS; every variant
   that has at least one contributing study gets `Comments = "SmallCohortCount"` (this is
   what rule 3 gives anyway, since `K_j <= K`). (GWASLab choice: warn rather than raise,
   because INTERFACE.md lists no error for this case.)
3. **Per-variant minimum.** The residual test has `K_j - T - 1` df ([P] Methods). [P] and
   [M] state the constraint only for the whole analysis. **GWASLab choice:** apply the same
   bound per variant: the variant is fitted only when `K_j >= T + 3` (residual df ≥ 2);
   otherwise `Comments = "SmallCohortCount"`. Justification: it is the manual's stated
   constraint applied to the studies that actually inform the variant; it guarantees a
   residual heterogeneity test with at least 2 df. The bound applies for `T = 0` too
   (`K_j >= 3`).
4. **Order of `Comments` checks** (GWASLab choice; first match wins):
   `NoValidStudies` (`K_j = 0`) → `NoAncestryMarkers` (`T > 0` and no marker, 3b) →
   `SmallCohortCount` (`K_j < T + 3`) → `collinear` (3c.4) → `NumericalFailure` (3c.5).
   `Ncohort`, `Nsample`, `EAF` and `Effects` are filled for every variant, fitted or not.

### 3b. Ancestry axes

1. **Distance** ([P] Methods, equation for `d_kk'`): over selected marker set `J`,

   $$d_{kk'} = \frac{\sum_j I_j (p_{kj} - p_{k'j})^2}{\sum_j I_j},$$

   i.e. the mean over selected markers of the squared difference in effect-allele frequency.
   EAF is used as given (alleles are already aligned, INTERFACE.md; the squared difference
   is the same for either allele). `D = [d_kk']`, symmetric, zero diagonal.
2. **Marker selection, automatic** ([P] Methods: "We recommend dividing the genome into 1 Mb
   bins, and utilising one variant with MAF of at least 5% in all GWAS from each bin"; the
   distance is taken "across autosomal variants").
   - Candidate: `CHR` in 1..22 (autosomes); every one of the `K` studies contributes
     (3a.1); `min(p_k, 1 - p_k) >= min_maf` in every study.
   - Threshold: the parameter `min_maf`. [P] recommends 0.05; the INTERFACE default is 0.01
     (see Section 5).
   - Bins: `bin = floor(POS / 1_000_000)` within each `CHR` (GWASLab choice: fixed,
     non-overlapping 1 Mb bins starting at position 0; [P] does not say where bins start).
   - One marker per non-empty bin. **GWASLab choice** of which one: the candidate with the
     smallest `POS`; ties broken by `SNPID` (string order, if the column exists), then by
     the tuple of study EAFs in study order (lexicographic). This is deterministic and
     independent of input row order. Exact duplicate rows give identical distances, so any
     remaining tie is immaterial.
3. **Marker selection, user supplied** (`selected_marker_snpids`; [C] v0.2 allows
   precalculated axes, [P] leaves the marker set to the user via `I_j`). **GWASLab choice:**
   - Requires a `SNPID` column, else `UsageError`.
   - Use every row whose `SNPID` is in the list and in which all `K` studies contribute; the
     MAF filter, autosome filter and binning are **not** applied (the user chose them).
   - Log how many listed IDs were found and usable; listed IDs absent from the table are
     reported as a count.
4. **No markers** (`T > 0` and the marker set is empty): log a warning; every variant with
   `K_j >= 1` gets `NoAncestryMarkers`. When `T = 0`, no markers or MDS are needed.
5. **Classical MDS** ([P]: "multi-dimensional scaling of the distance matrix, D"; [M] cites
   PLINK MDS; [G]). With `J_K = I - 11'/K`,

   $$B = -\tfrac12 J_K D^{(2)} J_K,\qquad D^{(2)}_{kk'} = d_{kk'}^2,$$

   eigen-decompose `B = V Λ V'` with `λ_1 >= λ_2 >= ...`, and set
   `x_kt = sqrt(max(λ_t, 0)) · V_kt` for `t = 1..T`.
   Interpretation note: `d_kk'` from 3b.1 is used as the dissimilarity, exactly as the
   paper's equation defines it, and classical MDS squares dissimilarities. The paper also
   calls `D` a matrix of "Euclidean distances"; if the intended dissimilarity were
   `sqrt(d_kk')`, `B` would be `-1/2 J D J`. This spec follows the equation as printed
   (see Section 5).
6. **Number of axes**: `T = num_pcs` leading axes. If `λ_t <= 1e-12 · λ_1` (or `λ_1 <= 0`)
   for some `t <= T`, log a warning that axis `t` is degenerate (GWASLab choice). The axis is
   kept, its coordinates are ~0, and the rank check (3c.4) marks variants `collinear`.
7. **Sign convention** (GWASLab choice, undocumented in [P]/[M]): for each axis, the study
   with the largest `|x_kt|` gets a positive coordinate; among ties within a relative
   `1e-12`, the first in study order decides. Scale is the classical-MDS scale above (no
   further standardisation). Axes are centred (`sum_k x_kt = 0`) by construction. Equal
   eigenvalues make the axes within the tied eigenspace arbitrary; log a warning when
   `|λ_t - λ_{t+1}| <= 1e-10 · λ_1` for `t < T` and some `λ_{t+1}` among the kept axes.
   The three test statistics depend only on the column space of the design, so they do not
   depend on sign, scale or rotation within a tied eigenspace; `beta_t`/`se_t` (`t >= 1`) do.
8. Axes are computed once, from all `K` studies, and used for every variant.

### 3c. Per-variant weighted regression

1. **Model** ([P] eq. (1)): `E(b_kj) = α_j + Σ_t β_tj x_kt`, each study weighted by
   `v_kj^{-1}` ([P]: "The contribution of the k th GWAS is weighted by the estimated inverse
   variance of the reference allele effect"). With `W = diag(w_kj)`, `k in S_j`:

   $$\hat\theta = (A'WA)^{-1}A'Wb,\qquad \hat\theta = (\hat\alpha,\hat\beta_1,\ldots,\hat\beta_T).$$

   `beta_0 = α̂`, `beta_t = β̂_t`.
2. **Standard errors**: `se_t = sqrt(diag((A'WA)^{-1}))`, **not** multiplied by a residual
   variance estimate. Basis: [P] treats the variances as known and refers all deviance
   differences directly to chi-square distributions (Gaussian model with dispersion fixed at
   1, [W]); [P] gives no explicit SE formula, so this is a GWASLab choice consistent with the
   paper's tests. Residual heterogeneity is tested separately (3d), not absorbed into SEs.
3. **Deviance** of a fitted sub-model with known variances is its weighted residual sum of
   squares `RSS = Σ_k w_k (b_k - fitted_k)^2` ([W]).
4. **Rank deficiency** (GWASLab choice): compute the singular values of `W^{1/2} A` after
   scaling each column to unit Euclidean norm; if `σ_min <= 1e-10 · σ_max` (or any column has
   zero norm), set `Comments = "collinear"` and leave statistics NaN. No pseudo-inverse fit.
   Typical cause: the contributing studies have identical or linearly dependent coordinates.
5. If any output statistic is non-finite after a full-rank fit, `Comments =
   "NumericalFailure"`, statistics NaN.
6. Numerically, solve by QR/least squares on `W^{1/2}A` and `W^{1/2}b` (or Cholesky of
   `A'WA`); compute deviances from residuals or the identities in 3d. Variants that share
   `S_j` share `A` and can be fitted together (INTERFACE.md).

### 3d. The three tests ([P] Methods)

With `RSS_full` (model (1) unconstrained), `RSS_int` (intercept only, `β = 0`), and
`RSS_null = Σ w_k b_k^2` (all parameters 0):

| Test | Statistic | df | [P] wording |
| --- | --- | --- | --- |
| Association | `X = RSS_null − RSS_full = θ̂'(A'WA)θ̂` | `T + 1` | "comparing the deviance of model (1) with α = β1 = … = βT = 0 to that for which the parameters are unconstrained" |
| Ancestry heterogeneity | `RSS_int − RSS_full` | `T` | "with β1 = … = βT = 0" |
| Residual heterogeneity | `RSS_full` | `K_j − T − 1` | "the deviance of model (1), with all parameters unconstrained" |

`RSS_int = Σ w b^2 − (Σ w b)^2 / Σ w` is Cochran's Q, so
`ancestry + residual = Q` (useful as a check). With `T = 0` the ancestry statistic is 0 with
0 df; GWASLab choice: report `chisq_ancestry_het = 0`, `ndf = 0`, `P = NaN` (a 0-df test has
no p-value). `P = chi2.sf(statistic, df)`. [P] also defines a 1-df test per axis
(`β_t = 0`); it is not in the INTERFACE output and is not required.

### 3e. Genomic control

1. **Input GC** (`use_genomic_control`; [M] `--gc`: "Use genomic control correction on input
   files"; [P]: "MR-MEGA can perform genomic control at the study level"). Neither source
   defines the statistic. **GWASLab choice** following [DR]: for each study `k`,

   $$\lambda_k = \max\!\left(1,\ \frac{\operatorname{median}_j (b_{kj}/s_{kj})^2}{\chi^2_{1,0.5}}\right),\quad \chi^2_{1,0.5} = 0.454936423119572,$$

   over all variants where study `k` contributes (all chromosomes; not only markers). Then
   `s_kj ← s_kj · sqrt(λ_k)`. The floor at 1 follows [DR], who use GC only to correct
   inflation. Log each `λ_k` (before flooring). A study with no contributing variant keeps
   `λ_k = 1`. Input GC is applied before the fit; it does not affect marker selection or MDS.
2. **Output GC** (`use_gco`; [M] `--gco`: "Use second genomic control correction on output
   file"; [P]: genomic control "after meta-regression", and in the kidney application
   "corrected for a second round of genomic control (λGC = 1.017)"). **GWASLab choice:**
   - `λ_out = max(1, median(chisq_association over fitted variants) / χ²_{T+1, 0.5})`,
     where `χ²_{T+1,0.5} = chi2.ppf(0.5, T+1)` (the association statistic has `T+1` df, so
     the 1-df constant of [DR] would be wrong).
   - Apply: `chisq_association ← chisq_association / λ_out`, recompute its P and `lnBF`;
     multiply every `se_t` (`t = 0..T`) by `sqrt(λ_out)`. Heterogeneity statistics are left
     unchanged (λ_out measures inflation of the association statistic, not of between-study
     contrasts).
   - Log `λ_out` (before flooring). With no fitted variant, `λ_out = 1`.

### 3f. Other output columns

1. **lnBF** ([P] Fine-mapping: `Λ_j = exp[(X_j − (T+1) ln K)/2]`, a Schwarz/BIC
   approximation [S]): `lnBF = (X_j − (T+1) ln K_j)/2`, natural log, using the (possibly
   GCO-corrected) association statistic. **GWASLab choice:** `K` is the variant's
   `K_j` (the number of observations in its regression, as in BIC); it equals the paper's
   `K` when every study contributes.
2. **Nsample** ([M]: "total number of samples"): sum of `N_k` over contributing studies
   whose `N_k` is finite and ≥ 0; missing `N` counts 0; `0` when no `N_i` column. Rounded to
   the nearest integer (GWASLab choice).
3. **EAF** ([M]: "average effect allele frequency (weighted by the samplesize of each input
   file)"): `Σ n_k p_k / Σ n_k` over contributing studies with usable `n_k`. **GWASLab
   choice:** when `Σ n_k = 0` (no or missing N), the unweighted mean of `p_k` over
   contributing studies; NaN when `K_j = 0`.
4. **Effects** ([M]): one character per study, in study order: `+` if `b_k > 0`, `-` if
   `b_k < 0`, `0` if `b_k == 0`, `?` if not contributing. [M] `-t` (p-value threshold for
   showing direction, default 1, i.e. always show) is not exposed; GWASLab behaves as the
   default. Input GC does not change signs.
5. `Ncohort = K_j`. Other derived columns (`BETA`, `SE`, `P`, `Z`, `Q_HET`, `DOF`, `P_HET`,
   `I2_HET`) are defined in INTERFACE.md from the quantities above. `I2_HET` with
   `Q_HET = 0`: GWASLab choice `0.0`.

### 3g. P-value precision

[M]: "As the current C++ library enables to calculate p-values>1e-14, you can use fixP.r
script to recalculate p-values in R based on chisq and ndf values down to
p-values>1e-325." Therefore p-values are computed directly from statistic and df with the
upper tail, `scipy.stats.chi2.sf(x, df)` (INTERFACE.md), never `1 − cdf`, giving full
relative precision down to the double-precision underflow (~1e-308; denormals to ~5e-324).
Results that underflow are reported as `0.0` (GWASLab choice; callers needing more can use
`chi2.logsf`). `x = 0` gives `P = 1`.

## 4. Test vectors

All values computed independently (hand algebra where stated, else scratch NumPy/SciPy).
Suggested tolerance: `rtol = 1e-9` unless stated.

**TV1 — distance (hand).** K=3 studies, 2 markers, EAF rows: s1 `(0.1, 0.5)`, s2
`(0.3, 0.5)`, s3 `(0.1, 0.9)`. `d12 = (0.2² + 0)/2 = 0.02`, `d13 = (0 + 0.4²)/2 = 0.08`,
`d23 = (0.2² + 0.4²)/2 = 0.10`.

**TV2 — MDS, collinear points (hand).** `D` of TV1. Since `0.02 + 0.08 = 0.10`, the three
studies lie on a line at mutual distances `d`: s2 at −0.02 and s3 at +0.08 relative to s1;
centring at the mean 0.02 gives `x = (−0.02, −0.04, 0.06)` for T=1 (largest |x| is s3,
positive). `B = [[4,8,−12],[8,16,−24],[−12,−24,36]]·1e-4`, `λ = (5.6e-3, 0, 0)` (numerically
~1e-18). Requesting T=2 here makes axis 2 degenerate (warning; variants `collinear`).

**TV3 — MDS, two studies (hand).** `D = [[0, d],[d, 0]]`, `d = 0.04`:
`B = (d²/4)[[1,−1],[−1,1]]`, `λ1 = d²/2 = 8e-4`, `x = (d/2, −d/2) = (0.02, −0.02)` (tie in
|x|: first study positive).

**TV4 — MDS, five studies (numeric).** EAF (4 markers):
s1 `(.10,.20,.30,.40)`, s2 `(.12,.22,.28,.45)`, s3 `(.30,.10,.50,.20)`,
s4 `(.35,.12,.55,.15)`, s5 `(.60,.40,.10,.30)`.
`D` upper triangle: d12 .000925, d13 .0325, d14 .048475, d15 .085, d23 .039425,
d24 .05645, d25 .079425, d34 .001975, d35 .0875, d45 .091475.
`λ1 = 5.6246882063e-3`, `λ2 = 2.0907920210e-3`; T=2 coordinates:

| study | x1 | x2 |
| --- | --- | --- |
| 1 | −0.014549933 | −0.0206863222 |
| 2 | −0.0064774463 | −0.0262529359 |
| 3 | −0.0217122907 | 0.0123404664 |
| 4 | −0.0232746892 | 0.0278546351 |
| 5 | 0.0660143592 | 0.0067441566 |

(rtol 1e-8; sign rule: largest |x| per axis positive — s5 on axis 1, s4 on axis 2.)

**TV5 — WLS, 4 studies, equal weights (hand).** T=1, `x = (−1, −1, 1, 1)`,
`b = (0.1, 0.2, 0.3, 0.5)`, `SE = 0.1` (w = 100).
`beta_0 = mean(b) = 0.275`, `beta_1 = Σxb/Σx² = 0.5/4 = 0.125`, `se_0 = se_1 =
sqrt(1/400) = 0.05`. Fitted `(0.15, 0.15, 0.4, 0.4)`, residuals `(−.05, .05, −.1, .1)`.
`RSS_full = 100·0.025 = 2.5`; `Q = RSS_int = 8.75`; association `= 400·0.275² + 400·0.125²
= 36.5` (df 2, `P = exp(−18.25) = 1.1861120151e-08`); ancestry `= 6.25` (df 1,
`P = 0.012419330651552`); residual `2.5` (df 2, `P = exp(−1.25) = 0.28650479686019`).
`lnBF = 18.25 − ln 4 = 16.863705638880`. `Z = 5.5`, `I2_HET = (2.5−2)/2.5 = 0.2`.
(Needs K_j = 4 ≥ T+3 = 4: fitted.)

**TV6 — WLS, unequal weights, TV4 axes (numeric).** T=2, all 5 studies,
`b = (0.05, 0.08, 0.20, 0.25, −0.02)`, `SE = (0.02, 0.03, 0.04, 0.05, 0.03)`.
`beta = (0.10464681012287, −2.1535741678526, 3.1154314785965)`,
`se = (0.015294278739240, 0.43560871315458, 0.79579300845347)`;
association 60.466860159263 (df 3, P 4.671959098918e-13); ancestry 30.259030289761 (df 2,
P 2.687416991459e-07); residual 3.3386953962924 (df 2, P 0.18836989960669);
`lnBF = 27.819273210980` (K_j = 5). Checked against `numpy.linalg.lstsq` on the
`sqrt(w)`-scaled system. **Invariance:** multiplying the axes by `(−3, 0.5)` leaves all three
statistics and `beta_0`, `se_0` unchanged; `beta_1, beta_2` become `(0.717858056,
6.2308629572)`, `se_1, se_2` become `(0.1452029044, 1.5915860169)`.

**TV7 — input GC (hand/numeric).** Study z-scores `(0.5, 1, 1.5, 2, 3)` → chi-squares
`(0.25, 1, 2.25, 4, 9)`, median 2.25, `λ = 2.25/0.454936423119572 = 4.945746011214906`;
an SE of 0.1 becomes `0.1·sqrt(λ) = 0.2223903327758`. z-scores `(0.1, 0.2, 0.6)`: raw
`λ = 0.0879243735327` → floored to 1 (SEs unchanged).

**TV8 — output GC (hand).** T=1 (df 2, `χ²_{2,0.5} = 2 ln 2 = 1.3862943611199`). Association
statistics `(1, 2, 3)`: `λ_out = 2/(2 ln 2) = 1/ln 2 = 1.442695040888963`; corrected
`(ln 2, 2 ln 2, 3 ln 2) = (0.6931471806, 1.3862943611, 2.0794415417)`, P `(2^{-1/2}, 1/2,
2^{-3/2}) = (0.7071067812, 0.5, 0.3535533906)` (sf of χ²₂ is `exp(−x/2)`). Applying the same
`λ_out` to TV5: association `36.5/λ_out = 25.29987209044`, P 3.2077652559e-06,
`lnBF = 11.263641684099`, `se_0 = 0.05·sqrt(λ_out) = 0.0600561204393`; ancestry and residual
unchanged.

**TV9 — lnBF (hand).** `X = 40`, `T = 2`, `K_j = 10`: `(40 − 3 ln 10)/2 =
16.546122360509`.

**TV10 — rank deficiency.** T=1; a variant whose 4 contributing studies all have
`x = 0.2` (e.g. 4 of 6 studies share coordinates): `A` has rows `[1, 0.2]`, so column 2 =
0.2 × column 1; after unit-norm column scaling both columns equal `(1,1,1,1)/2` and the
singular values are `(sqrt(2), 0)` for any weights
(the unscaled 3-row case gives `(1.7663521733, ~3e-17)`) → `collinear`. With only 3 such
studies the comment is `SmallCohortCount`, which is checked first.

**TV11 — too few cohorts.** T=2, variant with K_j = 4 → `SmallCohortCount` (needs 5).
Input with K = 4 studies and `num_pcs = 2` → warning, all variants with ≥1 study
`SmallCohortCount`, no MDS. Variant with no contributing study → `NoValidStudies`,
`Effects` all `?`, `Nsample = 0`, `EAF = NaN`.

**TV12 — Nsample, EAF, Effects (hand).** 4 studies; for one variant: study 1 `BETA 0.1,
EAF 0.2, N 1000`; study 2 `BETA 0, EAF 0.5, N 500`; study 3 `BETA −0.2, EAF 0.3, N NaN`;
study 4 not contributing. `Ncohort = 3`, `Nsample = 1500`, `EAF = (200 + 250)/1500 = 0.3`,
`Effects = "+0-?"`. Same variant without any `N_i` columns: `Nsample = 0`,
`EAF = (0.2+0.5+0.3)/3 = 0.3333333333`.

**TV13 — marker selection.** K=2, `min_maf = 0.05`, all studies contributing unless stated:

| row | CHR | POS | SNPID | EAF_1 | EAF_2 | selected? |
| --- | --- | --- | --- | --- | --- | --- |
| a | 1 | 1 200 000 | rsA | 0.30 | 0.40 | yes (bin 1, smallest POS) |
| b | 1 | 1 900 000 | rsB | 0.20 | 0.25 | no (same bin, later) |
| c | 1 | 999 999 | rsC | 0.03 | 0.40 | no (MAF < 0.05 in study 1) |
| d | 1 | 500 000 | rsD | 0.50 | 0.50 | yes (bin 0; row c ineligible) |
| e | 23 | 100 | rsE | 0.40 | 0.40 | no (not autosomal) |
| f | 2 | 1 200 000 | rsF | 0.40 | missing | no (not in all studies) |
| g | 2 | 1 300 000 | rsG | 0.96 | 0.90 | no (MAF 0.04 in study 1) |

Selected `{a, d}`; result must not change when rows are shuffled. With
`selected_marker_snpids = ["rsC", "rsE", "rsF"]`: markers `{c, e}` (MAF/autosome filters
skipped; f lacks study 2).

**TV14 — P precision.** `chi2.sf(100, 1) = 1.5239706048320995e-23` whereas
`1 − chi2.cdf(100, 1) = 0.0`; `chi2.sf(60, 1) = 9.485737571073854e-15` (below MR-MEGA's
documented 1e-14 floor); `chi2.sf(1400, 3) = 2.945619361016289e-303`;
`chi2.sf(3000, 1) = 0.0` (underflow, reported as 0).

## 5. Known or possible differences from the MR-MEGA v0.2 program

These follow from documentation gaps or deliberate choices; the program was not run or read.

1. **Distance used in MDS** (3b.5): the paper's equation (mean squared EAF difference) is
   used as the dissimilarity and squared by classical MDS. If the program uses the square
   root (a true Euclidean distance, as the word "Euclidean" in [P] suggests) or a mean
   absolute difference ("mean allele frequency difference" in the Discussion of [P]), axes,
   `beta_t`, `se_t` (t ≥ 1) and, through the different column space, all three statistics
   will differ. Highest-priority item to check against published MR-MEGA results.
2. **Axis sign, scale and centring** (3b.5–3b.7): undocumented; affects `beta_t`/`se_t`
   for `t >= 1` and `beta_0`/`se_0` (intercept = effect at the axes' origin). Statistics are
   unaffected by sign/scale.
3. **Marker selection details**: bin origin, which marker per bin, autosome restriction, the
   MAF default (INTERFACE default 0.01 vs. the 0.05 recommended by [P]) and the handling of
   user markers may differ from the program. [M] documents neither binning nor a MAF option.
4. **Minimum cohorts**: [P] allows `T = K − 2` (residual df 1); this spec follows [M]
   (`T <= K − 3`) and applies it per variant. The program may fit variants with fewer
   cohorts or apply the bound only globally.
5. **SE scaling** (3c.2): SEs are unscaled (known variances). If the program scales by the
   residual mean square, `se_t` will differ (statistics are unaffected).
6. **Genomic control**: statistic, variant set, floor at 1, and what GCO corrects (here:
   association statistic, its P and lnBF, and all SEs; not heterogeneity tests) are GWASLab
   choices. Also INTERFACE defaults turn both GC steps **on**, whereas in [M] `--gc` and
   `--gco` are opt-in flags.
7. **lnBF**: uses `K_j` per variant; the program may use the total number of cohorts.
8. **P values**: full precision via `chi2.sf`; the program's documented output is limited
   to P > 1e-14 ([M]), so very small P values will differ (ours are correct).
9. **EAF without N, Nsample rounding, `T = 0` ancestry test (P = NaN)**,
   `I2_HET` at `Q = 0`: GWASLab choices.
10. **Input formats**: binary-trait input as OR with 95% CI, strand flipping, allele
    alignment and `--filter` options of the program are out of scope (INTERFACE.md takes
    aligned BETA/SE). `-t` direction threshold is fixed at its default 1.
11. **Supplementary material of [P] was not read** (inaccessible); it may document details
    of items 1–3.

## 6. Black-box calibration

Added 2026-12-17 by the implementer after comparing the implementation with
`test/golden/mrmega_v02.tsv` (MR-MEGA v0.2 run as a black box; CALIBRATION.md). Only that
output file and the fixture inputs in `test/_support/mrmega_case.py` were used. Scratch
scripts: one-off NumPy/SciPy, not kept in the repository. Relative differences below are the
maximum over all fitted variants and both sizes unless stated; the golden file has 6
significant digits (rounding up to 5e-6 relative).

### Method of inference

Cochran's Q (`ancestry + residual`) does not depend on the axes and matched the golden file
from the start (max rel. diff 2e-6), which fixes the weights as `1/SE^2`. The residual
statistic depends only on the column space of `[1, X]`; fitting an unconstrained 6x2 `X` to
the 16 (17) residual statistics reproduced them to 2e-6, identifying that column space
(projector) uniquely. Candidate MDS readings and marker sets were then compared with it by
exhaustive search over all 2^15 (2^16) subsets of the variants present in every study.

### Decisions

| Item | Alternatives tried | Adopted | Evidence |
| --- | --- | --- | --- |
| Distance in MDS (3b.5, §5.1) | (a) `d_kk'` squared again by classical MDS, `B = -1/2 J D^(2) J` (spec as written); (b) `d_kk'` used as a squared Euclidean distance, `B = -1/2 J D J` (the "Euclidean" wording); (c) mean absolute difference, both ways; (d) frequencies folded to MAF; (e) pairwise-complete variants | **(b)** | Only (b) with markers {v3, v4, v5, v7, ..., v17(, v18)} reproduced the projector (max abs. diff 4e-7 / 9e-7, sizes 17 / 18). No subset under (a), (c) or (d) came within 2e-2. |
| Axis scale and origin (3b.5–3b.7) | classical-MDS scale `sqrt(λ)`, centred | as spec | `beta_0`, `se_0` (origin-dependent) and `|beta_t|`, `se_t` (scale-dependent) match to 7e-6. Signs compared up to sign as CALIBRATION.md allows. |
| Coefficient SEs (3c.2, §5.5) | unscaled `sqrt(diag((A'WA)^-1))`; scaled by `sqrt(RSS/(K_j-T-1))`; scaled by `max(1, ·)` | **scaled by residual mean square, no floor** | unscaled: max rel. diff 0.85 in every `se_t`; scaled: 3e-6; floored: 1.1 (variants with `RSS/df < 1`, e.g. v5 and v6 with `--gc`, need the unfloored scale). The all-zero-effect variant v17 has `se = 0` in the program, as the scaled formula gives. The three tests are unaffected. |
| Marker choice within a 1 Mb bin (3b.2) | smallest POS (spec); largest POS; all variants (no binning) | **largest POS** (ties: largest SNPID, then largest EAF tuple) | Bin 1 holds v2 (1,001,000) and v3 (1,200,000); only v3 is in the program's set. Unbinned and smallest-POS sets do not reproduce the projector. Largest POS and largest MAF both pick v3; position was adopted as the simpler rule. |
| Bin 0 / variant v1 | — | **not adopted (residual difference 1)** | The program's set excludes v1 (POS 1000, alone in bin 0, min MAF 0.0685, present in all studies). No reading of [P] or [M] excludes it (MAF, autosome and completeness filters pass; v9 with MAF 0.0528 is used). GWASLab keeps v1. |
| MAF default (§5.3) | 0.01 (INTERFACE), 0.05 ([P]) | 0.01 (unchanged) | Undetermined: every fixture variant has MAF >= 0.0528 in all studies. |
| Minimum cohorts (3a.3, §5.4) | `K_j >= T+2`; `K_j >= T+3` | **`K_j >= T+3`** (spec) | v11 (`K_j = 4`, T = 2) is `SmallCohortCount`; v6 (`K_j = 5`) is fitted. |
| Input GC statistic (3e.1) | median `z^2`/0.4549 over all contributing variants (spec); mean `z^2` | **median** (spec) | Factors back-solved from the `--gc` output equal median `z^2`/0.454936 exactly when the study has an even number of variants (studies 2, 3, 6 of size 17; 1, 4, 5 of size 18: rel. diff < 1e-5). Mean `z^2` is far off (15.1 vs 8.04 for study 1). Floor at 1: untestable (all factors > 1); kept per [DR]. |
| Median of an odd count (GC centre) | true median; lower middle order statistic | **true median (residual difference 2)** | For odd counts the program used the order statistic just below the median (1-based `x_((n-1)/2)`): size 17, study 1: back-solved 8.04453 = sorted value 8 of 17, median 11.7332; study 4: 3.53019 vs 4.97835; study 5: 1.94831 vs 2.45677; size 18 studies 2, 3, 6 likewise. Output GC shows the same: size 18 (17 fitted variants) ratio 8.51865 = lower value, median gives 9.83870; size 17 (16 fitted) ratio 11.4556 = median. This is not a reading of [DR], [P] or [M]; GWASLab keeps the median. For genome-wide data the two neighbouring order statistics differ negligibly. |
| Output GC df (3e.2) | `chi2.ppf(0.5, 1)`; `chi2.ppf(0.5, T+1)` | **`T+1`** (spec) | size 18, `--gco`: the variant at the GC centre gets `chisq = 2.36597 = chi2.ppf(0.5, 3)`, `P = 0.5`. |
| What output GC corrects (3e.2, §5.6) | association statistic + P + lnBF + all SEs (spec); association statistic + P only | **association statistic and its P only** | With and without `--gco`: `lnBF`, every `beta_t`, `se_t`, ancestry and residual columns are identical (max abs. diff 0). |
| lnBF `K` (3f.1, §5.7) | `K_j`; total `K` | **`K_j`** (spec), from the statistic **before** output GC | v6 (`K_j = 5`): `lnBF = (38.5753 − 3 ln 5)/2 = 16.8735`; v17: `−3 ln 6 / 2 = −2.68764`. |
| Nsample, EAF, Effects, Ncohort, ndf | spec | spec | Exact match for all 140 rows; EAF to 1e-6. |
| P values (3g) | — | `chi2.sf` (spec) | The program prints `NA` for most odd-df P values once the statistic exceeds ~4 (e.g. `chisq = 4.08`, 3 df) and for a zero statistic. Where it prints a value above 1e-10, ours match to 1e-4 relative (6-digit print of the statistic). |

### Changes to the §4 test vectors

Under the adopted readings, values in §4 that depend on the distance reading or SE scaling
change; the tests use recomputed or hand-derived values:

- TV2: with (b), `D` of TV1 is no longer collinear (`sqrt(.02) + sqrt(.08) != sqrt(.10)`);
  TV2 is not used. A one-marker input (points on a line) is used for the degenerate-axis case.
- TV3: `λ1 = d/2 = 0.02`, `x = (sqrt(d)/2, −sqrt(d)/2) = (0.1, −0.1)`.
- TV4: coordinates are checked against PCA of the centred frequency matrix divided by
  `sqrt(M)` (identical to classical MDS of squared Euclidean distances); `D` values unchanged.
- TV5: `se_0 = se_1 = 0.05·sqrt(2.5/2) = 0.0559017`; statistics unchanged.
- TV6: coefficients, SEs and statistics are checked against `numpy.linalg.lstsq` on the
  weight-scaled system with the new axes; the invariance properties still hold.
- TV8: SEs are not changed by output GC, and lnBF keeps the uncorrected statistic.

### Residual differences from the program's output

1. **Automatic markers include v1** (bin 0); the program's set does not. With automatic
   markers every axis-dependent column differs on the fixture (Q, Comments, Effects,
   Nsample, Ncohort, ndf, EAF still match). The golden test passes the program's marker set
   via `selected_marker_snpids` and then matches to 2e-5.
2. **Genomic-control centre for odd counts**: GWASLab uses the median. On the fixture this
   changes `--gc` results by up to 0.1 relative in SEs and 1.2 in the test statistics (more
   in coefficients near zero), and size 18 `--gco` association statistics by 13%
   (factor 9.83870 vs 8.51865). The golden test injects the program's
   factors (rescaling `SE_i` for input GC, the statistic for output GC) and then matches to
   2e-5 for all four flag combinations; GWASLab's own flags are compared fully where every
   median is over an even count (no GC; size 17 with `--gco`).
3. **P values**: ours are defined where the program prints `NA` (see table).

### Maintainer decision (2026-12-17)

The maintainer confirmed that GWASLab keeps the documented behaviour for residual differences
1 and 2 (keep every eligible marker; use the median for genomic control) and keeps the floor
of 1 on the output genomic-control factor, whose behaviour for λ < 1 the reference output
cannot show. The differences are documented in the MR-MEGA method page
(`docs_build/methods/mr-mega.md`, "Comparison with official MR-MEGA v0.2").

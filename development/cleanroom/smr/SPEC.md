# SMR and HEIDI: clean-room specification

Target module: `src/gwaslab_agent/algorithm/core/smr_statistics.py` (functions and conventions
fixed by `INTERFACE.md` in this folder). This file says how to compute them.

## 0. Provenance

Written 2026-12-17 from the sources below only. **No source code of SMR, or of any other
program implementing SMR/HEIDI, was opened, searched or recalled**, nor any file of the
GWASLab repository other than `INTERFACE.md`. Every rule cites a source; where the sources
are silent the rule is labelled **GWASLab choice** with a reason.

| Tag | Source (accessed 2026-12-17) |
|---|---|
| [Z16] | Zhu Z, Zhang F, Hu H, *et al.* Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. *Nat Genet* 48, 481–487 (2016). doi:10.1038/ng.3538. Full text with Online Methods and equation images: https://www.nature.com/articles/ng.3538 |
| [Z16-SN] | Supplementary Information of [Z16] (Supplementary Note §2, §3, §4, §9): https://static-content.springer.com/esm/art%3A10.1038%2Fng.3538/MediaObjects/41588_2016_BFng3538_MOESM39_ESM.pdf |
| [W18] | Wu Y, Zeng J, Zhang F, *et al.* Integrative analysis of omics summary data reveals putative mechanisms underlying complex traits. *Nat Commun* 9, 918 (2018). doi:10.1038/s41467-018-03371-0. PMC5834629, fetched via NCBI E-utilities `efetch` (Methods: "SMR and HEIDI test for pleiotropic association", "Multi-SNP-based SMR test") |
| [DOC] | SMR online user documentation, https://yanglab.westlake.edu.cn/software/smr/ (http://cnsgenomics.com/software/smr/ served the identical page): option text for `--heidi-mtd`, `--peqtl-smr`, `--peqtl-heidi`, `--ld-upper-limit`, `--ld-lower-limit`, `--max_num_ld`, `--heidi-min-m`, `--heidi-max-m`, `--cis-wind`, `--diff-freq`, `--smr-multi`, and the "Update log" (v0.64, v0.65, v0.701, v1.4.0) |
| [QF] | Ahmed M, Ghazal M, Mahadi M, Al-Naffouri TY. *Quadratic Forms in Gaussian Random Variables: Theoretical Results and Applications* (preprint), arXiv:2605.09577, https://arxiv.org/pdf/2605.09577 — §1.2 canonical representation (eqs 1.12–1.13), §3.4 Imhof inversion (eqs 3.60, 3.64), moment matching of Liu, Tang & Zhang 2009 (eq 3.99), §3.5.3 saddlepoint, Lugannani–Rice (eqs 3.113–3.116) and the Barndorff-Nielsen form used by Kuonen 1999 (eq 3.117) |

Could not be accessed (so used only through [QF]'s statements of them): Kuonen D. (1999)
*Biometrika* 86, 929–935 (EPFL open copy sits behind a bot-verification page, which was not
bypassed; publisher copy paywalled); Liu, Tang & Zhang (2009) *CSDA* 53, 853–856; Imhof (1961);
Davies (1980). PubMed Central's page for [W18] showed a reCAPTCHA (the E-utilities copy was
used instead); Europe PMC returned HTTP 503; [Z16] is not in PMC. The SMR GitHub README was not
retrieved (raw paths returned 404) and was not needed.

Notation: for variant $i$ of a probe, $\hat\beta_{x,i}$ = `bx[i]`, $s_{x,i}$ = `sx[i]`
(QTL effect on the exposure), $\hat b_{y,i}$ = `by[i]`, $s_{y,i}$ = `sy[i]` (GWAS effect on
the outcome); $z_{x,i}=\hat\beta_{x,i}/s_{x,i}$, $z_{y,i}=\hat b_{y,i}/s_{y,i}$; $r_{ij}$ the
signed LD correlation in the same allele coding. [Z16] writes $\hat\beta_{zx}$, $\hat b_{zy}$,
$\hat b_{xy}$. [Z16-SN] §3 prints "$z_{zx}=\hat\beta_{zx}/\mathrm{var}(\hat\beta_{zx})$"; this
is read as the usual $z=\hat\beta/\mathrm{SE}$, consistent with [Z16] eq (5) and with [Z16-SN] §2
("$z=\hat b/\mathrm{SE}$").

---

## 1. `smr_wald(bx, sx, by, sy)`

**Estimate** ([Z16] eq 3; [W18] Methods):
$$\hat b_{xy}=\hat b_{y}/\hat\beta_{x}.$$

**Variance** — delta method, GWAS and QTL estimates from independent samples so the
covariance term is 0 ([Z16] eq 4 and the sentence after it), true values replaced by
estimates ([Z16] text after eq 4):
$$\widehat{\mathrm{var}}(\hat b_{xy})=\frac{s_y^2}{\hat\beta_x^2}+\frac{\hat b_y^2\,s_x^2}{\hat\beta_x^4},
\qquad \mathrm{SE}_{\rm SMR}=\sqrt{\widehat{\mathrm{var}}(\hat b_{xy})}.$$
(Algebraically equal to $\hat b_{xy}^2(1/z_y^2+1/z_x^2)$ of eq 4; the form above is required
because it stays finite when $\hat b_y=0$.)

**Statistic and P value** ([Z16] eq 5; [W18] "$(\hat b_{xy}/\mathrm{SE})^2\sim\chi^2_1$"):
$$T_{\rm SMR}=\hat b_{xy}^2/\widehat{\mathrm{var}}(\hat b_{xy})=\frac{z_y^2z_x^2}{z_y^2+z_x^2},
\qquad p_{\rm SMR}=\Pr(\chi^2_1>T_{\rm SMR})=2\,\Phi\!\left(-\sqrt{T_{\rm SMR}}\right).$$
Compute $p$ as `2*scipy.special.ndtr(-sqrt(T))` (full relative precision in the tail,
INTERFACE convention).

Requirements:
- Broadcast over array inputs; return `(b_smr, se_smr, p_smr)`.
- Evaluate under `np.errstate(divide="ignore", invalid="ignore", over="ignore")`. IEEE results
  are the contract: `bx == 0` gives `b = ±inf` (or `nan` if `by == 0`), `se = inf`, $T$ =
  `nan`, $p$ = `nan`. `by == 0, bx != 0` gives `b = 0`, `se = sy/|bx|`, $p=1$.
- No input validation beyond IEEE arithmetic (**GWASLab choice**: the function is a vectorised
  kernel; the caller filters invalid SEs).

---

## 2. `heidi_candidates(z, p_threshold, limit)`

1. $p_i = 2\Phi(-|z_i|)$ via `2*ndtr(-abs(z))`.
2. Keep $i$ with finite $z_i$ and $p_i < $ `p_threshold`. Source: [DOC] `--peqtl-heidi`
   "threshold of eQTL p-value to select eQTLs for the HEIDI test. The default value is
   1.57e-3, which is equivalent to a chi-squared value (df=1) of 10"; [Z16] Methods "removed
   SNPs … with $P_{\rm eQTL}>1.6\times10^{-3}$ … to avoid weak instrumental variables".
   Strict `<` at equality is a **GWASLab choice** (equality has measure zero; matches "select …
   below threshold" in INTERFACE).
3. If more than `limit` qualify, keep the `limit` with largest $|z|$. Source: [DOC]
   `--max_num_ld` "the number of top SNPs (ranked by their eQTL z-scores) used for LD pruning.
   The default is 500" (v1.4.0 update log). Ties in $|z|$: the lower index wins (**GWASLab
   choice**: deterministic; a stable sort on $(-|z|, i)$).
4. Return the kept indices sorted ascending, dtype `int64` (INTERFACE).

## 3. Caller step 2b (LD window with the top variant) — for reference

Keep candidate $j$ if $\ell\le r_{0j}^2\le u$, with $u$ = `--ld-upper-limit` (default 0.9) and
$\ell$ = `--ld-lower-limit` (default 0.05) ([DOC]; the lower limit was added in v0.701).
Rationale for $u$: "SNPs in almost perfect LD with the top cis-eQTL are not informative for the
HEIDI test" ([Z16] Methods, "excluded SNPs in LD with the top cis-eQTL at $r^2>0.9$"). Rationale
for $\ell$: removing "SNPs in low LD or not in LD with the top associated eQTL" ([DOC]).
Inclusive bounds are a **GWASLab choice** consistent with "$r^2>0.9$ excluded". The top variant
is always kept. Because every remaining candidate has $r^2\le u$ with the top variant, the
pruning of §4 can never remove the top variant.

## 4. `heidi_prune(ld, upper_r2)`

Goal ([Z16], [W18] "after pruning SNPs for either too strong or too weak LD", [DOC]
`--ld-upper-limit`): no retained pair with $r^2>u$. Near-duplicate instruments carry no extra
information and make the correlation matrix $\mathbf R$ of §6 near-singular. The documentation
does not say which member of a pair is removed for the HEIDI test ([DOC] only says SMR-multi
uses "a weighted vertex coverage algorithm … and eQTL p-value as the weight").

**Superseded by §11.** Original GWASLab choice — greedy minimum vertex cover, because `heidi_prune` receives only the LD
matrix and the goal is to keep as many instruments as possible:

1. $n$ = `ld.shape[0]`. Build the conflict graph: $i\ne j$ are in conflict when
   $\lnot(r_{ij}^2\le u)$ — i.e. $r_{ij}^2>u$ **or $r_{ij}$ is not finite** (missing LD is treated
   as a conflict so that an unusable pair cannot enter $\mathbf R$). The diagonal is ignored.
2. While any conflict remains among kept variants: for each kept variant count its conflicts
   with other kept variants; remove the variant with the largest count; break ties by removing
   the **largest index** (lower indices are kept; with candidates ascending this is
   deterministic). Recount after each removal.
3. Return the kept indices ascending, `int64`.

Properties to test: the result has no pair with $r^2>u$; a variant with no conflict is never
removed (so the top variant survives, §3); `ld` with no conflicts returns `arange(n)`.

## 5. `strongest_heidi(indices, z, limit)`

[DOC] `--heidi-max-m`: "If the number of cis-SNPs included in the HEIDI test after LD pruning
is larger than m, then only the top m SNPs (ranked by eQTL p-value) will be used in the test.
The default value is 20." [DOC] `--heidi-mtd` 1 (the default, "new HEIDI test") "uses up to
the top 20 SNPs in the cis-eQTL region **(including the top cis-eQTL)**"; [W18] "the top 20
associated mQTLs/eQTLs after pruning". Ranking by two-sided P equals ranking by $|z|$.

- If `len(indices) <= limit`: return `indices` unchanged.
- Else keep the `limit` entries with largest $|z_{\text{indices}[k]}|$, ties to the lower index
  (**GWASLab choice**), return ascending `int64`.
- The count **includes** the top variant ([DOC] wording above); it is retained automatically
  because it has the largest $|z|$.

**Minimum number** ([DOC] `--heidi-min-m`, default 3): "We will skip the HEIDI test if the
number of SNPs is smaller than the threshold". **GWASLab choice**: the count includes the top
variant, the same convention as `--heidi-max-m`; so the default requires $m\ge 3$ variants, i.e.
at least two differences $d_i$. The caller applies this check (INTERFACE 2e); `heidi_p` itself
accepts any $m\ge2$.

---

## 6. `heidi_p(bx, sx, by, sy, ld, anchor)`

Input: length-$m$ vectors, $m\times m$ signed LD $\mathbf L=(r_{ij})$, `anchor` = index $t$
of the top variant. Let $S=\{0,\dots,m-1\}\setminus\{t\}$, $k=m-1=|S|$.

### 6.1 Per-variant estimates ([Z16] "HEIDI" Methods, eq 7)
$$\hat b_{xy(i)}=\hat b_{y,i}/\hat\beta_{x,i},\qquad i=0,\dots,m-1.$$
Under pleiotropy (one causal variant) $b_{xy(i)}$ is the same for all variants in LD with the
causal variant ([Z16] eq 7).

### 6.2 Differences ([Z16] Methods; [W18] Methods)
$$\hat d_i=\hat b_{xy(i)}-\hat b_{xy(t)},\quad i\in S;\qquad
\hat{\mathbf d}\sim\mathrm{MVN}(\mathbf d,\mathbf V),\ \ H_0:\mathbf d=\mathbf 0.$$

### 6.3 Covariance of the per-variant estimates ([Z16] eq 9; derivation [Z16-SN] §3)
[Z16-SN] §3 applies the delta method to
$\mathrm{cov}(\hat b_{xy(i)},\hat b_{xy(j)})=E(\hat b_{xy(i)}\hat b_{xy(j)})-E(\hat b_{xy(i)})E(\hat b_{xy(j)})$,
sets $\mathrm{cov}(\hat b_y,\hat\beta_x)=0$ (independent samples), approximates
$1+1/\chi^2_{zx}\approx1$ in $E(\hat b_y/\hat\beta_x)$, and uses "the sampling correlation between
the estimates of SNP effects equals the LD correlation", giving
$$\mathrm{cov}(\hat b_{y,i},\hat b_{y,j})=r_{ij}s_{y,i}s_{y,j},\qquad
\mathrm{cov}(\hat\beta_{x,i},\hat\beta_{x,j})=r_{ij}s_{x,i}s_{x,j},$$
and the stated result ([Z16] eq 9):
$$C_{ij}\equiv\mathrm{cov}(\hat b_{xy(i)},\hat b_{xy(j)})
=\frac{r_{ij}\,s_{y,i}s_{y,j}}{\hat\beta_{x,i}\hat\beta_{x,j}}
+\hat b_{xy(i)}\hat b_{xy(j)}\left(\frac{r_{ij}}{z_{x,i}z_{x,j}}-\frac{1}{z_{x,i}^2z_{x,j}^2}\right).$$
True values are replaced by estimates, as [Z16] does for the SMR test ("we can replace them by
their estimates"). Apply the formula to **all** $(i,j)$ including $i=j$ ($r_{ii}=1$), which gives
$C_{ii}=s_{y,i}^2/\hat\beta_{x,i}^2+\hat b_{xy(i)}^2(1/z_{x,i}^2-1/z_{x,i}^4)$. (Spec reading: eq 9
is stated for general $i,j$; note the diagonal carries the $-1/z^4$ correction term that the
SMR variance of §1, eq 4, does not.) The correction term is kept: it is part of the published
formula.

Vectorised: with $\mathbf a=\mathbf s_y/\hat{\boldsymbol\beta}_x$, $\mathbf b=\hat{\mathbf b}_{xy}$,
$\mathbf w=1/\mathbf z_x$:
$\mathbf C=\mathbf L\circ(\mathbf a\mathbf a^\top)+(\mathbf b\mathbf b^\top)\circ\big(\mathbf L\circ\mathbf w\mathbf w^\top-(\mathbf w^{2})(\mathbf w^{2})^\top\big)$.

### 6.4 Covariance of the differences ([Z16] eq 8)
$$V_{ij}=C_{ij}-C_{it}-C_{jt}+C_{tt},\qquad i,j\in S.$$

### 6.5 Standardisation and statistic ([Z16] Methods)
$$z_{d(i)}=\hat d_i/\sqrt{V_{ii}},\qquad R_{ij}=V_{ij}/\sqrt{V_{ii}V_{jj}},\qquad
\mathbf z_d\sim\mathrm{MVN}(\mathbf 0,\mathbf R)\ \text{under }H_0,$$
$$T_{\rm HEIDI}=\mathbf z_d\mathbf I\mathbf z_d^\top=\sum_{i\in S}z_{d(i)}^2 .$$
[Z16]: "a quadric form of standard normal variables, the distribution of which is not explicit
but can be approximated by the Satterthwaite or Saddlepoint method"; [W18] cites the saddlepoint
method of Kuonen (1999) for the analogous set-based statistic.

### 6.6 Null distribution
For $\mathbf x\sim\mathrm{MVN}(\mathbf 0,\boldsymbol\Sigma)$ and symmetric $\mathbf A$,
$\mathbf x^\top\mathbf A\mathbf x\overset{d}{=}\sum_\ell\lambda_\ell\chi^2_{1,\ell}$ (independent
central $\chi^2_1$), with $\lambda_\ell$ the eigenvalues of $\boldsymbol\Sigma\mathbf A$ ([QF]
§1.2, eqs 1.12–1.13). Here $\mathbf A=\mathbf I$, $\boldsymbol\Sigma=\mathbf R$:
$$T_{\rm HEIDI}\ \overset{H_0}{\sim}\ Q=\sum_{\ell=1}^{k}\lambda_\ell\chi^2_1,\qquad
\lambda_\ell=\text{eigenvalues of }\mathbf R,\quad \textstyle\sum_\ell\lambda_\ell=\mathrm{tr}\,\mathbf R=k.$$
$$p_{\rm HEIDI}=\Pr(Q>T_{\rm HEIDI})\quad(\S7).$$

### 6.7 Algorithm and failure handling (GWASLab choices unless cited)
1. Cast to float64; check shapes ($m\ge2$, `ld` $m\times m$, $0\le t<m$). Any non-finite
   value in `bx, sx, by, sy` or in `ld` → `nan`. Any `sx <= 0`, `sy <= 0` or `bx == 0` → `nan`.
2. Compute $\mathbf C$ (6.3) and $\mathbf V$ (6.4) under `np.errstate(all="ignore")`.
   If any $V_{ii}\le0$ or non-finite → `nan` (INTERFACE: non-positive variances).
3. $\mathbf z_d$, $T$; $\mathbf R$, then symmetrise $\mathbf R\leftarrow(\mathbf R+\mathbf R^\top)/2$.
4. $\lambda$ = `numpy.linalg.eigvalsh(R)`; on `LinAlgError` → `nan`. Clip negatives to 0
   ($\mathbf R$ is a covariance in theory; small negative eigenvalues come from rounding or from
   LD-reference mismatch, and a weighted $\chi^2$ needs non-negative weights). Let
   $\lambda_{\max}=\max\lambda$; if $\lambda_{\max}\le0$ or non-finite → `nan`. Drop
   $\lambda_\ell\le10^{-10}\lambda_{\max}$ (numerically zero components contribute nothing).
5. Return $\Pr(Q>T)$ from §7 as a float.
6. The result must not depend on the order of variants or on flipping the coded allele of a
   non-anchor variant (negating its `bx`, `by` and its row/column of `ld`) — test vector 5.

---

## 7. Upper tail of $Q=\sum_{\ell=1}^k\lambda_\ell\chi^2_1$, $\lambda_\ell>0$

**Method choice.** The papers name the saddlepoint method ([Z16] Methods; [W18] cites Kuonen
1999). The saddlepoint approximation keeps relative accuracy in the far tail where numerical
inversion (Imhof, eq 3.60 of [QF]) loses all relative precision because its error is absolute
(observed: at $p\approx2\times10^{-10}$, adaptive quadrature of eq 3.60 returned $7.8\times10^{-5}$).
So: exact closed form when it exists, otherwise the Kuonen saddlepoint with a near-mean patch.

**Cumulant generating function** ([QF] eq 3.113 with $\nu_\ell=1$, $\delta_\ell=0$), for
$t<1/(2\lambda_{\max})$:
$$K(t)=-\tfrac12\sum_\ell\log(1-2\lambda_\ell t),\quad
K'(t)=\sum_\ell\frac{\lambda_\ell}{1-2\lambda_\ell t},\quad
K''(t)=2\sum_\ell\frac{\lambda_\ell^2}{(1-2\lambda_\ell t)^2}.$$
Compute $K$ with `log1p(-2*lam*t)`. $\mu=K'(0)=\sum\lambda_\ell$,
$\sigma^2=K''(0)=2\sum\lambda_\ell^2$.

**Algorithm** `wchisq_sf(q, lam)`:
1. $q$ not finite → `nan`. $q\le0$ → 1.
2. **Exact case.** If $\lambda_{\max}-\lambda_{\min}\le10^{-12}\lambda_{\max}$ (all weights equal,
   always true for $k=1$, i.e. $m=2$): $Q=\bar\lambda\chi^2_k$ exactly, return
   `scipy.stats.chi2.sf(q / mean(lam), k)`. (GWASLab choice; exact.)
3. **Near-mean patch.** Let $\delta=10^{-3}$. If $|q-\mu|<\delta\sigma$: with
   $q_\pm=\mu\pm\delta\sigma$, return the linear interpolation
   $P(q_-)+(P(q_+)-P(q_-))(q-q_-)/(q_+-q_-)$ of step 4 evaluated at $q_\pm$.
   Reason: at $q=\mu$ the saddlepoint is $\hat t=0$ and $w=v=0$ ([QF] text after eq 3.115), and
   for $|w|\lesssim10^{-6}$ cancellation in $\hat tq-K(\hat t)$ and $\log(v/w)/w$ destroys the
   result (observed: at $q-\mu=10^{-8}\sigma$ the raw formula gave 0.159 instead of 0.365). At
   $|w|\approx10^{-3}$ the formula is still smooth to $<10^{-6}$; interpolation keeps $P$
   continuous. (GWASLab choice; [QF] eq 3.116 gives the Lugannani–Rice limit at $q=\mu$ as an
   alternative, but it does not match the Barndorff-Nielsen form used below and would leave a
   jump of $\approx3\times10^{-3}$.)
4. **Saddlepoint.** Solve $K'(\hat t)=q$. $K'$ is strictly increasing on
   $(-\infty,1/(2\lambda_{\max}))$, so the root is unique. Bracket (derived here from elementary
   bounds on $\lambda/(1-2\lambda t)$):
   - $q>\mu$ ($\hat t>0$): for $t>0$, $\lambda_{\max}/(1-2\lambda_{\max}t)<K'(t)\le\mu/(1-2\lambda_{\max}t)$, hence
     $$a=\frac{1-\mu/q}{2\lambda_{\max}}\le\hat t<b=\frac{1-\lambda_{\max}/q}{2\lambda_{\max}}<\frac1{2\lambda_{\max}}.$$
   - $q<\mu$ ($\hat t<0$): for $t<0$, $\mu/(1-2\lambda_{\max}t)\le K'(t)<k/(-2t)$
     (because $\lambda/(1-2\lambda t)<1/(-2t)$), hence
     $$a=-\frac{k}{2q}<\hat t\le b=\frac{1-\mu/q}{2\lambda_{\max}}<0.$$
   Let $f(t)=K'(t)-q$. If $f(a)\ge0$ take $\hat t=a$; elif $f(b)\le0$ take $\hat t=b$ (rounding
   at an endpoint that is exact when weights are nearly equal); else `scipy.optimize.brentq(f,
   a, b, xtol=1e-300, rtol=4*eps, maxiter=500)`.
5. **Tail formula** — Barndorff-Nielsen form used by Kuonen ([QF] eq 3.117, with $w,v$ from
   eq 3.115):
   $$w=\mathrm{sgn}(\hat t)\sqrt{2\big(\hat tq-K(\hat t)\big)},\qquad v=\hat t\sqrt{K''(\hat t)},\qquad
   r^*=w+\frac1w\log\frac vw,$$
   $$\Pr(Q>q)\approx1-\Phi(r^*)=\texttt{ndtr}(-r^*).$$
   Use `ndtr(-r*)`, never `1 - ndtr(r*)`; this keeps relative precision down to the double
   underflow ($\approx10^{-308}$) — [QF] notes Daniels' warning about $1-\Phi$ in the far tail.
   Guard $\hat tq-K(\hat t)$ at $\ge0$ before the square root. Clip the result to $[0,1]$.

**Measured accuracy** (scratch checks, §8): relative error vs exact is $+0.03\%$ to $+16\%$,
largest when one weight dominates (for $\lambda=(1)$: $+3\%$ at $p=0.05$, $+16\%$ at
$p=10^{-219}$; for 10 equal weights $<1.4\%$ throughout); always on the high side in the cases
checked. Absolute error near the mean $\approx0.01$.

---

## 8. Independent test vectors

Reference values were computed with a fresh scratch script written from this spec
(`/private/tmp/claude-501/s/562903511961/scratchpad/spec_work/code/ref.py`, NumPy 2.5 /
SciPy 1.17) and cross-checked by hand algebra, exact $\chi^2$, an exact two-term convolution
$\Pr(\lambda_1X_1+\lambda_2X_2>q)=\bar F_1(q/\lambda_1)+\int_0^{\sqrt{q/\lambda_1}}2s\,f_1(s^2)\,\bar F_1\big((q-\lambda_1s^2)/\lambda_2\big)\,ds$,
Imhof inversion ([QF] eq 3.60) and Monte Carlo ($4\times10^6$ draws). Tolerances: rtol
$10^{-10}$ for closed forms; rtol $10^{-8}$ against the saddlepoint values listed (they pin the
algorithm); the "exact" columns show how far the approximation is from the truth.

**TV1 — SMR.** `bx=0.5, sx=0.05, by=0.03, sy=0.01` ($z_x=10$, $z_y=3$).
$\hat b=0.06$; $T=9\cdot100/109=8.256880733944954$;
$\mathrm{SE}=0.06\sqrt{109/900}=0.020880613017821$; $p=2\Phi(-\sqrt T)=0.0040597825263149$.

**TV2 — SMR edge cases.** (a) `bx=0.5, sx=0.05, by=0, sy=0.01` → `(0.0, 0.02, 1.0)`.
(b) `bx=-0.2, sx=0.02, by=0.05, sy=0.01` ($z_x=-10$, $z_y=5$): $\hat b=-0.25$, $T=2500/125=20$,
$\mathrm{SE}=0.25/\sqrt{20}=0.055901699437495$, $p=\Pr(\chi^2_1>20)=7.744216431044e-06$.
(c) `bx=0` → `b=inf, se=inf, p=nan`, no warning. (d) vector inputs broadcast elementwise.

**TV3 — HEIDI, $m=2$, $r=0$ (exact $\chi^2_1$).** `bx=[0.5,0.3], sx=[0.05,0.05],
by=[0.1,0.09], sy=[0.01,0.01], ld=I, anchor=0`. $\hat b_{xy}=(0.2,0.3)$, $z_x=(10,6)$.
By hand: $C_{00}=0.0004+0.04(0.01-0.0001)=7.96\times10^{-4}$;
$C_{11}=0.0001/0.09+0.09(1/36-1/1296)=3.5416667\times10^{-3}$;
$C_{01}=0.06(0-1/3600)=-1.6666667\times10^{-5}$ (non-zero although $r=0$: the $-1/z^2z^2$ term);
$V=C_{11}+C_{00}-2C_{01}=4.371\times10^{-3}$; $d=0.1$; $T=0.01/0.004371=2.287805994051703$;
$\lambda=(1)$, exact: $p=\Pr(\chi^2_1>T)=0.130394129682676$.

**TV4 — HEIDI, $m=3$, signed LD, null-like.** `bx=[0.40,0.30,0.25], sx=[0.04]*3,
by=[0.080,0.050,0.060], sy=[0.010,0.010,0.011]`,
`ld=[[1,0.6,-0.3],[0.6,1,0.2],[-0.3,0.2,1]]`, `anchor=0`.
$\mathbf d=(-0.0333333333,\ 0.04)$; $\mathbf V=\begin{pmatrix}1.0956776\text{e-}3&1.2787428\text{e-}3\\1.2787428\text{e-}3&5.5391873\text{e-}3\end{pmatrix}$;
$\mathbf z_d=(-1.007018260328,\ 0.537448639077)$; $R_{12}=0.519061458913$;
$T=1.302936816279158$; $\lambda=(0.480938541087,\ 1.519061458913)$.
Spec value (saddlepoint) $p=0.47887968469059$. Exact (two-term convolution) $0.48852853$;
Imhof $0.48852846$; Monte Carlo $0.48848\pm0.00025$.

**TV5 — invariances (same data as TV4).** Reorder variants to `[2,1,0]` with `anchor=2`, or
flip the allele of variant 1 (`bx[1]`, `by[1]` negated, row/column 1 of `ld` negated): $p$
unchanged ($0.47887968469059$).

**TV6 — HEIDI, heterogeneous.** As TV4 but `by=[0.080,-0.030,0.090]`:
$\mathbf z_d=(-7.454440512203,\ 1.838001464334)$, $T=58.94693273286907$,
$\lambda=(0.563958776321,\ 1.436041223679)$. Spec value $p=2.127393440408507\times10^{-10}$.
Exact (convolution) $1.9207\times10^{-10}$ (+10.8%); bounds
$\Pr(1.436\chi^2_1>T)\le p\le\Pr(1.436\chi^2_2>T)$ hold. (Imhof quadrature fails here — see §7.)

**TV7 — HEIDI failures.** Two identical variants, `bx=[0.4,0.4], by=[0.08,0.08],
ld=[[1,1],[1,1]]` → $V_{11}=0$ → `nan`. Any `nan` in inputs, `bx` containing 0, or `sx<=0` →
`nan`. None of these raise.

**TV8 — weighted $\chi^2$ tail `wchisq_sf`.** $\lambda=(1.6,0.9,0.4,0.1)$, $\mu=3$:

| $q$ | spec value | exact (Imhof / MC) |
|---|---|---|
| 1 | 0.7874501647072699 | 0.79064 / 0.79092±0.0002 |
| 3 (= $\mu$, patch) | 0.3646351513438369 | 0.37103 / 0.37157±0.0002 |
| 10 | 0.026018877868789713 | 0.026069 / 0.025998±0.00008 |
| 20 | 8.330545550896658e-4 | 7.927e-4 / 7.90e-4±0.14e-4 |
| 60 | 1.860902672866334e-9 | between $\Pr(1.6\chi^2_1>60)=9.14\text{e-}10$ and $\Pr(1.6\chi^2_4>60)=1.42\text{e-}7$ |

Equal weights (exact branch): $\lambda=(1,1,1)$, $q=12$ → `chi2.sf(12,3)` $=0.007383160505359777$;
$\lambda=(2)$, $q=30$ → `chi2.sf(15,1)` $=1.0751117672950056\times10^{-4}$. Continuity: the
values at $q=\mu\pm1.001\delta\sigma$ and $\mu\pm0.999\delta\sigma$ agree to $10^{-6}$.
Monotone: decreasing in $q$. Far tail: $q=1000$, $\lambda=(1,1,1,1)+10^{-9}\cdot(0,1,2,3)$ must
return a positive number within 5% of `chi2.sf(1000,4)` $=3.57\times10^{-215}$.

**TV9 — selection helpers.** `z=[2.0,-8.0,3.5,nan,-3.5,1.0,12.0,3.3]`, threshold $1.57\times10^{-3}$
(two-sided P: 0.0455, 1.2e-15, 4.65e-4, nan, 4.65e-4, 0.317, 3.6e-33, 9.67e-4):
`heidi_candidates(z,1.57e-3,10)` → `[1,2,4,6,7]`; `limit=3` → `[1,2,6]` (tie 2 vs 4 → 2).
`strongest_heidi([1,2,4,6,7], z, 3)` → `[1,2,6]`; `strongest_heidi([2,4,7], z, 2)` → `[2,4]`;
`strongest_heidi([2,4], z, 5)` → `[2,4]` unchanged.

**TV10 — pruning.** $u=0.9$.
`ld=[[1,.97,.2,.1,0],[.97,1,.96,.3,.1],[.2,.96,1,.5,-.2],[.1,.3,.5,1,-.98],[0,.1,-.2,-.98,1]]`:
conflicts (0,1), (1,2), (3,4); variant 1 has 2 → removed; then (3,4) tie → remove 4 → `[0,2,3]`.
`[[1,.2,.3],[.2,1,.96],[.3,.96,1]]` → `[0,1]`. Same with the (1,2) entry `nan` → `[0,1]`.
`eye(4)` → `[0,1,2,3]`. Note $r=-0.98$ conflicts ($r^2$ is used).

---

## 9. Where this spec may knowingly differ from the SMR program's numbers

1. **Weighted-$\chi^2$ tail.** The papers say "Satterthwaite or Saddlepoint" without the
   exact formula. This spec uses Kuonen's Barndorff-Nielsen form ([QF] eq 3.117) with an exact
   branch for equal weights (always used when $m=2$) and a near-mean interpolation. The program
   may use Lugannani–Rice, Satterthwaite, a different root finder or tolerance, or a different
   near-mean rule; P values could differ by up to ~1e-2 near the mean and by several percent
   in the tail (both approximations are ~10% off the exact value for one dominant weight).
   *Maintainer option:* for $p\gtrsim10^{-6}$ an exact inversion (Imhof/Davies) would be
   more accurate than any saddlepoint; not adopted to stay close to the cited method.
2. **Diagonal of $\mathbf C$.** The $-\hat b_{xy}^2/z_x^4$ term is applied on the diagonal
   because eq 9 is stated for general $i,j$. If the program uses the SMR variance (eq 4) on
   the diagonal, $V_{ii}$ differs by $O(\hat b_{xy}^2/z_x^4)$ — negligible for $|z_x|\ge3.2$.
3. **"New HEIDI" (`--heidi-mtd 1`).** Documentation describes it only as using "up to the top
   20 SNPs … (including the top cis-eQTL)"; [Z16] describes the original (all variants with
   $P<1.6\times10^{-3}$, $r^2\le0.9$). No other difference is documented, so none is implemented.
4. **Pruning rule.** Greedy vertex cover by conflict count with largest-index tie break is a
   GWASLab choice; the program's choice for HEIDI is undocumented. The selected set, and so
   $p_{\rm HEIDI}$ and `nsnp_HEIDI`, can differ in high-LD regions.
5. **Boundaries.** Strict $p<$ threshold for candidates, inclusive $[\ell,u]$ for LD with the top
   variant, $r^2>u$ for conflicts, $|z|$ ties to the lower index, `heidi-min-m` counting the top
   variant: all GWASLab choices.
6. **Exact normal tails.** $p_{\rm SMR}$ and candidate P values use `ndtr` (exact to double
   precision). Any program that caps or approximates very small P values will differ below
   about $10^{-300}$ or at its own approximation's accuracy.
7. **Eigenvalue cleaning.** Clipping negative eigenvalues and dropping those $\le10^{-10}\lambda_{\max}$
   are GWASLab choices for indefinite $\mathbf R$ (LD-reference mismatch).
8. **Not in scope here** (caller): allele-frequency QC (`--diff-freq`, default 0.2), the cis
   window (`--cis-wind`, default 2000 kb), the SMR instrument threshold (`--peqtl-smr`,
   default $5\times10^{-8}$), MAF filters — all from [DOC].

---

## 10. Integrator addendum (GWASLab choice, 2026-12-17)

Written by the integrating maintainer agent from the statistical literature only (Imhof 1961,
Biometrika 48:419–426; [QF] eq 3.60). It changes §7 for accuracy where HEIDI is used as a
filter (P around 0.01–0.05), where the saddlepoint over-states P by up to about 3% (§7
"Measured accuracy").

`wchisq_sf(q, lam)` keeps steps 1–2 of §7. After step 2:

1. Compute the saddlepoint value $P_{\rm sp}$ (§7 steps 3–5).
2. If $P_{\rm sp}\ge10^{-6}$, return Imhof's inversion instead:
   $$\Pr(Q>q)=\frac12+\frac1\pi\int_0^\infty\frac{\sin\theta(u)}{u\,\rho(u)}\,du,\quad
   \theta(u)=\tfrac12\sum_\ell\arctan(\lambda_\ell u)-\tfrac12qu,\quad
   \rho(u)=\prod_\ell(1+\lambda_\ell^2u^2)^{1/4},$$
   evaluated with `scipy.integrate.quad` (absolute tolerance about $10^{-12}$, enough
   subdivisions; compute $\log\rho$ as a sum for stability; the integrand tends to
   $\tfrac12(\sum_\ell\lambda_\ell-q)$ as $u\to0$). If the quadrature reports failure or the
   result is not finite, fall back to $P_{\rm sp}$. Clip to $[0,1]$.
3. Otherwise return $P_{\rm sp}$ (relative precision in the far tail).

Add tests: Imhof agrees with the exact $\chi^2$ for equal weights to $10^{-9}$ absolute, and
with Monte Carlo or the exact two-term convolution of TV-style cases to $10^{-4}$; the switch
at $10^{-6}$ keeps the function monotone in $q$ on a fine grid across the threshold within
the saddlepoint's relative error.

---

## 11. Maintainer decision: clump-order pruning (2026-12-17)

Replaces the vertex-cover rule of §4. The documentation of SMR and HEIDI does not say which
variant of a high-LD pair is removed (§4). The maintainer chose the ordering documented for
PLINK 1.9 `--clump` ("Index variants are chosen greedily starting with the lowest p-value",
https://www.cog-genomics.org/plink/1.9/postproc#clump, read 2026-12-17), in line with the
SMR documentation's use of the eQTL P value as the weight in SMR-multi.

1. The caller orders the candidates by decreasing QTL $|z|$ (stable for ties) before reading
   their LD matrix, so the matrix passed to `heidi_prune` is in priority order.
2. `heidi_prune` visits the variants in that order and retains variant $i$ unless it
   conflicts ($r^2>u$ or non-finite $r$) with a variant already retained.
3. Consequences: the strongest candidate (the top variant) is always retained; a dropped
   variant always conflicts with a stronger retained one; a variant without conflicts is
   never dropped. Compared with §4, fewer variants may be retained when one strong variant
   conflicts with several weaker ones that do not conflict with each other.

Test: for $r_{01}^2=r_{02}^2=0.94$, $r_{12}^2=0.01$, `heidi_prune` returns `[0]`.

---

## 12. Integrator addendum: fast Imhof evaluation (2026-12-17)

Numerical analysis only; no SMR material. Replaces the adaptive quadrature of §10, which made
about 1,000 scalar callbacks per call (about 1.5 ms).

- Write Imhof's integrand as $\operatorname{Im}[f(u)/u]$, $f(u)=e^{-i\omega u}\prod_\ell
  (1-i\lambda_\ell u)^{-1/2}$, $\omega=q/2$. The branch points of $f$ are $u=-i/\lambda_\ell$
  (real part 0) and $e^{-i\omega u}$ decays in the lower half-plane.
- Head $[0,U]$, $U=4\pi/\omega$: Gauss–Legendre (32 nodes) on panels starting at
  $1/(4\lambda_{\max})$ and doubling, each at most one period $2\pi/\omega$ long.
- Tail: by Cauchy's theorem, $\int_U^\infty f(u)/u\,du=-i\int_0^\infty f(U-it)/(U-it)\,dt$;
  the factor $e^{-\omega t}$ makes it a Gauss–Laguerre integral (64 nodes).
- The returned value is Imhof's when it is at least $10^{-6}$; otherwise the saddlepoint
  value (§7), which keeps relative precision in the far tail.

Validation: absolute error at most $3\times10^{-15}$ (relative $9\times10^{-11}$ for
$P\ge10^{-6}$) against Ruben's (1962) exact series on 400 random weight vectors; equal weights
agree with the exact $\chi^2$ to $10^{-10}$ down to $q$ at the $10^{-4}$ quantile. HEIDI with
$m=20$: median 0.09 ms per call.

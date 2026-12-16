---
title: Genomic SEM
summary: Model the genetic covariance of several traits with latent factors, and run a GWAS of a factor.
ops:
  - analysis.estimate_gcov_by_ldsc
  - analysis.fit_sem
  - analysis.estimate_qtrait
  - analysis.run_sem_gwas
stage: analysis
skill: true
---

# Genomic SEM

Genomic structural equation modelling (Grotzinger et al. 2019) fits a model, for example
one common factor, to the genetic covariance of several traits, and then estimates a
factor effect for each variant. Q_SNP tests how well the SNP's pattern of trait
associations fits the model. GWASLab runs multivariate LDSC, model fitting and factor
GWAS in Python. Factor GWAS supports iterative and closed-form estimation.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent heritability estimate-gcov-by-ldsc</code><code>ms.estimate_gcov_by_ldsc()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · table</span><span class="gl-pill">needs · CHR, POS</span></div>

[All parameters →](../../reference/analysis.md#analysisestimate_gcov_by_ldsc){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent heritability fit-sem</code><code>ms.fit_sem()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · table</span></div>

[All parameters →](../../reference/analysis.md#analysisfit_sem){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent heritability estimate-qtrait</code><code>ms.estimate_qtrait()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · table</span></div>

[All parameters →](../../reference/analysis.md#analysisestimate_qtrait){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent heritability run-sem-gwas</code><code>ms.run_sem_gwas()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · sumstats</span><span class="gl-pill">needs · CHR, POS, EA, NEA</span></div>

[All parameters →](../../reference/analysis.md#analysisrun_sem_gwas){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Several traits share genetic risk and you want the shared part: a common factor and the
  variants acting on it (here: asthma, atopic dermatitis and allergic rhinitis).
- You want to test a structural model of the traits (which factors, which paths) on their
  genetic covariance, from summary statistics only.
- For pairwise genetic correlations only, use
  [`estimate_rg_by_ldsc`](../../LDSCinGWASLab.md); for a meta-analysis of one trait in
  several studies, [meta-analysis](../../MetaAnalysis.md).

## Quick start

=== "Python"

    ```python
    --8<-- "examples/guides/genomic_sem.py:gcov"
    ```

    ```python
    --8<-- "examples/guides/genomic_sem.py:gwas"
    ```

=== "CLI"

    ```bash
    gwaslab-agent heritability estimate-gcov-by-ldsc --in allergy.gsf \
      --ref-ld-chr eas_ldscores/ --no-get-hm3 \
      --sample-sizes 175948 168103 161563 \
      --sample-prevalences 0.074 0.0256 0.0489 \
      --population-prevalences 0.07 0.1 0.3 \
      --save-gcov allergy_gcov.json --out gcov.tsv
    gwaslab-agent heritability run-sem-gwas --in allergy.gsf \
      --gcov allergy_gcov.json \
      --trait-types binary binary binary --out factor.gsf
    ```

`estimate_gcov_by_ldsc` returns the heritabilities, genetic covariances and correlations
and saves the [covariance structure](../../concepts/intermediate-files.md#genomic-sem) (S, its sampling covariance V, the LDSC intercepts I).
`run_sem_gwas` reads it and returns a `Sumstats` with BETA, SE, Z and P of the SNP effect
on the factor, Q_SNP and CONVERGED per variant, ready for `get_lead` and the plots:

![Manhattan plot of the allergy common factor](../../images/guides/genomic-sem/factor_manhattan.png)

## Before you start

<!-- gl:requirements analysis.run_sem_gwas -->
- Two or more studies: `gwaslab-agent io merge` (Python `gl.SumstatsMulti`).
- Columns `CHR`, `POS`, `EA`, `NEA`.
<!-- /gl -->

- One `SumstatsMulti` with all the traits: rsID (LDSC matches the LD scores by rsID), EA,
  NEA, EAF and BETA, SE (or Z, P). Run `basic_check` on each study first, and keep
  HapMap3 variants for the LDSC step (`filter_variants(kind="hapmap3")`).
- LD scores of the right ancestry, as for `estimate_h2_by_ldsc` (`ref_ld_chr`; EAS here).
- Per trait: the sample size (N column or `sample_sizes`) and, for a binary trait, the
  sample and population prevalences, so that S is on the liability scale.
- `trait_types`: `binary` when BETA is a log odds ratio, `continuous` for a linear model,
  `linprob` for a binary trait analysed with a linear model. They set how BETA and SE
  are scaled before the fit (GenomicSEM `sumstats()`: `se.logit`, `OLS`, `linprob`).
- MAF for the SNP variance 2·MAF·(1 − MAF) comes from the mean EAF of the studies;
  GenomicSEM reads it from a reference file.

## Recipes

### Download and prepare the studies

The example uses three BioBank Japan GWAS of Sakaue et al. (2021) from the GWAS Catalog
(about 530 MB each):

```python
--8<-- "examples/guides/genomic_sem.py:download"
```

```python
--8<-- "examples/guides/genomic_sem.py:qc"
```

Each study keeps about 1.06 M HapMap3 variants.

### Genetic covariance and a common factor

```python
--8<-- "examples/guides/genomic_sem.py:gcov"
```

```python
--8<-- "examples/guides/genomic_sem.py:fit"
```

The liability-scale genetic correlations are 0.29 (asthma–AD), 0.51 (asthma–AR) and 0.25
(AD–AR). `fit_sem()` without a model fits one common factor with the first loading fixed
to 1, as GenomicSEM `commonfactor()`. Standardised loadings (STD_GENOTYPE):

```text
 LHS OP    RHS   EST     SE  STD_GENOTYPE
  F1 =~ ASTHMA 0.243  0.076         0.753
  F1 =~     AD 0.162  0.057         0.379
  F1 =~     AR 0.202  0.065         0.672
```

`fit_sem("...")` takes any model in lavaan syntax (`=~`, `~`, `~~`, fixed values `1*`,
labels, bounds and `:=`).

### GWAS of the common factor

```python
--8<-- "examples/guides/genomic_sem.py:gwas"
```

The iterative estimator processes 1,029,306 variants in about 4.5 minutes on one core
(1,600 do not converge). 200 reach P < 5 × 10⁻⁸ in
19 loci (HLA-DQB1, GATA3, TSLP, IL4R, RORA, IKZF3, ID2, …). The factor follows asthma, the
trait with the most cases and the largest loading: 18 of the 19 loci reach P < 5 × 10⁻⁸ in
a single study within 500 kb, mostly asthma, and allergic rhinitis alone has none.

### Variants that do not act through the factor

Q_SNP tests whether the SNP's effects on the traits differ from what the factor predicts
(χ² with k − 1 degrees of freedom):

```python
--8<-- "examples/guides/genomic_sem.py:qsnp"
```

```text
          rsID  CHR        POS      BETA      Q_SNP       P_Q_SNP
     rs1420106    2  103035044  0.018264  74.359221  7.130178e-17
     rs3755267    2  103038587  0.018399  74.220683  7.641586e-17
     rs2272128    2  103039929  0.018453  74.161178  7.872359e-17
```

Only IL1RL1/IL18R1 on chromosome 2 passes 5 × 10⁻⁸. There, atopic dermatitis has the
opposite effect to asthma and allergic rhinitis (rs1420106: β = −0.19 for AD, +0.04 and
+0.05 for the others), so the factor does not describe this locus.

![Q_SNP of the allergy factor](../../images/guides/genomic-sem/qsnp_manhattan.png)

### Your own model

A model with `SNP` as a variable is fitted to every variant (GenomicSEM `userGWAS()`); the
reported parameter is the first `factor ~ SNP` unless `parameter=` names another:

```python
--8<-- "examples/guides/genomic_sem.py:user"
```

By default (`fix_measurement=True`, as GenomicSEM) the model without SNP is fitted once and
its loadings are fixed for every SNP, which is faster and more stable. Here the factor
variance is fixed to 1, so BETA is in standard deviations of the factor; CHISQ_MODEL,
DF_MODEL, P_MODEL and AIC_MODEL give the fit of the model per SNP.

### Closed-form estimation

Use `analytic=True` to estimate effects on factors defined by the same loadings across
all SNPs. Both examples use the allergy studies and covariance structure from the quick start.

=== "Python"

    ```python
    --8<-- "examples/guides/genomic_sem.py:analytic"
    ```

=== "CLI"

    ```bash
    gwaslab-agent heritability run-sem-gwas --in allergy.gsf \
      --gcov allergy_gcov.json --trait-types binary binary binary \
      --analytic --out factor_analytic.gsf
    ```

The estimator fits the no-SNP measurement model once by DWLS. It then uses the fitted
loadings as predictors in a weighted regression of the trait effects for each SNP. It
computes sandwich SEs from the full sampling covariance and calculates Q_SNP directly
from the trait-effect residuals. The iterative common-factor fit re-estimates free
loadings for each SNP, so BETA, SE and Q_SNP can differ between the estimators.
[Analytic estimator preprint](https://doi.org/10.64898/2026.06.03.729606)

The closed-form estimator supports the common factor and custom factor models with free
`factor ~ SNP` paths, including second-order factors and regressions between factors. An effect
reported for a factor is its direct path from the SNP, as in the iterative fit. GenomicSEM 0.0.5's
`userGWAS(analytic=TRUE)` does not solve those two kinds of model; the estimates here were compared
with its iterative `userGWAS`. Use `parameter="F2~SNP"` to report F2 from a model with
multiple factors. Q_SNP remains the omnibus test across all traits in that model, with
`Q_SNP_DF` equal to the number of traits minus the number of factors regressed on SNP.
`CONVERGED` indicates whether the SNP effect and Q were successfully computed. The
per-SNP model fit columns (CHISQ_MODEL, DF_MODEL, P_MODEL and AIC_MODEL) apply to
iterative user models. Use the defaults `fix_measurement=True` and `gc="standard"`
with `analytic=True`.

### Two correlated factors: Q_Factor

With more than one factor, `fit_sem` adds GenomicSEM's Q_Factor for every pair of
correlated factors. It tests the residual covariances between the indicators of one factor
and those of the other: a significant Q says the factor correlation does not account for
how the two sets of traits covary, for example because two traits on different factors share
genetic risk of their own.

```python
model = "F1 =~ T1 + T2 + T3\nF2 =~ T4 + T5 + T6"
multi.fit_sem(model, gcov="traits_gcov.json")
multi.sem_fit["Q_Factor"]  # FACTOR_1, FACTOR_2, Q, Q_DF, P
```

Q_Factor is given only when the fit is admissible (latent correlations within [−1, 1]).
A pair fixed to correlation 0 (`F1 ~~ 0*F2`) has no test.

### Does a trait relate to the factor or to single indicators? QTrait

`estimate_qtrait` takes the indicators of one common factor and tests each other trait in the
covariance structure (GenomicSEM `QTrait()`). It compares a model where the trait's genetic
factor acts on the common factor with one where it acts on each indicator.

```python
qt = multi.estimate_qtrait(
    indicators=["T1", "T2", "T3", "T4", "T5"],
    traits=["EDU", "BMI"],
    gcov="traits_gcov.json",
)
qt[["TRAIT", "RG_CPM", "Q_CPM", "Q_P_CPM", "LSRMR_CPM",
    "HETEROGENEITY_CPM", "UNCONSTRAINED_PATHS"]]
```

RG_CPM is the trait's effect on the factor (genetic correlation scale). A trait is
heterogeneous (HETEROGENEITY_CPM) when RG_CPM and Q_Trait are significant after Bonferroni
correction over the traits and lSRMR, the root mean square residual genetic correlation, is
large. For such a trait, follow-up models free the paths to the indicators with the largest
residuals; UNCONSTRAINED_PATHS lists them and the `_FUM` columns give the last follow-up model.
The plots of GenomicSEM's `QTrait()` are not drawn.

## Key options

<!-- gl:options analysis.estimate_gcov_by_ldsc ref_ld_chr sample_prevalences population_prevalences save_gcov -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `ref_ld_chr` | `--ref-ld-chr` | `null` | Prefix of per-chromosome LD score files (`folder/` or `folder/@`); `"auto"`: the 1000 Genomes LD scores of the studies' shared ancestry (EUR or EAS). |
| `sample_prevalences` | `--sample-prevalences` | `null` | Proportion of cases of each study (NaN for a continuous trait); from each study's metadata when omitted. |
| `population_prevalences` | `--population-prevalences` | `null` | Population prevalence of each study (NaN for a continuous trait), for liability-scale S and V of binary traits. |
| `save_gcov` | `--save-gcov` | `null` | Save S, V and the rest of the covariance structure here (JSON), for `fit_sem(gcov=...)`. |
<!-- /gl -->

<!-- gl:options analysis.estimate_qtrait indicators traits mresid lsrmr -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `indicators` | `--indicators` | required | Studies loading on the common factor (at least three). |
| `traits` | `--traits` | `null` | External studies tested one at a time; all other studies when omitted. |
| `mresid` | `--mresid` | `0.25` | Outlier residual: \|residual genetic correlation\| at least this times the root mean square of the trait's observed genetic correlations with the indicators (and `mresid_threshold`). |
| `lsrmr` | `--lsrmr` | `0.25` | High lSRMR: above this times the root mean square of the observed genetic correlations (and `lsrmr_threshold`). |
<!-- /gl -->

<!-- gl:options analysis.run_sem_gwas model parameter gcov trait_types fix_measurement gc maf_filter analytic -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `model` | `--model` | `null` | lavaan model with `SNP` as a variable, e.g. `"F1 =~ NA*T1 + T2 + T3\nF1 ~~ 1*F1\nF1 ~ SNP"`; the common factor of all studies (first loading 1) regressed on SNP when omitted. |
| `parameter` | `--parameter` | `null` | Parameter reported as BETA and SE, e.g. `F1~SNP`; the first latent variable regressed on SNP when omitted. |
| `gcov` | `--gcov` | `null` | Covariance structure saved by `estimate_gcov_by_ldsc(save_gcov=...)`. |
| `trait_types` | `--trait-types` | `null` | Per study `continuous` (BETA standardised from P and N), `binary` (BETA = log OR and its SE) or `linprob` (binary trait analysed by a linear model: P and effective N); `binary` for studies with a sample prevalence in their metadata, else `continuous`. |
| `fix_measurement` | `--fix-measurement` | `true` | For an iterative user model, fix the no-SNP model at its estimates (all but variances). |
| `gc` | `--gc` | `"standard"` | Correct the SNP SEs by the LDSC intercepts: `standard` (√intercept), `conserv` (intercept) or `none`. |
| `maf_filter` | `--maf-filter` | `0.01` | Drop variants with MAF (mean EAF of the studies, folded) below this. |
| `analytic` | `--analytic` | `false` | Fit the measurement model once without SNP and estimate effects in closed form. Requires `fix_measurement=True` and `gc="standard"`. Report one factor's effect and the omnibus Q across all traits in the model. |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `the model did not converge`, or a negative factor variance in `fit_sem` | The model is not identified by these traits, e.g. traits with genetic correlations near 0 | Choose traits that share genetic risk; check the `RG` column of `estimate_gcov_by_ldsc` |
| `N SNP(s) have a negative variance estimate`; NEGATIVE_VARIANCE is True | A residual variance below 0 for those SNPs (a Heywood case; lavaan warns) | BETA and P are usable, Q_SNP is not; when the warning says most SNPs, the model does not fit the traits |
| CONVERGED is False for some variants | The iterative fit failed or the closed-form effect and Q could not be estimated for the SNP | BETA, SE and P are NaN for those variants. If many fail, inspect the model and the trait SEs. |
| `the no-SNP measurement model is not identified` | The closed-form estimator could not identify all the measurement parameters from the trait covariances | Check factor indicators and scale constraints with `fit_sem`. |
| `study N needs BETA (log odds ratio) and SE` | A `binary` trait without BETA and SE | Give BETA and SE, or use `linprob` / `continuous` |
| `the model does not use SNP` | `run_sem_gwas` got a model without `SNP` | Add a regression on SNP, e.g. `F1 ~ SNP` |

## Comparison with GenomicSEM

### Iterative estimation on BioBank Japan allergy traits

The allergy example was run with GenomicSEM 0.0.5 (lavaan 0.6-19) on the same inputs:
LDSC and the common factor on all HapMap3 variants, the two GWAS on 3,536 variants
(3,000 at random, every variant at P < 5 × 10⁻⁸ in either GWAS, and 300 that GWASLab could
not fit). The script is `examples/guides/genomic_sem_vs_genomicsem.py` (with
`genomic_sem_vs_genomicsem.R`); run it after `genomic_sem.py`.

| Step | Agreement with GenomicSEM |
|---|---|
| LDSC: S, V, I | relative difference below 10⁻¹¹ |
| `commonfactor()` / `fit_sem()` | estimates and SEs within 10⁻⁸ |
| commonfactorGWAS, 3,057 variants | BETA within 4 × 10⁻⁶ SE; SE 1.4 × 10⁻⁶, Q 1.3 × 10⁻⁵ (relative) |
| userGWAS, all 3,536 variants | BETA within 2 × 10⁻⁵ SE; SE 2 × 10⁻⁸, Q_SNP 10⁻⁶ (relative) |
| P < 5 × 10⁻⁸ | the same variants: 200 of 200 (commonfactorGWAS), 179 of 179 (userGWAS) |

The remaining differences come from the optimisers' stopping rules (lavaan's `nlminb`
against a batched Levenberg-Marquardt fit). They matter in two places:

- 178 variants where a residual variance goes negative (lavaan warns; NEGATIVE_VARIANCE
  here), many of them among the strongest hits. BETA agrees within 0.02 SE and P on the
  plot below, but Q differs by up to 97 %: Q is unreliable for these variants in both tools.
- Of the 301 variants GWASLab could not fit, 288 make GenomicSEM stop with a singular
  matrix. One such variant ends the whole `commonfactorGWAS()` call, so the R script runs
  blocks of 100 variants and retries a failed block one variant at a time. GenomicSEM
  returns estimates for the other 13 (8 with a negative-variance warning).

![GWASLab against GenomicSEM, −log10 P](../../images/guides/genomic-sem/vs_genomicsem.png)

Time on one core of a shared machine whose load varied between runs (ranges: two runs); the
R times for 1.03 M variants scale its time per variant:

| Step | GenomicSEM | GWASLab |
|---|---|---|
| LDSC, 3 traits, 1.06 M variants | 11 s | 2 s |
| userGWAS, 3,536 variants | 82 s | 0.3–1.9 s |
| commonfactorGWAS, 3,536 variants | 752 s | 20–84 s |
| userGWAS, 1.03 M variants | ≈ 7 h | 176 s |
| commonfactorGWAS, 1.03 M variants | ≈ 61 h | 276 s |

GWASLab fits all variants of a batch together, since only the SNP row of S and the SNP
block of V change between variants; GenomicSEM calls lavaan once per variant. Variants the
batch fit misses are refitted one at a time; they are 8.5 % of the compared set (chosen on
purpose) but 0.16 % of the genome, which is why commonfactorGWAS on the compared set takes
tens of seconds. On simulated data the two agree as closely (estimates 3 × 10⁻⁷, SEs 2 × 10⁻⁸).

### Closed-form estimation on simulated traits

For 30 simulated SNPs across four traits, GWASLab and R GenomicSEM
`userGWAS(analytic=TRUE)` used the same converted effects and common-factor model.

| Quantity | Maximum absolute difference |
|---|---:|
| BETA | 2.2 × 10⁻¹¹ |
| SE | 1.7 × 10⁻¹² |
| Q_SNP | 1.4 × 10⁻⁸ |

For timing, we repeated 285 simulated SNPs to make 100,000 records. On one thread,
the GWASLab numerical core took 15.9 s with iterative common-factor estimation and
0.014–0.020 s with closed-form estimation, about 800–1,100 times faster in this test.
These times include fitting and Q_SNP
calculation on converted effects and exclude file I/O and effect conversion. The
closed-form path does one measurement-model fit for the entire run.

Not ported: ML estimation, HDL, stratified LDSC, TWAS, `parallel` and MPI.

## See also

- [Genomic SEM formulas](../../methods/genomic-sem.md)
- [LDSC](../../LDSCinGWASLab.md): heritability and pairwise genetic correlation.
- [Multiple studies](../load-save/multiple-studies.md): building the `SumstatsMulti`.
- [Lead variants](../loci/lead-variants.md): loci of the factor GWAS.
- Grotzinger et al. (2019), [Genomic structural equation modelling](https://doi.org/10.1038/s41562-019-0566-x);
  Sakaue et al. (2021), [A cross-population atlas of genetic associations](https://doi.org/10.1038/s41588-021-00931-x).

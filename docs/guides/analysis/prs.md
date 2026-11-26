---
title: Polygenic score estimation and evaluation
summary: Estimate weights with PRS-CS, score genotypes, and evaluate individual scores against observed phenotypes.
ops:
  - analysis.run_prscs
  - analysis.calculate_prs
  - analysis.score_pgs
  - io.read_prs
  - analysis.evaluate_prs
  - viz.plot_prs_distribution
  - viz.plot_prs_roc
  - viz.plot_prs_quantiles
  - viz.plot_prs_comparison
stage: analysis
skill: true
---

# Polygenic scores

Use PRS-CS to estimate SNP weights, or score target genotypes with existing weights.
To evaluate individual scores, match them to observed traits and compare models with
and without each score on the same individuals.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs run-prscs</code><code>ss.run_prscs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · files</span><span class="gl-pill">needs · CHR, POS, EA, NEA, BETA, SE</span><span class="gl-pill gl-pill--req">prscs</span></div>

[All parameters →](../../reference/analysis.md#analysisrun_prscs){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs calculate-prs</code><code>ss.calculate_prs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · table</span><span class="gl-pill gl-pill--req">plink2</span></div>

[All parameters →](../../reference/analysis.md#analysiscalculate_prs){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs score-pgs</code><code>gl.score_pgs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · table</span><span class="gl-pill gl-pill--req">plink2</span></div>

[All parameters →](../../reference/analysis.md#analysisscore_pgs){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent io read-prs</code><code>gl.read_prs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · table</span></div>

[All parameters →](../../reference/io.md#ioread_prs){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs evaluate-prs</code><code>gl.evaluate_prs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · files</span><span class="gl-pill gl-pill--req">statsmodels</span></div>

[All parameters →](../../reference/analysis.md#analysisevaluate_prs){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs plot-prs-distribution</code><code>gl.plot_prs_distribution()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · figure</span><span class="gl-pill gl-pill--req">matplotlib</span></div>

[All parameters →](../../reference/viz.md#vizplot_prs_distribution){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs plot-prs-roc</code><code>gl.plot_prs_roc()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · figure</span><span class="gl-pill gl-pill--req">matplotlib</span></div>

[All parameters →](../../reference/viz.md#vizplot_prs_roc){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs plot-prs-quantiles</code><code>gl.plot_prs_quantiles()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · figure</span><span class="gl-pill gl-pill--req">matplotlib</span></div>

[All parameters →](../../reference/viz.md#vizplot_prs_quantiles){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent prs plot-prs-comparison</code><code>gl.plot_prs_comparison()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · figure</span><span class="gl-pill gl-pill--req">matplotlib</span></div>

[All parameters →](../../reference/viz.md#vizplot_prs_comparison){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- You have individual scores and phenotypes and want to estimate the gain in R² or AUC after adjusting for covariates.
- You have GWAS summary statistics and want to estimate weights for scoring target genotypes.
- You have a PRS-CS LD reference that matches the ancestry of the GWAS sample.
- If you already have SNP weights, score target genotypes with `calculate_prs` or
  [apply a PGS Catalog score](../../GenomicIO.md#read-and-apply-a-pgs-catalog-score).

## Quick start

=== "Python"

    ```python
    --8<-- "examples/guides/prs.py:quick"
    ```

=== "CLI"

    ```bash
    gwaslab-agent analysis run-prscs --in bmi.gsf \
      --prscs /path/to/PRScs/PRScs.py \
      --python /path/to/prscs-env/bin/python \
      --ref-dir ldblk_1kg_eas --bim-prefix target \
      --n-gwas 160000 --chromosomes 22 --out bmi
    ```

`bmi_pst_eff_a1_b0.5_phiauto_chr22.txt` contains CHR, rsID, POS, A1, A2 and the
posterior per-allele effect of A1. The file has no header.

## Before you start

<!-- gl:requirements analysis.run_prscs -->
- Sumstats loaded and checked: `ss.qc()` (CLI `gwaslab-agent qc check`).
- Columns `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`.
- `prscs` on `PATH`.
<!-- /gl -->

- Pass the script path with `prscs=` (CLI `--prscs`) or use a `prscs` launcher on PATH.
  If PRS-CS has its own Python environment, pass its interpreter with `python=` (CLI `--python`).
  A launcher must accept the upstream command-line options and produce the usual PRS-CS files.
  See [upstream setup and dependency versions](https://github.com/getian107/PRScs#getting-started).
- Download and unpack the LD panel for the GWAS ancestry. Keep the original panel folder
  name, such as `ldblk_1kg_eas` or `ldblk_ukbb_eur`.
- Pass the prefix of the target PLINK `.bim` as `bim_prefix`.
- Pass the GWAS sample size as `n_gwas` or provide an `N` column (the median is rounded to an
  integer). GWASLab matches HapMap3 by rsID or by coordinates in the specified genome build.

## Recipes

### Score target genotypes with PLINK 2

`study.calculate_prs(bfile=target)` uses `BETA` and PLINK's default mean imputation.
To compare with `gl.score_pgs(...)` on the same additive model and genotypes, use
`study.calculate_prs(bfile=target, mode="no-mean-imputation")`. Inspect the reported
matched and scored variant counts. Coordinate matching requires one target hit per
weight after checking EA and any supplied NEA. Set `id_to_use="rsID"` to match target
IDs on the same chromosome. A duplicate target ID raises an error by default.
Use PLINK's `ignore-dup-ids` modifier to skip it. Catalog weights with a declared
variant count must contain that many rows, including when partial target matching is enabled.

Pass a clump lead table or a subset of it with `weights`. The target can have
different variant IDs from the LD panel when matching by coordinates and alleles.

```python
leads = study.clump(
    bfile=ld_reference, backend="native", clump_p1=1, clump_p2=0.01
)
scores = study.calculate_prs(
    bfile=target, weights=leads.loc[leads.P <= 0.3]
)
```

`weights` also accepts a CSV, TSV or Parquet path containing GWASLab columns. For
CLI use, export the desired lead table and pass it with `--weights` to
`gwaslab-agent prs calculate-prs`. Omitting `weights` uses the whole input study.

A whole target is scored in one PLINK run. Use an `@` in the prefix for disjoint
chromosome files with the same samples. For the uncertainty of the weighted sum,
use `mode="se"` with per-variant standard errors in `SE`. PLINK assumes independent
weight estimates. For chromosome files produced with this modifier, set
`gl.read_prs("chr1.sscore", chromosomes=["chr2.sscore"], se=True)` to combine
their independent standard errors in quadrature. PLINK uses the same output column
names for ordinary scores and their standard errors. Aggregation reads the numeric
precision written in each chromosome file. A single whole-genome run avoids intermediate
rounding, which can matter when large positive and negative contributions nearly cancel.

### Compare clumping and thresholding with PLINK 1.9

GWASLab reproduced the height tutorial's best in-sample threshold of **P ≤ 0.3**
and **ΔR² of 0.1612372**. Of the 503 genotyped individuals in the original tutorial
data, 483 passed QC and 472 had a height measurement. Both models used those same
472 people. Sex and six genotype PCs explained 0.2253494 of the variance in height.
Adding the mean score for 117,599 SNPs raised R² to 0.3865866.
[Base data and QC](https://choishingwan.github.io/PRS-Tutorial/base/) ·
[Target data and QC](https://choishingwan.github.io/PRS-Tutorial/target/) ·
[PLINK height tutorial](https://choishingwan.github.io/PRS-Tutorial/plink/)

| Inclusive P threshold | SNPs scored | ΔR² (PLINK 1.9 + R) | ΔR² (GWASLab) |
|---:|---:|---:|---:|
| 0.001 | 16,339 | 0.0913894 | 0.0913894 |
| 0.05 | 57,792 | 0.1451303 | 0.1451303 |
| 0.1 | 75,337 | 0.1522870 | 0.1522870 |
| 0.2 | 99,312 | 0.1551054 | 0.1551054 |
| **0.3** | **117,599** | **0.1612372** | **0.1612372** |
| 0.4 | 132,602 | 0.1601054 | 0.1601054 |
| 0.5 | 145,699 | 0.1605226 | 0.1605226 |

PLINK 1.9 and GWASLab using PLINK 2 independently selected the same 193,758 lead SNPs.
At all seven thresholds, every exported mean score and scoring denominator agreed for
all 483 genotyped participants who passed QC. The largest absolute difference in ΔR²
between R and GWASLab was below 3.4 × 10⁻¹⁵. In the full results, `r_` denotes R
fits to PLINK 1.9 scores, `gw_` denotes the GWASLab workflow, and `common_score_`
denotes GWASLab fits to the PLINK 1.9 scores.
[Download the full comparison, including β, SE and P (TSV)](../../assets/prs-tutorial-comparison.tsv)

#### Reproduce the score comparison

To match the tutorial's analysis, derive `BETA` from `OR` with
`study.fill_data(cols=["BETA"])`, clump once with `clump_p1=1`, `clump_p2=0.01`,
`clump_r2=0.1` and `clump_kb=250`, and score the lead variants with `P <= threshold`
at each of the seven thresholds. Use `SCORE1_AVG` for each model. Pass all seven
score columns to `evaluate_prs` with `standardize=False`, sex and six PCs as
covariates, and height as a quantitative trait. The threshold with the largest
`DELTA_R2` gives the best fit in the analysis sample.

From a source checkout with PLINK 1.9, PLINK 2, Rscript and the PRS extra installed,
run `python -m pytest test/analysis/test_prs_tutorial.py` to repeat the comparison
on 160 simulated individuals. The test checks each person's score against PLINK 1.9
and each threshold's regression against R.

#### Clumping performance on the tutorial data

The default Arrow-backed SNP ID matcher looks up chromosome, position and allele
pair in batches and writes the matched IDs back in one operation. Clumping also
reuses the variant IDs loaded from the reference panel across chromosomes.

| Operation | Input size | Elapsed time |
|---|---|---:|
| Previous ID matcher | First 50,000 study rows, 49,053 overlapping reference rows | 219.00 s |
| Batched ID matcher | Same 50,000 study rows and reference rows | 0.088 s |
| Batched ID matcher | All 499,617 study rows, 489,805 target variants | 0.76 s |
| Full `Sumstats.clump()` call | Same full dataset, including panel I/O and PLINK 2 | 6.08 s |

These wall times came from one machine. The matcher timings start after the tables
are in memory. The two 50,000-row runs produced byte-identical matched ID columns.
The full clumping call used four PLINK threads.

### Evaluate individual scores

Install `gwaslab-agent[prs]` for regression and `gwaslab-agent[viz]` for figures. Start with an
individual score DataFrame from `study.calculate_prs(...)` or `gl.score_pgs(...)`.
For [saved scores](../../concepts/intermediate-files.md#prs-scores), read TSV, CSV, Parquet, PLINK 1 `.profile`, or PLINK 2 `.sscore`.
Additional chromosome files must contain the same samples and score columns.

```python
import gwaslab_agent as gl

scores = gl.read_prs("chr1.sscore", chromosomes=["chr2.sscore"])
result = gl.evaluate_prs(
    scores, scores=["SCORE1_SUM"],
    traits={"height": "quantitative", "t2d": "binary"},
    phenotypes="traits.tsv", covariates="adjust.tsv",
    covars=["age", "PC1"],
    cases={"t2d": "case"}, prevalence={"t2d": 0.08}, groups=5,
)
print(result.metrics[["TRAIT", "N_MATCHED", "N", "DELTA_R2"]])
gl.plot_prs_distribution(scores, score="SCORE1_SUM")
gl.plot_prs_roc(result.roc, out="roc.svg")
gl.plot_prs_quantiles(result.quantiles, traits=["t2d"])
gl.plot_prs_comparison(
    result.metrics, kind="heatmap", metric="DELTA_R2",
)
```

```bash
gwaslab-agent analysis evaluate-prs --data cohort.sscore \
  --scores SCORE1_SUM \
  --traits '{"height":"quantitative","t2d":"binary"}' \
  --phenotypes traits.tsv \
  --covariates adjust.tsv --covars age PC1 \
  --cases '{"t2d":"case"}' \
  --prevalence '{"t2d":0.08}' --groups 5 --out evaluation
gwaslab-agent viz plot-prs-roc --data evaluation/roc.tsv \
  --out roc.svg
```

Use `IID` and, when available on both sides, `FID`. IDs in text files retain leading zeros.
For different ID systems, supply `id_map` with source `IID` and `TARGET_IID`; include
`FID` and `TARGET_FID` for family-specific IDs. The evaluator joins first, then takes
complete cases across the requested scores and covariates separately for each phenotype.
Adjustment columns must be numeric; encode categorical covariates as indicators beforehand.

* **metrics.tsv** gives counts of scored, matched, unmatched, excluded and analyzed
  individuals. Effects are per analysis-sample SD by default (set `standardize=False`
  for raw units). Binary results include OR, Wald confidence intervals, Nagelkerke R²
  and in-sample AUC for the baseline and full models. `R2_TYPE` identifies ordinary
  or Nagelkerke R². `DELTA_R2` is full minus baseline on the same scale. The liability-scale conversion
  uses observed-scale linear-model R² and the supplied population prevalence.
* **roc.tsv** contains the FPR and TPR from those same fitted models. AUC measures
  discrimination on the fitting sample. Use `best_by="DELTA_R2"` for descriptive
  score ranking in the comparison plot.
* **quantiles.tsv** uses cutpoints from all matched, observed values of each score.
  Groups are numbered from 1, with a cutpoint assigned to the lower group.
  Supply `probabilities=[0, .1, .9, 1]` and `reference_group=2` for a central reference.
  Per-group counts support `case_fraction` (cases / observed group members),
  `case_share` (cases / all cases of that trait) and `case_ratio`
  (numerator / denominator case counts for the two `ratio_traits`). Zero denominators
  produce a gap in the plot. The two phenotypes can have different numbers of
  observed individuals. Interpret this ratio as a ratio of case counts.
  `Q_LOW` and `Q_HIGH` give the percentile boundaries as probabilities from 0 to 1.
  `LOWER` and `UPPER` give the corresponding raw scores. The figure marks the reference
  group and shows odds ratios on a log axis with a reference line at 1.
  `EFFECT_STATUS` identifies estimated contrasts, the reference, empty groups,
  an empty reference, separation, or another fit failure. Counts and proportions
  remain available when the grouped model cannot estimate effects. Empty groups have
  zero members and an undefined within-group case fraction.

PLINK 2 chromosome averages require the effective `DENOM` column. For new runs,
include `cols=+scoresums,+denom` in PLINK's score options. For an existing average-only
file without a denominator, evaluate its supplied `*_AVG` column directly.
For PLINK 1, `read_prs` exposes `SCORE` as `SCORE1_AVG` and `SCORESUM` as
`SCORE1_SUM`. When the original allele-based run used `no-mean-imputation`,
pass `profile_no_mean_imputation=True` to reconstruct sums from `CNT`.
A PLINK score with total `DENOM=0` remains in the score file and is excluded from
evaluation and distribution plots. An observed score of zero is included.
For PLINK 1 profiles, `PHENO=-9` is missing by default. Set
`profile_missing_phenotype` when reading a profile that uses a different code.
[PLINK 1 scoring options](https://www.cog-genomics.org/plink/1.9/score) ·
[PLINK 2 score columns](https://www.cog-genomics.org/plink/2.0/formats#sscore)

### Figures from a simulated cohort

The four examples use the same 600 simulated individuals.

```python
--8<-- "examples/7_visualization/prs_evaluation.py:cohort"
```

**Score distribution by case status**

![Score distribution by case status](../../images/viz/prs_distribution.png)

```python
--8<-- "examples/7_visualization/prs_evaluation.py:distribution"
```

**In-sample ROC curves**

![In-sample ROC curves](../../images/viz/prs_roc.png)

```python
--8<-- "examples/7_visualization/prs_evaluation.py:roc"
```

**Odds ratios by score quintile**

![Odds ratios by score quintile](../../images/viz/prs_quantiles.png)

```python
--8<-- "examples/7_visualization/prs_evaluation.py:quantiles"
```

**Adjusted score effects**

![Adjusted score effects](../../images/viz/prs_comparison.png)

```python
--8<-- "examples/7_visualization/prs_evaluation.py:comparison"
```

### Choose phi on a validation sample

For a smaller GWAS, try fixed values of `phi` and evaluate the resulting scores in a
validation sample. Each value writes its own files. When omitted, PRS-CS estimates `phi`
from the data.

```python
for phi in [1e-6, 1e-4, 1e-2, 1]:
    study.run_prscs(**options, chromosomes=[22], phi=phi)
```

### Run all chromosomes

Omit `chromosomes` to process all 22 autosomes. Set `threads` to run multiple chromosomes
concurrently. Each external process uses the same `seed` setting.

```python
files = study.run_prscs(**options, threads=4)
```

## Key options

<!-- gl:options analysis.run_prscs prscs python n_gwas phi chromosomes threads seed out beta_std write_pst -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `prscs` | `--prscs` | `null` | Path to the external `PRScs.py` script. Defaults to the `prscs` executable on PATH. |
| `python` | `--python` | `null` | Python executable for `PRScs.py`. Defaults to the current Python interpreter. |
| `n_gwas` | `--n-gwas` | `null` | GWAS sample size, or the rounded median N when omitted. |
| `phi` | `--phi` | `null` | Global shrinkage; learned from the data when omitted. |
| `chromosomes` | `--chromosomes` | `null` | Chromosomes to process (1-22 when omitted). |
| `threads` | `--threads` | `1` | Chromosomes run in parallel, one worker process each. |
| `seed` | `--seed` | `null` | Random seed, 123 when omitted. |
| `out` | `--out` | `null` | Prefix of the output files, e.g. `results/bmi` writes `results/bmi_pst_eff_a1_b0.5_phiauto_chr1.txt`; `prscs` in the current directory when omitted. |
| `beta_std` | `--beta-std` | `false` | Return standardized effect sizes. |
| `write_pst` | `--write-pst` | `false` | Write the posterior samples. |
<!-- /gl -->

## Troubleshooting

| Symptom | What to check |
|---|---|
| `prscs` required or script missing | Pass the path to the installed `PRScs.py` with `--prscs`. |
| A Python import or NumPy error from PRS-CS | Use a Python environment with the upstream dependency versions and pass its interpreter with `--python`. |
| A chromosome was skipped because the effects file was empty | Check rsID and allele overlap between the LD reference, sumstats and target `.bim`. |

## See also

- [Polygenic scores](../../calculations/polygenic-scores.md)
- [Individual PRS evaluation formulas and worked quantile example](../../calculations/prs-evaluation.md)
- [Ge et al. (2019), PRS-CS](https://doi.org/10.1038/s41467-019-09718-5)

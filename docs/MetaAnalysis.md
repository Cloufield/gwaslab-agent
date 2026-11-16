# Meta-Analysis

GWASLab meta-analyses summary statistics from two or more GWAS with inverse-variance weights. Both the fixed-effects and the random-effects (DerSimonian-Laird) models are supported, plus trans-ancestry meta-regression with MR-MEGA.

## Overview

All multi-study work goes through one class, `gl.SumstatsMulti`. It merges N >= 2 studies into one wide table (one row per variant) and runs the meta-analysis with `.run_meta_analysis()`. Two studies and many studies use the same class and the same method.

!!! info "Coming from GWASLab v4"
    v4 had `SumstatsPair` (two studies), `SumstatsMulti` (N studies), `SumstatsSet` (long table) and `SumstatsT`. v5 keeps only `SumstatsMulti`:

    | v4 | v5 |
    |----|----|
    | `gl.SumstatsPair(s1, s2)` | `gl.SumstatsMulti([s1, s2], names=[...])` |
    | `gl.SumstatsMulti(objs, engine=..., merge_mode=...)` | `gl.SumstatsMulti(objs, keep_all_variants=...)` (no `engine`, no `merge_mode`) |
    | `gl.SumstatsSet(...)` / `.data` (long) | `multi.to_long()` |
    | `gl.SumstatsT(...)` | `harmonize.align_to_template` op |
    | `pair.filter_value(...)` | `multi.filter_value_multi(expr=...)` |
    | `pair.clump(...)` | `multi.clump_multi(...)` |
    | `pair.compare_af()` / `gl.compare_effect(s1, s2)` | `multi.plot_compare_af()` / `multi.plot_compare_effect()` |
    | `gl.plot_miami2(path1=s1, path2=s2)` | `multi.plot_miami()` ([Miami plot](MiamiPlot.md)) |
    | `pair.stacked_mqq()` | `multi.plot_stacked()` |
    | `meta_regress_mrmega(multi)` | `multi.run_meta_regression()` |

    Behaviour you will notice in the merged table (`multi.data`):

    - The shared columns are `SNPID`, `rsID`, `CHR`, `POS`, `EA`, `NEA`. **Every other column of study i is suffixed `_i`** (`BETA_1`, `BETA_2`, `STATUS_1`, ...); v4 left some columns unsuffixed.
    - Alleles are those of the first study that has the variant; the other studies are flipped to match.
    - `STATUS_i` (and every other `_i` column) is NA where study i lacks the variant; v4 copied the other study's STATUS.
    - Rows are sorted by CHR, POS. `N_i` and `STATUS_i` are nullable integers (`Int64`).
    - Duplicate study names get `_<i>` appended; the group name is the study names joined by `_`.
    - `filter_value_multi` changes the object in place and returns it.
    - Two-study ops (Miami plot, AF and effect comparison, coloc, MR, ...) raise `UsageError` for N != 2.

## Quick Start

### Load and merge

```python
import gwaslab as gl

# From files: one call loads every study and merges them
multi = gl.load_multi(["female.tsv.gz", "male.tsv.gz"], fmt="auto",
                      names=["female", "male"], build="19")

# Or from Sumstats objects you already have
s1 = gl.Sumstats("female.tsv.gz", fmt="auto", build="19", verbose=False)
s2 = gl.Sumstats("male.tsv.gz", fmt="auto", build="19", verbose=False)
multi = gl.SumstatsMulti([s1, s2], names=["female", "male"])

multi                     # SumstatsMulti(2 studies: female, male; ... variants x ... columns)
multi.data                # wide table: SNPID, CHR, POS, EA, NEA, BETA_1, SE_1, ..., BETA_2, SE_2, ...
multi.studies             # the component Sumstats objects
multi.names, multi.suffixes   # ['female', 'male'], ['_1', '_2']
```

`gl.load_multi` also takes glob patterns (`"cohort_*.tsv.gz"`, expanded in sorted order), GSF files, or a single multi GSF written by `multi.to_gsf("pair.gsf")`. Without `names`, study names are the file names without extensions.

### Run the meta-analysis

```python
result = multi.run_meta_analysis()                     # fixed effects
result = multi.run_meta_analysis(random_effects=True)  # also DerSimonian-Laird

result.data[["SNPID", "BETA", "SE", "P", "I2", "P_HET"]]
```

`run_meta_analysis` returns a new `gl.Sumstats` (study name `<group>_meta`), so every single-study method (`plot_mqq`, `get_lead`, `to_format`, ...) works on the result.

The same code works for any number of studies:

```python
multi = gl.load_multi(["cohort_*.tsv.gz"], fmt="auto", build="19")
result = multi.run_meta_analysis(random_effects=True)
```

### Command line

```bash
# merge once and keep the merged studies as one multi GSF
gwaslab io load-multi --paths female.tsv.gz male.tsv.gz --fmt auto --names female male --build 19 --out pair.gsf

# meta-analysis from the multi GSF, or directly from per-study GSFs
gwaslab ops run-meta-analysis --in pair.gsf --random-effects --out meta.gsf
gwaslab ops run-meta-analysis --in a.gsf --in b.gsf --in c.gsf --out meta.gsf
```

With several `--in` GSFs, study names come from each GSF's metadata; use `io load-multi --names` to set them explicitly.

## SumstatsMulti

### Creating a SumstatsMulti object

```python
multi = gl.SumstatsMulti(
    [s1, s2, s3],             # list of Sumstats objects (at least 2; not modified)
    names=["A", "B", "C"],    # optional; default: each study's study_name, made unique
    keep_all_variants=True,   # True: union of variants; False: only variants in every study
    verbose=True,
)
```

| Parameter | Description | Default |
|-----------|-------------|---------|
| `studies` | List of `Sumstats` objects, at least two | required |
| `names` | Study names, one per study, unique | study names from meta |
| `keep_all_variants` | Keep the union of variants (`True`) or only variants present in every study (`False`) | `True` |
| `verbose` | Write progress to the log | `True` |

Variants are matched by CHR, POS and allele set. Variants with missing alleles or positions never match.

### Running the meta-analysis

```python
result = multi.run_meta_analysis(random_effects=False, verbose=True)
```

**Returns:** a `Sumstats` object with the meta-analysis results.

### Other multi-study ops

| Method | CLI | What it does |
|--------|-----|--------------|
| `multi.to_long(variant_ids=None, out=None)` | `gwaslab multi to-long` | Long table with a `STUDY` column, one row per variant and study |
| `multi.filter_value_multi(expr=...)` | `gwaslab ops filter-value-multi` | Keep rows of the wide table matching a SQL expression, e.g. `"MLOG10P_1 > 7.3 AND P_2 < 0.05"` |
| `multi.get_lead_multi(sig_level=5e-8, window_kb=500)` | `gwaslab ops get-lead-multi` | Joint lead variants using the smallest P over all studies (`P_MIN`, `P_MIN_COL`) |
| `multi.clump_multi(bfile=... \| pfile=... \| vcf=...)` | `gwaslab analysis clump-multi` | Clump the variants of study 1 with PLINK2 (e.g. instruments for `run_two_sample_mr`) |
| `multi.run_meta_regression(...)` | `gwaslab analysis run-meta-regression` | MR-MEGA (see below) |
| `multi.to_gsf(path)` | `gwaslab io load-multi ... --out pair.gsf` | Save the merged studies as one multi GSF |

Plots: [Miami plot](MiamiPlot.md) (`plot_miami`), [effect-size comparison](EffectSize.md) (`plot_compare_effect`, `plot_compare_af`), [variant set plot](VariantSetPlot.md) (`plot_effect_multi`) and stacked Manhattan panels (`plot_stacked`). The full list of ops and their parameters is in the generated reference: [multi](reference/multi.md), [ops](reference/ops.md), [analysis](reference/analysis.md), [viz](reference/viz.md).

## Meta-Analysis Models

### Fixed-Effects Model

The fixed-effects model assumes all studies estimate the same underlying effect size. The weighted average is calculated as:

$$\beta_{meta} = \frac{\sum w_i \beta_i}{\sum w_i}$$

where $w_i = 1/SE_i^2$ is the inverse-variance weight.

**Standard error:**
$$SE_{meta} = \sqrt{\frac{1}{\sum w_i}}$$

### Random-Effects Model (DerSimonian-Laird)

The random-effects model accounts for between-study heterogeneity using the DerSimonian-Laird estimator.

**Between-study variance (tau²):**
$$\tau^2 = \max\left(0, \frac{Q - df}{C}\right)$$

where:
- $Q = \sum w_i \beta_i^2 - \frac{(\sum w_i \beta_i)^2}{\sum w_i}$ (Cochran's Q statistic)
- $df = k - 1$ (degrees of freedom, where $k$ is the number of studies)
- $C = \sum w_i - \frac{\sum w_i^2}{\sum w_i}$

**Random-effects weights:**
$$w_i^{RE} = \frac{1}{SE_i^2 + \tau^2}$$

**Random-effects estimate:**
$$\beta_{RE} = \frac{\sum w_i^{RE} \beta_i}{\sum w_i^{RE}}$$

## Output Columns

### Fixed-Effects Columns

| Column | Description |
|--------|-------------|
| `BETA` | Meta-analysis effect size (weighted average) |
| `SE` | Standard error of meta-analysis estimate |
| `Z` | Z-score (BETA / SE) |
| `P` | P-value (two-tailed) |
| `N` | Total sample size (sum across studies) |
| `EAF` | Weighted average effect allele frequency |
| `DOF` | Degrees of freedom (number of studies - 1) |
| `Q` | Cochran's Q statistic for heterogeneity |
| `P_HET` | P-value for heterogeneity test (chi-square) |
| `I2` | I² statistic (percentage of variance due to heterogeneity) |
| `DIRECTION` | Direction of effect in each study (e.g., "++" for both positive) |

### Random-Effects Columns (when `random_effects=True`)

Additional columns:

| Column | Description |
|--------|-------------|
| `BETA_RANDOM` | Random-effects meta-analysis effect size |
| `SE_RANDOM` | Standard error of random-effects estimate |
| `Z_RANDOM` | Z-score for random-effects model |
| `P_RANDOM` | P-value for random-effects model |

## Heterogeneity Statistics

### Cochran's Q

$$Q = \sum w_i \beta_i^2 - \frac{(\sum w_i \beta_i)^2}{\sum w_i}$$

Q follows a chi-square distribution with $df = k - 1$ degrees of freedom under the null hypothesis of no heterogeneity.

### I² Statistic

$$I^2 = \max\left(0, \frac{Q - df}{Q}\right) \times 100\%$$

I² represents the percentage of total variation across studies due to heterogeneity rather than chance:
- 0-25%: Low heterogeneity
- 25-50%: Moderate heterogeneity
- 50-75%: High heterogeneity
- 75-100%: Very high heterogeneity

## Handling Missing Data

GWASLab automatically handles missing data:

1. **Deduplication**: Variants are deduplicated by `CHR:POS:EA:NEA` before analysis
2. **Valid Study Mask**: Only studies with valid data are included:
   - `BETA` not null
   - `SE` not null and > 0
   - `N` not null
   - `EAF` not null
3. **NA Handling**: Variants with missing data in some studies are handled gracefully:
   - Fixed-effects: Only studies with valid data contribute to the meta-analysis
   - DOF is adjusted based on the number of studies with valid data

## Edge Cases

### Single Study

When only one study has valid data for a variant:
- `DOF = 0` (no heterogeneity test possible)
- `I2 = 0` (no heterogeneity)
- `P_HET = NaN` (cannot compute)
- Meta-analysis result equals the single study result

### Zero or Negative Q

When $Q \leq df$:
- `I2 = 0` (no heterogeneity detected)
- `tau² = 0` (random-effects equals fixed-effects)

### Division by Zero Guards

GWASLab includes guards to prevent division by zero:
- I² calculation: Returns 0 when $Q \leq 0$
- tau² calculation: Returns 0 when $C \leq 0$ or $Q \leq df$

## Examples

### Example 1: Two-study meta-analysis

```python
import gwaslab as gl

multi = gl.load_multi(["study1.tsv.gz", "study2.tsv.gz"], fmt="auto",
                      names=["study1", "study2"], keep_all_variants=False, build="19")

# Fixed effects
result_fe = multi.run_meta_analysis()
print(result_fe.data[["SNPID", "BETA", "SE", "P", "I2"]].head())

# Fixed and random effects
result_re = multi.run_meta_analysis(random_effects=True)
print(result_re.data[["SNPID", "BETA", "BETA_RANDOM", "SE", "SE_RANDOM"]].head())
```

### Example 2: Three or more studies, union of variants

```python
import gwaslab as gl

studies = [gl.Sumstats(f"study{i}.tsv.gz", fmt="auto", build="19", verbose=False) for i in (1, 2, 3)]
multi = gl.SumstatsMulti(studies, names=["EUR", "EAS", "AFR"], verbose=False)

result = multi.run_meta_analysis(random_effects=True)

# DIRECTION has one character per study: "+", "-" or "?" (missing)
print(result.data[["SNPID", "BETA", "DIRECTION", "DOF"]].head())

significant = result.data[result.data["P_RANDOM"] < 5e-8]
print(f"Found {len(significant)} significant variants")
```

### Example 3: Checking heterogeneity

```python
result = multi.run_meta_analysis(random_effects=True)

heterogeneous = result.data[(result.data["I2"] > 50) & (result.data["P_HET"] < 0.05)]
print(f"Found {len(heterogeneous)} variants with significant heterogeneity")
print(heterogeneous[["SNPID", "I2", "P_HET", "BETA", "BETA_RANDOM"]].head())
```

### Example 4: Filter the merged table before meta-analysis

```python
# keep variants significant in study 1 and nominally significant in study 2
multi.filter_value_multi(expr="MLOG10P_1 > 7.3 AND P_2 < 0.05")
result = multi.run_meta_analysis()
```

`filter_value_multi` filters `multi.data` in place; the component studies in `multi.studies` are not changed, and `multi.merge()` rebuilds the full wide table from them.

!!! note "Numbers in filter expressions"
    Write thresholds in decimal (`P_1 < 0.00000005`) or on the MLOG10P scale (`MLOG10P_1 > 7.3`). Scientific notation such as `5e-8` is currently rejected by the SQL parser.

## MR-MEGA (Meta-Regression for Genome-wide Association Studies)

MR-MEGA is a meta-regression method that accounts for genetic ancestry differences between cohorts using Multidimensional Scaling (MDS). Unlike standard fixed-effects or random-effects meta-analysis, MR-MEGA explicitly models ancestry-related heterogeneity by incorporating principal components derived from EAF (Effect Allele Frequency) distances between cohorts.

### Overview

MR-MEGA performs meta-regression by:

1. **Capturing genetic diversity**: Uses MDS to extract principal components from EAF correlation distances between cohorts
2. **Meta-regression model**: Fits a weighted least squares regression model:
   $$Y = \beta_0 + \beta_1 \cdot PC_1 + \beta_2 \cdot PC_2 + \ldots + \varepsilon$$
   where $Y$ is the effect size from each cohort, and $PC_1, PC_2, \ldots$ are MDS principal components
3. **Statistical tests**: Provides association, ancestry heterogeneity, and residual heterogeneity tests

**Reference**: Mägi, R., Horikoshi, M., Sofer, T., et al. (2017). Trans-ethnic meta-regression of genome-wide association studies accounting for ancestry increases power for discovery and improves fine-mapping resolution. *Human molecular genetics*, 26(18), 3639-3650.

### Quick Start

```python
import gwaslab as gl

multi = gl.load_multi(["cohort_*.tsv.gz"], fmt="auto", build="19")   # e.g. 5 cohorts

result = multi.run_meta_regression(
    num_pcs=2,                  # number of axes of genetic variation
    use_genomic_control=True,   # genomic-control correction of the input SEs
    use_gco=True,               # second genomic-control correction of the output
    min_maf=0.01,               # minimum MAF (in every cohort) of the markers used for the MDS
    out="mrmega.tsv.gz",        # optional: write the table
)

print(result[["SNPID", "BETA", "SE", "P", "P_HET"]].head())
```

```bash
gwaslab analysis run-meta-regression --in cohorts.gsf --num-pcs 2 --out mrmega.tsv.gz
```

`run_meta_regression` returns a `pandas.DataFrame` (not a `Sumstats`). Each study needs `BETA_i`, `SE_i`, `EAF_i` and `N_i`, and there must be more than `num_pcs + 2` studies.

### Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `num_pcs` | Number of axes of genetic variation; requires `num_pcs < n_studies - 2` | `2` |
| `use_genomic_control` | Genomic-control correction of the input standard errors | `True` |
| `use_gco` | Second genomic-control correction of the output statistics | `True` |
| `min_maf` | Minimum MAF (in every study) of the markers used for the MDS | `0.01` |
| `out` | Write the table here (`.tsv`, `.tsv.gz` or `.parquet`) | `None` |

### Output Columns

| Column | Description |
|--------|-------------|
| `BETA` | Main association effect (intercept $\beta_0$) |
| `SE` | Standard error of main association effect |
| `Z` | Z-score (BETA / SE) |
| `P` | P-value of the MR-MEGA association test (`num_pcs + 1` degrees of freedom) |
| `Q` | Residual heterogeneity chi-square statistic |
| `DOF` | Degrees of freedom for residual heterogeneity test |
| `P_HET` | P-value for residual heterogeneity test |
| `I2` | I² statistic (percentage of variance due to residual heterogeneity) |
| `EAF` | Weighted average effect allele frequency |
| `Nsample` | Total sample size |
| `Ncohort` | Number of cohorts with valid data |
| `Effects` | Direction of effect in each cohort |

Additional MR-MEGA specific columns:

- `beta_0`, `se_0`: Intercept (main effect)
- `beta_1`, `se_1`, ..., `beta_{num_pcs}`, `se_{num_pcs}`: PC coefficients
- `chisq_association`, `ndf_association`, `P-value_association`: Association test statistics
- `chisq_ancestry_het`, `ndf_ancestry_het`, `P-value_ancestry_het`: Ancestry heterogeneity test statistics
- `chisq_residual_het`, `ndf_residual_het`, `P-value_residual_het`: Residual heterogeneity test statistics
- `lnBF`: Natural logarithm of Bayes factor

### When to Use MR-MEGA

MR-MEGA is particularly useful when:

1. **Trans-ethnic meta-analysis**: Combining studies from different ancestral populations
2. **Ancestry-related heterogeneity**: When genetic ancestry differences may confound associations
3. **Improved fine-mapping**: MR-MEGA can improve fine-mapping resolution by accounting for ancestry
4. **Multiple cohorts**: Works best with 5+ cohorts (minimum 4 with `num_pcs=1`)

### Examples

#### Example 1: Comparing MR-MEGA with standard meta-analysis

```python
result_fe = multi.run_meta_analysis()
result_mrmega = multi.run_meta_regression(num_pcs=2)

comparison = result_fe.data.merge(
    result_mrmega[["SNPID", "BETA", "SE", "P"]],
    on="SNPID",
    suffixes=("_FE", "_MRMEGA"),
)
print(comparison[["SNPID", "BETA_FE", "BETA_MRMEGA", "P_FE", "P_MRMEGA"]].head())
```

#### Example 2: Checking ancestry heterogeneity

```python
result = multi.run_meta_regression(num_pcs=2)

ancestry_het = result[(result["P-value_ancestry_het"] < 0.05) & (result["P"] < 5e-8)]
print(f"Found {len(ancestry_het)} significant variants with ancestry heterogeneity")
print(ancestry_het[["SNPID", "P-value_ancestry_het", "BETA", "P"]].head())
```

### Constraints and Limitations

1. **Number of cohorts**: More than `num_pcs + 2` cohorts (recommended: 5+)
2. **Marker selection**: Requires sufficient markers with valid EAF across all cohorts
3. **Computational cost**: More computationally intensive than standard meta-analysis due to MDS and regression steps

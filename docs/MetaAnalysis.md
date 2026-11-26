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
import gwaslab_agent as gl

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

result.data[["SNPID", "BETA", "SE", "P", "I2_HET", "P_HET"]]
```

`run_meta_analysis` returns a new `gl.Sumstats` (study name `<group>_meta`), so every single-study method (`plot_mqq`, `get_lead`, `save`, ...) works on the result.

The same code works for any number of studies:

```python
multi = gl.load_multi(["cohort_*.tsv.gz"], fmt="auto", build="19")
result = multi.run_meta_analysis(random_effects=True)
```

### Command line

```bash
# merge once and keep the merged studies as one multi GSF
gwaslab-agent io load-multi --paths female.tsv.gz male.tsv.gz --fmt auto --names female male --build 19 --out pair.gsf

# meta-analysis from the multi GSF, or directly from per-study GSFs
gwaslab-agent ops run-meta-analysis --in pair.gsf --random-effects --out meta.gsf
gwaslab-agent ops run-meta-analysis --in a.gsf --in b.gsf --in c.gsf --out meta.gsf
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
| `multi.to_long(variant_ids=None, out=None)` | `gwaslab-agent multi to-long` | Long table with a `STUDY` column, one row per variant and study |
| `multi.filter_value_multi(expr=...)` | `gwaslab-agent ops filter-value-multi` | Keep rows of the wide table matching a SQL expression, e.g. `"MLOG10P_1 > 7.3 AND P_2 < 0.05"` |
| `multi.get_lead_multi(sig_level=5e-8, window_kb=500)` | `gwaslab-agent ops get-lead-multi` | Joint lead variants using the smallest P over all studies (`P_MIN`, `P_MIN_COL`) |
| `multi.clump_multi(bfile=... \| pfile=... \| vcf=...)` | `gwaslab-agent analysis clump-multi` | Clump the variants of study 1 with PLINK2 (e.g. instruments for `run_two_sample_mr`) |
| `multi.run_meta_regression(...)` | `gwaslab-agent analysis run-meta-regression` | MR-MEGA (see below) |
| `multi.to_gsf(path)` | `gwaslab-agent io load-multi ... --out pair.gsf` | Save the merged studies as one multi GSF |

Plots: [Miami plot](MiamiPlot.md) (`plot_miami`), [effect-size comparison](EffectSize.md) (`plot_compare_effect`, `plot_compare_af`), [effect sizes in several studies](EffectSize.md#several-studies) (`plot_effect_multi`) and stacked Manhattan panels (`plot_stacked`). The full list of ops and their parameters is in the generated reference: [multi](reference/multi.md), [ops](reference/ops.md), [analysis](reference/analysis.md), [viz](reference/viz.md).

## Meta-analysis models and output columns

The default fit uses inverse-variance fixed effects. Set
`random_effects=True` to also fit the DerSimonian–Laird random-effects
model. See [Meta-analysis calculations](calculations/meta-analysis.md)
for formulas, output columns, eligibility rules and edge cases.

## Examples

### Example 1: Two-study meta-analysis

```python
import gwaslab_agent as gl

multi = gl.load_multi(["study1.tsv.gz", "study2.tsv.gz"], fmt="auto",
                      names=["study1", "study2"], keep_all_variants=False, build="19")

# Fixed effects
result_fe = multi.run_meta_analysis()
print(result_fe.data[["SNPID", "BETA", "SE", "P", "I2_HET"]].head())

# Fixed and random effects
result_re = multi.run_meta_analysis(random_effects=True)
print(result_re.data[["SNPID", "BETA", "BETA_RANDOM", "SE", "SE_RANDOM"]].head())
```

### Example 2: Three or more studies, union of variants

```python
import gwaslab_agent as gl

studies = [gl.load(f"study{i}.tsv.gz", fmt="auto", build="19", verbose=False) for i in (1, 2, 3)]
multi = gl.SumstatsMulti(studies, names=["EUR", "EAS", "AFR"], verbose=False)

result = multi.run_meta_analysis(random_effects=True)

# DIRECTION has one character per study: "+", "-", "0" or "?" (excluded)
print(result.data[["SNPID", "BETA", "DIRECTION", "DOF"]].head())

significant = result.data[result.data["P_RANDOM"] < 5e-8]
print(f"Found {len(significant)} significant variants")
```

### Example 3: Checking heterogeneity

```python
result = multi.run_meta_analysis(random_effects=True)

heterogeneous = result.data[(result.data["I2_HET"] > 0.5) & (result.data["P_HET"] < 0.05)]
print(f"Found {len(heterogeneous)} variants with significant heterogeneity")
print(heterogeneous[["SNPID", "I2_HET", "P_HET", "BETA", "BETA_RANDOM"]].head())
```

### Example 4: Filter the merged table before meta-analysis

```python
# keep variants significant in study 1 and nominally significant in study 2
multi.filter_value_multi(expr="P_1 < 5e-8 AND P_2 < 0.05")
result = multi.run_meta_analysis()
```

`filter_value_multi` filters `multi.data` in place; the component studies in `multi.studies` are not changed, and `multi.merge()` rebuilds the full wide table from them.

## Comparison with METAL

### Numerical agreement

We compared inverse-variance fixed effects and heterogeneity on 500,000
simulated variants across three cohorts. The first cohort had every variant.
Each later cohort omitted about 3% of the variants and reported about 3% with
the effect and other alleles swapped. We ran METAL 2020-05-05 with
`SCHEME STDERR` and `ANALYZE HETEROGENEITY`, matched variants by marker ID,
and expressed both outputs relative to the same effect allele. [METAL release](https://github.com/statgen/METAL/releases/tag/2020-05-05)

![Six scatter plots of GWASLab v5 against METAL. Beta, SE, association P, Cochran’s Q and I² follow the diagonal. Effect allele frequency shows a small spread.](images/guides/meta-analysis/metal-scatter.png)

Each panel shows 12,000 sampled variants. The dashed diagonal marks equality,
and the maximum absolute difference is calculated across all 500,000 variants.
Both tools agreed exactly on the variant set, sample size, degrees of freedom
and aligned effect direction. With METAL set to print 17 decimal places for
`Effect` and `StdErr`, the largest differences were about 4.2 × 10⁻¹⁷ for
`BETA` and 1.0 × 10⁻¹⁷ for `SE`. In this run METAL printed association P values
to four significant digits and Cochran’s Q to three decimal places. I² is
shown as a percentage in both outputs. [METAL result writer](https://github.com/statgen/METAL/blob/2020-05-05/metal/Main.cpp#L132-L161) · [Heterogeneity output](https://github.com/statgen/METAL/blob/2020-05-05/metal/Main.cpp#L665-L676)

For the 461 variants contributed by a single cohort, GWASLab left `P_HET`
missing and METAL reported 1. METAL also reports 1 when Cochran’s Q is below
10⁻⁷. [GWASLab calculations](calculations/meta-analysis.md) · [METAL heterogeneity test](https://github.com/statgen/METAL/blob/2020-05-05/metal/Main.cpp#L665-L676)

### How effect allele frequency is pooled

For each variant, let $f_i$ be the frequency of the aligned effect allele in
cohort $i$, $N_i$ its sample size for that variant, and $SE_i$ its effect standard
error. Each tool sums over the cohorts it includes for that variant.

**GWASLab** reports `EAF` as a sample-size-weighted mean.

$$
\mathrm{EAF}_{\mathrm{GWASLab}} = \frac{\sum_i N_i f_i}{\sum_i N_i}
$$

**METAL** reports `Freq1` as an inverse-variance-weighted mean when
`SCHEME STDERR` and `AVERAGEFREQ ON` are enabled.

$$
\mathrm{Freq1}_{\mathrm{METAL}} = \frac{\sum_i f_i / SE_i^2}{\sum_i 1 / SE_i^2}
$$

For example, take two cohorts with aligned frequencies of 0.20 and 0.40,
sample sizes of 1,000 and 3,000, and standard errors of 0.05 and 0.10.
GWASLab gives more weight to the larger cohort and reports **0.35**. METAL
gives more weight to the cohort with the smaller standard error and reports
**0.24**. Both tools use inverse-variance weights for the pooled fixed effect.
In the simulation above, the largest frequency difference was 1.95 percentage
points. [GWASLab calculations](calculations/meta-analysis.md) · [METAL weights](https://github.com/statgen/METAL/blob/2020-05-05/metal/Main.cpp#L1082-L1083) · [METAL frequency accumulation](https://github.com/statgen/METAL/blob/2020-05-05/metal/Main.cpp#L1190-L1206)

### Runtime and peak memory

We timed fresh processes from uncompressed cohort TSVs to a written result TSV
on an Apple M5 with 32 GB of memory. Each number is the median of three runs,
with fixed effects and heterogeneity enabled in both tools.

| Cohorts | Variants | GWASLab v5 time | METAL time | GWASLab v5 peak RSS | METAL peak RSS |
|---:|---:|---:|---:|---:|---:|
| 3 | 500,000 | 4.26 s | 3.77 s | 814 MiB | 167 MiB |
| 8 | 500,000 | 6.68 s | 8.02 s | 1,412 MiB | 167 MiB |

In a separate comparison with the previous GWASLab implementation, the
Polars update reduced merge time from 23.58 s to 5.31 s and fixed-effect meta
time on an already merged table from 14.25 s to 5.01 s at 10 million variants.
Peak RSS exceeded the project's target of 1.5 times input size in the
in-memory benchmarks. [Benchmark and plot reproduction](https://github.com/Cloufield/gwaslab-agent/tree/main/benchmarks/multi)

## MR-MEGA (Meta-Regression for Genome-wide Association Studies)

See [MR-MEGA](calculations/mr-mega.md) for the weighted regression and heterogeneity tests.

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
import gwaslab_agent as gl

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
gwaslab-agent analysis run-meta-regression --in cohorts.gsf --num-pcs 2 --out mrmega.tsv.gz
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

# Phenotype processing

Prepare one row per individual before GWAS or PRS evaluation. Start with the sample
identifier, declare outcome and covariate columns, inspect missing values, then select
the analysis population for each trait. Use the same individuals for transformations,
covariate plots and GWAS export.

For separate enrollment, measurement and medication tables, use `gl.PhenotypeStudy` to retain every visit, then derive a `Phenotype` for GWAS. The [504-person worked example](worked-example.md) includes downloadable inputs, three follow-up rules and all resulting sample counts.

For treated measurements or covariate-adjusted traits, see [Medication adjustment and regression residuals](adjustment.md).

[Command line and YAML](../guides/analysis/phenotype-processing.md) · [Architecture and implementation stages](architecture.md)

For several one-row-per-person tables, see [assemble tables with one row per individual](worked-example.md#assemble-tables-with-one-row-per-individual).

## Inspect a cohort

`Phenotype.check_ids` reads the sample key before enforcing uniqueness. Its `ROW`
column counts data rows from one. Range checks return flagged sample IDs, fields and values and leave the measurements intact. The constructor accepts a DataFrame, a delimited
file with a header, or Parquet. Text IDs retain leading zeros. When constructing a
DataFrame yourself, read the ID columns as strings.

```python
import pandas as pd
import gwaslab_agent as gl

cohort = pd.DataFrame({
    "IID": ["001", "002", "003", "004", "005", "006"],
    "BMI": [22.0, 25.0, -9, 28.0, 21.0, 32.0],
    "height": [168, 175, 170, 163, 171, 173],
    "diabetes": [1, 2, 1, 2, 1, 2],
    "age": [41, 55, 32, 48, 44, 58],
    "site": ["North", "South", "South", "North", "South", "North"],
})
issues = gl.Phenotype.check_ids(cohort)
ph = gl.Phenotype(
    cohort,
    traits={"BMI": "quantitative", "height": "quantitative", "diabetes": "binary"},
    covariates={"age": "quantitative", "site": "categorical"},
    missing={"BMI": [-9]},
    binary_labels={"diabetes": (1, 2)},  # control, case
)
summary = ph.qc()
flagged = ph.outliers({"BMI": (10, 80)})  # example study-defined bounds
```

The BMI row reports five observed measurements and one missing value. The diabetes
row reports three cases and three controls. Binary fields are stored as control 0
and case 1. Blank fields, `.`, `NA` and `NaN` are recognized in declared data
columns. Additional missing codes apply only to their declared field.

## Check and normalize one trait

Using the [longitudinal example data](worked-example.md#run-the-example), take one
baseline systolic blood pressure (SBP) per person. Inspect the SBP row of the QC
table for missingness, minimum and maximum. A study-defined range check returns
flagged measurements for review. Here the transformation uses all observed values.

```python
import gwaslab_agent as gl

study = gl.PhenotypeStudy.from_config("study.yaml")
baseline = study.to_phenotype(rule="baseline", baseline="V0", fields=["SBP"])
print(baseline.qc().set_index("FIELD").loc["SBP", ["N", "N_MISSING", "MIN", "MAX"]])
flagged = baseline.outliers({"SBP": (70, 220)})  # illustrative bounds in mmHg
normalized = baseline.transform("SBP", method="zscore", out="SBP_z")
```

![Baseline systolic blood pressure in mmHg and in standard deviations for the same people](example/sbp_normalization.png)

Both panels use the same observations. Z-scoring expresses each measurement in
standard deviations from the mean and preserves the shape of the distribution.
For [rank-based inverse normal scores](#select-one-gwas-population), use
`method="int"` with a new output name.

## Center MRI traits within scan batches

For a matrix of regional brain volumes, keep one row per person and one column per
region. Inspect missingness by scan batch, then center each region on the median
of its observed volumes within that batch. For example, in batch A below the
left hippocampal median is 3,700 mm³ and the right median is 4,000 mm³.
Participant 003 therefore has a centered left volume of +200 mm³ even though
their right volume is missing.

```python
import pandas as pd
import gwaslab_agent as gl

mri = pd.DataFrame({
    "IID": ["001", "002", "003", "004", "005", "006"],
    "scan_batch": ["A", "A", "A", "B", "B", "B"],
    "left_hippocampus": [3500, 3700, 3900, 4100, 4200, 4600],
    "right_hippocampus": [3900, 4100, None, 4300, 4500, 4700],
})
regions = ["left_hippocampus", "right_hippocampus"]
mri_ph = gl.Phenotype(mri, traits=dict.fromkeys(regions, "quantitative"),
                      covariates={"scan_batch": "categorical"})
missingness = mri_ph.plot_missingness(regions, group="scan_batch")
centered = mri_ph.median_center(regions, group="scan_batch")
print(centered.data[["IID", "left_hippocampus_centered", "right_hippocampus_centered"]])
print(centered.history[-1]["strata"])
```

The same operation on 120 simulated participants in three scan batches is shown
below. Each box summarizes one region in one batch. After centering, the median
of every observed group is zero and the vertical axis still measures mm³.

![Simulated hippocampal volumes and within-batch deviations for both regions](example/mri_batch_centering.png)

The returned object keeps the original columns. A missing batch gives missing
centered values for that person. A region missing throughout a batch has an
observed count of zero and a missing median in the history. To summarize several
centered regions, pass their new column names to [phenotype PCA](#compute-phenotype-pcs-or-evaluate-a-score).
[Figure generation script](example/preprocessing_figures.py)

## Select one GWAS population

Join external covariates by sample key. The example uses a DataFrame; the same call
accepts a PLINK `.eigenvec` file, including headerless FID/IID files. Samples
without coordinates stay in the cohort with missing PC values.

```python
pcs = pd.DataFrame({
    "IID": ["006", "005", "004", "003", "001"],
    "PC1": [-0.01, 0.03, -0.02, 0.04, 0.02],
    "PC2": [0.03, -0.01, 0.02, 0.01, -0.03],
})
ph = ph.add_covariates(pcs, fields={"PC1": "quantitative", "PC2": "quantitative"})
adjust = ["age", "PC1", "PC2"]
bmi = ph.select_samples(trait="BMI", covariates=adjust, samples=cohort[["IID"]])
bmi_z = bmi.transform("BMI", method="zscore", out="BMI_Z")
paths = bmi_z.export_gwas("bmi_inputs", trait="BMI_Z", covariates=adjust)
```

The inputs now contain four individuals. Sample 002 lacks PC coordinates and 003
lacks BMI. In a study, pass the genotype sample table to `samples`. Z-scores use
the observed mean and population SD (`ddof=0`) on the selected population.
Use `method="int"` for a rank-based inverse normal transform with average ranks
and Blom's offset of 3/8. Both methods return a new object and append a record to
`.history`.

| Output | Use |
| --- | --- |
| `phenotype.tsv` | PLINK 2 `--pheno`. Binary traits use control 1 and case 2. |
| `covariates.tsv` | PLINK 2 `--covar` when covariates are selected. Each categorical covariate is written as 0/1 indicators `<field>_<level>` against its first sorted level. |
| `keep.tsv` | PLINK 2 `--keep`. Keys and order match both data files. |
| `report.tsv` | Final N, selection counts and case/control counts for binary traits. |

## Visualize covariates and genetic ancestry PCs

```python
from gwaslab_agent.viz.layout.save import save_figure

fig = ph.plot_ancestry_pcs(x="PC1", y="PC2", group="site", analysis=bmi_z)
save_figure(fig, "bmi_ancestry_pcs.png")
fig = bmi_z.plot_covariates(["age", "site"], group="diabetes", proportions=True)
fig = ph.plot_missingness(["BMI", "age", "PC1", "PC2"], group="site")
fig = ph.plot_correlation(["BMI", "age", "PC1", "PC2"])
```

The left panel has five people with measured genetic PCs. The right panel uses the
four BMI analysis IDs. A point keeps its coordinates and group color across panels.
Choose other imported components with `x` and `y`. For categorical fields,
`proportions=True` divides category counts by the size of each group, including its
missing category. The missingness heatmap labels each cell with missing/total counts.
The correlation heatmap labels each Pearson correlation with its pairwise complete N.

![Genetic PCs grouped by site for the cohort and the BMI analysis sample](ancestry-pcs.png)

## Compute phenotype PCs or evaluate a score

```python
pca = ph.pca(["BMI", "height"])
print(pca.scores, pca.loadings, pca.variance, pca.scaling)
fig = ph.plot_pcs(pca, x="PC1", y="PC2", group="site")
```

Phenotype PCA centers and scales the selected traits using sample SD (`ddof=1`)
on their joint complete sample. Scores retain the sample keys. The loadings use
the input trait order and `variance.FRACTION` uses total variance across components.
The scatter plot labels each axis with its explained variance and colors the
samples by site using the same GWASLab palette as the ancestry plot.

Pass the object to `gl.evaluate_prs` via `phenotypes=ph`. Supply the trait types
being evaluated and the names of adjustment covariates. For example, given a keyed
score DataFrame named `scores` with a column named `PGS`, the call is shown below.

```python
result = gl.evaluate_prs(
    scores, scores=["PGS"], traits={"diabetes": "binary"},
    phenotypes=ph, covars=["age", "PC1", "PC2"],
)
```

PRS model fitting uses the optional `prs` extra. The evaluator uses the object's
encoded case value of 1 and selects complete samples for that comparison.

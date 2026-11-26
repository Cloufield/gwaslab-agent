# Medication adjustment and regression residuals

Start from the measurement and medication status at the same visit. Derive a
treatment-adjusted column, select the genotyped analysis sample, then fit any
covariate model and transform its residuals on that sample. Each operation returns
a new `Phenotype` with the original columns and sample keys.
See [quantitative phenotype calculations](../calculations/phenotype-processing.md)
for the formulas and fitting-sample conventions.

## Choose the medication rule

| Rule | Treated observation | Example in a study protocol |
| --- | --- | --- |
| `method="add", value=c` | Observed value + c, in the original units | A blood-pressure GWAS added 15 mmHg to systolic BP and 10 mmHg to diastolic BP. [Evangelou et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6284793/) |
| `method="divide", value=f` | Observed value / f | A lipid study used 0.70 for treated LDL-C. Another used 0.63. Choose the divisor from the protocol and drug definition for your cohort. [TOPMed/UKB study](https://link.springer.com/article/10.1186/s13059-025-03698-0) · [UK Biobank LDL-C study](https://diabetesjournals.org/diabetes/article-abstract/69/10/2194/16090) |
| `method="exclude"` | Missing in the derived column | Use an untreated-only sensitivity analysis to assess dependence on the correction. Compare its sample size and composition with the primary analysis. |

The offset or divisor is explicit. These corrections estimate an untreated trait
for population analysis. Their interpretation depends on the drug definition,
trait and measurement units. [Tobin et al.](https://pubmed.ncbi.nlm.nih.gov/16152135/)

In each rule, untreated samples keep the observed measurement. Missing status or
a missing measurement gives a missing derived value. Use `labels=(untreated, treated)`
for the two known codes and declare unknown codes through `missing` at load time.
An unexpected third code raises an error.

```python
import numpy as np
import pandas as pd
import gwaslab_agent as gl

rng = np.random.default_rng(42)
cohort = pd.DataFrame({
    "IID": [f"{i:03d}" for i in range(24)],
    "SBP": rng.normal(126, 12, 24),  # mmHg, synthetic measurements
    "bp_drug": ["no", "yes"] * 11 + ["unknown", "yes"],
    "age": rng.integers(35, 75, 24),
    "site": ["North", "North", "South", "South"] * 6,
    "sex": ["F", "M"] * 12,
})
ph = gl.Phenotype(
    cohort, traits={"SBP": "quantitative"},
    covariates={"bp_drug": "categorical", "age": "quantitative",
                "site": "categorical", "sex": "categorical"},
    missing={"bp_drug": "unknown"},
)
bp = ph.adjust_medication("SBP", medication="bp_drug", labels=("no", "yes"),
                          method="add", value=15, out="SBP_adj")
print(bp.history[-1])  # 12 treated, 11 untreated and 1 unknown
```

## Fit the residual phenotype

For a pooled model, `residualize` returns the observed outcome minus its fitted
value from ordinary least squares with an intercept. Quantitative covariates enter
as numeric columns. Categorical covariates use one indicator per observed level
after the first sorted reference level. For age squared, interactions or other
prespecified numeric terms, supply the corresponding columns as quantitative
covariates. [R linear model documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html)

```python
covars = ["age", "sex", "site"]
# Substitute the genotype sample table for the example's list of IDs.
analysis = bp.select_samples(trait="SBP_adj", covariates=covars, samples=cohort[["IID"]])
fit = analysis.residualize("SBP_adj", covariates=covars, out="SBP_resid")
print(fit.history[-1])  # complete N, residual degrees of freedom, references and coefficients
rint = fit.transform("SBP_resid", method="int", out="SBP_resid_int")
files = rint.export_gwas("sbp_inputs", trait="SBP_resid_int", covariates=covars)
```

The exported example has 23 people. When fitting on a table with incomplete
records, their residuals remain missing and rows retain their original positions.
A rank-deficient design or a fit with zero residual degrees of freedom raises an
error. The exported example includes the original adjustment covariates in the
association model. `covariates.tsv` keeps quantitative covariates as stored and
writes each categorical covariate as 0/1 indicator columns named
`<field>_<level>`, one per level after the same sorted reference level that
`residualize` uses. Here the columns are `age`, `sex_M` and `site_South`,
so PLINK 2, REGENIE and SAIGE fit the same covariate coding as the residual
model. A missing category is missing in every indicator. Levels sort as text, so
numeric codes 1, 2 and 10 use 1 as the reference and give `<field>_10` and
`<field>_2`.

In two-stage GWAS, rank transformation can reintroduce
correlation with covariates, so the downstream adjustment is part of the method.
[Sofer et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6416071/) · [McCaw et al.](https://pubmed.ncbi.nlm.nih.gov/31883270/)

## Fit and rank within a stratum

Some anthropometric GWAS fit separate covariate models and rank the residuals
within each sex. Specify the grouping field on **both** operations to reproduce
that order. Each group gets its own intercept, slopes, sample size and rank
denominator. [Sex-stratified anthropometric GWAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC3674993/)

```python
by_sex = analysis.residualize("SBP_adj", covariates=["age", "site"],
                              group="sex", out="SBP_resid_sex")
by_sex = by_sex.transform("SBP_resid_sex", method="int", group="sex",
                          out="SBP_int_sex")
print(by_sex.history[-2]["strata"])
```

Individuals missing the grouping field receive a missing derived value. If an
observed group cannot support its regression, the error identifies that group.

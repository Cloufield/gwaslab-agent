---
title: Prepare phenotypes from the command line
summary: Run individual-level phenotype QC and transformations from a table or YAML workflow.
ops: [phenotype.assemble, phenotype.qc, phenotype.prepare_gwas, phenotype.pca, phenotype.plot_pcs, phenotype.plot_ancestry_pcs, phenotype.plot_covariates]
stage: analysis
skill: false
---

# Prepare phenotypes from the command line

## When to use

Use the `phenotype` commands to prepare individual-level measurements before GWAS.
The commands call the same methods as the Python `Phenotype` object. To run them with supplied data and check the results, follow the [worked blood pressure example](../../phenotype/worked-example.md).

## Quick start

```bash
gwaslab-agent phenotype qc --data cohort.tsv \
  --traits '{"SBP":"quantitative"}' --out qc.tsv
gwaslab-agent phenotype prepare-gwas --data cohort.tsv --trait SBP \
  --covariates '{"age":"quantitative","site":"categorical"}' \
  --adjust age site --residualize --transform int --out sbp_inputs
```

The second command creates PLINK 2 phenotype, covariate and keep files on the
same sample. In the covariate file each categorical covariate becomes 0/1
indicator columns named `<field>_<level>`, one per level after the first sorted
level, which is the reference used by `--residualize`. A site with levels A and
B is written as `site_B`. The outcome is named `SBP_resid_int`. The report includes sample
counts and a JSON `HISTORY` column with the fit coefficients and transformation parameters.

## Before you start

Supply IID and optional FID. Declare the columns that can be used with
`--covariates`, then select the final adjustment columns with `--adjust`. Use
`--samples` for a keyed genotype sample list. For binary outcomes supply
`--kind binary` and optionally `--binary-labels '{"case":["control","case"]}'`
when the trait column is named `case`.

## Recipes

**Repeated visits and separate source tables.** Assemble the participant roster,
visit measurements and medication records, then export the configured baseline,
latest complete and mean phenotypes. The worked example supplies the YAML and
all five source tables.

```bash
gwaslab-agent phenotype assemble --config study.yaml --out assembled
```

**Medication-adjusted blood pressure.** The downloadable pipeline runs QC,
applies the specified medication offset, fits the residual phenotype and ranks
it on the selected sample. Adapt the study-specific correction and missing codes
to your protocol. Run the file after saving it locally. [Download the YAML workflow](../../phenotype/prepare-gwas.yaml)

```bash
gwaslab-agent run prepare-gwas.yaml --set cohort=cohort.tsv \
  --out-dir results
```

**Two sources of PCs.** Compute [components of selected phenotype columns](../../concepts/intermediate-files.md#phenotype-pca) and
plot their scores by site. The last command plots genetic coordinates from a
PLINK eigenvector table for the cohort and the GWAS keep file.

```bash
gwaslab-agent phenotype pca --data cohort.tsv --fields BMI height \
  --out trait_pcs
gwaslab-agent phenotype plot-pcs --data cohort.tsv --pca trait_pcs \
  --group site --out phenotype_pcs.png
gwaslab-agent phenotype plot-ancestry-pcs --data cohort.tsv \
  --pcs geno.eigenvec \
  --group site --samples sbp_inputs/keep.tsv --out ancestry.png
```

**Covariates on the exported sample.** Read the GWAS covariate file to view the
age distribution by site on the exact sample used for association testing. The
file holds the site indicator `site_B`, so group by it.

```bash
gwaslab-agent phenotype plot-covariates \
  --data sbp_inputs/covariates.tsv \
  --covariates '{"age":"quantitative","site_B":"categorical"}' \
  --fields age --group site_B --out age_by_site.png
```

## Key options

| Option | Effect |
| --- | --- |
| `--medication` | JSON object with field and method, plus the correction value and status labels when applicable. Treatment correction precedes sample selection. |
| `--pcs`, `--pc-fields` | Import external PC covariates for preparation. Include the chosen columns in `--adjust` to fit and export them. |
| `--group` | Select complete cases on this grouping column and fit or transform separately per stratum. If selected in `--adjust`, it remains in the exported covariates and is omitted from within-stratum predictors. |
| `--transform` | Apply `int` or `zscore` after selection and optional regression. |
| `--missing` | Per-field missing codes as JSON. Unknown medication status yields a missing adjusted trait. |

## Troubleshooting

A duplicate sample key or ambiguous IID-only match raises an input error. A
rank-deficient residual model needs a revised adjustment set. When a stratum
has too few complete observations, the fit error identifies it.

## See also

[Quantitative phenotype formulas](../../calculations/phenotype-processing.md) · [Medication adjustment and residuals](../../phenotype/adjustment.md) · [Python processing tutorial](../../phenotype/index.md)

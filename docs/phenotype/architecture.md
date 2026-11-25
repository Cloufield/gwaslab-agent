# Phenotype architecture and implementation

A phenotype table has one row per individual. A quantitative or binary outcome,
a covariate and a genetic principal component can belong to the same individual.
GWAS preparation and PRS evaluation consume these records using explicit sample keys.

```mermaid
flowchart TD
    entry["L5 · Python and CLI"] --> api["L4 · API adapters"]
    entry --> ph["L4 · Phenotype"]
    api --> study["L4 · PhenotypeStudy"]
    study --> visits["L2 · Sample and visit matching, visit summaries"]
    study --> io
    study --> ph
    api --> prs["L3 · PRS evaluation"]
    ph --> qc["L2 · Phenotype QC"]
    ph --> ops["L2 · Sample matching and transformations"]
    ph --> pca["L3 · Phenotype PCA"]
    ph --> viz["L3 · Covariate, genetic PC and phenotype PC plots"]
    ph --> io["L1 · Sample table I/O"]
    prs --> ops
    prs --> io
    ops --> schema["L0 · Sample keys and field definitions"]
    io --> schema
    qc --> schema
    ops --> math["L0 · Numerical transformations"]
    pca --> math
```

## Data contracts

* **Identity.** Keep IID and optional FID as strings, including leading zeros. Match by
  both keys when both tables have FID. Matching by IID alone requires unique IIDs on
  both sides. Preserve input order. Report duplicate or incomplete keys before analysis.
* **Fields.** Declare quantitative and binary traits separately from covariates.
  Interpret missing codes per field and record binary encoding. Reserve sample keys
  for identity. Keep raw measurements alongside derived columns.
* **Analysis population.** Intersect with the genotyped sample list and select
  complete records for each outcome and its covariates. Use those exact keys for
  transformations, GWAS export and the analysis-sample panel of QC figures.
  PRS evaluation defines its own complete sample per trait across the requested scores.
* **Medication and residual phenotypes.** Field-specific treatment rules produce a
  derived value and counts by treatment status. Table operations build the complete
  design per analysis sample or stratum. The numerical layer fits OLS. History
  retains coefficients, reference levels, residual degrees of freedom and fitted N.
  See [medication adjustment and residuals](adjustment.md).
* **Two sources of PCs.** Genetic PC scores come from a keyed external file.
  Phenotype PCA uses selected quantitative traits on their joint complete sample.
  Return keyed scores, trait loadings, variance explained and centering/scaling values.
  The phenotype PC plot aligns scores with cohort annotations by sample key and
  labels its axes with explained variance. Both PC plots use the GWASLab theme.
* **Boundaries.** The public API unwraps domain objects. Analysis and visualization
  consume tables and arrays. Site, ancestry or case labels used in plots come
  from supplied sample annotations. Each plot reports the population it displays.

## Delivery and acceptance

| Stage | Deliverable | Acceptance |
| --- | --- | --- |
| 1. Foundation | Sample I/O, key validation, one-to-one matching, independent phenotype facade | Reordering input rows or using leading-zero IDs preserves sample identity. Existing score-file tests pass. |
| 2. GWAS preparation | Field QC, missing-code handling, quantitative transforms, per-trait complete samples and export | Phenotype, covariate and keep files have identical keys and order. Report stage counts and binary case/control totals. |
| 3. Visualization | Continuous and categorical distributions, missingness and correlation heatmaps, and genetic PC scatter plots | Cohort and analysis panels use the same axes and group colors. Counts distinguish excluded samples from missing coordinates. |
| 4. Multivariate analysis and PRS | Phenotype PCA and a phenotype input adapter for PRS evaluation | PCA reconstructs a known standardized matrix. Equivalent keyed tables and objects produce the same PRS metrics. |
| 5. File interfaces | Registered CLI operations for QC, GWAS preparation, phenotype PCA, covariate plots and genetic PC plotting. YAML steps accept keyed sample files. [CLI and YAML guide](../guides/analysis/phenotype-processing.md) | Exported results and counts agree with the Python workflow on the same inputs. |

The study retains a participant table and a dated measurement table keyed by sample and visit. Baseline and latest-complete selection return the visit ID and date. Within-person means record counts and date ranges per field. Enrollment, event and censoring dates remain available alongside the original visit history. [Multi-table worked example](worked-example.md)

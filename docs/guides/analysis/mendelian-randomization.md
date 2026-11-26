---
title: Mendelian randomization
summary: Run two-sample MR, export STROBE-MR evidence, and assess the interpretation of the estimates.
ops:
  - analysis.run_two_sample_mr
stage: analysis
skill: true
---

# Mendelian randomization

## When to use

Use this workflow when you have GWAS summary statistics for an exposure and an outcome and a
defined causal question. Study 1 is the exposure, and study 2 is the outcome. Specify the
population, exposure contrast, and outcome before interpreting the estimates.

## Quick start

Pass an aligned `SumstatsMulti` and an [instrument table](../../concepts/intermediate-files.md#two-sample-mr) with a `SNPID` column. Use an explicit
method list to match the analysis plan.
Without a method list, the default methods run; when only one instrument remains, the
Wald ratio runs instead, as with the TwoSampleMR default list.

```python
results = multi.run_two_sample_mr(
    instruments="instruments.tsv",
    methods=["mr_ivw", "mr_weighted_median", "mr_egger_regression"],
    strobe_mr=True,
    out="mr-results",
)
```

```bash
gwaslab-agent analysis run-two-sample-mr --in exposure_outcome.gsf \
  --instruments instruments.tsv \
  --methods mr_ivw mr_weighted_median mr_egger_regression \
  --strobe-mr --out mr-results
```

To select instruments with the built-in clumping backend and pass the result directly
to MR, use the same aligned pair for both calls.

```python
instruments = multi.clump_multi(
    bfile="reference/EUR", backend="native", require_outcome=True
)
results = multi.run_two_sample_mr(
    instruments=instruments, methods=["mr_ivw"], out="mr-results"
)
```

`require_outcome=True` limits the LD candidates to rows with finite `BETA_2` and
finite positive `SE_2`. This lets a variant with an available outcome become the lead
when a stronger exposure association in the same LD window has no usable outcome
effect. Clumping ranks candidates by exposure significance. Leave the option off
to select instruments using exposure significance across the wide table, including
exposure-only rows. MR applies its own validity and strength checks after clumping.
For CLI use, run `gwaslab-agent loci clump-multi` with `--require-outcome --out instruments.tsv`
and pass that file to `--instruments`.

## Before you start

- Verify the study order, genome build, allele harmonization, and effect units for both
  GWAS. Review the GWAS phenotype definitions and the cohort composition.
- Supply exposure instruments chosen for the stated causal question. Record the
  association threshold, LD reference and its ancestry, clumping parameters, and any
  proxy rules in the analysis record.
- Supply per-SNP sample sizes or verified overrides. For a binary exposure, supply
  case and control counts and population prevalence for liability R² and F. For a
  binary outcome, provide the corresponding inputs to estimate its liability R²
  for Steiger. Confirm that binary GWAS effects used for these calculations are log odds.

## Recipes

### Complete the STROBE-MR checklist

`strobe_mr=True` or `--strobe-mr` adds two TSVs to the result paths. A run without usable
instruments returns an empty result.

| Result key | Contents |
|---|---|
| `strobe_mr` | Fixed item order from the 2021 STROBE-MR checklist, with short topic labels and run evidence |
| `strobe_mr_instruments` | SNP IDs, aligned effect and non-effect alleles, both GWAS associations, available EAF, N and P, and the exposure F used to filter each SNP |

The checklist uses `recorded` for available technical evidence, `partial` for an item with
some supporting facts, and `needs_input` when the run supplies no evidence for that item.
`source` names the input metadata, calculation stage, or result key supporting the entry.
For example, `heterogeneity` is the Cochran Q across MR instruments. Item 10c calls for
heterogeneity across cohorts in the original GWAS meta-analysis.

Use the GWAS publications, cohort documentation and analysis records to verify phenotype
definitions, scale and adjustments, LD selection, overlap, ethics, preregistration and
disclosures. Fill `manuscript_page` and `manuscript_excerpt` from the actual manuscript.
Transfer the completed entries to the journal's checklist if required. [Official
STROBE-MR checklist and fillable forms](https://www.strobe-mr.org/) ·
[Explanation and elaboration](https://www.bmj.com/content/375/bmj.n2233).

The exposure and outcome results use the scales of the stored GWAS associations. Document
the exposure contrast and any justified conversion in the manuscript. `N_1` and `N_2`
are the effective per-SNP sample sizes passed by GWASLab, which may reflect overrides.
The R instrument TSV uses the SNPs in the TwoSampleMR single-SNP output after harmonization.
The shared Steiger calculation uses the prepared GWASLab instruments. Its row in the
checklist gives the number of SNPs supplied to that calculation.

### Assess whether the MR answers the research question

1. **Start with phenotype identity.** Check case definitions, diagnostic criteria, units,
   transformations, age at measurement, exposure window, recruitment and ancestry. Distinguish
   genetic liability to a diagnosis, a proxy for a behavior, and a modifiable intervention.
   A lifelong genetic influence and a short-term intervention often represent different
   contrasts. State the contrast the data can support. [Interpreting MR with a binary exposure](https://doi.org/10.1007/s10654-018-0424-6).
2. **Relevance.** Check the original SNP selection and strength, F distribution, LD
   independence or LD modeling, and suitability of the reference panel. Consider winner's
   curse and whether the exposure association transfers to the outcome population.
3. **Independence.** Compare cohorts, ancestry, recruitment and GWAS covariates. Look for
   population structure, relatedness, selection, and participant overlap. Record the
   overlap estimate and its source, or state that overlap is unknown. Assess its possible
   impact together with instrument strength. [Bias from participant overlap](https://doi.org/10.1002/gepi.21998).
4. **Exclusion restriction.** Inspect plausible pathways from instruments to outcome,
   other associated traits, and horizontal pleiotropy. For a cis analysis, consider
   whether exposure and outcome signals colocalize rather than arise from separate
   causal variants in LD. Assess the relevance of tissue, timing and biological mechanism.
5. **Read estimators and diagnostics together.** Report the prespecified estimator and
   its uncertainty, then compare direction, magnitude and uncertainty across appropriate
   sensitivity estimators. Use Q, the Egger intercept, single-SNP and leave-one-out
   results to investigate specific concerns. Discuss sparse instruments and low power
   when interpreting inconclusive diagnostics. Steiger compares explained variance.
   Check measurement error, scales and prevalence before interpreting the comparison.
   [MR practice guidelines](https://doi.org/10.12688/wellcomeopenres.15555.3) ·
   [Steiger directionality](https://doi.org/10.1371/journal.pgen.1007081).
6. **Triangulate across designs.** Compare findings with independent MR, within-family
   analyses, prospective cohorts, trials or other designs as appropriate. Describe which
   biases each design is vulnerable to, which biases are shared, and whether the studies
   ask sufficiently similar questions. Explain discrepancies in terms of contrasts,
   uncertainty and likely biases. [Triangulation in epidemiology](https://doi.org/10.1093/ije/dyw314).

Report **interpretability** as interpretable (`可解读`), key evidence missing
(`关键材料不足`), or material conflict (`存在关键冲突`). Report **evidence for the
specified claim** as supportive (`支持`), suggestive but uncertain (`提示但不确定`),
inconsistent (`结果不一致`), or no clear effect observed (`未观察到明确效应`).
State the exact claim, evidence with sources, and remaining unknowns. When a phenotype
mismatch puts the claim outside the scope of the data, explain that mismatch and
withhold the evidence label for that claim.

| Example | Assessment |
|---|---|
| IVW is significant, but the exposure GWAS measures liability to start smoking and the question concerns smoking cessation after diagnosis. | Material conflict for the cessation question. Report the actual exposure and withhold a causal statement about cessation. |
| Exposure and outcome are suitable, estimates agree, and participant overlap is undocumented. | Key evidence missing. Record the unknown overlap, consider its impact alongside F, and qualify the evidence. Seek cohort documentation or an independent outcome GWAS. |
| Estimators, within-family MR, and a trial with a comparable contrast agree, with distinct sources of bias. | Interpretable and supportive if the underlying checks also hold. State the contrast, possible remaining biases, and uncertainty about other populations or exposure periods. |

### Compare with TwoSampleMR 0.7.14

The Python and R implementations used the same six simulated instruments.
One outcome allele pair was reversed in the input to GWASLab to exercise
harmonization. The top row compares six method estimates, with SE and
−log₁₀(P) shown for the three methods with deterministic uncertainty.
Simple mode, weighted mode and weighted median estimate uncertainty by
bootstrap, so their SE and P depend on the random draws. The bottom row
compares the six single-SNP Wald estimates.

![TwoSampleMR and GWASLab effect estimates, standard errors and negative log P for method-level and single-SNP fits.](../../images/guides/mendelian-randomization/twosamplemr-agreement.png)

From a source checkout with `gwaslab-agent[dev,viz]` installed, run
`python scripts/plot_port_agreement.py two-sample-mr`.
[R reference generator](https://github.com/Cloufield/gwaslab-agent/blob/main/test/_support/two_sample_mr_reference.R)

## Key options

<!-- gl:options analysis.run_two_sample_mr instruments f_check methods backend strobe_mr -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `instruments` | `--instruments` | `null` | Instrument table with a SNPID column, such as the result of clump_multi. Uses all variants of the wide table when omitted. |
| `f_check` | `--f-check` | `10` | Keep instruments with F strictly above this threshold. The quantitative exposure F assumes effects on a unit-variance phenotype, as in the R workflow. |
| `methods` | `--methods` | `null` | TwoSampleMR method names; IVW, simple mode, weighted median, Egger, IVW-MRE and weighted mode when omitted. Python also supports `mr_wald_ratio` for one SNP. |
| `backend` | `--backend` | `"python"` | Native Python by default. Choose `R` to use Rscript and the TwoSampleMR package. |
| `strobe_mr` | `--strobe-mr` | `false` | Export a partially filled STROBE-MR checklist and retained instrument evidence as TSV. |
<!-- /gl -->
<!-- /gl -->

## Troubleshooting

- A blank evidence cell means the run supplied no evidence for that item. Use its
  topic and the official checklist to locate the required material.
- When a Steiger P value is unavailable, inspect the study sample sizes and availability
  of both sets of R² values. The direction, if returned, is the larger R² comparison.
- If the R and Python retained counts differ, inspect the R single-SNP output and
  harmonization log. Check the study labels and final SNP IDs before comparing results.

## See also

- [Two-sample MR formulas and diagnostics](../../calculations/two-sample-mr.md)
- [Two-sample MR tutorial with figures](../../tutorial/09-several-studies.md#two-sample-mendelian-randomization)
- [Per-SNP R² and F](../../PerSNPh2.md)
- [STROBE-MR Statement](https://doi.org/10.1001/jama.2021.18236)

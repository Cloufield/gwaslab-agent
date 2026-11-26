# LDSC

Read for LDSC input preparation, SNP heritability, genetic correlation, or annotation-
stratified estimation.

## Decide where to stop

- For an input table for LDSC's `munge_sumstats.py`, use the [save guide](../tasks/save.md)
  if the needed preparation is already done. For standard preparation and export,
  inspect the [`ldsc-munge` pipeline](../pipelines.md#ldsc-munge). It runs basic check,
  filters to HapMap3 and exports an LDSC-format table, which may contain `Beta` and `P`.
  Check that the filters match the requested protocol and stop when the requested file
  is produced. If the user needs the munged `.sumstats.gz` file, check the downstream
  munging tool's input requirements and run that step as requested.
- For estimation, use `analysis.estimate_h2_by_ldsc` for SNP heritability,
  `analysis.estimate_rg_by_ldsc` for genetic correlation,
  `analysis.estimate_partitioned_h2_by_ldsc` for stratified heritability, or
  `analysis.estimate_h2_cts_by_ldsc` for a cell-type-specific analysis.
  Check each installed op for its own reference inputs and munging options.

```bash
gwaslab-agent describe ldsc-munge
gwaslab-agent describe analysis.estimate_h2_by_ldsc
gwaslab-agent describe analysis.estimate_rg_by_ldsc
```

## Check study and reference inputs

- Confirm build and ancestry for the sumstats, LD score files and regression
  weights. For stratified analyses, check the baseline and annotation-specific
  resources and any required frequency files.
- Check usable SNP identifiers, alleles, signed `Z` or `BETA`/`SE`, and sample
  sizes. Verify whether the study reports per-SNP `N`, total `N`, or effective
  sample size and use the quantity appropriate to the requested method. Keep signed
  effects in a consistent allele orientation across traits for `rg`. The CLI takes
  comparison studies as GSF paths in `--other-traits`.
- For case-control h², distinguish the observed and liability scales and verify the
  source of sample and population prevalence before requesting a liability-scale
  estimate.
- Check the log for allele match counts, SNP overlap and filtering, and report the
  retained SNP count, reference and weights, estimate scale, uncertainty and warnings.
  If performing export only, verify the header and retained rows in the exported file.

# Example prompts

## Quality control, Manhattan and QQ plots

Use `test/raw/dirty_sumstats.tsv` from the GWASLab checkout as the input, or give
the agent the path, format, and genome build of your own file.

```text
Use the gwaslab skill. Load test/raw/dirty_sumstats.tsv (GWASLab format, GRCh37),
run basic QC and remove duplicate variants, then make a combined Manhattan and QQ plot.
Write the checked GSF and mqq.png to new paths. Report row counts and warnings.
```

## Lead variants and regional plot

```text
Find the lead variants at P < 5e-8 and draw a regional plot of the strongest one
using eas.vcf.gz as the LD reference.
```

# 9. Several studies

Compare BioBank Japan BMI and height in GRCh37. Download the two GWAS-SSF
files from the repository root, then run the comparison. The
[two-sample MR example](#two-sample-mendelian-randomization) uses synthetic data
and can be run on its own.

```bash
bash examples/0_sample_data/download_sample_data.sh
python examples/tutorial/render_all.py ch09_multi
```

The download is about 480 MB. The [BMI](https://www.ebi.ac.uk/gwas/studies/GCST90018727)
and [height](https://www.ebi.ac.uk/gwas/studies/GCST90018739) files omit per-SNP
sample sizes, so the example uses the reported study totals for LDSC.
[Study citations](../PaperReference.md#sample-studies) · [Data terms](../LICENSE.md#data-and-reference-terms)

## Align the studies and find leads

Keep allele-matched HapMap3 variants, attach their rsIDs, and QC each study.
`SumstatsMulti` aligns the effects to the same allele before combining the
studies. `get_lead_multi` picks the strongest variant in each window using
`P_MIN`, the smallest P across the two studies.

```python
--8<-- "examples/tutorial/ch09_multi.py:load"
```

See the [multiple-studies guide](../guides/load-save/multiple-studies.md) for
how to retain the union or intersection of the input variants.

## Compare significance and effects

The Miami plot shows both genome-wide scans on one chromosome axis. At the
MC4R locus, stacked panels put the two tracks on the same GRCh37 coordinate axis.

```python
--8<-- "examples/tutorial/ch09_multi.py:plots"
```

![Miami plot of BBJ BMI and height](../images/tutorial/bmi_height_miami.png)

![Stacked association plots at the MC4R locus](../images/tutorial/bmi_height_stacked.png)

Use the effect scatter to compare allele-aligned betas across significant
variants. The forest plot shows the estimates and 95% confidence intervals
for the five strongest joint leads with an effect in both studies.

```python
--8<-- "examples/tutorial/ch09_multi.py:effects"
```

![Allele-aligned effects for BMI and height](../images/tutorial/bmi_height_effects.png)

![Study-specific estimates at the five leads](../images/tutorial/bmi_height_forest.png)

## Estimate genetic correlation

Cross-trait LDSC uses genome-wide HapMap3 summary statistics and East Asian
LD scores. Read `rg` alongside its jackknife standard error in `se`. The
estimate describes genome-wide genetic correlation. The forest plot answers
the variant-level question for the selected leads.

```python
--8<-- "examples/tutorial/ch09_multi.py:rg"
```

The example writes `bmi_height_leads.tsv` and `bmi_height_rg.tsv` to the
tutorial working directory. With the supplied files, `rg` is approximately
−0.044 with a standard error of 0.020.

## Two-sample Mendelian randomization

Run the standalone example from the repository root. It uses the Python backend
and needs only the installed GWASLab package with plotting support.

```bash
python examples/tutorial/render_all.py ch09_mr
```

### Estimate the effect

Create two quantitative-trait studies from seven synthetic candidates on
different chromosomes. The exposure goes first in `SumstatsMulti`. GWASLab
aligns the outcome beta and allele frequency for `iv2`, which reports the
opposite effect allele. The example supplies the candidate IDs explicitly and
keeps six instruments with exposure F statistics strictly above 10. For a real
GWAS, you can pass the instrument table from
[`clump_multi`](../reference/analysis.md#analysisclump_multi).

```python
--8<-- "examples/tutorial/ch09_mr.py:run"
```

IVW estimates an effect of **0.3182** (SE 0.0429). MR-Egger estimates **0.2952**
(SE 0.1437, P = 0.109). The script selects these two deterministic estimators so the
figures can be reproduced. Omitting `methods` also runs bootstrap estimators, whose
standard errors and P values can vary between runs.

The example also writes two STROBE-MR TSVs. In `strobe_mr`, item 4c records the
seven candidate rows, the F exclusion, and the six retained SNPs. Item 10d.ii
(participant overlap) remains `needs_input`. The companion `strobe_mr_instruments`
table gives the aligned associations and exposure F for each retained SNP.

### Plot the instruments and sensitivity estimates

The scatter plot uses the SNPs retained in `singlesnp` and orients both effects to the
exposure-increasing allele. Bars show ±1 SE. The MR-Egger line uses the intercept
from the `pleiotropy` table. The funnel plot puts each SNP's Wald ratio against its
precision (`1 / SE`), with vertical lines for the two full-set estimates.

```python
--8<-- "examples/tutorial/ch09_mr.py:scatter_funnel"
```

![MR scatter plot with six SNPs, IVW and MR-Egger lines, beside a funnel plot of the same SNPs](../images/tutorial/mr_scatter_funnel.png)

Use `plot_forest(meta=False, ratio=False)` to display the existing Wald ratio and IVW
estimates on the beta scale with normal-based 95% confidence intervals. In the
leave-one-out plot, each SNP label identifies the instrument omitted for that row.
The IVW estimates range from 0.292 to 0.335 across the six leave-one-out fits.

```python
--8<-- "examples/tutorial/ch09_mr.py:forest"
```

![Forest plot of six individual Wald ratios and the full-set IVW estimate](../images/tutorial/mr_single_snp.png)

![Leave-one-out forest plot with six IVW refits and the all-instrument estimate](../images/tutorial/mr_leave_one_out.png)

The six result tables are written to `examples/tutorial/output/two_sample_mr/`.
The `heterogeneity` table reports Cochran's Q, `pleiotropy` reports the MR-Egger
intercept test, and `directionality` reports the Steiger test.

### Read the Steiger result

Both backends sum the per-SNP R² over the retained instruments. For a quantitative
trait, the calculation uses beta, SE and N, with an approximate P-and-N fallback
when R² is unavailable and `0 < P ≤ 1` and `N > 2`. A binary trait uses
[logit liability-scale R²](../calculations/per-snp-r2.md#binary-trait-on-the-logit-liability-scale).
Unavailable liability R² stays missing, including when EAF or prevalence is absent.

The Fisher z test uses the average N for each trait. An unavailable or invalid N,
or an average N of 3 or less, leaves the P value missing. With valid sample sizes
and just one sum of R² equal to 1, the reported P is the Fisher z limit of 0. Two
sums equal to 1 leave P missing. A sum outside `[0, 1]` leaves both direction and P
missing.
[Python and CLI options](../reference/analysis.md#analysisrun_two_sample_mr) ·
[STROBE-MR export and interpretation guide](../guides/analysis/mendelian-randomization.md)

Next, [compose and save](10-compose-and-save.md).

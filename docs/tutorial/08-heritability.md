---
title: "8. Heritability and power"
summary: Estimate SNP heritability and confounding with LD score regression, and see with trumpet and power plots which effects this study could find.
---

# 8. Heritability and power

Chapter 2 left an open question: λGC = 1.33. Is that confounding, or the polygenic signal
of a large study? And chapter 5 found that the novel loci have smaller effects than the
known ones. This chapter answers both: LD score regression for the first, power for the
second.

## SNP heritability with LDSC

LD score regression (Bulik-Sullivan et al. 2015) regresses each variant's χ² on its LD
score, the sum of its r² with the variants around it. A variant in high LD tags more
causal variants, so under polygenicity its χ² is higher. Confounding such as population
stratification raises all χ² equally, whatever the LD. The slope estimates the
heritability; the intercept estimates the inflation not due to polygenicity.

The LD scores must come from the study's ancestry. The sample data have the 1000 Genomes
East Asian LD scores, one file per chromosome; `@` in the prefix stands for the chromosome:

```python
--8<-- "examples/tutorial/ch08_h2.py:ldsc"
```

```text
h2_liab       0.17695997
h2_liab_se    0.01107688
Lambda_gc     1.32982693
Mean_chi2     1.49125406
Intercept     1.09147712
Intercept_se  0.01056279
Ratio         0.18621142
Ratio_se      0.02150169
```

LDSC runs on the HapMap3 variants only (1,079,390 matched here), the well-imputed common
variants its LD scores were computed for. The extra chromosome 7 variants of the sample
file are not used.

How to read it:

- **Intercept 1.09.** Without confounding it would be 1. 1.09 is a small excess, common
  in large biobank studies, where part of the intercept also reflects polygenicity
  rather than confounding (Loh et al. 2018).
- **Ratio 0.19** = (intercept − 1) / (mean χ² − 1): 19 % of the inflation of the mean χ²
  comes from the intercept, 81 % from polygenicity. So λGC = 1.33 is mostly real signal,
  as chapter 2 assumed.
- **h2_liab 0.18 (SE 0.011).** The SNP heritability on the liability scale: 18 % of the
  variation in liability to T2D is explained by the common variants. For a case-control
  study the liability scale needs two prevalences: in the sample (`samp_prev`, 19 %
  cases) and in the population (`pop_prev`, about 10 % for T2D in Japanese adults). They
  can also be stored in the metadata at load time.

Without the prevalences you get the heritability on the observed scale, which depends on
the share of cases in the sample and cannot be compared across studies:

```python
--8<-- "examples/tutorial/ch08_h2.py:ldsc_obs"
```

```text
       h2_obs       h2_se
0  0.10394433  0.00650644
```

To use the LD scores without writing the path each time, register the folder once,
`gl.add_local_data("1kg_eas_ldscores", "eas_ldscores/")`, and pass `ref_ld_chr="auto"`
and `w_ld_chr="auto"`: GWASLab picks the EAS or EUR set from the study's `ancestry`
([LD score regression](../calculations/ld-score-regression.md)).

## Trumpet plot

Which effects could this study find? A trumpet plot draws the significant variants by
frequency and effect size, with the effect size that reaches a given power at each
frequency. We draw the 75 lead variants of chapter 5, coloured known or novel:

```python
--8<-- "examples/tutorial/ch08_h2.py:trumpet"
```

![Trumpet plot of the T2D lead variants](../images/tutorial/trumpet.png){ width="560" }

How to read it:

- **x axis:** minor allele frequency, log scale. **y axis:** the effect of the minor
  allele, log odds ratio. Points above 0 are minor alleles that raise risk.
- **The curves** are the effect size that this study (36,614 cases, 155,150 controls)
  detects at P < 5 × 10⁻⁸ with 20 %, 40 %, 60 % and 80 % power. They are close together:
  in a study this large, a small increase in effect takes the power from 20 % to 80 %.
- **The shape.** Common variants (MAF 0.2–0.5) are found with log OR down to 0.05.
  At MAF 0.03 the study needs about 0.15. Every point is near or outside the curves,
  and none are inside: the study cannot see small effects of rare alleles. The empty
  middle of the trumpet is not an absence of such effects, it is a lack of power.
- **Known loci** (red) are mostly among the largest effects at their frequency. The two
  largest effects, *TCF7L2* (MAF 4.5 %) and *PAX4* (MAF 9 %), are far outside the
  curves. The first GWAS, with a few thousand cases, could only find effects like these.
- **Variants near the curves** were found with about 50 % power. Their effect sizes are
  probably overestimated (winner's curse): among variants with that true effect, the ones
  that happened to get a larger estimate are the ones that passed the threshold.

`anno_min_effect=0.15` labels only the variants with |log OR| > 0.15. For a quantitative
trait use `trait="quantitative"` with `n_samples`.

## Power of one variant

`get_power` gives the power to detect one variant. The *PAX4* risk allele (C of rs2233580,
frequency 0.91 in this study) has OR = e^0.276 = 1.32. With the full study the power is
1.0. With 5,000 cases and 5,000 controls:

```python
--8<-- "examples/tutorial/ch08_h2.py:power"
```

```text
  Expected power: 0.24441656910275356
```

24 %. An East Asian GWAS of the first wave's size would most likely have missed this
locus, though its effect is larger than that of most known loci.

## Power curves for planning

`gl.plot_power` draws the effect size needed for 80 % power against frequency, here for
three numbers of cases:

```python
--8<-- "examples/tutorial/ch08_h2.py:power_curves"
```

![Effect size for 80 % power by number of cases](../images/tutorial/power_by_cases.png){ width="480" }

At MAF 0.3, 2,000 cases detect log OR ≈ 0.22 (OR 1.25); 36,614 cases detect 0.05
(OR 1.05). Going from 2,000 to 36,614 cases makes the detectable effect four times
smaller. At MAF 0.001 even the full study needs OR ≈ 2. Only one quantity can vary per
plot: `n_case`, `n_control`, `prevalence`, `sig_level` or `power`.

## Next

9. Several studies *(coming)*: compare T2D with BMI and height (Miami plot, effect
comparison, genetic correlation).

See also: [LD score regression](../calculations/ld-score-regression.md) ·
[Heritability scales](../calculations/heritability-scale.md) ·
[Trumpet and power plots](../TrumpetPlot.md) ·
[Statistical power](../calculations/statistical-power.md) ·
[Winner's curse](../calculations/winners-curse.md)

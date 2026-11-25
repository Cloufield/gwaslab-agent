---
title: "7. Fine-mapping"
summary: Find which variants at the PAX4 locus are likely causal, with ABF for one signal and SuSiE for several, and see which conclusions depend on the LD reference.
---

# 7. Fine-mapping

Chapter 6 left two questions about the *PAX4* locus. Three variants next to the lead have
almost the same P value: which is causal? And is the group at 127.23 Mb a second signal?
Fine-mapping answers with a probability per variant, the **posterior inclusion
probability** (PIP), and a **credible set**: the smallest set of variants that holds the
causal one with 95 % probability.

## One signal: ABF

Approximate Bayes factors (Wakefield 2009) need only BETA and SE. They assume exactly one
causal variant in the window, so they need no LD:

```python
--8<-- "examples/tutorial/ch07_finemap.py:abf"
```

```text
             rsID             P           PIP  CREDIBLE_SET
517368  rs2233580  4.101000e-74  7.164320e-01          True
517397  rs3757787  3.101000e-73  2.463307e-01          True
517348 rs61160304  3.058000e-72  3.723729e-02         False
518296 rs72607744  3.292000e-62  3.582259e-12         False
```

The lead rs2233580 gets PIP 0.72 and rs3757787 0.25. Together they make the 95 % credible
set. With one causal variant assumed, the PIPs follow the P values: the lead's P is 7.6
times smaller than that of rs3757787, and its PIP 2.9 times larger. `w=0.2` is the prior standard deviation of the
effect (log odds); `coverage=0.95` sets the credible set.

ABF cannot separate signals. Every variant at the locus is compared as if it alone
explained the association.

## Several signals: SuSiE

SuSiE (Wang et al. 2020) fits up to `L` signals at once and gives one credible set per
signal. It needs the signed LD matrix r between the variants, so it needs a reference
panel. This example uses PLINK 2 to convert the panel and PLINK 1.9 to compute the
matrix (`conda install -c bioconda plink plink2`). GWASLab includes a Python backend
for SuSiE. [Built in or susieR](#built-in-or-susier)

### The reference panel

`calculate_ld_matrix` matches the summary statistics to the reference panel by
chromosome, position and allele pair. This example converts the VCF to PLINK BED
and uses the summary statistics' ID style for the BED variant names.

```python
--8<-- "examples/tutorial/ch07_finemap.py:ref"
```

`@:#_$r_$a` writes `CHR:POS_REF_ALT` (NEA is the reference allele after
harmonization). `--mac 1` keeps variants with at least one copy of the minor
allele in the panel so the signed correlations are defined. Extract the locus,
compute signed `r` and write the files SuSiE reads.

```python
--8<-- "examples/tutorial/ch07_finemap.py:ld"
```

For each locus, `finemap/` contains the window's summary statistics, the signed `r`
matrix aligned to their effect alleles, a SNP order file and a file list. GWASLab
uses the variants shared with the reference. Before fitting, `run_susie_rss` checks
the declared allele coding, the SNP order and the matrix values. Missing LD values
raise an error by default.
[Fine-mapping file layout](../concepts/intermediate-files.md#fine-mapping-inputs) ·
[Shared LD checks and legacy file lists](../GenomicIO.md#validate-ld-for-fine-mapping)

### L = 1 is ABF

With one signal allowed, SuSiE is the same model as ABF:

```python
--8<-- "examples/tutorial/ch07_finemap.py:susie1"
```

```text
   N_SNP       PIP  CREDIBLE_SET_INDEX            SNPID  ...
0   2065  0.716236                   1  7:127253550_C_T  ...
1   2094  0.246458                   1  7:127258384_C_T  ...
```

The PIPs are close to the ABF results and the same two variants form the credible set.

### L = 10

```python
--8<-- "examples/tutorial/ch07_finemap.py:susie"
```

SuSiE finds three credible sets. With rsIDs, frequency and P added:

```text
CREDIBLE_SET_INDEX         rsID        POS     EAF             P       PIP
                 1    rs2233580  127253550  0.0919  4.101000e-74  0.811322
                 1    rs3757787  127258384  0.0991  3.101000e-73  0.166805
                 2         <NA>  126945614  0.0021  7.181000e-09  1.000000
                 3  rs535151695  127437161  0.0022  1.941000e-01  1.000000
```

`get_cs_lead()` returns the variant with the highest PIP in each set. The figure stacks the
regional plot, the PIPs and the genes (`gl.plot_panels`, see chapter 10 for layouts):

```python
--8<-- "examples/tutorial/ch07_finemap.py:panels"
```

![Regional plot, SuSiE PIPs and genes at PAX4](../images/tutorial/finemap_panels.png)

Set 2 is at 126.95 Mb, just outside the plotted window.

## How to read the result

**Set 1 is the main signal.** The same two variants appear at `L = 1` and `L = 10`.
With multiple effects, rs2233580 has PIP 0.81 and rs3757787 has PIP 0.17. The
lead is a missense variant (R192H in *PAX4*). The fit uses the association
statistics and LD without a functional annotation prior.

**Sets 2 and 3 each contain a rare variant.** Their EAFs are around 0.2 % in
the study. In particular, rs535151695 has marginal P = 0.19 despite high fitted
PIP. LD for rare variants is difficult to estimate from 504 reference samples.
Checking these sets with in-sample LD or a conditional analysis can show
whether they persist with a better-matched LD estimate.

### Does the reference fit the study?

After the LD input checks, `run_susie_rss` can draw a `kriging_rss` diagnostic
that compares each variant's observed z-score with the z-score predicted from its
neighbours through the LD matrix. It is saved next to the PIP table of the locus
(`finemap/locus-ld-*/..._susie.png`).

![SuSiE diagnostic, expected vs observed z](../images/tutorial/susie_diagnostic.png){ width="400" }

Points on the diagonal mean the LD matrix fits the z values. Red points are variants whose
z does not fit; a few are expected. Many points off the line, or points on the mirror line
(observed ≈ −expected, an allele flip), mean the panel does not fit the study, and the
credible sets cannot be trusted. Here most points follow the line, and four variants are
red.

λ in the corner estimates how far the panel LD is from the LD of the study: 0 is a
perfect fit. The log has the same number and names the red variants:

```text
  -LD consistency (kriging_rss): lambda = 0.236; 4 possible allele flip(s): 7:126759268_C_T, ...
```

A value of 0.236 indicates a mismatch between the reference LD and the GWAS
statistics. It adds uncertainty to the results for the rare variants.

## Built in or susieR

`run_susie_rss` runs SuSiE in Python by default. The code is a NumPy translation of
susieR 0.14.2 (`susie_rss` and `kriging_rss`, BSD-3 licence) and follows the same steps.
`backend="R"` runs susieR itself through `Rscript`, when R and susieR are installed. Both
read the same files and return the same table, so the two are easy to compare:

```python
--8<-- "examples/tutorial/ch07_finemap.py:compare"
```

The comparison reports the largest PIP difference and whether each variant
was assigned to the same credible set. The two implementations can differ
slightly from floating-point rounding.

Points to know:

- **The diagnostic.** The log likelihood ratios behind the red points can differ
  slightly because susieR fits the mixture weights with `mixsqp` and GWASLab uses EM.
- **Arguments.** Extra susieR arguments go in `susie_kwargs` as a dict
  (`susie_kwargs={"coverage": 0.9}`). With `backend="R"` they go in `susie_args` as R
  code (`susie_args=", coverage=0.9"`). `null_weight` is not available in Python.
- **Colocalization.** `coloc.abf` and `coloc.susie` are built in the same way
  (`run_coloc_abf`, `run_coloc_susie`); they need two studies, see
  [Colocalization](../calculations/colocalization.md).

## Next

[8. Heritability and power](08-heritability.md): how much of T2D risk the common variants
explain, and why the loci of chapter 5 have the effect sizes they have.

See also: [ABF fine-mapping](../calculations/abf-finemapping.md) ·
[SuSiE fine-mapping](../calculations/susie-finemapping.md) · [Panels](../PanelSystem.md)

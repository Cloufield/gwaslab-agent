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
panel, and plink 1.9 and plink2 to compute the matrix
(`conda install -c bioconda plink plink2`). SuSiE itself is built into GWASLab; R is
not needed (see [Built in or susieR](#built-in-or-susier) below).

### The reference panel

`calculate_ld_matrix` matches the sumstats to the reference panel **by variant ID**. The
VCF names its variants `7:126253551:G:T`, the sumstats `7:126253551_G_T`, so nothing would
match. Convert the VCF to PLINK format with IDs in the sumstats style:

```python
--8<-- "examples/tutorial/ch07_finemap.py:ref"
```

`@:#_$r_$a` writes `CHR:POS_REF_ALT`, which is the SNPID after harmonization in
chapter 3 (NEA is the reference allele). Then extract the locus, compute r and write the
files SuSiE reads:

```python
--8<-- "examples/tutorial/ch07_finemap.py:ld"
```

```text
      -Variants in locus (7:127253550_C_T): 3632
      -Variants with perfect matched alleles:3627
      -Variants with flipped alleles:5
      -Total Variants matched:3632
```

For each locus, `finemap/` now has the sumstats of the window, the r matrix with signs
aligned to the effect alleles, and a file list that `run_susie_rss` reads. All 3,632
variants of the window are in the panel; five have EA and NEA the other way round and get
their sign flipped. Variants not in the panel would be dropped.

### L = 1 is ABF

With one signal allowed, SuSiE is the same model as ABF:

```python
--8<-- "examples/tutorial/ch07_finemap.py:susie1"
```

```text
   N_SNP       PIP  CREDIBLE_SET_INDEX            SNPID  ...
0   2089  0.716234                   1  7:127253550_C_T  ...
1   2118  0.246459                   1  7:127258384_C_T  ...
```

Same PIPs, same credible set. It is a good first check that the inputs are right.

### L = 10

```python
--8<-- "examples/tutorial/ch07_finemap.py:susie"
```

SuSiE finds three credible sets. With rsIDs, frequency and P added:

```text
CREDIBLE_SET_INDEX         rsID        POS     EAF             P       PIP
                 1    rs3757787  127258384  0.0991  3.101000e-73  0.698138
                 1   rs61160304  127249659  0.1012  3.058000e-72  0.277326
                 2  rs118173939  127344794  0.0327  2.227000e-09  0.251889
                 2   rs75550235  127286950  0.0330  2.389000e-09  0.207761
                 2    rs3824004  127253551  0.0291  1.121000e-10  0.116045
                 2          ...   (6 more, 127.19–127.63 Mb, EAF 3 %, PIP 0.05–0.08)
                 3  rs150626020  127690907  0.0262  1.074000e-08  0.808724
                 3  rs139350262  127449629  0.0239  5.493000e-08  0.123851
                 3  rs143516012  127409313  0.0237  1.079000e-07  0.061348
```

`get_cs_lead()` returns the variant with the highest PIP in each set. The figure stacks the
regional plot, the PIPs and the genes (`gl.plot_panels`, see chapter 10 for layouts):

```python
--8<-- "examples/tutorial/ch07_finemap.py:panels"
```

![Regional plot, SuSiE PIPs and genes at PAX4](../images/tutorial/finemap_panels.png)

## How to read the result

**Set 1 is the main signal, but the lead is not in it.** rs2233580 now has PIP 0.02.
SuSiE prefers rs3757787 and rs61160304. Nothing about the data changed between `L=1` and
`L=10`. The preference changed because SuSiE now also fits sets 2 and 3, and the r of those
low-frequency variants with each of the three common ones differs slightly in the
reference panel. The three common variants are in strong LD (r = 0.87–0.90 in the panel)
and their z differ by less than 0.2 out of 18. A difference that small is decided by the third
decimal of r, which 504 reference samples do not estimate well, and which may differ in
the 191,764 study participants. The robust statement is "one of these three"; which one
is not settled by these data. rs2233580 is a missense variant (R192H in *PAX4*), which is
prior evidence the statistics do not use.

**The 127.23 Mb group was not a second signal.** No credible set contains it. It had
z = −8.9 and r = 0.22 with the lead, small r, but the lead has z = −18.2. Conditional on
the lead, its z becomes

(−8.9 − 0.22 × −18.2) / √(1 − 0.22²) ≈ −4.9,

P ≈ 10⁻⁶. Most of its association was borrowed from the lead. Low r² with a very strong
lead is not enough to call a signal independent.

**Sets 2 and 3 are low-frequency signals.** Their variants have EAF 2–3 % and are almost
uncorrelated with the lead (|r| < 0.06), so their association (P ≈ 10⁻⁸–10⁻¹⁰) does not
come from it. Set 2 has ten variants spread over 440 kb: they lie on one rare haplotype
and are in near-perfect LD, so the data cannot narrow it down. Treat both sets as
hypotheses. A 3 % allele appears about 30 times in 504 people, and r for rare variants is
estimated with large error. Check them with in-sample LD or a conditional analysis in the
study itself before reporting them.

**Grey points with high PIP.** Two variants (127.17 and 127.60 Mb) have PIP ≈ 0.45 but no
set. SuSiE drops a set when its variants are not correlated with each other
(`min_abs_corr=0.5`): such an effect is spread over unrelated variants and is not a
credible signal.

### Does the reference fit the study?

`run_susie_rss` also draws a diagnostic (`kriging_rss` of susieR): the z of each variant
predicted from its neighbours through the LD matrix, against the observed z. It is saved
next to the PIP table of the locus (`finemap/..._susie.png`).

![SuSiE diagnostic, expected vs observed z](../images/tutorial/susie_diagnostic.png){ width="400" }

Points on the diagonal mean the LD matrix fits the z values. Red points are variants whose
z does not fit; a few are expected. Many points off the line, or points on the mirror line
(observed ≈ −expected, an allele flip), mean the panel does not fit the study, and the
credible sets cannot be trusted. Here most points follow the line, and four variants are
red.

λ in the corner estimates how far the panel LD is from the LD of the study: 0 is a
perfect fit. The log has the same number and names the red variants:

```text
  -LD consistency (kriging_rss): lambda = 0.2696; 4 possible allele flip(s): 7:126759268_C_T, ...
```

0.27 means the 504 reference samples describe the LD of this locus only roughly. This is
one more reason not to choose between the three common variants of set 1.

## Built in or susieR

`run_susie_rss` runs SuSiE in Python by default. The code is a NumPy translation of
susieR 0.14.2 (`susie_rss` and `kriging_rss`, BSD-3 licence) and follows the same steps.
`backend="R"` runs susieR itself through `Rscript`, when R and susieR are installed. Both
read the same files and return the same table, so the two are easy to compare:

```python
--8<-- "examples/tutorial/ch07_finemap.py:compare"
```

```text
largest PIP difference: 9.9e-10
same credible sets: True
```

```text
          SNPID   PIP_py    PIP_R  CREDIBLE_SET_INDEX_py  CREDIBLE_SET_INDEX_R
7:127690907_G_T 0.808724 0.808724                      3                     3
7:127258384_C_T 0.698138 0.698138                      1                     1
7:127170600_G_A 0.478888 0.478888                     -1                    -1
7:127596606_A_G 0.445133 0.445133                     -1                    -1
7:127249659_C_T 0.277326 0.277326                      1                     1
```

Across all 3,632 variants the PIPs differ by less than 10⁻⁹, and every variant is in the
same credible set. The differences are rounding: the two programs add the same numbers
in a different order. susieR shows differences of the same size when its own input is
changed by 10⁻¹⁵.

Points to know:

- **Speed.** The fit takes about as long in both (about 10 s here, including the
  diagnostic). Both use the same linear-algebra library. The Python version does not
  start R or write files for it, which saves about a second per locus.
- **The diagnostic.** λ and the flagged variants are the same. Only the logLR values
  behind the red points can differ slightly, because susieR fits the mixture weights with
  `mixsqp` and GWASLab with EM, and the weights are not unique.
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

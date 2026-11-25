---
title: "6. One locus"
summary: Zoom into one locus with a regional plot coloured by LD, look at the LD structure, and get the LD matrix for fine-mapping.
---

# 6. One locus

The *PAX4* locus on chromosome 7 is the fourth strongest T2D locus in this study. The lead
variant, rs2233580, is a missense variant in *PAX4* (EAF 9 %). It is common in East Asians
and almost absent in Europeans, which is why European GWAS did not find this locus. The
1000 Genomes East Asian genotypes in the sample data cover it.

## Regional plot with LD

```python
--8<-- "examples/tutorial/ch06_locus.py:region"
```

![Regional plot of the PAX4 locus](../images/tutorial/region_ld.png)

What the plot shows:

- **Top:** variants within ±500 kb of the lead. The lead variant (triangle) is the most
  significant one in the window unless you name one with `lead=`. Each point is coloured
  by its r² with the lead, computed from the genotypes in `ld_vcf`. A grey X marks
  a variant with missing r², labelled **NA** in the legend.
- **Right axis, blue line:** recombination rate. LD tends to break at recombination
  hotspots.
- **Bottom:** genes, with the gene of the lead in red.

How to read it:

- Next to the lead, two variants with r² > 0.7 are almost as significant. On P values
  alone they cannot be told apart. Chapter 7 weighs them.
- Several variants 130–360 kb away reach P ≈ 10⁻⁶⁰ and are in LD with the lead
  (orange, red), though the variants between them are not. The risk allele sits on a long
  East Asian haplotype, and variants on that haplotype share its association. A locus is
  defined by LD, not by distance. Check a plot like this before reporting one locus as
  two.
- Around 127.23 Mb, a group of variants at P ≈ 10⁻¹⁸ is dark blue: r² < 0.2 with the
  lead. An association that strong with little LD to the lead may be a **second signal**
  in the same locus, or part of the lead's signal: with a lead this strong, even weak LD
  carries some association along. Chapter 7 tells the two apart.

## LD structure

`plot_ld_block` draws the r² of every pair of variants in a region as a triangle, like
Haploview:

```python
--8<-- "examples/tutorial/ch06_locus.py:ld_block"
```

![LD heatmap around the lead](../images/tutorial/ld_block.png){ width="560" }

Each variant at the top is connected to its column of the triangle; the highlighted lead
is the red line. Red cells are pairs in strong LD. The pattern is fragmented, without
clean blocks: a few variants are in strong LD with each other across the window while
their neighbours are not, which fits the long haplotype above.

## The LD matrix

Fine-mapping needs the correlation between the variants as a matrix:

```python
--8<-- "examples/tutorial/ch06_locus.py:ld_matrix"
```

```text
((713, 18), (713, 713))
```

`get_ld_matrix_from_vcf` matches the sumstats variants in the region to the VCF by
position and alleles and returns them (713 here) with their r² matrix: one row and column
per variant, in the same order. Pairs with a variant that does not vary in the panel are
NaN. The row of the lead, next to the P values:

```text
         rsID             P   R2_LEAD
    rs2233580  4.101000e-74  1.000000
    rs3757787  3.101000e-73  0.815242
   rs61160304  3.058000e-72  0.763573
   rs12669223  4.286000e-58  0.569529
   rs12673470  1.618000e-36  0.266198
     rs806214  7.131000e-19  0.050487
```

The last row is the second signal: P = 7 × 10⁻¹⁹ and r² = 0.05 with the lead.

This matrix holds r², which has no sign. Fine-mapping methods that model several
signals need the signed correlation r, aligned to the effect alleles; chapter 7 computes it.

The reference panel matters. LD from 504 East Asian samples fits this study. LD from a
panel of another ancestry, or from too few samples, gives wrong r², and fine-mapping on a
wrong matrix gives wrong credible sets.

## Next

[7. Fine-mapping](07-finemap.md): which variants of this locus are likely causal, and how many signals it has.

See also: [Regional plot](../guides/plot/regional-plot.md) · [Panels and LD blocks](../PanelSystem.md) ·
[LD proxies](../LDProxy.md)

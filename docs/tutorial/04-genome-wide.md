---
title: "4. Genome-wide view"
summary: Draw Manhattan and QQ plots, adjust them for a paper, and see where significant variants cluster.
---

# 4. Genome-wide view

With the data checked and aligned, look at the whole genome: where the associations are,
how strong, and whether the P values behave as a whole.

## Manhattan and QQ plot

```python
--8<-- "examples/tutorial/ch04_genome.py:mqq"
```

![Manhattan and QQ plot, default](../images/tutorial/mqq.png)

**a, Manhattan plot.** One point per variant: position on the x axis, −log₁₀P on the y
axis, chromosomes in alternating colours. The dashed line is genome-wide significance,
P = 5 × 10⁻⁸. Each tower is a locus: a strongly associated variant and the variants in LD
with it. T2D in 191,764 people has dozens of loci. The strongest, on chromosomes 11, 9
and 6, reach P < 10⁻⁸⁰. Chapter 5 finds the lead variant of each and names the nearest
gene.

Chromosome 7 is denser than the others because the sample file holds every chr7 variant
but only HapMap3 variants elsewhere ([Data](index.md#0-data)).

**b, QQ plot**, the same as in [chapter 2](02-qc.md#check-inflation) without MAF strata:
the early lift from the diagonal is the polygenic inflation (λGC = 1.33), and the tail is
the loci.

## Adjust it for a paper

The default plot spends most of its height on one peak at P = 10⁻¹⁵². The bottom is a
solid band of a million null variants. A few style settings fix both:

```python
--8<-- "examples/tutorial/ch04_genome.py:mqq_tuned"
```

![Manhattan and QQ plot, adjusted](../images/tutorial/mqq_tuned.png)

- `axes.skip: 2` starts the y axis at −log₁₀P = 2, so the 96 % of variants with P > 0.01
  are not drawn. The file is smaller and the plot draws faster. The zigzag on the axis
  marks the skip.
- `axes.cut: 30` compresses everything above −log₁₀P = 30 into the top part of the axis.
  The many loci between 8 and 30 now have room, and the tallest peaks still show.
- `suggestive_level=1e-6` adds a dotted line for suggestive associations.
- `figure.width: "double"` sizes the figure for a two-column journal page (183 mm).

All style keys are listed in the [visualization reference](../reference/viz.md). The
[Manhattan and QQ guide](../Visualization.md) shows more variants (Manhattan only, QQ
only, annotations).

## Where do significant variants cluster?

A Manhattan plot shows how strong each locus is, not how many significant variants it
has. The SNP-density plot (also called a Brisbane plot) shows that count: for every
significant variant, how many other significant variants lie within 500 kb.

```python
--8<-- "examples/tutorial/ch04_genome.py:density"
```

![SNP density of significant variants](../images/tutorial/snp_density.png)

Large counts mark loci where the association spreads over many variants in LD, or several
signals lie close together. Here the count also depends on how many variants the file has
per region: the two highest clusters are on chromosome 7, where the file has every
variant. Compare clusters within a chromosome, or between files with the same variant
density.

## Next

[5. Loci](05-loci.md): extract the lead variant of each locus, check which are novel, and
annotate the nearest genes.

See also: [Manhattan and QQ plots](../Visualization.md) ·
[SNP density](../BrisbanePlot.md) · [Styles](../Styles.md)

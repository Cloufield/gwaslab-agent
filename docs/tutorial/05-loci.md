---
title: "5. Loci"
summary: Extract one lead variant per locus, name the nearest gene, mark known and novel loci, and plot them.
---

# 5. Loci

A Manhattan plot shows towers. For a results table, each tower has to become one row: its
lead variant, the nearest gene, and whether the locus was already known.

## Lead variants

The example annotates the BBJ T2D leads with Ensembl GRCh37 gene models.
[Study citation](../PaperReference.md#sample-studies) · [Reference data citations](../PaperReference.md#reference-data-and-regions)

```python
--8<-- "examples/tutorial/ch05_loci.py:lead"
```

```text
 -Found 1256 significant variants in total...
 -Identified 75 lead variants!
 -Wrote 75 rows to t2d_leads.tsv
```

`get_lead` takes the variants with P < 5 × 10⁻⁸, picks the most significant one, removes
the significant variants within 500 kb of it, and repeats until none are left. 1,256
significant variants collapse into 75 loci. The strongest:

```text
         rsID  CHR        POS     EAF    BETA              P  LOCATION          GENE
    rs2237896   11    2858440  0.3966 -0.2485  4.050000e-153         0         KCNQ1
   rs10811661    9   22134094  0.5652  0.1747   1.256000e-86    101109  RP11-145E5.5
    rs9368222    6   20686996  0.4247  0.1719   3.974000e-85         0        CDKAL1
    rs2233580    7  127253550  0.0919  0.2761   4.101000e-74         0          PAX4
    rs7901695   10  114754088  0.9553 -0.2948   3.355000e-49         0        TCF7L2
```

`anno=True` adds the nearest gene (`GENE`) and the distance to it (`LOCATION`, 0 when the
variant lies inside the gene). The gene annotation is downloaded on first use. Keep in
mind:

- The nearest gene is a label, not the causal gene. The chr9 lead lies 101 kb from
  the nearest annotated transcript, a clone-named gene. The locus is known as *CDKN2A/B*.
- 500 kb is a distance rule, not LD. Two independent signals closer than 500 kb count as
  one locus. Signals in long-range LD further apart count as two. Chapter 6 shows both.

## Known or novel?

A locus is novel if no previously reported association lies near it. The known loci
usually come from the [GWAS Catalog](../PaperReference.md#sample-studies). The call
`s.get_novel(efo="MONDO_0005148")` downloads every
reported T2D association, but for T2D that is thousands of records and can take a long
time. Any table with `CHR` and `POS` works as well. Here we use the ten loci reported by
the first wave of T2D GWAS in 2007–2008, placed at their lead in this study:

```python
--8<-- "examples/tutorial/ch05_loci.py:known"
```

```python
--8<-- "examples/tutorial/ch05_loci.py:novel"
```

```text
NOVEL
True     65
False    10
```

`get_novel` runs `get_lead` and marks every lead within 1 Mb of a known locus as known.
`DISTANCE_TO_KNOWN` and `KNOWN_ID` say which known locus is closest. Against this
2008 list, 65 of the 75 loci are novel. Against the full GWAS Catalog most of them would be
known: this study was published in 2019 and is itself in the Catalog.

## Plot the loci

### Annotated Manhattan and QQ plot

Chapter 4 drew the plain figure. For a paper you usually want the loci named, a few of
them pointed out, and the QQ plot split by frequency. Each of these is one option:

```python
--8<-- "examples/tutorial/ch05_loci.py:manhattan"
```

![Manhattan and QQ plot with gene labels, highlighted loci and MAF-stratified QQ](../images/tutorial/mqq_anno.png)

| Option | What it does here |
|---|---|
| `anno="GENENAME"` | labels lead variants with the nearest gene (`"CHR:POS"` or a column name also work) |
| `anno_set=strong` | labels only these variants instead of every lead: the 14 loci with P < 10⁻²⁰ |
| `anno_alias` | replaces the label of a variant. The chr9 lead lies in an intergenic region whose nearest transcript has a clone name; the locus is known as *CDKN2A/B* |
| `highlight`, `highlight_window_kb` | colours the variants within 1 Mb of each given variant, one colour per locus in order: *PAX4* (chapter 6) red, *KCNQ1* green |
| `stratified=True` | one QQ curve per MAF bin, as in [chapter 2](02-qc.md#check-inflation) |
| `suggestive_level` | the dotted line at P = 10⁻⁶ |
| `axes.skip`, `axes.cut` | as in [chapter 4](04-genome-wide.md#adjust-it-for-a-paper); a lower cut (20) leaves the labelled loci more room |
| `labels.rotation: 90` | vertical labels, which pack closer than the default 40° |

Without `anno_set`, at most 40 labels are drawn (style key `labels.max`), the most
significant loci first. Style keys are listed in the [visualization
reference](../reference/viz.md).

### Phenogram

A phenogram places the loci on the chromosome ideograms. It is a good overview when there
are too many loci to label on a Manhattan plot. We draw it from the table of loci, with
each locus coloured by known or novel:

```python
--8<-- "examples/tutorial/ch05_loci.py:phenogram"
```

![Phenogram of T2D loci](../images/tutorial/phenogram.png)

`extract_leads=False` marks every row of the table instead of extracting leads again.
`gl.load` keeps only the reserved columns unless `other=` names the extra ones.

### What kind of loci are they?

A Sankey diagram follows the loci through categories, here from known/novel to the size of
the effect (log odds ratio) to the allele frequency:

```python
--8<-- "examples/tutorial/ch05_loci.py:sankey"
```

![Sankey: known or novel, effect size, frequency](../images/tutorial/sankey_loci.png){ width="640" }

How to read it:

- All ten known loci have |BETA| > 0.1 (odds ratio above 1.1 per allele). The first GWAS
  had the power to find only large effects.
- The novel loci mostly have smaller effects: 54 of 65 have |BETA| between 0.05 and 0.1.
  Larger samples find smaller effects. Chapter 8 makes this exact with a power curve.
- The four low-frequency loci (MAF < 5 %) all have |BETA| > 0.1. A rare allele needs a
  large effect to reach significance. This is the trumpet shape of chapter 8.

## Next

[6. One locus](06-locus.md): zoom into the *PAX4* locus with LD from a reference panel.

See also: [Lead variants](../guides/loci/lead-variants.md) ·
[Novel loci](../ExtractNovel.md) · [Phenogram](../PhenogramPlot.md) ·
[Sankey plot](../SankeyPlot.md)

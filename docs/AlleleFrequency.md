# Allele frequency comparison

| Op | Input | Figure |
|---|---|---|
| `plot_compare_af` | `SumstatsMulti`, 2 studies | EAF of study 2 against study 1, with the two EAF distributions |
| `plot_daf` | one study with `DAF` (or `RAF`) | EAF against the reference allele frequency |

Both mark variants whose frequencies differ by more than `daf_threshold` (0.16 by
default); such variants often have swapped or mislabelled alleles.

## Two studies

The example uses BBJ BMI and height loaded as in [Miami and stacked plots](MiamiPlot.md).
Both come from the same cohort, so their frequencies agree closely.

```python
--8<-- "examples/7_visualization/two_studies.py:compare_af"
```

![Allele frequency comparison](images/viz/compare_af.png)

## Against a reference panel

`harmonize.check_af` adds `DAF` (EAF minus the ALT allele frequency in a reference VCF);
`plot_daf` then plots EAF against the reference frequency:

```python
s.check_af(ref_path="EAS.ALL.split_norm_af.1kgp3v5.hg19.vcf.gz", ref_alt_freq="AF")
s.plot_daf(out="daf.png")
```

A table that already has the reference frequency in an `RAF` column needs no `check_af`.

## Two studies with frequency outliers { #two-studies-with-frequency-outliers }

Here the two illustrative studies have identical allele definitions and two variants with an
absolute frequency difference greater than 0.16. The scatter highlights those variants and the
histogram compares the two frequency distributions.

```python
--8<-- "examples/7_visualization/two_studies.py:compare_af_full"
```

![Allele-frequency comparison with outliers](images/viz/compare_af_full.png)

[Gallery figure](Gallery.md#compare_af_full) · Rebuild with
`python examples/7_visualization/render_all.py two_studies` from the repository root.

## BBJ against 1000 Genomes EAS { #bbj-against-1000-genomes-eas }

Use the BBJ T2D study loaded as in [Manhattan and QQ plots](Visualization.md) and the tutorial’s
1000 Genomes EAS chr7 VCF. Match alleles at the same position and calculate the reference
frequency of the study effect allele. The 0.08 guide marks frequency outliers.

```python
--8<-- "examples/7_visualization/gallery_only.py:daf_input"
--8<-- "examples/7_visualization/gallery_only.py:daf_full"
```

![Allele frequencies against a reference](images/viz/daf_full.png)

[Gallery figure](Gallery.md#daf_full) · Rebuild with
`python examples/7_visualization/render_all.py gallery_only` from the repository root.

## Command line

```bash
gwaslab-agent viz plot-compare-af --in bmi.gsf --in height.gsf --out compare_af.png
gwaslab-agent viz plot-daf --in harmonized.gsf --daf-threshold 0.2 --out daf.png
```

Parameters: [plot_compare_af](reference/viz.md#vizplot_compare_af),
[plot_daf](reference/viz.md#vizplot_daf).

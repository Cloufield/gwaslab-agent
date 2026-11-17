# Allele frequency comparison

| Op | Input | Figure |
|---|---|---|
| `plot_compare_af` | `SumstatsMulti`, 2 studies | EAF of study 2 against study 1, and the distribution of the difference |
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

## Command line

```bash
gwaslab viz plot-compare-af --in bmi.gsf --in height.gsf --out compare_af.png
gwaslab viz plot-daf --in harmonized.gsf --daf-threshold 0.2 --out daf.png
```

Parameters: [plot_compare_af](reference/viz.md#vizplot_compare_af),
[plot_daf](reference/viz.md#vizplot_daf).

# Meta-analysis

Combine two small, simulated GRCh37 studies of the same trait from
`examples/workflows/data/`. The cohorts represent independent samples with
effects on the same scale. One variant is shared with its effect and other
alleles swapped between files. Each cohort also contributes one unique variant.

QC each study before merging. `SumstatsMulti` matches variants by coordinates
and alleles, then aligns effects to a common effect allele. The union of
variants includes cohort-specific rows. The analysis uses `BETA`, `SE`, `N`
and `EAF` from each contributing study and fits the fixed-effects model with
inverse-variance weights. `random_effects=True` adds a DerSimonian–Laird fit.
[Meta-analysis reference](../reference/ops.md#opsrun_meta_analysis)

## Python

```bash
python examples/workflows/meta_analysis.py
```

```python
--8<-- "examples/workflows/meta_analysis.py"
```

## Command line

```bash
OUT="${OUT:-examples/workflows/output/meta-analysis}"
DATA=examples/workflows/data
mkdir -p "$OUT"

gwaslab-agent io load --path "$DATA/cohort-a.tsv" --fmt gwaslab \
  --build 19 --study cohort_a --out "$OUT/a-raw.gsf"
gwaslab-agent io load --path "$DATA/cohort-b.tsv" --fmt gwaslab \
  --build 19 --study cohort_b --out "$OUT/b-raw.gsf"
gwaslab-agent qc basic-check --in "$OUT/a-raw.gsf" --remove --remove-dup \
  --out "$OUT/a.gsf"
gwaslab-agent qc basic-check --in "$OUT/b-raw.gsf" --remove --remove-dup \
  --out "$OUT/b.gsf"
gwaslab-agent ops run-meta-analysis --in "$OUT/a.gsf" --in "$OUT/b.gsf" \
  --random-effects --out "$OUT/meta.gsf"
gwaslab-agent viz view-sumstats --in "$OUT/meta.gsf" --out "$OUT/meta.tsv"
```

## Read the results

`meta.tsv` has three rows, and `meta.gsf` can be opened as a `Sumstats` object.
At position 100, cohort B's effect changes from −0.12 for A to +0.12 for G
after alignment. The pooled fixed-effect `BETA` is **0.1082** for G, `N` is
3,000 and `DIRECTION` is `++`. The `BETA_RANDOM` and `SE_RANDOM` columns hold
the random-effects fit. The heterogeneity test at that site gives `I2_HET = 0`
and `P_HET ≈ 0.798`. A row contributed by only one cohort has a missing
`P_HET`. [Meta-analysis guide](../MetaAnalysis.md) · [Multiple studies](../guides/load-save/multiple-studies.md)

See the [METAL comparison](../MetaAnalysis.md#comparison-with-metal) for
scatter plots and timings on 500,000 simulated variants.

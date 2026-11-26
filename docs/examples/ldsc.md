# LDSC

Estimate SNP heritability from the bundled BBJ T2D summary statistics. The
example uses GRCh37 and the East Asian (EAS) chromosome LD scores in
`test/ref/eas_ldscores/`. The `@` in the quoted reference prefix stands for
the chromosome number. This bundled panel supplies both the reference and
regression weights for the example. Choose LD scores appropriate for the
ancestry of your study. LDSC uses `N`, signed effects (`Z` or `BETA` and `SE`)
and alleles on overlapping HapMap3 SNPs. [LDSC reference](../reference/analysis.md#analysisestimate_h2_by_ldsc)

## Python

```bash
python examples/workflows/ldsc.py
```

The first run writes `h2.tsv`. To also run genetic correlation, download the
BBJ BMI sample and pass it to the same script. The download script retrieves
BMI and height, which are also used by the plotting examples.

```bash
bash examples/0_sample_data/download_sample_data.sh
python examples/workflows/ldsc.py \
  --bmi examples/0_sample_data/bbj_bmi.txt.gz
```

```python
--8<-- "examples/workflows/ldsc.py"
```

## Command line

### SNP heritability

```bash
OUT="${OUT:-examples/workflows/output/ldsc}"
INPUT=test/ref/bbj_t2d_hm3_chr7_variants.txt.gz
LD='test/ref/eas_ldscores/@'
mkdir -p "$OUT"

gwaslab-agent io load --path "$INPUT" --fmt gwaslab --build 19 \
  --out "$OUT/t2d-raw.gsf"
gwaslab-agent qc basic-check --in "$OUT/t2d-raw.gsf" \
  --remove --remove-dup --out "$OUT/t2d.gsf"
gwaslab-agent analysis estimate-h2-by-ldsc --in "$OUT/t2d.gsf" \
  --ref-ld-chr "$LD" --w-ld-chr "$LD" --munge --out "$OUT/h2.tsv"
```

The estimator matches the study to HapMap3 and `--munge` applies LDSC's
additional filters. For LDSC-format exports, see `04_format_conversion.sh`
and the save guide.
[Command line examples](../CLIWorkflowExamples.md) · [LDSC export](../guides/load-save/save.md#ldsc-input-hapmap3-snps-without-the-mhc)

### Genetic correlation (optional)

After the commands above, use the downloaded GRCh37 BBJ BMI file. This GWAS-SSF
file lacks rsIDs and per-variant `N`. The HapMap3 export adds matching rsIDs
using coordinates and alleles. For this sample, use the reported study size of
163,835 as a constant approximation and keep full precision with Parquet.
Use per-variant `N` whenever it is available in your own data.
[BBJ BMI sample size](https://www.pgscatalog.org/score/PGS005337/)

```bash
BMI=examples/0_sample_data/bbj_bmi.txt.gz
gwaslab-agent io load --path "$BMI" --fmt ssf --build 19 \
  --out "$OUT/bmi-raw.gsf"
gwaslab-agent io save --in "$OUT/bmi-raw.gsf" --fmt gwaslab \
  --tab-fmt parquet --hapmap3 --sample-size 163835 --no-write-log \
  --out "$OUT/bmi"
gwaslab-agent io load --path "$OUT/bmi.hapmap3.gwaslab.parquet" \
  --fmt gwaslab --tab-fmt parquet --build 19 \
  --out "$OUT/bmi-hm3.gsf"
gwaslab-agent qc basic-check --in "$OUT/bmi-hm3.gsf" \
  --remove --remove-dup --out "$OUT/bmi.gsf"
gwaslab-agent analysis estimate-rg-by-ldsc --in "$OUT/t2d.gsf" \
  --other-traits "$OUT/bmi.gsf" --trait-names T2D BMI \
  --ref-ld-chr "$LD" --w-ld-chr "$LD" --out "$OUT/rg.tsv"
```

## Read the results

`h2.tsv` contains one row. In this run, `h2_obs` is about **0.101**, its standard
error `h2_se` is **0.0066**, and `Intercept` is about **1.106**. The h² estimate
is on the observed scale. The intercept is the fitted chi-square level at zero
LD score. Its deviation from 1 helps assess inflation unrelated to polygenic
signal captured by the LD score.

`rg.tsv` contains the T2D–BMI estimate in `rg` (about **−0.279**), its standard
error in `se` and the P value in `p`. Check the LDSC log for how many SNPs
survived reference and allele matching, and use `se` to assess the uncertainty
of the estimate. [Genetic correlation reference](../reference/analysis.md#analysisestimate_rg_by_ldsc)

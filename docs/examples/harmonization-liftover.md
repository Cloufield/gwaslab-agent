# Harmonization and Liftover

Take a chr7 interval from the bundled Biobank Japan type 2 diabetes (BBJ T2D)
summary statistics. Use `test/ref/chr7.fasta.gz` to check alleles in GRCh37, then
use the bundled GRCh37-to-GRCh38 chain to convert the coordinates. Install the
reference extra from the checkout with `python -m pip install -e '.[ref]'`.

Run QC before selecting the interval so CHR and POS are standardized. Because
QC has already run, pass `basic_check=False` to `harmonize()`. The source FASTA
lets GWASLab check the alleles and flip allele-specific statistics where needed.
[Harmonization reference](../reference/harmonize.md#harmonizeharmonize)

## Python

```bash
python examples/workflows/harmonization_liftover.py
```

```python
--8<-- "examples/workflows/harmonization_liftover.py"
```

## Command line

```bash
OUT="${OUT:-examples/workflows/output/harmonization-liftover}"
INPUT=test/ref/bbj_t2d_hm3_chr7_variants.txt.gz
mkdir -p "$OUT"

gwaslab-agent io load --path "$INPUT" --fmt gwaslab --build 19 \
  --chrom-pat '^7$' --out "$OUT/raw.gsf"
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --remove-dup \
  --out "$OUT/qc.gsf"
gwaslab-agent ops filter-region --in "$OUT/qc.gsf" \
  --region 7:126753550-127753550 --out "$OUT/region.gsf"
gwaslab-agent harmonize harmonize --in "$OUT/region.gsf" \
  --no-basic-check --ref-seq test/ref/chr7.fasta.gz \
  --out "$OUT/harmonized-hg19.gsf"
gwaslab-agent qc lookup-status --in "$OUT/harmonized-hg19.gsf" \
  --out "$OUT/harmonized-status.tsv"
gwaslab-agent viz view-sumstats --in "$OUT/harmonized-hg19.gsf" \
  --expr 'POS == 126753700' --out "$OUT/hg19-variant.tsv"
gwaslab-agent harmonize liftover --in "$OUT/harmonized-hg19.gsf" \
  --to-build 38 --out "$OUT/lifted-hg38.gsf"
gwaslab-agent viz view-sumstats --in "$OUT/lifted-hg38.gsf" \
  --expr 'POS == 127113646' --out "$OUT/hg38-variant.tsv"
```

## Read the results

`harmonized-status.tsv` shows source-build alignment outcomes. Compare the
variant in `hg19-variant.tsv` with the one in `hg38-variant.tsv`. Its position
moves from **7:126753700** to **7:127113646**, and both GSF checkpoints contain
3,632 variants. The liftover log counts unmapped variants, which are dropped by
default. For downstream work that requires alleles aligned to GRCh38, run
harmonization again on `lifted-hg38.gsf` with a GRCh38 FASTA.
[Liftover reference](../reference/harmonize.md#harmonizeliftover)

For reference VCFs, strand inference and rsID assignment, see `02_harmonize.sh`
and `03_liftover.sh`. [Command line examples](../CLIWorkflowExamples.md)

# Quality control

Start with `test/raw/dirty_sumstats.tsv`, a bundled table with malformed
coordinates, alleles and statistics, plus duplicates. The example uses GRCh37
(`19`). Use the recorded build of your own input when loading it.

`basic_check()` standardizes IDs, coordinates and alleles, checks statistics,
normalizes indels and sorts the table. `remove=True` drops variants with invalid
chromosomes, positions or alleles. `remove_dup=True` also removes duplicated and
multiallelic variants. The sanity check can discard invalid statistics with
either setting. [Basic check](../guides/qc/basic-check.md) · [QC reference](../reference/qc.md#qcbasic_check)

## Python

```bash
python examples/workflows/quality_control.py
```

```python
--8<-- "examples/workflows/quality_control.py"
```

## Command line

```bash
OUT="${OUT:-examples/workflows/output/quality-control}"
mkdir -p "$OUT"

gwaslab-agent io load --path test/raw/dirty_sumstats.tsv \
  --fmt auto --build 19 --out "$OUT/raw.gsf"
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --remove-dup \
  --out "$OUT/qc.gsf"
gwaslab-agent qc lookup-status --in "$OUT/qc.gsf" --out "$OUT/status.tsv"
gwaslab-agent io save --in "$OUT/qc.gsf" --fmt gwaslab \
  --out "$OUT/qc" --no-write-log
```

## Read the results

The input has **63 variants** and the checked table has **16**. The QC log shows
which checks ran and where rows were removed. In `status.tsv`, `Count` and
`Percentage(%)` summarize the remaining variants by their decoded STATUS fields.
Use `qc.gsf` for the next GWASLab operation and `qc.gwaslab.tsv.gz` for a
tab-separated copy. [Status codes](../StatusCode.md#reading-the-status-of-a-sumstats)

For alternative flag combinations and the built-in `qc-standard` pipeline, see
[`01_basic_qc.sh` in the command line examples](../CLIWorkflowExamples.md).

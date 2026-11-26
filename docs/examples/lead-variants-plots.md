# Lead variants and plots

Use the bundled GRCh37 BBJ T2D file at
`test/ref/bbj_t2d_hm3_chr7_variants.txt.gz`. It contains HapMap3 variants across
the genome plus additional chr7 variants. Install the plotting extra from the
checkout with `python -m pip install -e '.[viz]'`.

After QC, use `get_lead()` to find significant variants grouped into loci. The
defaults are a significance threshold of `5e-8` and a 500 kb distance window.
The Python script chooses the strongest lead on chr7 for the regional plot.
The CLI uses that same lead and its 1 Mb interval for this sample.
[Lead variants guide](../guides/loci/lead-variants.md)

## Python

```bash
python examples/workflows/lead_variants_plots.py
```

```python
--8<-- "examples/workflows/lead_variants_plots.py"
```

## Command line

```bash
OUT="${OUT:-examples/workflows/output/lead-variants-plots}"
INPUT=test/ref/bbj_t2d_hm3_chr7_variants.txt.gz
mkdir -p "$OUT"

gwaslab-agent io load --path "$INPUT" --fmt gwaslab --build 19 \
  --out "$OUT/raw.gsf"
gwaslab-agent qc basic-check --in "$OUT/raw.gsf" --remove --remove-dup \
  --out "$OUT/qc.gsf"
gwaslab-agent ops get-lead --in "$OUT/qc.gsf" --out "$OUT/leads.tsv"
gwaslab-agent viz plot-mqq --in "$OUT/qc.gsf" --out "$OUT/mqq.png"
gwaslab-agent viz plot-region --in "$OUT/qc.gsf" \
  --region 7:126753550-127753550 --lead 7:127253550_C_T \
  --no-show-genes --no-show-recombination --out "$OUT/regional.png"
```

## Read the results

`leads.tsv` contains **75 lead variants**, including `7:127253550_C_T`. Use
`mqq.png` to look at associations across the genome and compare observed and
expected P values. `regional.png` shows all available associations around the
selected lead. The example uses the summary statistics for the local plot.
Add build-matched LD and gene tracks using the [regional plot guide](../guides/plot/regional-plot.md).

For separate Manhattan and QQ plots and more locus extraction recipes, see
`05_plot.sh` and `06_extract.sh`. [Command line examples](../CLIWorkflowExamples.md)

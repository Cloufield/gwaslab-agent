# CLI Workflow Examples

Runnable shell scripts in `examples/10_cli/` and `examples/11_report/` show the v5 CLI on the
bundled test data. Run one with `cd examples/10_cli && bash 01_basic_qc.sh`, or all with
`bash examples/10_cli/run_all.sh` (`OFFLINE=1` skips the network steps). Outputs go to
`output/` next to the script. Each command prints one JSON result on stdout and its log on
stderr; see [Command Line Interface](CLI.md) for the grammar.

| Script | Task | Main commands |
|---|---|---|
| `01_basic_qc.sh` | basic QC | `io load`, `qc basic-check [--remove] [--remove-dup]`, `io save`, `run qc-standard` |
| `02_harmonize.sh` | harmonization | `harmonize harmonize --ref-seq [--ref-rsid-vcf] [--ref-infer]`, `run harmonize-standard` |
| `03_liftover.sh` | liftover | `io load --build 19`, `ops infer-build`, `harmonize liftover --to-build 38`, `run liftover` |
| `04_format_conversion.sh` | format conversion | `list formats`, `reference check-format`, `io save --fmt ldsc\|vcf\|ssf\|gwaslab`, `run format-convert`, `run ldsc-munge` |
| `05_plot.sh` | plots | `viz plot-manhattan`, `plot-qq`, `plot-mqq`, `plot-region`, `run plot-standard` |
| `06_extract.sh` | lead and novel loci | `ops get-lead`, `analysis get-novel --known-path\|--efo`, `run lead-and-novel` |
| `07_pipeline.sh` | pipelines | `list pipelines`, `describe`, `run <builtin>`, `run my_pipeline.yaml`, `--dry-run`, `--resume`, `io history --as-pipeline` + replay |
| `08_utility.sh` | discovery and references | `version`, `list`, `describe`, `config get-default-directory`, `reference get-path\|check-format\|check-available-ref\|download-sumstats` |
| `09_variant_filters.sh` | PLINK-style filters | `qc fix-chr\|fix-pos`, `ops search`, `ops filter-value --expr`, `qc fill-data --cols MAF`, `ops filter-variants`, `ops filter-region --bed`, `ops filter-flanking` |
| `10_fill.sh` | derive statistics | `qc fill-data --cols P\|MAF\|P_MANTISSA P_EXPONENT [--overwrite]` |
| `11_report/01_report.sh` | QC report | `ops filter-region`, `harmonize harmonize`, `viz report --regional-plot-kwargs`, `run report` |

## A typical chain

```bash
gwaslab-agent io load --path raw.tsv.gz --fmt auto --build 19 --out s.gsf
gwaslab-agent qc basic-check --in s.gsf --remove --remove-dup --out s.gsf
gwaslab-agent harmonize harmonize --in s.gsf --no-basic-check --ref-seq hg19.fa.gz --out s.gsf
gwaslab-agent harmonize liftover --in s.gsf --to-build 38 --out s.gsf
gwaslab-agent ops get-lead --in s.gsf --out leads.tsv
gwaslab-agent viz plot-mqq --in s.gsf --out mqq.png
gwaslab-agent io save --in s.gsf --fmt vcf --bgzip --tabix --out s_hg38
```

`--out s.gsf` names the GSF written (another suffix is replaced: `--out s.tsv` writes `s.gsf`; the JSON result's
`outputs` gives the path). `io save --out` is a prefix: the last command writes `s_hg38.vcf.gz` and
`s_hg38.vcf.gz.tbi`. With `--tabix` the file is written sorted by CHR and POS, whatever the order
of the table after liftover.

## The same chain as a pipeline

```yaml
# my_pipeline.yaml
pipeline: qc-harmonize-liftover
version: 1
description: QC, harmonize, lift to hg38, leads, plot, VCF.
params:
  ref_seq: {type: path, required: true}
inputs:
  sumstats: {kind: sumstats, fmt: auto}
steps:
  - op: qc.set_build
    build: "19"
  - op: qc.basic_check
    remove: true
    remove_dup: true
    checkpoint: true
  - op: harmonize.harmonize
    basic_check: false
    ref_seq: ${ref_seq}
    checkpoint: true
  - op: harmonize.liftover
    to_build: "38"
  - op: ops.get_lead
    out: ${out_dir}/leads.tsv
  - op: viz.plot_mqq
    out: ${out_dir}/mqq.png
  - op: io.save
    fmt: vcf
    bgzip: true
    tabix: true
    out: ${out_dir}/s_hg38
```

```bash
gwaslab-agent run my_pipeline.yaml --in raw.tsv.gz --set ref_seq=hg19.fa.gz --out-dir out/ --dry-run
gwaslab-agent run my_pipeline.yaml --in raw.tsv.gz --set ref_seq=hg19.fa.gz --out-dir out/
```

## Replay a chain

```bash
gwaslab-agent io history --in s.gsf --as-pipeline steps.yaml
gwaslab-agent run steps.yaml --in raw.tsv.gz --out-dir replay/
```

The replay applies the recorded steps to the original input; the run result includes a
checksum of the final table.

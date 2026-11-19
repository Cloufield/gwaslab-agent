# Command Line Interface (CLI)

GWASLab v5 has one command grammar. Every capability is an **op** run as
`gwaslab <group> <op>`; fixed workflows are **pipelines** run as `gwaslab run <pipeline>`.
The CLI calls the same ops, with the same parameter names, as the Python API.

```
gwaslab <group> <op> [--in PATH]... [--out PATH] [op params] [global flags]
gwaslab run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume]
gwaslab list ops|pipelines|formats|refs|styles
gwaslab describe <group>.<op> | <pipeline>
gwaslab version
gwaslab dev manifest|skill-ref|docs [--check]
```

Groups: `io`, `qc`, `harmonize`, `ops`, `analysis`, `viz`, `multi`, `reference`, `config`.
The generated [CLI reference](reference/index.md) lists every op with its parameters, and
[Built-in pipelines](reference/pipelines.md) lists every pipeline.

!!! warning "The v4 flag CLI was removed"
    `gwaslab --input ... --qc ...` and the other v4 flag invocations exit with code 2 and a
    JSON `UsageError` pointing to `gwaslab list pipelines` and `gwaslab list ops`. See
    [Migrating from the v4 CLI](#migrating-from-the-v4-cli).

## Quick start

```bash
# 1. Load a raw file once into GSF (parquet + metadata, lossless between steps)
gwaslab io load --path sumstats.tsv.gz --fmt auto --build 19 --out s.gsf

# 2. Run ops on the GSF
gwaslab qc basic-check --in s.gsf --remove --remove-dup --out s.gsf
gwaslab harmonize harmonize --in s.gsf --ref-seq hg19.fa.gz --ref-rsid-vcf dbsnp.vcf.gz --out s.gsf
gwaslab ops get-lead --in s.gsf --sig-level 5e-8 --window-kb 500 --out leads.tsv
gwaslab viz plot-mqq --in s.gsf --out mqq.png

# 3. Export
gwaslab io save --in s.gsf --fmt ldsc --out s_ldsc

# Or the same kind of work as one built-in pipeline
gwaslab run harmonize-standard --in sumstats.tsv.gz --set ref_seq=hg19.fa.gz --out-dir out/
```

## Inputs and outputs

- `--in` takes **GSF files only**. Other formats enter through
  `gwaslab io load --path FILE --fmt NAME --out s.gsf`, where `NAME` is a formatbook entry
  (`gwaslab list formats`) or `auto`. Pipelines load their inputs themselves.
- Ops whose output is `sumstats` write a GSF to `--out` (the input file may be overwritten).
  Tables (`.tsv`, `.tsv.gz`, `.parquet`), figures (format from the extension) and other files
  are written to the op's `--out`.
- `io save --fmt NAME --out PREFIX` writes `PREFIX.<fmt>.tsv.gz` (or `.vcf.gz`, ...) plus a log.

## Discovering ops

```bash
gwaslab list ops                  # id, command, input/output kinds, summary
gwaslab list pipelines            # built-in pipelines
gwaslab describe qc.basic_check   # parameters (flag, type, default, choices), needs, requires
gwaslab describe harmonize-standard
gwaslab qc basic-check --help     # human-readable usage on stderr
```

`list ops` and `describe` read only the committed manifest and start instantly. Agents and
scripts should read `describe` (JSON), not `--help`.

## Global flags

| Flag | Meaning |
|---|---|
| `--quiet` | no log on stderr |
| `--log PATH` | also write the log to a file |
| `--threads N` | worker threads (sets `POLARS_MAX_THREADS` before `gwaslab` is imported) |
| `--dry-run` | resolve the op call or pipeline steps and check the existence of `--in` paths without executing |

Verify paths passed as op parameters, such as `io.load --path`, and check actual
columns, tools, extras and reference data separately before running.

## Machine contract

Every invocation prints **exactly one JSON object** on stdout; the log goes to stderr.

```json
{"op": "qc.basic_check", "status": "ok", "outputs": {"out": "s.gsf"},
 "value": null, "summary": {"rows_in": 63, "rows_out": 20}, "warnings": [], "elapsed_s": 3.0}
```

On error, `error.hint` names the op or command that fixes the problem when one is known:

```json
{"op": "io.save", "status": "error",
 "error": {"type": "InputError", "message": "HapMap3 lists exist for builds 19 and 38, not '99'",
           "hint": {"op": "qc.set_build", "command": null}}}
```

| Exit | Exception | Meaning |
|---|---|---|
| 0 | — | success |
| 1 | other | unexpected failure (bug) |
| 2 | `UsageError` | bad command, unknown op, invalid parameter, v4 flags |
| 3 | `InputError` | missing or unreadable input, wrong format, missing column |
| 4 | `DependencyError` | missing tool, extra, reference file or network |
| 5 | `OpError` | the op failed on valid input |

## Common tasks

### Quality control

```bash
gwaslab qc basic-check --in s.gsf --out checked.gsf                    # fix and normalize; sanity checks may drop rows
gwaslab qc basic-check --in s.gsf --remove --remove-dup --out s.gsf    # drop bad and duplicated variants
gwaslab qc fix-chr --in s.gsf --out s.gsf                              # single fix steps
gwaslab qc fix-pos --in s.gsf --out s.gsf
gwaslab qc remove-dup --in s.gsf --mode md --out s.gsf
gwaslab run qc-standard --in raw.tsv --out-dir qc/                     # pipeline: QC, save GSF
```

### Fill missing statistics

```bash
gwaslab qc fill-data --in s.gsf --cols P --out s.gsf                   # MLOG10P -> P
gwaslab qc fill-data --in s.gsf --cols MAF --out s.gsf                 # EAF -> MAF
gwaslab qc fill-data --in s.gsf --cols P_MANTISSA P_EXPONENT --out s.gsf
gwaslab qc fill-data --in s.gsf --cols P --overwrite --out s.gsf
```

See [Data conversion](Conversion.md) for the formulas.

### Filters

Value filters use SQL syntax.

```bash
gwaslab ops filter-value --in s.gsf --expr "CHR IN (1, 2) AND MAF >= 0.01" --out s.gsf
gwaslab ops filter-value --in s.gsf --expr "SNPID NOT IN ('1:100_A_G', '2:300_C_T')" --out s.gsf
gwaslab ops search --in s.gsf --variant-ids rs123 1:100_A_G --out s.gsf           # keep listed variants
gwaslab ops filter-region --in s.gsf --region 7:126253550-128253550 --out s.gsf
gwaslab ops filter-region --in s.gsf --bed regions.bed --no-keep --out s.gsf       # drop BED regions
gwaslab ops filter-variants --in s.gsf --kind hapmap3 --out s.gsf                  # snp|indel|palindromic|hla|hapmap3
gwaslab ops filter-variants --in s.gsf --kind hla --no-keep --out s.gsf
gwaslab ops filter-flanking --in s.gsf --variant-ids rs123 --window-kb 500 --out s.gsf
```

### Harmonization

```bash
gwaslab harmonize harmonize --in s.gsf --ref-seq hg38.fa.gz --out s.gsf
gwaslab harmonize harmonize --in s.gsf --ref-seq hg38.fa.gz \
    --ref-infer 1kg_eas_hg38.vcf.gz --ref-alt-freq AF \
    --ref-rsid-vcf dbsnp.vcf.gz --threads 4 --out s.gsf
gwaslab harmonize assign-rsid --in s.gsf --ref-path dbsnp.vcf.gz --out s.gsf
gwaslab harmonize rsid-to-chrpos --in s.gsf --ref-path dbsnp.vcf.gz --out s.gsf
gwaslab run harmonize-standard --in raw.tsv --set ref_seq=hg38.fa.gz --set ref_rsid_vcf=dbsnp.vcf.gz --out-dir out/
```

Reference VCF lookups use `bcftools`, which must be on `PATH`.

### Genome build and liftover

```bash
gwaslab ops infer-build --in s.gsf --out s.gsf                         # detect hg19/hg38 from HapMap3 SNPs
gwaslab qc set-build --in s.gsf --build 19 --out s.gsf
gwaslab harmonize liftover --in s.gsf --to-build 38 --out s.gsf        # from the build in meta
gwaslab harmonize liftover --in s.gsf --from-build 19 --to-build 38 --remove --out s.gsf
gwaslab run liftover --in raw.tsv --set from_build=19 --set to_build=38 --out-dir lifted/
```

### Format conversion

```bash
gwaslab list formats
gwaslab reference check-format --path ldsc                             # column mapping of a format
gwaslab io save --in s.gsf --fmt ldsc --out out/s                      # gzipped by default
gwaslab io save --in s.gsf --fmt gwaslab --tab-fmt csv --no-gzip --out out/s
gwaslab io save --in s.gsf --fmt vcf --bgzip --tabix --out out/s
gwaslab io save --in s.gsf --fmt ssf --out out/s
gwaslab io save --in s.gsf --fmt ldsc --hapmap3 --exclude-hla --out out/s
gwaslab run format-convert --in raw.tsv --set to_fmt=ldsc --out-dir out/
gwaslab run ldsc-munge --in raw.tsv --set build=19 --out-dir ldsc/
```

### Lead and novel loci

```bash
gwaslab ops get-lead --in s.gsf --sig-level 5e-8 --window-kb 500 --out leads.tsv
gwaslab analysis get-novel --in s.gsf --known-path known_loci.tsv --out novel.tsv
gwaslab analysis get-novel --in s.gsf --efo EFO_0001360 --only-novel --out novel.tsv   # GWAS Catalog (network)
gwaslab run lead-and-novel --in raw.tsv --set known_path=known_loci.tsv --out-dir loci/
```

### Plots

```bash
gwaslab viz plot-manhattan --in s.gsf --out manhattan.png
gwaslab viz plot-qq --in s.gsf --out qq.png
gwaslab viz plot-mqq --in s.gsf --sig-level 1e-5 --out mqq.pdf
gwaslab viz plot-region --in s.gsf --region 7:126253550-128253550 --ld-vcf 1kg_eas_hg19.vcf.gz --out region.png
gwaslab viz plot-manhattan --in s.gsf --style-overrides '{"ylim": [0, 50]}' --out manhattan.png
gwaslab run plot-standard --in raw.tsv --out-dir plots/
```

### QC report

```bash
gwaslab viz report --in s.gsf --out report.html \
    --regional-plot-kwargs '{"ld_vcf": "1kg_eas_hg19.vcf.gz"}'
gwaslab run report --in raw.tsv --out-dir report/
```

### Configuration and reference data

```bash
gwaslab version
gwaslab config get-default-directory
gwaslab config set-default-directory --dir-path /data/gwaslab      # persisted in ~/.gwaslab/settings.json
gwaslab list refs                                                  # downloaded reference files
gwaslab reference check-available-ref                              # reference catalog
gwaslab reference get-path --name 1kg_eas_hg19
gwaslab reference download-ref --name 1kg_eas_hg19                 # large download; network
gwaslab reference add-local-data --keyword my_panel --local-path /data/panel.vcf.gz
gwaslab reference remove-local-record --keyword my_panel
gwaslab reference download-sumstats --accession GCST90270926 --directory downloads/
gwaslab reference update-formatbook
```

## Pipelines

A pipeline is a YAML file of ops run in memory, in order, with substitution from `params`,
`inputs` and `out_dir`. The whole file is validated before the first step.

```yaml
pipeline: my-qc
version: 1
description: QC, harmonize, plot, save.
params:
  ref_seq:   {type: path, required: true}
  sig_level: {type: float, default: 5.0e-8}
inputs:
  sumstats: {kind: sumstats, fmt: auto}
steps:
  - op: qc.basic_check
    remove: true
    checkpoint: true
  - op: harmonize.harmonize
    basic_check: false
    ref_seq: ${ref_seq}
    checkpoint: true
  - op: viz.plot_mqq
    sig_level: ${sig_level}
    out: ${out_dir}/mqq.png
  - op: io.save
    fmt: gsf
    out: ${out_dir}/harmonized.gsf
```

```bash
gwaslab run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/ --dry-run
gwaslab run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/
gwaslab run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/ --resume   # restart from the last checkpoint
```

An input can pass further `io.load` parameters in `load`, e.g.
`sumstats: {kind: sumstats, fmt: auto, load: {build: "19", other: [INFO]}}`; `io history
--as-pipeline` writes the parameters of the original load there.

`run` writes `<out_dir>/run.json` after every step and a GSF checkpoint after steps with
`checkpoint: true`. With several inputs, name them: `--in sumstats=raw.tsv`.

### From a chain of commands to a pipeline

Every op records a step in the GSF. Turn an exploratory chain into a reproducible pipeline:

```bash
gwaslab io history --in s.gsf                              # step records as JSON
gwaslab io history --in s.gsf --as-pipeline steps.yaml     # the same steps as a pipeline
gwaslab run steps.yaml --in raw.tsv --out-dir replay/      # replay from the original input
```

## Migrating from the v4 CLI

| v4 | v5 |
|---|---|
| `gwaslab --input f --fmt auto --qc --remove --remove-dup --out o --to-fmt gwaslab` | `gwaslab io load --path f --fmt auto --out s.gsf`; `gwaslab qc basic-check --in s.gsf --remove --remove-dup --out s.gsf`; `gwaslab io save --in s.gsf --fmt gwaslab --out o` — or `gwaslab run qc-standard --in f --out-dir DIR` |
| `--harmonize --ref-seq FA --ref-rsid-vcf VCF --ref-infer VCF` | `gwaslab harmonize harmonize --in s.gsf --ref-seq FA --ref-rsid-vcf VCF --ref-infer VCF --out s.gsf` |
| `--liftover 19 38` | `gwaslab harmonize liftover --in s.gsf --from-build 19 --to-build 38 --out s.gsf` |
| `--infer-build` | `gwaslab ops infer-build --in s.gsf --out s.gsf` |
| `--to-fmt ldsc --bgzip --tabix --hapmap3` | `gwaslab io save --in s.gsf --fmt ldsc --bgzip --tabix --hapmap3 --out o` |
| `--fill P MAF` | `gwaslab qc fill-data --in s.gsf --cols P MAF --out s.gsf` |
| `--extract ids.txt` / `--exclude ids.txt` | `gwaslab ops search --variant-ids ...` / `gwaslab ops filter-value --expr "SNPID NOT IN (...)"` |
| `--extract-bed` / `--exclude-bed` | `gwaslab ops filter-region --bed f.bed [--no-keep]` |
| `--chr 1 2`, `--maf 0.01`, `--mac 20` | `gwaslab ops filter-value --expr "CHR IN (1, 2) AND MAF >= 0.01 AND 2 * N * MAF >= 20"` |
| `--snps-only` | `gwaslab ops filter-variants --kind snp` |
| `--plot mqq` / `manhattan` / `qq` / `regional` | `gwaslab viz plot-mqq` / `plot-manhattan` / `plot-qq` / `plot-region --region CHR:START-END` |
| `--get lead` / `--get novel --efo ...` | `gwaslab ops get-lead` / `gwaslab analysis get-novel --efo ...` |
| `gwaslab report --input f ...` | `gwaslab viz report --in s.gsf --out r.html` or `gwaslab run report` |
| `gwaslab version` | `gwaslab version` (now JSON) |
| `gwaslab config`, `gwaslab path KEY` | `gwaslab config get-default-directory`, `gwaslab reference get-path --name KEY` |
| `gwaslab formatbook list` / `show NAME` / `update` | `gwaslab list formats` / `gwaslab reference check-format --path NAME` / `gwaslab reference update-formatbook` |
| `gwaslab list ref` | `gwaslab list refs`, `gwaslab reference check-available-ref` |
| `gwaslab ref add` / `ref remove` | `gwaslab reference add-local-data` / `remove-local-record` |
| `gwaslab download-ref` / `download-sumstats` | `gwaslab reference download-ref --name` / `download-sumstats --accession` |

Runnable examples of every row are in `examples/10_cli/` and `examples/11_report/`; see
[CLI workflow examples](CLIWorkflowExamples.md).

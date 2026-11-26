# Command Line Interface (CLI)

GWASLab v5 has one command grammar. Every capability is an **op** run as
`gwaslab <group> <op>`; fixed workflows are **pipelines** run as `gwaslab-agent run <pipeline>`.
Use the [operation catalog](reference/explorer.md) to find a task and see its Python and CLI calls.
Each operation has a stable ID used by pipelines and execution results.

```
gwaslab <group> <op> [--in PATH]... [--out PATH] [op params] [global flags]
gwaslab-agent run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume]
gwaslab-agent list ops|topics|pipelines|formats|refs|styles
gwaslab-agent search [QUERY] [--topic TOPIC] [--input none|sumstats|multi]
gwaslab-agent describe <op-id> | <group> <op> | <pipeline>
gwaslab-agent version
gwaslab-agent dev manifest|skill-ref|docs [--check] [--root DIR]
gwaslab-agent dev structure [--check | --write-baseline] [--root DIR]
gwaslab-agent dev check [--root DIR] | audit OP_ID [--no-run] [--root DIR]
```

`gwaslab-agent dev` commands are for maintainers and run from the repository root; without
`--check` they write generated files and refuse a root that has no `docs/` folder (exit 2).

Commands are grouped by task, including `qc`, `loci`, `plot`, `finemap`, `heritability`,
`cross-trait`, `prs`, and `phenotype`. File readers stay in `io`, the group of their op
ID: `gwaslab-agent io read-ldsc --path h2.log` (op `io.read_ldsc`, Python
`gl.io.read_table(path, format="ldsc")`). The task-group spellings used before, such as
`gwaslab-agent heritability read-ldsc`, still run as aliases. For individual-level sample tables, see the
[phenotype command guide](guides/analysis/phenotype-processing.md). See
[built-in pipelines](reference/pipelines.md) for multi-step workflows.

!!! warning "The v4 flag CLI was removed"
    `gwaslab-agent --input ... --qc ...` and the other v4 flag invocations exit with code 2 and a
    JSON `UsageError` pointing to `gwaslab-agent list pipelines` and `gwaslab-agent list ops`. See
    [Migrating from the v4 CLI](#migrating-from-the-v4-cli).

## Quick start

```bash
# Read a raw file directly for a single task
gwaslab-agent plot manhattan --in sumstats.tsv.gz --input-format auto --input-build 19 --out manhattan.png

# Save GSF to retain metadata and continue with additional operations
gwaslab-agent qc check --in sumstats.tsv.gz --input-build 19 --remove --remove-dup --out s.gsf
gwaslab-agent harmonize apply --in s.gsf --ref-seq hg19.fa.gz --ref-rsid-vcf dbsnp.vcf.gz --out aligned.gsf
gwaslab-agent loci lead --in aligned.gsf --sig-level 5e-8 --window-kb 500 --out leads.tsv
gwaslab-agent plot mqq --in aligned.gsf --out mqq.png

# 3. Export
gwaslab-agent io save --in aligned.gsf --fmt ldsc --out s_ldsc

# Or the same kind of work as one built-in pipeline
gwaslab-agent run harmonize-standard --in sumstats.tsv.gz --set ref_seq=hg19.fa.gz --out-dir out/
```

## Inputs and outputs

- Single-study commands accept a raw table or GSF through `--in`. For a raw table,
  select a Formatbook entry with `--input-format` (default `auto`), supply the build with
  `--input-build` (default unknown), or choose a layout with `--input-table-format tsv|csv|parquet`.
  Use `io load` for custom column mapping or files split by chromosome.
- Multi-study commands take one multi-study GSF or several single-study GSFs;
  `io load-multi` combines raw tables. GSF inputs carry their own metadata.
- Ops whose output is `sumstats` write a GSF to `--out` (the input file may be overwritten);
  another suffix is replaced by `.gsf`, and `outputs.out` in the result gives the file written.
  Tables (`.tsv`, `.tsv.gz`, `.parquet`), figures (format from the extension) and other files
  are written to the op's `--out`.
- `io save --fmt NAME --out PREFIX` writes `PREFIX.<fmt>.tsv.gz` (or `.vcf.gz`, ...) plus a log.
- `none` or `null` sets an optional parameter to None. Choices are matched without regard to
  case (`--mode z` is `Z`).

## Discovering ops

```bash
gwaslab-agent list topics
gwaslab-agent search "lead variants" --topic select --input sumstats
gwaslab-agent describe ops.get_lead
gwaslab-agent describe loci lead
gwaslab-agent list ops
gwaslab-agent list pipelines
gwaslab-agent describe harmonize-standard
gwaslab-agent loci --help
```

The corresponding Python queries return the same records.

```python
import gwaslab_agent as gl

matches = gl.catalog.search("lead variants", topic="select", input="sumstats")
op = gl.catalog.describe("ops.get_lead")
```

Operation queries read the packaged catalog. Use `describe` for Python and CLI parameter
schemas, input and output types, requirements and example links.

## Global flags

| Flag | Meaning |
|---|---|
| `--quiet` | no log on stderr |
| `--log PATH` | also write the log to a file (its folder must exist; the log is written when the op fails too, and with `--quiet`) |
| `--threads N` | worker threads: sets `POLARS_MAX_THREADS` before `gwaslab` is imported and is passed to ops that take a `threads` parameter (`gwaslab-agent run` sets a pipeline's `threads` param, when it declares one) |
| `--dry-run` | resolve the op call or pipeline steps and check the existence of `--in` paths without executing; a missing input is an `InputError` (exit 3), as in a real run |

`--out` (and `run --out-dir`) is checked before anything runs: its folder, or the nearest
existing folder above it, must be a writable folder, else `UsageError` (exit 2); missing
folders below it are created. A failure while writing outputs is also a `UsageError`.
List parameters (`nargs +`) accept repeated flags: `--cols P --cols MAF` is `--cols P MAF`.

Verify paths passed as op parameters, such as `io.load --path`, and check actual
columns, tools, extras and reference data separately before running.

## Machine contract

Every invocation prints **exactly one JSON object** on stdout; the log goes to stderr.
The exceptions are help: `gwaslab`, `gwaslab-agent --help` and `gwaslab <group> [<op>] --help`
print usage on stderr, nothing on stdout, and exit 0. The JSON is strict: a non-finite
number (`NaN`, `inf`) or a missing value is written as `null`.

```json
{"op": "qc.basic_check", "status": "ok", "outputs": {"out": "s.gsf"},
 "value": null, "summary": {"rows_in": 63, "rows_out": 20}, "warnings": [], "elapsed_s": 3.0}
```

`summary.rows_in` is the number of variants in the input; `rows_out` is the number of rows
of the output: the sumstats after the op, or the returned table for table ops such as
`ops get-lead`.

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
| 130 | `Interrupted` | stopped with Ctrl-C (`KeyboardInterrupt`) |

An op that calls `sys.exit(n)` gives a `SystemExit` error (exit 1); `sys.exit(0)` is success
with `value: null`. A failed `gwaslab-agent run` also carries `pipeline`, the step records so far in
`steps` (the failed one with its `error`) and `failed_step`, the index of that step.

## Common tasks

### Quality control

```bash
gwaslab-agent qc check --in s.gsf --out checked.gsf                    # fix and normalize; sanity checks may drop rows
gwaslab-agent qc check --in s.gsf --remove --remove-dup --out s.gsf    # drop bad and duplicated variants
gwaslab-agent qc fix-chr --in s.gsf --out s.gsf                              # single fix steps
gwaslab-agent qc fix-pos --in s.gsf --out s.gsf
gwaslab-agent qc remove-dup --in s.gsf --mode md --out s.gsf
gwaslab-agent run qc-standard --in raw.tsv --out-dir qc/                     # pipeline: QC, save GSF
```

### Fill missing statistics

```bash
gwaslab-agent qc fill-data --in s.gsf --cols P --out s.gsf                   # MLOG10P -> P
gwaslab-agent qc fill-data --in s.gsf --cols MAF --out s.gsf                 # EAF -> MAF
gwaslab-agent qc fill-data --in s.gsf --cols P_MANTISSA P_EXPONENT --out s.gsf
gwaslab-agent qc fill-data --in s.gsf --cols P --overwrite --out s.gsf
```

See [Data conversion](Conversion.md) for the formulas.

### Filters

Value filters use SQL syntax.

```bash
gwaslab-agent loci filter-value --in s.gsf --expr "CHR IN (1, 2) AND MAF >= 0.01" --out s.gsf
gwaslab-agent loci filter-value --in s.gsf --expr "SNPID NOT IN ('1:100_A_G', '2:300_C_T')" --out s.gsf
gwaslab-agent loci search --in s.gsf --variant-ids rs123 1:100_A_G --out s.gsf           # keep listed variants
gwaslab-agent loci filter-region --in s.gsf --region 7:126253550-128253550 --out s.gsf
gwaslab-agent loci filter-region --in s.gsf --bed regions.bed --no-keep --out s.gsf       # drop BED regions
gwaslab-agent loci filter-variants --in s.gsf --kind hapmap3 --out s.gsf                  # snp|indel|palindromic|hla|hapmap3
gwaslab-agent loci filter-variants --in s.gsf --kind hla --no-keep --out s.gsf
gwaslab-agent loci filter-flanking --in s.gsf --variant-ids rs123 --window-kb 500 --out s.gsf
```

### Harmonization

```bash
gwaslab-agent harmonize apply --in s.gsf --ref-seq hg38.fa.gz --out s.gsf
gwaslab-agent harmonize apply --in s.gsf --ref-seq hg38.fa.gz \
    --ref-infer 1kg_eas_hg38.vcf.gz --ref-alt-freq AF \
    --ref-rsid-vcf dbsnp.vcf.gz --threads 4 --out s.gsf
gwaslab-agent harmonize assign-rsid --in s.gsf --ref-path dbsnp.vcf.gz --out s.gsf
gwaslab-agent harmonize rsid-to-chrpos --in s.gsf --ref-path dbsnp.vcf.gz --out s.gsf
gwaslab-agent run harmonize-standard --in raw.tsv --set ref_seq=hg38.fa.gz --set ref_rsid_vcf=dbsnp.vcf.gz --out-dir out/
```

Reference VCF lookups use `bcftools`, which must be on `PATH`.

### Genome build and liftover

```bash
gwaslab-agent harmonize infer-build --in s.gsf --out s.gsf                         # detect hg19/hg38 from HapMap3 SNPs
gwaslab-agent harmonize set-build --in s.gsf --build 19 --out s.gsf
gwaslab-agent harmonize liftover --in s.gsf --to-build 38 --out s.gsf        # from the build in meta
gwaslab-agent harmonize liftover --in s.gsf --from-build 19 --to-build 38 --remove --out s.gsf
gwaslab-agent run liftover --in raw.tsv --set from_build=19 --set to_build=38 --out-dir lifted/
```

### Format conversion

```bash
gwaslab-agent list formats
gwaslab-agent reference check-format --path ldsc                             # column mapping of a format
gwaslab-agent io save --in s.gsf --fmt ldsc --out out/s                      # gzipped by default
gwaslab-agent io save --in s.gsf --fmt gwaslab --tab-fmt csv --no-gzip --out out/s
gwaslab-agent io save --in s.gsf --fmt vcf --bgzip --tabix --out out/s
gwaslab-agent io save --in s.gsf --fmt ssf --out out/s
gwaslab-agent io save --in s.gsf --fmt ldsc --hapmap3 --exclude-hla --out out/s
gwaslab-agent run format-convert --in raw.tsv --set to_fmt=ldsc --out-dir out/
gwaslab-agent run ldsc-munge --in raw.tsv --set build=19 --out-dir ldsc/
```

### Lead and novel loci

```bash
gwaslab-agent loci lead --in s.gsf --sig-level 5e-8 --window-kb 500 --out leads.tsv
gwaslab-agent annotation get-novel --in s.gsf --known-path known_loci.tsv --out novel.tsv
gwaslab-agent run lead-and-novel --in raw.tsv --set known_path=known_loci.tsv --out-dir loci/
```

To build `known_loci.tsv` from GWAS Catalog associations, follow the
[GWAS Catalog query and validation workflow](GWASCatalogAPI.md).

### Plots

```bash
gwaslab-agent plot manhattan --in s.gsf --out manhattan.png
gwaslab-agent plot qq --in s.gsf --out qq.png
gwaslab-agent plot mqq --in s.gsf --sig-level 1e-5 --out mqq.pdf
gwaslab-agent plot region --in s.gsf --region 7:126253550-128253550 --ld-vcf 1kg_eas_hg19.vcf.gz --out region.png
gwaslab-agent plot manhattan --in s.gsf --style-overrides '{"axes.ylim": [0, 50]}' --out manhattan.png
gwaslab-agent run plot-standard --in raw.tsv --out-dir plots/
```

### QC report

```bash
gwaslab-agent plot report --in s.gsf --out report.html \
    --regional-plot-kwargs '{"ld_vcf": "1kg_eas_hg19.vcf.gz"}'
gwaslab-agent run report --in raw.tsv --out-dir report/
```

### Configuration and reference data

```bash
gwaslab-agent version
gwaslab-agent config get-default-directory
gwaslab-agent config set-default-directory --dir-path /data/gwaslab      # persisted in ~/.gwaslab_agent/settings.json
gwaslab-agent list refs                                                  # registered local datasets
gwaslab-agent list refs --kind pgs --source pgs_catalog                   # PGS Catalog scoring files
gwaslab-agent reference check-available-ref                              # reference catalog
gwaslab-agent reference get-path --name 1kg_eas_hg19
gwaslab-agent reference download-ref --name 1kg_eas_hg19                 # large download; network
gwaslab-agent reference add-local-data --keyword my_panel --local-path /data/panel.vcf.gz
gwaslab-agent reference remove-local-record --keyword my_panel
gwaslab-agent reference download-sumstats --accession GCST90002446 --output-dir downloads/
gwaslab-agent reference download-pgs --accession PGS000001 --build GRCh38 --output-dir downloads/
gwaslab-agent reference download-datasets --accessions GCST90002446 PGS000001 --build GRCh38
gwaslab-agent reference update-formatbook
```

[Catalog version selection, batch results, and local registry](Download.md#download-gwas-studies-and-pgs-scoring-files)

## Pipelines

A pipeline is a YAML file of ops run in memory, in order, with substitution from `params`,
`inputs` and `out_dir`. The file is validated before the first step: its structure, every
op and parameter (names, types, choices, required values), `on`, `checkpoint`, input and
`io.save` formats, and `requires`. Columns an op `needs` are checked after the inputs are
loaded, still before the first step. A malformed file is a usage error (exit 2).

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
gwaslab-agent run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/ --dry-run
gwaslab-agent run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/
gwaslab-agent run my_qc.yaml --in raw.tsv --set ref_seq=hg38.fa.gz --out-dir out/ --resume   # restart from the last checkpoint
```

An input can pass further `io.load` parameters in `load`, e.g.
`sumstats: {kind: sumstats, fmt: auto, load: {build: "19", other: [INFO]}}`; `io history
--as-pipeline` writes the parameters of the original load there.

`run` writes `<out_dir>/run.json` after every step and a GSF checkpoint after steps with
`checkpoint: true`. With several inputs, name them: `--in sumstats=raw.tsv`.

With several inputs every step that reads a study sets `on` (quote it as `"on"` or write it
bare; both read as the key `on`). A single-input op takes one input name and changes that
input in place for later steps. A multi-input op takes a list of two or more names (or one
multi GSF input) and merges them; a later multi-input step whose `on` names the same set of
inputs (in any order) runs on that merged object, so its changes carry forward:

```yaml
inputs:
  a: {kind: sumstats, fmt: auto}
  b: {kind: sumstats, fmt: auto}
steps:
  - op: ops.filter_value_multi
    "on": [a, b]
    expr: "P_1 < 5e-8"
  - op: ops.run_meta_analysis      # meta-analyses only the filtered variants
    "on": [a, b]
    out: ${out_dir}/meta.gsf
```

The merged object is built when the first step on that set runs; single-input steps that
change `a` or `b` after that do not reach it.
See [Resume a pipeline](concepts/intermediate-files.md#resume-a-pipeline) for
the checkpoint layout and the files to keep.

### From a chain of commands to a pipeline

Every op records a step in the GSF. Turn an exploratory chain into a reproducible pipeline:

```bash
gwaslab-agent io history --in s.gsf                              # step records as JSON
gwaslab-agent io history --in s.gsf --as-pipeline steps.yaml     # the same steps as a pipeline
gwaslab-agent run steps.yaml --in raw.tsv --out-dir replay/      # replay from the original input
```

The result reports the file in `outputs` (`{"as_pipeline": "steps.yaml"}`). When no recorded
step can be replayed (for example a GSF with only its load step), nothing is written and the
command is a `UsageError` (exit 2), since `gwaslab-agent run` needs at least one step.

Path parameters are recorded as absolute paths, so the pipeline runs from any directory;
an `out` parameter becomes `${out_dir}/<file name>`, so the replay writes into its output
directory. Numpy numbers and pandas Series are recorded as plain values. Only `s[...] = ...`
and assigning `s.data` record a change made outside an op (a `manual_edit`); an in-place edit
such as `s.data.loc[...] = ...` is not recorded, and a replay gives the table without it.
The pipeline stops before a `manual_edit` or a step with a parameter value that has no plain
form (a DataFrame, an object); its `description` names that step.

## Migrating from the v4 CLI

| v4 | v5 |
|---|---|
| `gwaslab-agent --input f --fmt auto --qc --remove --remove-dup --out o --to-fmt gwaslab` | `gwaslab-agent io load --path f --fmt auto --out s.gsf`; `gwaslab-agent qc check --in s.gsf --remove --remove-dup --out s.gsf`; `gwaslab-agent io save --in s.gsf --fmt gwaslab --out o` — or `gwaslab-agent run qc-standard --in f --out-dir DIR` |
| `--harmonize --ref-seq FA --ref-rsid-vcf VCF --ref-infer VCF` | `gwaslab-agent harmonize apply --in s.gsf --ref-seq FA --ref-rsid-vcf VCF --ref-infer VCF --out s.gsf` |
| `--liftover 19 38` | `gwaslab-agent harmonize liftover --in s.gsf --from-build 19 --to-build 38 --out s.gsf` |
| `--infer-build` | `gwaslab-agent harmonize infer-build --in s.gsf --out s.gsf` |
| `--to-fmt ldsc --bgzip --tabix --hapmap3` | `gwaslab-agent io save --in s.gsf --fmt ldsc --bgzip --tabix --hapmap3 --out o` |
| `--fill P MAF` | `gwaslab-agent qc fill-data --in s.gsf --cols P MAF --out s.gsf` |
| `--extract ids.txt` / `--exclude ids.txt` | `gwaslab-agent loci search --variant-ids ...` / `gwaslab-agent loci filter-value --expr "SNPID NOT IN (...)"` |
| `--extract-bed` / `--exclude-bed` | `gwaslab-agent loci filter-region --bed f.bed [--no-keep]` |
| `--chr 1 2`, `--maf 0.01`, `--mac 20` | `gwaslab-agent loci filter-value --expr "CHR IN (1, 2) AND MAF >= 0.01 AND 2 * N * MAF >= 20"` |
| `--snps-only` | `gwaslab-agent loci filter-variants --kind snp` |
| `--plot mqq` / `manhattan` / `qq` / `regional` | `gwaslab-agent plot mqq` / `plot manhattan` / `plot qq` / `plot region --region CHR:START-END` |
| `--get lead` / `--get novel --efo ...` | `gwaslab-agent loci lead` / `gwaslab-agent annotation get-novel --efo ...` |
| `gwaslab report --input f ...` | `gwaslab-agent plot report --in s.gsf --out r.html` or `gwaslab-agent run report` |
| `gwaslab-agent version` | `gwaslab-agent version` (now JSON) |
| `gwaslab-agent config`, `gwaslab path KEY` | `gwaslab-agent config get-default-directory`, `gwaslab-agent reference get-path --name KEY` |
| `gwaslab formatbook list` / `show NAME` / `update` | `gwaslab-agent list formats` / `gwaslab-agent reference check-format --path NAME` / `gwaslab-agent reference update-formatbook` |
| `gwaslab-agent list ref` | `gwaslab-agent list refs`, `gwaslab-agent reference check-available-ref` |
| `gwaslab ref add` / `ref remove` | `gwaslab-agent reference add-local-data` / `remove-local-record` |
| `gwaslab download-ref` / `download-sumstats` | `gwaslab-agent reference download-ref --name` / `download-sumstats --accession` |

Runnable examples of every row are in `examples/10_cli/` and `examples/11_report/`; see
[CLI workflow examples](CLIWorkflowExamples.md).

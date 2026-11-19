---
name: gwaslab
description: Run GWAS summary-statistics work with the GWASLab v5 CLI - loading and converting sumstats formats, QC, harmonisation, rsID assignment, liftover, lead/novel loci, LDSC, fine-mapping, colocalisation, MR, meta-analysis and plots (Manhattan, QQ, regional, Miami, forest). Use whenever a task involves GWAS summary statistics files or the gwaslab package, even if GWASLab is not named.
---

# GWASLab (v5 CLI)

Every GWASLab capability is an op, run as `gwaslab <group> <op>`. Fixed workflows are
pipelines, run as `gwaslab run <pipeline>`. Python calls the same ops with the same names
and parameters. Requires gwaslab >= 5.0.

## Procedure

1. **Check the install.**
   ```bash
   gwaslab version
   gwaslab config get-default-directory
   ```
   If `gwaslab version` prints 4.x, stop: this skill does not apply to v4.
2. **Find the op or pipeline.** Prefer a built-in pipeline when the task matches one.
   ```bash
   gwaslab list pipelines
   gwaslab list ops
   gwaslab describe qc.basic_check
   ```
   `describe` prints JSON: parameters with type, default, required, choices; `needs`
   (columns that must exist); `produces`; `requires` (tools, extras, references, network).
   Read it, or `references/ops.md`, instead of guessing parameter names. Never use
   `--help` text for parameter names.
3. **Validate before running.** Add `--dry-run` to the real command. It checks inputs,
   parameters, `needs` and `requires` and runs nothing.
4. **Run.** stdout is exactly one JSON object; logs are on stderr. Use `--quiet` to drop the
   log, `--log run.log` to keep it.
5. **Read the result and the exit code.** On error, `error.hint.command`, when present, is
   the command that fixes the problem; run it (after `--dry-run`) and retry.

   | Exit | Meaning | Action |
   |---|---|---|
   | 0 | ok | use `outputs` / `value` from the JSON |
   | 2 | usage error | fix the command; re-read `describe` |
   | 3 | input error | file missing or wrong `--fmt`, or a needed column is absent; follow `hint` |
   | 4 | dependency missing | install the tool/extra or download the reference (`gwaslab reference download-ref ...`); ask the user before downloading large references |
   | 5 | op failed on valid input | read `summary` and the log; often parameters filter everything out |
   | 1 | bug | report with the command and log |

## Data flow

- The interchange format is GSF (`.gsf`): parquet data plus meta (build, STATUS, step
  history, log). Load raw text once, keep `.gsf` between steps, export at the end.
- `--in` takes GSF only. Raw files enter through
  `gwaslab io load --path FILE --fmt NAME --out s.gsf`; `NAME` is a formatbook entry
  (`gwaslab list formats`) or `auto`. Unknown layout: inspect the header and pick the
  closest format; never rewrite columns in shell.
- Column names: `references/columns.md` lists the reserved columns with their `load`
  keyword, dtype, range and what changes on an EA/NEA swap. Keep other columns with
  `other=`; do not invent reserved-looking names.
- Ops with output `sumstats` modify the data and write `--out` (GSF). Tables, figures and
  tool outputs go to the op's own `--out`; the extension picks the file type.
- Multiple studies: merge once with
  `gwaslab multi merge --in a.gsf --in b.gsf --out ab.gsf` and reuse `ab.gsf`, or pass one
  `--in` per study to a multi op. Pairwise ops (coloc, MR, Miami plot) need exactly two
  studies.
- Large inputs: put several steps in one pipeline instead of chaining CLI calls; set
  `--threads N`. Long pipelines: mark steps `checkpoint: true` and continue an interrupted
  run with `--resume`.
- Genome build matters for harmonisation, liftover, gene annotation and plots. If the build
  is unknown, run `gwaslab ops infer-build` first.
- Reproduce or hand over an exploratory chain:
  `gwaslab io history --in s.gsf --as-pipeline steps.yaml`, then `gwaslab run steps.yaml`.

## Common chain

```bash
gwaslab io load --path raw.tsv.gz --fmt regenie --out s.gsf
gwaslab qc basic-check --in s.gsf --remove --out s.gsf
gwaslab harmonize harmonize --in s.gsf --ref-seq hg38.fa --ref-rsid-vcf dbsnp.vcf.gz --out s.gsf
gwaslab ops get-lead --in s.gsf --sig-level 5e-8 --window-kb 500 --out leads.tsv
gwaslab viz plot-mqq --in s.gsf --out mqq.png
gwaslab io save --in s.gsf --fmt ldsc --out s.ldsc.tsv.gz
```

Same thing as one pipeline:

```bash
gwaslab run harmonize-standard --in sumstats=raw.tsv.gz --out-dir out --set sumstats_fmt=regenie --set ref_seq=hg38.fa --set ref_rsid_vcf=dbsnp.vcf.gz
```

## Task map

Confirm exact names with `gwaslab describe`; this table only points to the right op.
For a task listed in `references/tasks/index.md`, read its guide first: it has worked
commands, prerequisites, the options that matter and fixes for common errors.

| Task | Op or pipeline |
|---|---|
| read any format / write any format | `io.load`, `io.save`; pipeline `format-convert` |
| standard QC | `qc.basic_check`; pipeline `qc-standard` |
| fix specific columns | `qc.fix_id`, `qc.fix_chr`, `qc.fix_pos`, `qc.fix_allele`, `qc.remove_dup` |
| fill missing statistics (P, MLOG10P, Z, BETA, SE, OR, EAF from MAF) | `qc.fill_data --cols ...` |
| infer genome build | `ops.infer_build` |
| align to reference, flip/strand | `harmonize.harmonize`; pipeline `harmonize-standard` |
| align to another study | `harmonize.align_to_template` |
| rsID ↔ CHR:POS | `harmonize.assign_rsid`, `harmonize.rsid_to_chrpos` |
| liftover | `harmonize.liftover`; pipeline `liftover` |
| allele-frequency checks | `harmonize.check_af`, `harmonize.infer_af` |
| filter by values | `ops.filter_value --expr "P < 5e-8 AND CHR = 6"` (SQL WHERE; exclude with `NOT (...)`) |
| filter by region | `ops.filter_region --region 6:25000000-34000000` or `--bed file.bed`; `--no-keep` excludes |
| filter around variants | `ops.filter_flanking --variant-ids rs123 --window-kb 500` |
| SNPs / indels / palindromic / HLA / HapMap3 | `ops.filter_variants --kind hapmap3` (`--no-keep` excludes) |
| lead / top loci | `ops.get_lead`, `ops.get_top`; pipeline `lead-and-novel` |
| novel loci (GWAS Catalog) | `analysis.get_novel` (needs network) |
| gene names next to variants | `ops.annotate_genes` |
| lambda GC, effective N | `ops.get_gc`, `ops.get_ess` |
| LDSC h2 / rg | `analysis.estimate_h2_by_ldsc`, `analysis.estimate_rg_by_ldsc`; pipeline `ldsc-munge` |
| clumping, LD matrix, proxies | `analysis.clump`, `analysis.calculate_ld_matrix`, `analysis.get_proxy` |
| fine-mapping | `ops.run_abf_finemapping`, `analysis.run_susie_rss` |
| colocalisation, MR (2 studies) | `analysis.run_coloc_susie`, `analysis.run_two_sample_mr` |
| meta-analysis (N studies) | `ops.run_meta_analysis` |
| Manhattan / QQ / both | `viz.plot_manhattan`, `viz.plot_qq`, `viz.plot_mqq`; pipeline `plot-standard` |
| regional plot with LD and genes | `viz.plot_region` (`--region`, `--ld-vcf`, `--gtf`) |
| two-study plots | `viz.plot_miami`, `viz.plot_compare_effect`, `viz.plot_compare_af` |
| N-study plots | `viz.plot_stacked`, `viz.plot_effect_multi` |
| custom multi-panel figure | `viz.plot_panels --layout panels.yaml` |
| QC report | pipeline `report` |
| references: list, download, register | `gwaslab list refs`, `gwaslab reference download-ref`, `gwaslab reference add-local-data` |

## Plots

- One op per plot type; no `mode` parameter.
- All plots share one theme, `gwaslab` (GWASLab v4 colours, Arial 7–8 pt, editable vector
  text). Pick width with `--style-overrides '{"figure.width": "double"}'` (`single` 89 mm,
  `onehalf`, `double` 183 mm); for slides, raise `font.size`, `font.label_size` and
  `labels.fontsize` the same way. Keep the same overrides for every figure in one paper.
- Content parameters (`region`, `sig_level`, `highlight`, `anno`, ...) are op parameters.
  Appearance is `--style-overrides '{"scatter.size": 4, "figure.width": "double"}'`
  (dotted keys; unknown keys or wrong types exit 2). `gwaslab describe viz.plot_region` lists
  an op's parameters (its `style_overrides` entry names the style sections it reads);
  `--style lab.yaml` applies a theme file that overrides some keys; every style key is in
  `docs/reference/viz.md`.
- Legends sit outside the plot (above, left-aligned; right of a panel with another above).
  Move them with `legend.position` (`above`, `right`, `below`, `inside`, `none`), drop one
  with `legend.hide: [maf]`; on a returned Figure, `gwaslab.viz.layers.legend.find_keys(fig)`
  maps legend names to matplotlib `Legend` objects (`gid` `gl-key:<name>`).
- `--anno GENENAME` needs a `GENENAME` column: run `ops.annotate_genes` first.
- Plots never fix data. A missing column is exit 3 with a `hint`; run the hinted op.

## Python

Same ops, same parameter names (`-` in CLI flags becomes `_`):

```python
import gwaslab as gl

ss = gl.load("raw.tsv.gz", fmt="regenie")
ss.basic_check(remove=True).harmonize(ref_seq="hg38.fa", ref_rsid_vcf="dbsnp.vcf.gz")
leads = ss.get_lead(sig_level=5e-8, window_kb=500)
ss.plot_mqq(out="mqq.png")
gl.run("harmonize-standard", inputs={"sumstats": ss}, params={"ref_seq": "hg38.fa"}, out_dir="out/")
```

Ops modify `ss`; call `ss.copy()` first to keep the original (cheap). Use Python when the
result feeds further Python code; use the CLI otherwise.

## Do not

- Do not edit sumstats with `awk`/`sed`/pandas before loading; use `--fmt` and QC ops.
- Do not pass v4 flags (`gwaslab --input ... --qc`); they exit with code 2.
- Do not load with the v4 form `gl.Sumstats(path, fmt=...)`, even if an example in the repo
  does; use `gl.load(path, fmt=...)`.
- Do not save with the v4 names `to_format` / `to_gsf` / `to_pickle` on one study; use
  `save(fmt=..., out=...)` (`fmt="gsf"` for a checkpoint). Several studies (`SumstatsMulti`)
  have no `save`: write them with `m.to_gsf("name")`.
- Do not download references without the user's agreement; they can be tens of GB.
- Do not parse the stderr log for results; use the stdout JSON.

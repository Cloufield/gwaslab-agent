---
title: Intermediate files
summary: Save GWASLab data and pass it between Python, CLI and pipeline steps.
---

# Intermediate files

Use these files to resume a run, reuse a reference, or pass an analysis input to
another GWASLab command. Each row shows what to save and how to reopen it.

| File | What it carries | Write it | Read it | Keep together |
|---|---|---|---|---|
| [GSF](#gsf-and-pipeline-checkpoints) | One study or an aligned set of studies | `study.save(fmt="gsf", out=...)` or `multi.to_gsf(...)` | `gl.load()`, `gl.load_gsf()` or `gl.load_multi()` | The file or the entire partition directory |
| [Pipeline checkpoint](#resume-a-pipeline) | The state of the studies after a completed step | `gwaslab-agent run` with `checkpoint: true` in the pipeline | Repeat the run with `--resume` | `run.json` and its referenced files under `checkpoints/` |
| [LD bundle](#ld-bundles) | A reference correlation matrix and its variant order | `io.write_ld()` | `io.read_ld()`, fine-mapping `--ld-bundle`, or SMR `--ld` | The complete `.ld.zip` archive |
| [Locus file list](#fine-mapping-inputs) | Locus summary statistics and LD aligned to the same variants | `gwaslab-agent finemap calculate-ld-matrix` or `gwaslab-agent finemap calculate-ld-matrix-multi` | `gwaslab-agent finemap susie --filelist` or `gwaslab-agent finemap multisusie --filelist` | The `.filelist`, matrix, summary statistics and SNP order files |
| [MR instrument table](#two-sample-mr) | Candidate exposure instrument IDs | `gwaslab-agent loci clump-multi --out instruments.tsv` | `gwaslab-agent analysis run-two-sample-mr --instruments` | The `SNPID` column and the corresponding aligned study pair |
| [MR result tables](#two-sample-mr) | Estimates, sensitivity analyses and optional STROBE-MR evidence | `gwaslab-agent analysis run-two-sample-mr --out` | `pd.read_csv()`; use `sep="\t"` for evidence tables | The returned output paths and the study pair used for the run |
| [Genomic SEM covariance](#genomic-sem) | LDSC covariance matrices and ordered trait names | `gwaslab-agent heritability estimate-gcov-by-ldsc --save-gcov` | `gwaslab-agent heritability fit-sem --gcov` or `run-sem-gwas --gcov` | The JSON and the trait order used to estimate it |
| [PRS scores](#prs-scores) | Individual scores for evaluation | `gwaslab-agent prs calculate-prs --out` or `gwaslab-agent prs score-pgs --out` | `gl.read_prs()` or `gwaslab-agent prs evaluate-prs --data` | `IID`, `FID` when available, and the score columns |
| [Phenotype PCA](#phenotype-pca) | Individual PC scores, loadings, variance and scaling | `gwaslab-agent phenotype pca --out` | `gwaslab-agent phenotype plot-pcs --pca` | The output directory and matching cohort sample IDs |

## GSF and pipeline checkpoints

GWASLab Standard Format (GSF) stores summary statistics in Parquet with
Zstandard compression by default. A single study can be saved as a `.gsf`
file or as a directory partitioned by columns such as `CHR`. The table
carries the variant and analysis columns, including `STATUS` when present.
GWASLab writes [v5 STATUS field codes](../StatusCode.md) by default.

The Parquet schema metadata identifies the format with `gwaslab_format=gsf`
and its version with `gwaslab_version=1.0`. The `gwaslab_full_meta` JSON
carries study information such as the genome build and species. Recorded
operations are stored in `gwaslab_agent.steps` within that JSON.

A multi-study GSF is a single file with one wide table. It stores shared
variant columns such as `SNPID`, `CHR`, `POS`, `EA` and `NEA` and
numbered study columns such as `BETA_1`, `SE_2` and `STATUS_2`. The
metadata records the study order and each study's metadata.

```python
import gwaslab_agent as gl

study = gl.load("study.tsv.gz", fmt="auto", build="19")
study.save(fmt="gsf", out="study.gsf")
study = gl.load("study.gsf")

written = study.save(
    fmt="gsf", out="study_by_chr", partition_cols=["CHR"]
)
chr7 = gl.load_gsf(written["sumstats"], filters="CHR == 7")

pair = gl.load_multi(["study.gsf", "second-study.gsf"])
pair.to_gsf("pair.gsf")
pair = gl.load_multi(["pair.gsf"])
```

On the CLI, one operation's GSF output becomes the next operation's input.

```bash
gwaslab-agent io load --path study.tsv.gz --fmt auto --build 19 \
  --out study.gsf
gwaslab-agent qc check --in study.gsf --out checked.gsf
gwaslab-agent io history --in checked.gsf
```

See the [GSF format specification](../GSF_Format.md) for column selection,
partitioning and metadata, and [Save and export](../guides/load-save/save.md)
for formats used by external tools.

### Resume a pipeline

After a step with `checkpoint: true`, the runner saves the current study
objects as `checkpoints/step<step>.<input>.gsf` in the output directory.
The corresponding step in `run.json` maps each named input to its
checkpoint path under `checkpoint`. A merged object that later multi-input
steps carry forward is saved as `checkpoints/step<step>.<a>+<b>.gsf` and
listed under `checkpoint_multi`. Use the same pipeline, inputs, parameters and output
directory with `--resume` to reload the latest completed checkpoint and
continue at the next step.

`run.json` is rewritten after every step, through a temporary file, so it is
always complete. It records the pipeline name and source, a fingerprint of the
resolved steps and inputs, the run `status` (`running`, `ok` or `error`), the
input paths, `params` (the value of every pipeline parameter used in the run:
`--set` values and defaults), and one entry per step with its status, outputs,
rows in and out, elapsed time and, on failure, the error.

```bash
gwaslab-agent run qc-standard --in study.gsf --out-dir qc-run
gwaslab-agent run qc-standard --in study.gsf --out-dir qc-run --resume
```

See the [CLI pipeline guide](../CLI.md#pipelines) for YAML examples and
checkpoint options.

## LD bundles

A native `.ld.zip` stores a reference LD matrix with its variant order.

| Archive member | Contents |
|---|---|
| `manifest.json` | Bundle version (`1`), statistic (`r` or `r2`), method, counted-allele convention and any recorded metadata sources |
| `variants.parquet` | Ordered variant metadata. Row `i` describes row and column `i` of the matrix. |
| `matrix.npy` or `matrix.npz` | One NumPy dense matrix or SciPy sparse matrix |

Signed `r` records the direction of correlation between the counted
alleles. Squared `r²` records the strength of correlation and discards
its sign. For signed LD, declare the counted allele when importing the
matrix. For example, use `allele_coding="ea"` if it counts `EA` from the
ordered variant table. Include `CHR`, `POS`, `EA` and `NEA` in that table
for downstream variant matching. `CHR` follows GWASLab numbering when the
bundle or a legacy LD map is matched: 1–22, `X`/`23`, `Y`/`24` and
`MT`/`M`/`25`, so `25` means MT, not PLINK's XY. Rows whose `CHR` is not a
chromosome of the species stay unmatched, and their count is logged as a
warning. The counted allele is `EA` for `allele_coding="ea"`, `REF` for
`"ref"` and `ALT` for `"alt"`. Use `ld.subset(indices)` to change the
variant selection or order on both axes and in the table together.

```python
from gwaslab_agent import io

variants = io.read_table("ordered-variants.tsv")
ld = io.read_ld(
    "reference.npy", variants=variants, statistic="r", allele_coding="ea"
)
io.write_ld("reference.ld.zip", ld)
ld = io.read_ld("reference.ld.zip")
```

See [Prepare LD for MultiSuSiE](../GenomicIO.md#prepare-ld-for-multisusie)
and [use signed LD in SMR](../guides/analysis/smr.md#combine-a-qtl-long-table-with-precomputed-signed-ld).

## Fine-mapping inputs

LD preparation exports a tab-separated `.filelist` with one row per locus
for a single study, or one row per locus and study for multi-study runs.
Use the returned `filelist` path for the next step.

| File list field | File or value |
|---|---|
| `LOCUS` or `SNPID` | Locus identifier |
| `STUDY` | Study label |
| `LD_R_MATRIX` | `.ld.gz`, a gzip-compressed square matrix of tab-separated correlations |
| `LOCUS_SUMSTATS` | `.sumstats` or `.sumstats.gz`, with variant IDs, alleles and the available effect statistics |
| `SNPID_LIST` | `.snplist.raw`, one variant ID per line in the order used by the summary statistics and both LD matrix axes |
| `LD_STATISTIC`, `LD_ALLELE_CODING` | Use `r` and `ea` for signed LD aligned to the effect alleles in the summary statistics |
| `SUBSTUDY` | For multi-study files, the study number starting at 1 in input order |

GWASLab writes absolute paths in new file lists. When moving the files,
update those paths or rewrite them relative to the directory containing
the `.filelist`. Keep each matrix, summary statistics file and SNP order
file together and preserve their shared variant order.

Pass the file list to [SuSiE](../tutorial/07-finemap.md) or
[MultiSuSiE](../GenomicIO.md#prepare-ld-for-multisusie) with
`--filelist`. [SuSiE colocalization](../calculations/colocalization.md#gwaslab-implementation)
prepares its own two-study locus files from a reference and applies the
same LD input checks.

## Two-sample MR

Save the aligned pair as a multi-study GSF with study 1 as the exposure
and study 2 as the outcome. The clumping step writes candidate instruments
with a `SNPID` column. MR selects those IDs from the aligned pair and uses
the effect estimates and sample information stored in the GSF.

```bash
gwaslab-agent io merge --in exposure.gsf --in outcome.gsf --out pair.gsf
gwaslab-agent loci clump-multi --in pair.gsf --bfile reference/EUR \
  --backend native --require-outcome --out instruments.tsv
gwaslab-agent analysis run-two-sample-mr --in pair.gsf \
  --instruments instruments.tsv --methods mr_ivw --strobe-mr \
  --out mr-results
```

The returned paths identify the CSV tables by key (`mr`,
`heterogeneity`, `pleiotropy`, `singlesnp`, `leaveoneout` and
`directionality`). Each file ends in its key, for example `.singlesnp`.
With `--strobe-mr`, two TSVs record checklist evidence and the instruments
retained for the analysis.

See the [MR guide](../guides/analysis/mendelian-randomization.md) and
[plotting examples](../tutorial/09-several-studies.md#plot-the-instruments-and-sensitivity-estimates)
for how to use these outputs.

## Other files passed between steps

### Genomic SEM

`estimate-gcov-by-ldsc --save-gcov` writes a JSON file identified by
`"format": "gwaslab-gcov-1"`. It includes the ordered trait names, the
genetic covariance matrix `S`, its sampling covariance `V`, and the LDSC
intercepts `I`. Pass the JSON with `--gcov` to `fit-sem` or
`run-sem-gwas` and keep the input studies in the same trait order.
[Genomic SEM workflow](../guides/analysis/genomic-sem.md#quick-start)

### PRS scores

Save individual scores with `--out`, then read the score table with
`gl.read_prs()` or pass it to `gwaslab-agent prs evaluate-prs --data`.
GWASLab reads CSV, TSV and Parquet score tables as well as PLINK
`.profile` and `.sscore` files. Keep the score columns and the `IID`
and, when present, `FID` sample keys for matching phenotypes.
[PRS evaluation](../guides/analysis/prs.md#evaluate-individual-scores)

### Phenotype PCA

`gwaslab-agent phenotype pca --out` writes `scores.tsv`, `loadings.tsv`,
`variance.tsv` and `scaling.tsv` to a directory. Pass the directory to
`gwaslab-agent phenotype plot-pcs --pca`, which reads the scores and variance.
Pass the keyed cohort table with `--data` to supply group annotations.
[Phenotype PCA commands](../guides/analysis/phenotype-processing.md#recipes)

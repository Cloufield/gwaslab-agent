# Assigning CHR/POS

`.rsid_to_chrpos()` fills in missing **CHR** and **POS** from each variant's **rsID**. It looks
the rsIDs up in HDF5 files built once from a dbSNP VCF with `gl.process_vcf_to_hfd5()`.

For the parameters and the CLI form, see the
[`harmonize.rsid_to_chrpos` reference](reference/harmonize.md#harmonizersid_to_chrpos).

## Quick start

```python
import gwaslab_agent as gl

# 1. One-time setup: build the HDF5 files from a dbSNP VCF
gl.process_vcf_to_hfd5(vcf="GCF_000001405.25.gz", threads=6)

# 2. Fill in CHR and POS
mysumstats = gl.load("sumstats_with_rsid_only.txt.gz", fmt="auto", build="19")  # the VCF's build
mysumstats.rsid_to_chrpos(ref_path="GCF_000001405.25.gz", threads=6)
```

## Build the HDF5 files

### Reference VCF from dbSNP

Download a dbSNP VCF and its index on the build you want for CHR and POS:

| Registry name | File | Build |
| --- | --- | --- |
| `dbsnp_v157_hg19` | `GCF_000001405.25.gz` (+ `.tbi`) | hg19 |
| `dbsnp_v157_hg38` | `GCF_000001405.40.gz` (+ `.tbi`) | hg38 |

```python
gl.download_ref("dbsnp_v157_hg19")
vcf = gl.get_path("dbsnp_v157_hg19")
```

The VCF must be indexed (`.tbi` for a bgzipped VCF, `.csi` for a BCF), and **bcftools** must
be on your `PATH`:

```bash
bcftools --version
```

### gl.process_vcf_to_hfd5()

`process_vcf_to_hfd5` reads the VCF with `bcftools query` and writes one HDF5 file per
chromosome. A full dbSNP VCF (about 30 GB) can take 1–3 hours. You only need to do this once
per VCF.

```python
gl.process_vcf_to_hfd5(vcf=vcf, threads=6)                          # beside the VCF
gl.process_vcf_to_hfd5(vcf=vcf, directory="dbsnp_h5/", threads=6)   # in another directory
```

| Option | Type | Description | Default |
| --- | --- | --- | --- |
| `vcf` | path | dbSNP VCF/BCF, indexed | required |
| `directory` | path | Output directory, created when missing | the VCF's directory |
| `complevel` | int | HDF5 compression level (0–9) | `3` |
| `threads` | int | Chromosomes processed in parallel | `1` |
| `chr_list` | list | Chromosomes to process | all |
| `overwrite` | bool | Rebuild files that already exist; otherwise they are skipped | `False` |

dbSNP names chromosomes by RefSeq accession (`NC_000001.10`, ...). GWASLab maps them to
chromosome numbers automatically.

!!! note "Run it from a script"
    `process_vcf_to_hfd5` and `rsid_to_chrpos` use several processes. In a script, put the
    calls under `if __name__ == "__main__":`. In a notebook or the interactive prompt this is
    not needed.

### HDF5 file layout

The files are named `{vcf name}.chr{N}.rsID_CHR_POS_mod10.h5`, for example
`GCF_000001405.25.chr1.rsID_CHR_POS_mod10.h5`. The chromosome is taken from the file name and
is not stored inside.

Each file holds ten groups, `group_0` to `group_9`. An rsID goes to group `rs number % 10`, so
`rs123456789` is in `group_9`. Each group is a table indexed by the rs number (`rsn`, int64)
with one column, `POS` (int32). That is about 12 bytes per variant before compression; a full
dbSNP release compresses to roughly 9–14 GB at `complevel=3`.

```text
dbsnp_h5/
├── GCF_000001405.25.chr1.rsID_CHR_POS_mod10.h5
│   ├── group_0   index rsn (int64), column POS (int32)
│   ├── ...
│   └── group_9
├── GCF_000001405.25.chr2.rsID_CHR_POS_mod10.h5
└── ... one file per chromosome
```

To look up one rsID by hand:

```python
import pandas as pd

rsn = 123456789
with pd.HDFStore("dbsnp_h5/GCF_000001405.25.chr1.rsID_CHR_POS_mod10.h5", mode="r") as store:
    group = store[f"group_{rsn % 10}"]
    print(group.loc[[rsn]] if rsn in group.index else "not on chr1")
```

## .rsid_to_chrpos()

`ref_path` can be:

- the HDF5 directory;
- one HDF5 file;
- the VCF the files were built from, when they sit beside it (the default output directory).

```python
mysumstats.rsid_to_chrpos(ref_path="dbsnp_h5/", threads=6)
mysumstats.rsid_to_chrpos(ref_path="GCF_000001405.25.gz", threads=6)
```

| Option | Type | Description | Default |
| --- | --- | --- | --- |
| `ref_path` | path | HDF5 directory, HDF5 file, or the VCF they were built from | — |
| `ref_name` | str | Registry name of the VCF, instead of `ref_path` | — |
| `threads` | int | Worker processes | `4` |

From the command line:

```bash
gwaslab-agent harmonize rsid-to-chrpos --in s.gsf --ref-path dbsnp_h5/ --threads 6 --out s.gsf
```

### What it changes

- **Only missing values are filled.** Existing CHR and POS are kept.
- Rows without a valid rsID (`rs` followed by digits) are left unchanged.
- When a row already has a CHR, only that chromosome's file is searched, which is much faster.
  Rows without a CHR are searched in every file, and the first match is kept.
- Rows whose chromosome has no HDF5 file are left unchanged.
- For every matched row, `STATUS` records the object's genome build. Load the sumstats with
  `build=` set to the build of the dbSNP VCF, because the positions come from it. Rows that got
  their POS from the reference also get `fixed=from_rsid`. Afterwards CHR and POS are
  standardized as in `.basic_check()`.

### Performance

- Build the HDF5 files once and reuse them for every dataset.
- Memory use grows with `threads`: each worker loads one group of one file at a time.

## Changes from GWASLab 4.x

| 4.x | v5 |
| --- | --- |
| `.rsid_to_chrpos2(path=...)`, `ref_rsid_to_chrpos_hdf5=...`, `ref_rsid_to_chrpos_vcf=...` | `.rsid_to_chrpos(ref_path=...)` |
| `build`, `rsid`, `chrom`, `pos`, `status` options | Removed. The build is the object's build (`gl.load(..., build=...)`), and the standard column names are used |
| `gl.process_ref_vcf()` (before 3.4.42) | `gl.process_vcf_to_hfd5()` |

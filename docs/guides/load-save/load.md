---
title: Load sumstats
summary: Read a sumstats file (text, gzip, parquet or GSF) into GWASLab with standard column names.
ops:
  - io.load
stage: load-save
skill: true
---

# Load sumstats

Reads a sumstats file and renames its columns to GWASLab's
[reserved headers](../../reserved_header.md) (`SNPID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`,
`SE`, `P`, …). Every later step works on these names.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent io load</code><code>gl.load()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · sumstats</span></div>

[All parameters →](../../reference/io.md#ioload){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Start of every analysis: raw output of PLINK, REGENIE, SAIGE, BOLT-LMM, METAL, GWAS
  Catalog (SSF) and others, plain or gzip text, or parquet.
- Files split by chromosome (`chr1.tsv.gz`, `chr2.tsv.gz`, …).
- Reopen a GSF file written by an earlier step.
- Several studies at once: `gl.load_multi` (CLI `gwaslab-agent io load-multi`).

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent io load --path raw.tsv.gz --fmt regenie \
      --build 38 \
      --out s.gsf
    ```

    The CLI keeps sumstats in [GSF](../../GSF_Format.md) between steps: load the raw file
    once, then pass `--in s.gsf` to every op.

=== "Python"

    ```python
    --8<-- "examples/guides/load.py:quick"
    ```

The log shows the columns read, their new names and the final order:

```text
-Reading columns          : BETA,NEA,POS,EA,SE,STATUS,EAF,DIRECTION,P,N,SNPID,CHR,rsID
-Renaming columns to      : BETA,NEA,POS,EA,SE,STATUS,EAF,DIRECTION,P,N,SNPID,CHR,rsID
-Current Dataframe shape : 1103020  x  13
-Genomic coordinates are based on GRCh37/hg19...
-Reordering columns to    : SNPID,rsID,CHR,POS,EA,NEA,STATUS,EAF,BETA,SE,P,DIRECTION,N
```

## Before you start

<!-- gl:requirements io.load -->
- Nothing beyond loaded sumstats.
<!-- /gl -->
- Which software wrote the file: that is the `fmt` name (`gwaslab-agent list formats`).
- The genome build of the positions (`19` or `38`). Without it the build is `99`
  (unknown) until [basic check](../qc/basic-check.md) infers it.
- Check the source's effect scale and allele definitions before mapping columns.
  Map odds ratios to `OR`; the corresponding `BETA` is `log(OR)`. Map a frequency
  to `EAF` only if it counts the effect allele. Keep minor allele frequency in
  `MAF` unless its orientation is known.

## Recipes

### Pick the format by software name

`fmt` names a [formatbook](https://github.com/Cloufield/formatbook) entry, which maps the
tool's headers to reserved headers and says which allele is the effect allele.

```bash
gwaslab-agent list formats
```

Common names: `plink2`, `plink`, `regenie`, `saige`, `bolt_lmm`, `fastgwa`, `metal`,
`ssf` (GWAS Catalog), `gwascatalog_hm`, `ldsc`, `vcf`, `gwaslab`.

### Let GWASLab guess the headers

```python
--8<-- "examples/guides/load.py:auto"
```

`auto` matches common header spellings and prints the three closest formats:

```text
-Top 3 inferred source formats:
  1. gwaslab [DETECTED] (score: 33.500) | 2. saige (score: 17.112) | 3. pheweb (score: 15.726)
```

`auto` assumes `A1`, `ALT` and `Frq` refer to the effect allele. When the tool is known,
name it with `fmt` instead.

Header names match ignoring case (`PVALUE` reads as `P`). `L95`/`U95` next to an `OR`, with no
`BETA`, read as `OR_95L`/`OR_95U`. The log warns when no column maps to a P value, `POS`, `EA`
or `NEA`. A GWAS Catalog `<file>-meta.yaml` next to the file sets the genome build when `build`
is not given.

### Map the columns yourself

```python
--8<-- "examples/guides/load.py:columns"
```

Each column parameter names the input column that holds that reserved column; it
overrides the mapping of `fmt`. `ref`/`alt` keep the reference and alternative alleles as
`REF`/`ALT`; use `ea`/`nea` to say which is the effect allele. `other=[...]` keeps extra
columns under their own names.

```bash
gwaslab-agent io load --path raw.tsv --snpid SNP --chrom CHR \
  --pos POS \
  --ea ALT --nea REF --eaf Frq --beta BETA --se SE --p P \
  --build 19 --out s.gsf
```

### Load part of a file

```python
--8<-- "examples/guides/load.py:subset"
```

`nrows` is the quickest way to test a command on a large file. `chrom_pat` and
`snpid_pat` are regular expressions matched from the start of the value, so `"2"` also
matches 20–22; anchor it as `"^2$"`. They apply to any text file, to each file of a `chr@`
pattern and to parquet input. A pattern needs the column it filters: without a CHR (or
SNPID) column, loading stops with an `InputError`.

### Files split by chromosome

```python
--8<-- "examples/guides/load.py:split"
```

`@` in the file name stands for the chromosome; every matching file in the folder is read and
the tables are joined. An `@` in a folder name is part of the path. A missing file, or a
pattern that matches no file, stops loading with an `InputError` naming the path.

### Record what the study is

```python
--8<-- "examples/guides/load.py:meta"
```

`study`, `trait`, `build`, `species` and `ancestry` go into the meta, are kept in GSF,
and are used by later steps: `ancestry` picks the reference panel for LD, `species` the
chromosome names.

When `species` is omitted, GWASLab assumes human. The loader warns before QC if
it sees at least three rows labeled `Z` or `W` in total, or a versioned RefSeq
chromosome accession known only from a non-human reference in the bundled
mapping. For non-human studies, pass `species=` and `build=` in Python or
`--species` and `--build` on the CLI. See the
[chicken and Arabidopsis examples](../../examples/non-human.md).

### Reopen a GSF file

```python
--8<-- "examples/guides/load.py:gsf"
```

[GSF](../../concepts/intermediate-files.md#gsf-and-pipeline-checkpoints) stores the data as parquet with the meta (build, STATUS codes) and the history of
every step, so a reloaded file needs no `fmt` or column mapping.

For a GSF, `load` applies `nrows` (reading only the first row groups it needs) and the
labels `study`, `trait`, `ancestry`, `study_type` and `tissue`. A multi GSF (written by
`SumstatsMulti.to_gsf`) raises an `InputError`: open it with `gl.load_multi`. A `build` or `species` that differs from the stored one raises an
`InputError`; a `build` given for a file whose build is unknown is set. Column parameters,
`other`, `include`, `exclude`, `chrom_pat`, `snpid_pat` and `sep` do not apply to a GSF and
raise an `InputError`.

## Key options

<!-- gl:options io.load fmt build ancestry nrows include exclude chrom_pat other sep tab_fmt -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `fmt` | `--fmt` | `"auto"` | Formatbook format name (`gwaslab-agent list formats`), `gsf` or `auto` (`.gsf` paths load as GSF). |
| `build` | `--build` | `"99"` | Genome build (`19`, `38`, or `99` for unknown). |
| `ancestry` | `--ancestry` | `null` | 1000 Genomes superpopulation (`EUR`, `EAS`, `AMR`, `SAS`, `AFR`) or population code. |
| `nrows` | `--nrows` | `null` | Read only the first `nrows` rows (text, parquet or GSF input). |
| `include` | `--include` | `null` | Keep only these columns (input or reserved names). |
| `exclude` | `--exclude` | `null` | Drop these columns (input or reserved names). |
| `chrom_pat` | `--chrom-pat` | `null` | Regular expression matched from the start of the chromosome; load only matching rows. |
| `other` | `--other` | `null` | Further input columns to keep under their own names. |
| `sep` | `--sep` | `null` | Field separator. CSV layout defaults to a comma; other layouts use the format or file. |
| `tab_fmt` | `--tab-fmt` | `"tsv"` | Table layout of `path`. |
<!-- /gl -->

All column parameters (`snpid`, `rsid`, `chrom`, `pos`, `ea`, `nea`, `eaf`, `beta`, `se`,
`p`, `n`, …) are in the [full parameter list](../../reference/io.md#ioload).

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `No column of … maps to a GWASLab column … Make sure the separator is correct` (exit 3) | Wrong `sep` or `fmt`: the header is read as one column, or no header matches | Read the header (`zcat raw.tsv.gz \| head -2`); pass `sep=` or the column parameters |
| `make sure the separator is correct and the columns you specified are in the file` | A named column is missing, or an unusual separator | Read the header; pass `sep=` or fix the column parameters |
| `… is empty: no header line` (exit 3) | The file has no header line | Check the download; a header-only file loads as 0 rows |
| Warning `Header "BETA" appears more than once` | Repeated header; the copy is read as `BETA.1` and not mapped | Fix the header, or keep the copy with `other=["BETA.1"]` |
| Warning `variants have P = 0` | P below about 2.2e-308 (e.g. `1e-400`) underflows to 0 in float64 | Load `MLOG10P` (`mlog10p=`) or `BETA`/`SE` as well |
| `several input columns map to the same column (MARKER, SNPID -> SNPID)` (exit 3) | Two headers match the same reserved name under `fmt` | Name the one to use (`snpid="MARKER"`) or drop the other with `exclude=` |
| `BETA` has the opposite sign of the paper | Effect allele mapped to the wrong column | Check which allele the tool tests; set `ea=`/`nea=` explicitly |
| `Version of genomic coordinates is unknown (build: 99)` | No `build` given | Pass `build="19"` or `"38"`; or run `gwaslab-agent ops infer-build` |
| A needed column is missing later (exit 3) | Column not mapped, so it was dropped | Map it with its column parameter or keep it with `other=` |
| Text file is slow to reload in every CLI step | Raw text is parsed each time | Load once with `--out s.gsf`, pass `--in s.gsf` afterwards |

## See also

- [Basic check](../qc/basic-check.md): the next step after loading.
- [Reserved headers](../../reserved_header.md): the standard column names.
- [GSF format](../../GSF_Format.md): what a `.gsf` file holds.
- [Save and export](save.md) shows how to write the sumstats in another format.

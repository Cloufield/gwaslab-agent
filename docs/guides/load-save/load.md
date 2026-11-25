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
<div class="gl-opcard__calls"><code>gwaslab io load</code><code>gl.load()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · sumstats</span></div>

[All parameters →](../../reference/io.md#ioload){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Start of every analysis: raw output of PLINK, REGENIE, SAIGE, BOLT-LMM, METAL, GWAS
  Catalog (SSF) and others, plain or gzip text, or parquet.
- Files split by chromosome (`chr1.tsv.gz`, `chr2.tsv.gz`, …).
- Reopen a GSF file written by an earlier step.
- Several studies at once: `gl.load_multi` (CLI `gwaslab io load-multi`).

## Quick start

=== "CLI"

    ```bash
    gwaslab io load --path raw.tsv.gz --fmt regenie --build 38 \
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
- Which software wrote the file: that is the `fmt` name (`gwaslab list formats`).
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
gwaslab list formats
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

### Map the columns yourself

```python
--8<-- "examples/guides/load.py:columns"
```

Each column parameter names the input column that holds that reserved column; it
overrides the mapping of `fmt`. `ref`/`alt` keep the reference and alternative alleles as
`REF`/`ALT`; use `ea`/`nea` to say which is the effect allele. `other=[...]` keeps extra
columns under their own names.

```bash
gwaslab io load --path raw.tsv --snpid SNP --chrom CHR --pos POS \
  --ea ALT --nea REF --eaf Frq --beta BETA --se SE --p P \
  --build 19 --out s.gsf
```

### Load part of a file

```python
--8<-- "examples/guides/load.py:subset"
```

`nrows` is the quickest way to test a command on a large file. `chrom_pat` and
`snpid_pat` are regular expressions matched from the start of the value, so `"2"` also
matches 20–22; anchor it as `"^2$"`.

### Files split by chromosome

```python
--8<-- "examples/guides/load.py:split"
```

`@` in the path stands for the chromosome; every matching file in the folder is read and
the tables are joined.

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

## Key options

<!-- gl:options io.load fmt build ancestry nrows include exclude chrom_pat other sep tab_fmt -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `fmt` | `--fmt` | `"auto"` | Formatbook format name (`gwaslab list formats`), `gsf` or `auto` (`.gsf` paths load as GSF). |
| `build` | `--build` | `"99"` | Genome build (`19`, `38`, or `99` for unknown). |
| `ancestry` | `--ancestry` | `null` | 1000 Genomes superpopulation (`EUR`, `EAS`, `AMR`, `SAS`, `AFR`) or population code. |
| `nrows` | `--nrows` | `null` | Read only the first `nrows` rows. |
| `include` | `--include` | `null` | Keep only these columns (input or reserved names). |
| `exclude` | `--exclude` | `null` | Drop these columns (input or reserved names). |
| `chrom_pat` | `--chrom-pat` | `null` | Regular expression; load only rows whose chromosome matches (`chr@` files). |
| `other` | `--other` | `null` | Further input columns to keep under their own names. |
| `sep` | `--sep` | `null` | Field separator. CSV layout defaults to a comma; other layouts use the format or file. |
| `tab_fmt` | `--tab-fmt` | `"tsv"` | Table layout of `path`. |
<!-- /gl -->

All column parameters (`snpid`, `rsid`, `chrom`, `pos`, `ea`, `nea`, `eaf`, `beta`, `se`,
`p`, `n`, …) are in the [full parameter list](../../reference/io.md#ioload).

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `make sure the separator is correct and the columns you specified are in the file` | Wrong `fmt`, a named column is missing, or an unusual separator | Read the header (`zcat raw.tsv.gz \| head -2`); pass `sep=` or the column parameters |
| `several input columns map to the same column (MARKER, SNPID -> SNPID)` (exit 3) | Two headers match the same reserved name under `fmt` | Name the one to use (`snpid="MARKER"`) or drop the other with `exclude=` |
| `BETA` has the opposite sign of the paper | Effect allele mapped to the wrong column | Check which allele the tool tests; set `ea=`/`nea=` explicitly |
| `Version of genomic coordinates is unknown (build: 99)` | No `build` given | Pass `build="19"` or `"38"`; or run `gwaslab ops infer-build` |
| A needed column is missing later (exit 3) | Column not mapped, so it was dropped | Map it with its column parameter or keep it with `other=` |
| Text file is slow to reload in every CLI step | Raw text is parsed each time | Load once with `--out s.gsf`, pass `--in s.gsf` afterwards |

## See also

- [Basic check](../qc/basic-check.md): the next step after loading.
- [Reserved headers](../../reserved_header.md): the standard column names.
- [GSF format](../../GSF_Format.md): what a `.gsf` file holds.
- [Save and export](save.md) shows how to write the sumstats in another format.

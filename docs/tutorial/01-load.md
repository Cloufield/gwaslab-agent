---
title: "1. Load and look"
summary: Load a sumstats file, look at the table and its metadata, and save it as GSF.
---

# 1. Load and look

Before changing anything, load the file and check that GWASLab read it the way you expect:
which columns it found, which genome build it assumes, and whether the numbers look like
a GWAS.

## Load

```python
--8<-- "examples/tutorial/ch01_load.py:load"
```

`fmt="auto"` matches the header against the known formats. The log says which
format won and how each column was renamed:

```text
 -Top 3 inferred source formats:
   1. gwaslab [DETECTED] (score: 41.237) | 2. saige (score: 17.112) | 3. pheweb (score: 15.726)
 -Exclude columns :STATUS
 -Reading columns          : SNPID,CHR,POS,EA,rsID,N,P,NEA,EAF,BETA,SE,DIRECTION
 -Current Dataframe shape : 1103020  x  12
 -Genomic coordinates are based on GRCh37/hg19...
 -Initiating a status column: STATUS ...
```

The other arguments describe the study and are kept with the data:

- `build="19"`: the coordinates are GRCh37. Give the build when you know it; ops that use
  a reference genome check against it. Chapter 3 shows how to infer it.
- `study`, `trait`, `ancestry`: names used in plot titles, in saved files and by ops
  that choose a reference panel by ancestry.
- `exclude=["STATUS"]`: this file was processed by an earlier GWASLab version and carries
  its STATUS column. We drop it to start from a raw file.

If your file has its own column names, name them instead of `fmt`
([Load sumstats](../guides/load-save/load.md)).

## Look at the table

```python
--8<-- "examples/tutorial/ch01_load.py:data"
```

```text
          SNPID       rsID CHR     POS EA NEA               STATUS     EAF    BETA      SE       P       N DIRECTION
0  1:752566_G_A  rs3094315   1  752566  A   G  1152922604118474752  0.8422 -0.0155  0.0131  0.2350  166718      +?--
1  1:752721_A_G  rs3131972   1  752721  A   G  1152922604118474752  0.2507  0.0204  0.0147  0.1650  166718      -?++
2  1:754182_A_G  rs3131969   1  754182  A   G  1152922604118474752  0.2505  0.0222  0.0166  0.1817  166718      -?++
```

`s.data` is a pandas DataFrame with the [reserved column names](../reserved_header.md):
`EA` is the effect allele, `EAF` its frequency, `BETA` the effect per copy of `EA` (log odds
ratio for T2D). `STATUS` records what has been checked for each variant; so far only the
build. The number is a packed code; chapter 2 shows how to read it.

The load log also warns `Columns with possibly incompatible dtypes: CHR`: chromosome X is
written `X`, so CHR is still text. The QC in chapter 2 converts it.

## Look at the metadata

```python
--8<-- "examples/tutorial/ch01_load.py:meta"
```

```text
('19', 'Type 2 diabetes', 'EAS')
```

`summary()` counts what is in the table:

```python
--8<-- "examples/tutorial/ch01_load.py:summary"
```

```text
{'variant_number': 1103020, 'min_P': 4.05e-153, 'min_minor_allele_freq': 0.001}
{'sample_size': 191764, 'sample_size_median': 191764.0, 'sample_size_min': 150186}
```

Things worth checking on any new file, with the values here:

| Check | Here | Why it matters |
|---|---|---|
| Rows | 1,103,020 | far fewer than expected means a truncated download or a filtered file |
| Chromosomes | 1–22 and X | missing chromosomes, or `chr1` style names, show up here |
| Smallest P | 4 × 10⁻¹⁵³ | a P of exactly 0, or a floor like `1e-300`, means P was capped |
| MAF | 0.001 and above | the study was filtered at MAF 0.1 % |
| N | 150,186–191,764 | per-variant N; varies when not all cohorts genotyped a variant |
| Missing rsID | 10,590 | variants without rsID; chapter 3 fills them |

## Save

```python
--8<-- "examples/tutorial/ch01_load.py:save"
```

This writes `t2d_raw.gsf`: the table as Parquet, together with the metadata and a log of
every op run so far. Loading a GSF is much faster than reading text, and it keeps
`build`, `trait` and `ancestry`. Chapter 2 starts from this file.

## Next

[2. Quality control](02-qc.md): standardize the table and look for problems.

See also: [Load sumstats](../guides/load-save/load.md) ·
[Save sumstats](../guides/load-save/save.md) · [GSF format](../GSF_Format.md)

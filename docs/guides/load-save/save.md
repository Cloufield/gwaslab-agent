---
title: Save sumstats
summary: Write the sumstats in another tool's format (LDSC, GWAS-SSF, METAL, VCF, ...) or as GSF.
ops:
  - io.save
stage: load-save
skill: true
---

# Save sumstats

Writes the sumstats with the column names and layout another tool expects, or as GSF to
continue in GWASLab later. A `.log` file with the full GWASLab log goes next to the output.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab io save</code><code>Sumstats.save()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · files</span></div>

[All parameters →](../../reference/io.md#iosave){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Hand the sumstats to another tool: LDSC, METAL, MAGMA, PLINK, coloc, MR packages.
- Submit to the GWAS Catalog (`ssf`).
- Index for region queries (`vcf` with tabix).
- Keep a checkpoint you can reopen with all metadata: `gsf`.

## Quick start

=== "CLI"

    ```bash
    gwaslab io save --in s.gsf --fmt ldsc --out t2d
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/save.py:quick"
    ```

`out` is a prefix: the file is `<out>.<fmt>.tsv.gz`. The LDSC file:

```text
CHR  POS     A1  A2  Frq     Beta     P           N       SNP
1    752566  G   A   0.1578  -0.0155  2.3500e-01  166718  rs3094315
```

## Before you start

<!-- gl:requirements io.save -->
- Sumstats loaded (`gl.load(...)`; CLI `gwaslab io load ... --out s.gsf`).
<!-- /gl -->
- The columns the target format needs. A format writes the columns it has a name for and
  skips the rest, so a missing `SE` or `N` is not an error: check the output header.
- `rsID` for formats keyed by rsID (LDSC `SNP`, `extract` lists):
  [assign rsIDs](../../AssignrsID.md) first.

## Recipes

### Pick the target format

```python
--8<-- "examples/guides/save.py:formats"
```

`fmt` takes any name from `gwaslab list formats`. Frequently used:

| `fmt` | For | Key columns written |
|---|---|---|
| `gwaslab` | GWASLab text, all reserved columns | `SNPID rsID CHR POS EA NEA STATUS EAF BETA SE P …` |
| `ldsc` | LDSC `munge_sumstats.py` | `CHR POS A1 A2 Frq Beta P N SNP` |
| `ssf` | GWAS Catalog submission | `chromosome base_pair_location effect_allele other_allele beta standard_error …` |
| `metal` | METAL | `MarkerName Allele1 Allele2 Freq1 Effect StdErr P-value Direction` |
| `plink` | PLINK `--clump` and tools reading PLINK output | `CHR BP A1 A2 FRQ BETA SE P NMISS SNP` |
| `vcf` | GWAS-VCF | `ES:SE:SS` per study in FORMAT |
| `bed` | 0-based intervals with alleles | `chrom start end alleles strand id` |

### LDSC input: HapMap3 SNPs without the MHC

```python
--8<-- "examples/guides/save.py:ldsc"
```

`hapmap3` keeps HapMap3 SNPs of the sumstats build; `exclude_hla` drops chr6:25–34 Mb
(`hla_start_mb`, `hla_end_mb`). Both are added to the file name.

```bash
gwaslab io save --in s.gsf --fmt ldsc --hapmap3 --exclude-hla --out t2d
```

### Indexed VCF

```python
--8<-- "examples/guides/save.py:vcf"
```

`bgzip` and `tabix` need `pysam` (`pip install "gwaslab[ref]"`); use them for any format
you want to query by region (`bed`, `vcf`).

### Write a subset

```python
--8<-- "examples/guides/save.py:subset"
```

`extract` and `exclude` read one ID per line, matched against `id_use` (`rsID`, or `SNPID`
when there is no rsID). Filter other ways first ([filter](../../QC&Filtering.md)), then save.

### Change the file layout

```python
--8<-- "examples/guides/save.py:layout"
```

`tab_fmt` is `tsv`, `csv` or `parquet`. `xymt_number=True` writes X/Y/MT as 23/24/25;
`md5sum=True` writes a checksum file.

### Keep a GSF checkpoint

```python
--8<-- "examples/guides/save.py:gsf"
```

GSF keeps the data, meta and step history; reopen it with
[`gl.load("t2d.gsf")`](load.md#reopen-a-gsf-file). In the CLI every op that changes the
sumstats already writes GSF with `--out s.gsf`.

## Key options

<!-- gl:options io.save fmt out tab_fmt gzip bgzip tabix hapmap3 exclude_hla extract id_use chr_prefix xymt_number float_formats include_status -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `fmt` | `--fmt` | required | `gsf` (parquet with meta, the format the CLI passes between steps) or a formatbook format (`gwaslab`, `ldsc`, `ssf`, `vcf`, `bed`, `vep`, `annovar`, ...; `gwaslab list formats`). |
| `out` | `--out` | required | For `gsf`: the output file (`.gsf` is appended when missing) or, with `partition_cols`, a directory. Otherwise the path prefix: files are named `<out>.<fmt>.<tab_fmt>[.gz]`. |
| `tab_fmt` | `--tab-fmt` | `"tsv"` | Table layout for formatbook formats other than vcf, bed, vep and annovar. |
| `gzip` | `--gzip` | `true` | Gzip-compress tabular output (level 6). |
| `bgzip` | `--bgzip` | `false` | BGzip-compress output (vcf, bed-like formats). |
| `tabix` | `--tabix` | `false` | Write a tabix index for bgzipped output. |
| `hapmap3` | `--hapmap3` | `false` | Keep only HapMap3 SNPs. |
| `exclude_hla` | `--exclude-hla` | `false` | Drop variants in the HLA region on chromosome 6. |
| `extract` | `--extract` | `null` | File with variant IDs (`id_use`) to keep. |
| `id_use` | `--id-use` | `"rsID"` | Identifier column read by `extract` and `exclude`; SNPID when rsID is absent. |
| `chr_prefix` | `--chr-prefix` | `""` | Prefix added to chromosome names (`chr`). |
| `xymt_number` | `--xymt-number` | `false` | Write sex and mitochondrial chromosomes as numbers (23, 24, 25). |
| `float_formats` | `--float-formats` | `null` | Per-column Python format strings (`{"BETA": "{:.6f}"}`). |
| `include_status` | `--include-status` | `true` | Write the STATUS column. |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| A column the tool needs is missing from the file | The sumstats lack it, and formats skip absent columns | Fill it first (`qc.fill_data`), e.g. `--cols Z` |
| LDSC `SNP` holds `1:752566_G_A` instead of rsIDs | No `rsID` column | Assign rsIDs before saving |
| `extract` keeps nothing | IDs in the file are rsIDs but `id_use` is `SNPID`, or the reverse | Set `id_use` to match the file |
| File name has `.hapmap3.noMHC` | Added by `hapmap3` / `exclude_hla` | Expected; rename if the next tool needs a fixed name |
| `bgzip`/`tabix` exit 4 | `pysam` not installed | `pip install "gwaslab[ref]"` |
| An uncompressed `.vcf` stays next to `.vcf.gz` | Known issue with `bgzip=True` | Delete it |
| `'SumstatsMulti' object has no attribute 'save'` | Several studies are saved differently from one | `m.to_gsf("name")` writes one GSF with all studies |

## See also

- [Load sumstats](load.md): the other direction; formats are the same formatbook names.
- [GSF format](../../GSF_Format.md): what a `.gsf` file holds.
- [LDSC](../../LDSCinGWASLab.md): run LDSC on the sumstats directly.

??? note "Changes from v4"
    `to_format(path, fmt=...)` and `to_gsf(...)` are `save(fmt=..., out=...)`; the v4 names
    still work and call `save`. v4 parameter names: `ssfmeta` → `ssf_meta`, `output_log` →
    `write_log`, `n` → `sample_size`. Prefer GSF to pickle for checkpoints: it keeps the
    meta and history and does not depend on the GWASLab version.

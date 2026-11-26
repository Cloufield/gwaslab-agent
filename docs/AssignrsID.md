# Assigning rsID

`.assign_rsid()` fills the **rsID** column by looking up each variant's **CHR**, **POS** and
allele pair in a reference. A reference record matches when its REF/ALT equal the variant's
NEA/EA in either order.

The reference can be:

- **A VCF/BCF with rsIDs in the ID column**, such as dbSNP. GWASLab reads it once with
  **bcftools**, extracting only the positions it needs into a lookup table, then matches all
  variants against that table.
- **A lookup table (TSV or Parquet)** with `CHR`, `POS`, the alleles (`REF`/`ALT` or
  `NEA`/`EA`) and `rsID` (or `ID`). The curated 1000 Genomes tables below have this form.
  No bcftools is needed.

For the parameters and the CLI form, see the
[`harmonize.assign_rsid` reference](reference/harmonize.md#harmonizeassign_rsid).

## Quick start

```python
import gwaslab_agent as gl

# 1. Download a reference (one-time setup)
gl.download_ref("1kg_dbsnp151_hg19_auto")

# 2. Load and standardize the sumstats
mysumstats = gl.load("your_sumstats.txt.gz", fmt="auto", build="19")
mysumstats.basic_check()  # run this first

# 3. Fill in missing rsIDs
mysumstats.assign_rsid(ref_name="1kg_dbsnp151_hg19_auto")
```

The [tutorial](tutorial/03-harmonize.md#fill-in-rsids) shows the same call on the BBJ
type 2 diabetes sample.

## Reference data

| Registry name | Content | Build |
| --- | --- | --- |
| `1kg_dbsnp151_hg19_auto` | 1000 Genomes autosome variants with dbSNP 151 rsIDs, as a table | hg19 |
| `1kg_dbsnp151_hg38_auto` | The same for hg38 | hg38 |
| `dbsnp_v157_hg19` | Full dbSNP b157 VCF (`GCF_000001405.25`) | hg19 |
| `dbsnp_v157_hg38` | Full dbSNP b157 VCF (`GCF_000001405.40`) | hg38 |
| `dbsnp_v151_hg19`, `dbsnp_v151_hg38` | Full dbSNP 151 VCF | hg19, hg38 |

Download a reference with `gl.download_ref("<name>")` and pass the same name as `ref_name`,
or pass any local file as `ref_path`. `gl.check_available_ref()` lists every registry entry.
Use a reference on the same build as the sumstats.

### 1000 Genomes rsID tables (common variants)

The tables hold about 80 million 1000 Genomes variants and are fast to search, but they
miss rare variants that only dbSNP has.

!!! note "1kg_dbsnp151_hg19_auto format"
    ```text
    ~/.gwaslab_agent$ zcat 1kg_dbsnp151_hg19_auto.txt.gz | head -4
    SNPID           rsID            CHR     POS     NEA     EA
    1:10177:A:AC    rs367896724     1       10177   A       AC
    1:10235:T:TA    rs540431307     1       10235   T       TA
    1:10352:T:TA    rs555500075     1       10352   T       TA
    ```

Matching uses `CHR`, `POS`, `NEA` and `EA`. The `SNPID` column is not used, so it does not
matter how the SNPIDs in your sumstats are written.

### dbSNP VCF/BCF (all variants)

For full coverage, including rare variants, use a dbSNP VCF. dbSNP names chromosomes by
RefSeq accession (`NC_000001.10`, ...). GWASLab maps these to your sumstats' chromosome
notation automatically, so no chromosome dictionary is needed.

!!! note "VCF file from dbSNP"
    ```text
    zcat GCF_000001405.25.vcf.gz | head -100 | tail -3
    NC_000001.10    10059   rs1570391745    C       G       .       .       RS=1570391745;dbSNPBuildID=154;SSR=0;...
    NC_000001.10    10060   rs1639544146    C       CT      .       .       RS=1639544146;SSR=0;...
    NC_000001.10    10060   rs1639544159    CT      C       .       .       RS=1639544159;SSR=0;...
    ```

The VCF needs a `.tbi` or `.csi` index and **bcftools** on your `PATH`:

```bash
bcftools --version
```

## Usage

```python
# A table, by registry name or path
mysumstats.assign_rsid(ref_name="1kg_dbsnp151_hg19_auto")
mysumstats.assign_rsid(ref_path="1kg_dbsnp151_hg19_auto.txt.gz")

# A dbSNP VCF, using more bcftools threads
mysumstats.assign_rsid(ref_path="GCF_000001405.25.vcf.gz", threads=8)

# Table first for speed, then dbSNP for the rare variants that are still missing
mysumstats.assign_rsid(ref_name="1kg_dbsnp151_hg19_auto")
mysumstats.assign_rsid(ref_name="dbsnp_v157_hg19")
```

With the default `overwrite="empty"`, the second call only looks up variants the first call
left without an rsID.

### Reuse the lookup table

Reading a dbSNP VCF is the slow step. GWASLab stores what it extracts in a cache under
`~/.gwaslab_agent/lookup/` and, with `reuse_lookup=True` (the default), reuses it on the next
run, extracting only positions it has not seen yet. To use a table you built yourself, pass it
as `lookup_path`; extraction is then skipped. On its own, `lookup_path` is used as the
reference:

```python
mysumstats.assign_rsid(lookup_path="my_rsid_lookup.tsv.gz")
```

`extract_threads` sets the number of worker processes for the extraction (one by default).

## Overwrite modes

`overwrite` controls which rsIDs **already on the object** may be replaced:

- **`"empty"`** (default): fill missing rsIDs only. Existing rsIDs are kept.
- **`"invalid"`**: also replace values that are not of the form `rs[0-9]+`.
- **`"all"`**: clear the rsID of every eligible variant, then fill from the reference.
  Variants the reference does not have end up without an rsID.

```python
mysumstats.assign_rsid(ref_name="1kg_dbsnp151_hg19_auto", overwrite="invalid")
```

## Which variants are looked up

Only variants with standardized coordinates and alleles are eligible: the `STATUS` presets
`coords_ok` and `alleles_ok`. Run `.basic_check()` first so that the statuses are set.
After the lookup, each variant that needed an rsID gets `rsid=assigned` or `rsid=missing` in
`STATUS`:

```python
mysumstats.lookup_status()
```

See [STATUS codes](StatusCode.md#fields-and-values) for the field values.

`.harmonize(ref_rsid_vcf=...)` runs the same lookup after the reference-genome and frequency
stages, with the same `overwrite` modes. See [Harmonization](Harmonization.md#rsid-assignment).

## Command line

```bash
gwaslab-agent harmonize assign-rsid --in s.gsf --ref-name 1kg_dbsnp151_hg19_auto --out s.gsf
gwaslab-agent harmonize assign-rsid --in s.gsf --ref-path GCF_000001405.25.vcf.gz --threads 8 --out s.gsf
```

## Checks for incomplete VCF indexes

A `.tbi` or `.csi` that was not built from your local copy of the VCF can make bcftools skip
variants without an error. GWASLab queries each chromosome by its `CHR:minPOS-maxPOS` range
and logs a warning when:

- a chromosome's lookup starts after the smallest target position and more than 5% of that
  chromosome's targets lie before it;
- among chromosomes with at least 500 eligible variants (at least five such chromosomes
  needed), one chromosome's fill rate is 0.15 or more below the median.

The warning gives the command to rebuild the index:

```bash
bcftools index -t -f GCF_000001405.25.vcf.gz
```

## Changes from GWASLab 4.x

| 4.x | v5 |
| --- | --- |
| `.assign_rsid(ref_rsid_tsv=..., ref_rsid_vcf=...)` | Two calls: `.assign_rsid(ref_path=<table>)`, then `.assign_rsid(ref_path=<vcf>)` |
| `.assign_rsid2(vcf_path=..., tsv_path=...)` (sweep mode) | `.assign_rsid(ref_path=...)`. Every VCF lookup now uses the one-pass extraction |
| `chunksize`, `convert_to_bcf`, `strip_info` | Removed |
| TSV matched on `SNPID` | Tables matched on `CHR`, `POS` and alleles, so SNPIDs need not be rebuilt after flips |
| `gl.get_number_to_NC()` chromosome dictionaries | Not needed; notation is mapped automatically |

!!! warning "gwaslab 4.2.0–4.2.1: VCF `assign_rsid` could attach the wrong rsID"
    In **4.2.0 and 4.2.1**, `.assign_rsid(ref_rsid_vcf=..., threads>1)` could write
    VCF-derived rsIDs onto the **wrong variants** when at least 10,000 rsIDs were still
    missing after the TSV step (GitHub [#225](https://github.com/Cloufield/gwaslab/issues/225)).
    Chromosome and position stayed correct; only the `rsID` column was permuted. **Re-run
    rsID assignment** on any 4.2.0/4.2.1 outputs produced with `ref_rsid_vcf` and `threads>1`.

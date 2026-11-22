# Genomic data I/O

Import `io` from GWASLab to read and write study data, reference files and analysis results. For study-level summary statistics and checkpoints, see [Load sumstats](guides/load-save/load.md) and [Save and export](guides/load-save/save.md).

| Data type | Python entry point |
|---|---|
| VCF/BCF, PLINK BED/PGEN filesets and BGEN | `io.open_genotypes()` |
| Numeric LD matrices, PLINK 2 matrices and native LD bundles | `io.read_ld()`, `io.write_ld()` |
| PGS Catalog original and harmonized scoring files | `io.read_score()` |
| Formatted GWAS tables and GSF | `io.read_sumstats()`, `io.write_sumstats()` |
| Delimited tables, Parquet, PLINK sidecars and tool result logs | `io.read_table()`, `io.write_table()` |
| BED/BEDPE and GTF/GFF | `io.read_intervals()`, `io.read_annotation()` |
| FASTA and genomic tracks | `io.open_sequence()`, `io.write_sequence()`, `io.open_track()`, `io.write_track()` |

The reader resolves the format within the chosen data type. Use `format=` for
ambiguous files, custom suffixes or formats such as LDSC logs that require an
explicit selection.

## Read a genotype region

```python
from gwaslab import io

dataset = io.open_genotypes(
    "reference.vcf.gz",
    build="GRCh38",
)

block = dataset.read(region="chr7:127000000-127500000", sample_ids=["sample_1", "sample_2"])
matrix = block.values
variants = block.variants.data
samples = block.samples
metadata = block.variants.metadata
```

Rows follow the order of the variant table and columns follow file sample order, including when samples are selected. Missing values are represented by `NaN`. The variant table includes the original `CONTIG`, a normalized `CHR` when one is available, a one-based `POS` and the `COUNTED_ALLELE`.

VCF/BCF reads use the index when available and scan otherwise. Select samples with `sample_ids=` or zero-based `sample_indices=`. The reader counts copies of the first ALT allele from GT and preserves the full ALT list in `ALTS`. The scale follows the observed ploidy.

For PLINK, pass the fileset prefix or the `.bed`/`.pgen` filename. Use `format="bed"` or `format="pgen"` when both filesets share a prefix. Select samples by increasing zero-based `sample_indices=`. BED counts A1 and PGEN counts ALT1 on the diploid scale. Use `dosage=True` for stored PLINK dosages, with hard calls used where the fileset has no stored dosages.

VCF/BCF needs `gwaslab[ref]`. PLINK genotype reads and Zstandard-compressed PVAR files need `gwaslab[plink]`. Filtering or converting a PLINK fileset through `PlinkDataset.write()` also needs the `plink2` executable.

### Read individual sample calls

`read_calls()` returns a `VariantCallBlock` with `variants`, `samples` and
`calls`. Select a region and samples as you would for a matrix read.
`calls[variant_index][sample_index]` follows the row order of both tables.

```python
dataset = io.open_genotypes("reference.vcf.gz", build="GRCh38")
block = dataset.read_calls(region="chr7:127000000-127500000", sample_ids=["sample_1"])
if block.calls:
    call = block.calls[0][0]
    print(call.gt, call.ds, call.gp)
```

| Format | Sample fields |
|---|---|
| VCF/BCF | `gt` preserves allele indices and phase separators, including mixed phasing. `ds` is a float or a tuple, and `gp` is a tuple in file order. Both are available independently of GT. |
| PGEN | `gt` represents the stored hardcall as an allele pair, with `\|` for phased heterozygotes. `alt1_dosage` is the effective biallelic dosage on the PLINK diploid scale, with hardcall fallback. |
| BGEN 1.2/1.3 | `ploidy` is the stored ploidy. `gp` follows BGEN's genotype order for unphased variants. For phased variants, `haplotype_probs` contains one probability tuple per haplotype, with probabilities ordered by the variant's `ALLELES` tuple. |

Unavailable fields have value `None`. An explicit missing VCF genotype retains
its GT string, such as `./.`. Missing entries inside VCF probability and
dosage vectors are represented by `None`.

Open a `.bgen` file with `gwaslab[bgen]` on Python 3.10 or later. The reader
uses the matching `.sample` file when present, then embedded sample IDs, then
generated IDs such as `sample_0`. BGEN alleles are reported in file order and
the reference orientation is unknown. The backend can create a metadata
cache to speed up subsequent opens.

### Coordinates and reference metadata

A region string such as `"chr7:100-200"` includes both endpoints. Internally, readers use a zero-based, half-open interval. File contig names are preserved for index queries. Recognized aliases and versioned RefSeq accessions are resolved using the species and assembly rules.

Supply `species=`, `build=` and `population=` when those values are known. Metadata preserves original declarations and their sources. Contradictory known builds raise an error, and a build without sufficient evidence can remain unknown. `population=` records the panel's population label. It does not select samples or infer study ancestry.

## Read and save LD

For precomputed text, NPY or SciPy sparse NPZ, pass a variant table whose rows are already in matrix order. Use `statistic="r2"` for squared correlation. For signed correlation, use `statistic="r"` and declare the counted-allele convention with `allele_coding=`.

```python
from gwaslab import io

variants = io.read_table("panel.variants.tsv")
ld = io.read_ld("panel.r2.npz", variants=variants, statistic="r2")

subset = ld.subset([0])
io.write_ld("panel-subset.ld.zip", subset)
restored = io.read_ld("panel-subset.ld.zip")
```

`subset()` selects the same ordered positions on both matrix axes and in the variant table. SciPy sparse NPZ input stays sparse through subsetting and bundle round-trips. The bundle includes both the matrix and its variant order, so reopening it needs no separate variant table.

For PLINK 2 matrices, provide a variant table with a unique ID column. GWASLab reads the `.vars` sidecar and reorders the table to match it. Use `id_column=` when the column is named something other than `SNPID`, or `vars_path=` to locate the sidecar explicitly.

```python
ld = io.read_ld(
    "panel.unphased.vcor1.bin",
    variants=variants,
    layout="square",
    precision=4,
    allele_coding="ref",
)
```

Use `layout="square"`, `"square0"` or `"triangle"` to match the PLINK output. Plain text, Zstandard text and binary matrices are supported. For binary files, use `precision=4` for PLINK `bin4` and `precision=8` for `bin`. The extension identifies signed `r` (`.vcor1`) or squared `r²` (`.vcor2`). Signed PLINK 2 input requires the generating convention, either `allele_coding="ref"` for `ref-based` output or `"major"` for the major-allele convention. Zstandard input requires the `zstandard` package from `gwaslab[plink]`.

These helpers read and write existing LD values. See [Linkage disequilibrium](calculations/linkage-disequilibrium.md) for computation and analysis workflows.

## Read study data and analysis results

```python
from gwaslab import io

study = io.read_sumstats("study.tsv.gz", format="gwaslab", build="GRCh38")
io.write_sumstats("study.gsf", study)
lead_variants = io.read_table("leads.tsv")
heritability = io.read_table("ldsc.log", format="ldsc", mode="h2")
```

`read_sumstats()` returns the table and study metadata. GSF supports column
selection and predicate filters. Existing GSF files and native LD bundles retain
their readers. Read intervals or annotations into tables, or open a sequence or
track handle to read records on demand. Both binary track readers use
`pyBigWig`. Writing bigBed additionally requires UCSC `bedToBigBed`.
Versioned outputs with sidecars require a fresh destination.

## Read and apply a PGS Catalog score

```python
import gwaslab as gl
from gwaslab import io

path = "PGS000001_hmPOS_GRCh38.txt.gz"
score = io.read_score(path)
print(score.metadata["pgs_id"], score.metadata["weight_type"])
print(score.data[["CHR", "POS", "EA", "NEA", "WEIGHT"]].head())

samples = gl.score_pgs(
    path,
    pfile="target",
    target_build="GRCh38",
    out="sample-scores.tsv",
)
```

`read_score()` reads original and harmonized Catalog files. The standard
columns use the coordinates for the file's effective build. The original
columns, optional scoring fields and header declarations remain available.
`WEIGHT` contains the Catalog's `effect_weight`. The loader detects the
Catalog header or accepts `format="pgscatalog"` explicitly.

```bash
gwaslab analysis score-pgs --path PGS000001_hmPOS_GRCh38.txt.gz \
  --pfile target --target-build GRCh38 --out sample-scores.tsv
```

Pass one local BED or PGEN fileset, or a VCF. The scoring command requires
PLINK 2, and the VCF input also uses the `gwaslab[ref]` extra. It validates
the assembly and matches each row by position and allele. Supply
`score_build=` when the scoring file omits its effective assembly. By default,
every model row must match a unique target. Use `allow_partial=True` to score
the matched rows and log how many were skipped.

`SCORE1_SUM` is the additive score. It uses observed effect-allele dosages
with no mean imputation for missing genotypes. `DENOM` records the observed
allele count used for the average. Non-additive models raise an error before
scoring.

## Where I/O lives

`gwaslab.io` owns the format registry, codecs, typed handles and file publication.
`gwaslab.schema` owns genome metadata and coordinates. `gwaslab.reference` looks up
and downloads resources, then hands paths to the same readers. Analysis and
external-tool runners use these codecs for their results and exchange files.

See the [Python API reference](reference/objects.md) for signatures and the
[I/O ops reference](reference/io.md) for the CLI commands.

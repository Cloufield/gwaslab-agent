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
from gwaslab_agent import io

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

VCF/BCF reads use the index when available and scan otherwise. Select samples with `sample_ids=` or increasing zero-based `sample_indices=`. The reader counts copies of the first ALT allele from GT and preserves the full ALT list in `ALTS`. Use `dosage=True` to prefer valid ALT1 `DS`, with a complete GT call as fallback. The scale follows observed ploidy.

For PLINK, pass the fileset prefix or the `.bed`/`.pgen` filename. Use `format="bed"` or `format="pgen"` when both filesets share a prefix. Select samples by increasing zero-based `sample_indices=`. BED counts A1 and PGEN counts ALT1 on the diploid scale. Use `dosage=True` for stored PLINK dosages, with hard calls used where the fileset has no stored dosages.

VCF/BCF needs `gwaslab-agent[ref]`. Dense BED reads, PGEN reads and Zstandard-compressed PVAR files need `gwaslab-agent[plink]`. Filtering or converting a PLINK fileset through `PlinkDataset.write()` also needs the `plink2` executable.

For BED, PGEN, VCF and BCF, `dataset.variant_table` pairs ordered variant metadata with `dataset.metadata`. Use `iter_blocks()` for batches in file order. Modes `counts` and `dosage` yield `GenotypeBlock` objects, and `calls` yields `VariantCallBlock` objects. Regional and sample selections work the same way as in `read()`. An empty region yields one block with zero variants, and an empty sample selection keeps variant rows with zero samples.

```python
for block in dataset.iter_blocks(region="chr7:127000000-127500000", mode="counts", block_size=4096):
    print(block.values.shape)
```

For algorithms that use bit masks, `open_packed_hardcalls()` maps a variant-major BED once and reads batches by increasing zero-based variant index. Every group of 64 selected samples uses three little-bit-order `uint64` masks for called, heterozygous and A1-homozygous genotypes. Unused bits in the last group are zero. The packed reader is included with GWASLab. [PLINK BED format](https://www.cog-genomics.org/plink/1.9/formats#bed)

```python
bed = io.open_genotypes("reference/EUR", format="bed")
with bed.open_packed_hardcalls(sample_indices=[0, 2, 5]) as reader:
    masks = reader.read([100, 101, 320])
```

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
| BED | `gt` is a diploid hardcall in A2/A1 order, with `/` between allele indices. |
| VCF/BCF | `gt` preserves allele indices and phase separators, including mixed phasing. A determinate GT supplies `ploidy`. `ds`, `gp`, `phase_set` and `haplotype_dosages` expose `DS`, `GP`, `PS` and `HDS`, respectively. |
| PGEN | `gt` preserves multiallelic hardcalls and heterozygote phase. `alt1_dosage` is the effective biallelic dosage on the PLINK diploid scale, with hardcall fallback. `haplotype_dosages` contains the effective dosage on each haplotype. An unphased dosage is split equally. |
| BGEN 1.2/1.3 | `ploidy` is the stored ploidy. `gp` follows BGEN's genotype order for unphased variants. For phased variants, `haplotype_probs` contains one probability tuple per haplotype, with probabilities ordered by the variant's `ALLELES` tuple. |

Unavailable fields have value `None`. An explicit missing VCF genotype retains
its GT string, such as `./.`. Missing entries inside VCF probability and
dosage vectors are represented by `None`.

Open a `.bgen` file with `gwaslab-agent[bgen]` on Python 3.10 or later. The reader
uses the matching `.sample` file when present, then embedded sample IDs, then
generated IDs such as `sample_0`. BGEN alleles are reported in file order and
the reference orientation is unknown. The backend can create a metadata
cache to speed up subsequent opens.

### Coordinates and reference metadata

A region string such as `"chr7:100-200"` includes both endpoints. Internally, readers use a zero-based, half-open interval. File contig names are preserved for index queries. Recognized aliases and versioned RefSeq accessions are resolved using the species and assembly rules.

Supply `species=`, `build=` and `population=` when those values are known. Metadata preserves original declarations and their sources. Contradictory known builds raise an error, and a build without sufficient evidence can remain unknown. `population=` records the panel's population label. It does not select samples or infer study ancestry.

## Read and save LD

See [LD bundles](concepts/intermediate-files.md#ld-bundles) for the archive
members and the variant order stored with a matrix.

For precomputed text, NPY or SciPy sparse NPZ, pass a variant table whose rows are already in matrix order. Use `statistic="r2"` for squared correlation. For signed correlation, use `statistic="r"` and declare the counted-allele convention with `allele_coding=`.

```python
from gwaslab_agent import io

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

Use `layout="square"`, `"square0"` or `"triangle"` to match the PLINK output. Plain text, Zstandard text and binary matrices are supported. For binary files, use `precision=4` for PLINK `bin4` and `precision=8` for `bin`. The extension identifies signed `r` (`.vcor1`) or squared `r²` (`.vcor2`). Signed PLINK 2 input requires the generating convention, either `allele_coding="ref"` for `ref-based` output or `"major"` for the major-allele convention. Zstandard input requires the `zstandard` package from `gwaslab-agent[plink]`.

These helpers read and write existing LD values. See [Linkage disequilibrium](calculations/linkage-disequilibrium.md) for computation and analysis workflows.

## Read study data and analysis results

```python
from gwaslab_agent import io

study = io.read_sumstats("study.tsv.gz", format="gwaslab", build="GRCh38")
io.write_sumstats("study.gsf", study)
lead_variants = io.read_table("leads.tsv")
heritability = io.read_table("ldsc.log", format="ldsc", mode="h2")
```

`read_sumstats()` returns the table and study metadata. GSF supports column
selection and predicate filters. Existing GSF files and native LD bundles retain
their readers. Read intervals or annotations into tables, or open a sequence or
track handle to read records on demand. `read_annotation()` expands GTF
`key "value"` and GFF3 `key=value` attributes into columns. Both binary track readers use
`pyBigWig`. Writing bigBed additionally requires UCSC `bedToBigBed`.
Versioned outputs with sidecars require a fresh destination.

## Read and apply a PGS Catalog score

For a score accession, use `gl.download_pgs("PGS000001", build="GRCh38")` to fetch the
file and get its local path. Pass that path to `io.read_score()` or `gl.score_pgs()`.
[Download and register PGS Catalog files](Download.md#download-gwas-studies-and-pgs-scoring-files)

```python
import gwaslab_agent as gl
from gwaslab_agent import io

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
gwaslab-agent analysis score-pgs --path PGS000001_hmPOS_GRCh38.txt.gz \
  --pfile target --target-build GRCh38 --out sample-scores.tsv
```

Pass one local BED or PGEN fileset, or a VCF. The scoring command requires
PLINK 2, and the VCF input also uses the `gwaslab-agent[ref]` extra. It validates
the assembly and matches each row by position and allele. Supply
`score_build=` when the scoring file omits its effective assembly. By default,
every model row must match a unique target. Use `allow_partial=True` to score
the matched rows and log how many were skipped.

`SCORE1_SUM` is the additive score. It uses observed effect-allele dosages
with no mean imputation for missing genotypes. `DENOM` records the observed
allele count used for the average. Non-additive models raise an error before
scoring.

## Validate LD for fine-mapping

See [Fine-mapping inputs](concepts/intermediate-files.md#fine-mapping-inputs)
for the file list fields and how to move the referenced files.

SuSiE RSS, SuSiE colocalization, MESuSiE and MultiSuSiE share the same LD
input checks. SuSiE RSS and SuSiE colocalization apply them for both
Python and R. `run_coloc_susie()` prepares a single reference LD matrix
for the aligned two-study locus.

1. **Prepare signed LD.** GWASLab matches the reference variants by `CHR`,
   `POS` and allele pair. It orders both matrix axes to match the summary
   statistics and adjusts signs to the effect alleles (`EA`). Multi-study
   preparation keeps the variants matched in every reference. Single-study
   preparation uses PLINK 1.9 for BED, PLINK 2 for PGEN, and PLINK 2 followed
   by PLINK 1.9 for VCF or BGEN. For precomputed single-study LD, pass
   `extract_ld_matrix(ld_statistic="r", ...)` when the input contains signed
   correlations coded to the variant map's effect alleles.
2. **Check the file list and variant order.** Each row points to the locus
   summary statistics in `LOCUS_SUMSTATS` and the matrix in `LD_R_MATRIX`.
   Signed LD is declared as `LD_STATISTIC=r` and `LD_ALLELE_CODING=ea`.
   `SNPID_LIST` points to a one-column file with one SNP ID per line in
   matrix order. GWASLab compares those IDs row by row with the summary
   statistics, which must have unique, nonempty IDs and distinct `EA` and
   `NEA` alleles. A matrix declared as `r2` is rejected.
3. **Check matrix values.** A locus with *n* variants must have an *n* × *n*
   matrix with finite values in [−1, 1], symmetry and a diagonal of ones.
   The range, symmetry and diagonal checks allow an absolute tolerance of
   `1e-5`. Missing values raise an error by default. Set `fillldna=True` in
   Python or `--fillldna` in the CLI to fill off-diagonal pairs whose two
   entries are both missing. Each pair is filled with zero and the number
   of pairs is logged. Missing diagonal entries, one-sided missing values
   and infinities raise errors.
4. **Check agreement across studies.** MultiSuSiE and MESuSiE require one
   row per input study per locus. `SUBSTUDY` numbers run from 1 in input
   study order. When both columns are present, each `STUDY` label must
   match the input study indicated by `SUBSTUDY`. MESuSiE also accepts
   older lists with matching, unique `STUDY` labels in place of `SUBSTUDY`.
   A shared reference can use one matrix path for several studies. Each
   study has its own summary statistics file. The studies must have the same
   `SNPID`, `EA` and `NEA` in the same order. `CHR` and `POS` are compared
   when available in both tables. Both methods also require finite `BETA`,
   positive finite `SE` and a finite sample size greater than 2 for each
   study. Per-study errors identify the locus and study.

SuSiE RSS and MESuSiE warn when an older file list omits LD declarations
or the order sidecar. MultiSuSiE requires them by default. Use
`assume_aligned_ld=True` in Python or `--assume-aligned-ld` in the CLI only
after verifying that the legacy matrix contains signed `r`, uses `EA`
and follows the locus summary statistics order on both axes. The option
allows missing declarations and order information. All supplied fields,
cross-study comparisons and matrix values are still checked. The counted
allele and variant order of a bare numeric matrix require provenance
from its source.

SuSiE RSS's optional `kriging_rss` diagnostic compares observed and
LD-predicted z-scores after input validation. See the
[SuSiE tutorial](tutorial/07-finemap.md#does-the-reference-fit-the-study).

## Prepare LD for MultiSuSiE

Use one ancestry-matched LD reference per study, in the order used to create the
`SumstatsMulti` object. Keep genome builds consistent across summary statistics
and references. For signed `r`, GWASLab keeps the BIM allele coding and reads
the emitted SNP order for PLINK 1.9 BED, reads the `.vars` order from PLINK 2
`--r-unphased square ref-based` for PGEN, and computes correlations directly
from genotypes for VCF/BCF. To use precomputed LD, pass one ordered bundle per
study via `ld_bundle`. Use `ld_bundle` on its own, since it is mutually exclusive
with `bfile`, `pfile` and `vcf`.

```python
files = multi.calculate_ld_matrix_multi(
    ld_bundle=["eur.ld.zip", "eas.ld.zip"], loci=["rs123"], out="locus-inputs"
)
results = multi.run_multisusie_rss(filelist=files["filelist"])
```

For an external text matrix, give `io.read_ld()` its ordered variant table and
declare `statistic="r"` and the counted allele convention. For example, use
`allele_coding="ea"` when the matrix counts the allele in the table's `EA`
column. The table must include `CHR`, `POS`, `EA` and `NEA` for this
convention. Use `io.write_ld()` to save the result as a bundle.

```bash
gwaslab-agent analysis calculate-ld-matrix-multi --in eur.gsf --in eas.gsf \
  --ld-bundle eur.ld.zip eas.ld.zip --loci rs123 --out locus-inputs
gwaslab-agent analysis run-multisusie-rss --in eur.gsf --in eas.gsf \
  --filelist PATH_TO_FILELIST --out credible-sets.tsv
```

Use the file list path returned by the first command. For verified legacy
files, the CLI option is `--assume-aligned-ld`.

LD preparation can run on its own. To fit the model, install the
[optional MultiSuSiE backend](get-started/install.md#optional-extras).

## Where I/O lives

`gwaslab_agent.io` owns the format registry, codecs, typed handles and file publication.
`gwaslab_agent.schema` owns genome metadata and coordinates. `gwaslab_agent.reference` looks up
and downloads resources, then hands paths to the same readers. Analysis and
external-tool runners use these codecs for their results and exchange files.

See the [Python API reference](reference/objects.md) for signatures and the
[I/O ops reference](reference/io.md) for the CLI commands.

# VCF I/O in GWASLab

GWASLab provides functions for working with VCF (Variant Call Format) and BCF files, including automatic chromosome detection, LD matrix calculation, and format conversion.

For direct reference-panel genotype reads with `io.open_genotypes()`, see [Genomic data I/O](GenomicIO.md).

## Supported File Formats

GWASLab supports:
- VCF files (`.vcf`)
- Compressed VCF files (`.vcf.gz`)
- BCF files (`.bcf`)
- Indexed VCF/BCF files (with `.tbi` or `.csi` indices)

## VCF File Detection and Chromosome Handling

### `is_vcf_file()`

Check if a file is a VCF or BCF file by examining headers.

```python
from gwaslab_agent.io.formats.vcf import is_vcf_file

if is_vcf_file("variants.vcf.gz"):
    print("This is a VCF/BCF file")
```

| Parameter | DataType | Description | Default |
|-----------|----------|-------------|---------|
| `path` | `str` | Path to the file to check | Required |

**Returns:**
- `bool` - True if the file is a VCF/BCF file, False otherwise

---

### `auto_check_vcf_chr_dict()`

Automatically determine chromosome naming convention used in VCF/BCF files.

```python
from gwaslab_agent.io.formats.vcf import auto_check_vcf_chr_dict
from gwaslab_agent.common.log import Log

log = Log()
vcf_chr_dict = auto_check_vcf_chr_dict(
    vcf_path="variants.vcf.gz",
    vcf_chr_dict=None,
    log=log,
    species="homo sapiens",
)
```

| Parameter | DataType | Description | Default |
|-----------|----------|-------------|---------|
| `vcf_path` | `str` or `None` | Path to the VCF/BCF file to check. If None, returns vcf_chr_dict | Required |
| `vcf_chr_dict` | `dict` or `None` | Optional pre-defined chromosome dictionary. If None, the function will attempt to determine the appropriate dictionary | `None` |
| `log` | `gwaslab_agent.common.log.Log` | Logging object for recording process information | Required |
| `species` | `str` or `None` | Species whose chromosome names and numbers are used | `None` (human) |

**Returns:**
- `dict` - A chromosome dictionary mapping that matches the chromosome naming convention used in the VCF/BCF file

**Detection order:**
1. RefSeq IDs (for hg19 or hg38 builds)
2. Chromosome prefixes (e.g., "chr1", "Chr1", "CHR1")
3. Standard numeric chromosomes (e.g., 1, 2, 3, ...)

!!! note "Automatic Detection"
    The function automatically detects the chromosome naming convention and filters the dictionary to only include contigs present in the VCF file.
    
!!! note "For Users"
    In most cases, you don't need to call this function directly. Chromosome format conversion is handled automatically by `ChromosomeMapper` when using functions like `assign_rsid()`, `infer_strand()`, etc. This function is primarily for internal use or advanced scenarios.

---

### `check_vcf_chr_prefix()`

Check for chromosome prefix in VCF/BCF file headers.

```python
from gwaslab_agent.io.formats.vcf import check_vcf_chr_prefix
from gwaslab_agent.common.log import Log

log = Log()
prefix = check_vcf_chr_prefix("variants.vcf.gz", log)
if prefix:
    print(f"Chromosome prefix detected: {prefix}")
```

| Parameter | DataType | Description | Default |
|-----------|----------|-------------|---------|
| `vcf_bcf_path` | `str` | Path to VCF/BCF file | Required |
| `log` | `gwaslab_agent.common.log.Log` | Logging object | Required |

**Returns:**
- `str` or `None` - Detected chromosome prefix (e.g., "chr", "Chr", "CHR") if found, otherwise None

---

### `check_vcf_chr_NC()`

Check for RefSeq chromosome IDs in VCF/BCF file headers.

```python
from gwaslab_agent.io.formats.vcf import check_vcf_chr_NC
from gwaslab_agent.common.log import Log

log = Log()
chr_dict = check_vcf_chr_NC("variants.vcf.gz", log)
if chr_dict:
    print("RefSeq IDs detected")

!!! note "For Users"
    This function is primarily for internal use. For high-level functions like `assign_rsid()`, `infer_strand()`, etc., chromosome format conversion is handled automatically by `ChromosomeMapper`. You don't need to call this function directly.
```

| Parameter | DataType | Description | Default |
|-----------|----------|-------------|---------|
| `vcf_bcf_path` | `str` | Path to VCF/BCF file | Required |
| `log` | `gwaslab_agent.common.log.Log` | Logging object | Required |

**Returns:**
- `dict` or `None` - Chromosome mapping dictionary for detected build (hg19/hg38) if found, otherwise None

---

## LD Matrix Calculation from VCF

### `Sumstats.get_ld_matrix_from_vcf()`

Compute the r² matrix of the variants in a region from a tabix-indexed VCF/BCF reference panel,
and return the matched variants with the matrix in the same order.

```python
import gwaslab_agent as gl

mysumstats = gl.Sumstats("sumstats.tsv.gz", fmt="gwaslab", build="19")

matched, ld_matrix = mysumstats.get_ld_matrix_from_vcf(
    vcf_path="reference.vcf.gz",
    region="1:1000-5000",
    out="ld_output",
)
```

| Parameter | DataType | Description | Default |
|-----------|----------|-------------|---------|
| `vcf_path` | `str` or `Path` | Reference panel VCF/BCF (tabix-indexed); `"auto"` uses the 1000 Genomes panel of the study's ancestry and build | Required |
| `region` | `str` | `CHR:START-END` (1-based, inclusive) | Required |
| `tabix` | `str` | Path of the `tabix` binary; looked up on `PATH` when not given | `None` |
| `out` | `str` or `Path` | Directory for `chr<CHR>_<START>_<END>_sumstats.tsv.gz` and `..._ldmatrix.npy` | `None` |
| `verbose` | `bool` | Write progress to the log | `True` |

**Returns:**
- `tuple` - (matched_sumstats, ld_matrix) where:
  - `matched_sumstats`: the region's allele-matched variants, ordered to match `ld_matrix`
  - `ld_matrix`: r² matrix as a NumPy array

Variants are matched to the panel by position and alleles. Each pair's r² uses the samples
with complete genotypes for both variants. The function behind the method is
`gwaslab_agent.ops.ld.get_ld_matrix_from_vcf(sumstats, *, vcf_path, region, mapper=None, tabix=None,
export_path=None, species=None, log)`.

---

## Output to VCF Format

GWASLab can output summary statistics in GWAS-VCF format using `Sumstats.save()`. See [Save and export](guides/load-save/save.md#indexed-vcf) for details.

```python
# Output sumstats as VCF
mysumstats.save(out="./output", fmt="vcf", bgzip=True, tabix=True)
```

**GWAS-VCF format features:**
- Standard VCF format with GWAS-specific fields
- Automatic header generation with metadata
- Support for bgzip compression and tabix indexing
- Allele frequency information in INFO field
- Summary statistics in FORMAT column

---

## Examples

!!! example "Check VCF file and detect chromosome format"
    ```python
    from gwaslab_agent.io.formats.vcf import is_vcf_file, auto_check_vcf_chr_dict
    from gwaslab_agent.common.log import Log
    
    vcf_path = "reference.vcf.gz"
    
    if is_vcf_file(vcf_path):
        log = Log()
        vcf_chr_dict = auto_check_vcf_chr_dict(
            vcf_path=vcf_path,
            vcf_chr_dict=None,
            log=log,
        )
        print(f"Chromosome dictionary: {vcf_chr_dict}")
    ```

!!! example "Calculate LD matrix from VCF"
    ```python
    from gwaslab_agent.ops.ld import get_ld_matrix_from_vcf
    from gwaslab_agent.common.log import Log
    import pandas as pd
    
    # Prepare sumstats
    sumstats = pd.DataFrame({
        "CHR": [1, 1, 1, 1],
        "POS": [1000, 2000, 3000, 4000],
        "NEA": ["A", "C", "G", "T"],
        "EA": ["T", "G", "A", "C"],
        "P": [1e-5, 1e-6, 1e-7, 1e-8]
    })
    
    matched_sumstats, ld_matrix = get_ld_matrix_from_vcf(
        sumstats,
        vcf_path="reference.vcf.gz",
        region="1:500-5000",
        log=Log(),
    )
    
    print(f"Matched variants: {len(matched_sumstats)}")
    print(f"LD matrix shape: {ld_matrix.shape}")
    ```

!!! example "Export LD results"
    ```python
    # Export results to a directory with the Sumstats method
    matched_sumstats, ld_matrix = mysumstats.get_ld_matrix_from_vcf(
        vcf_path="reference.vcf.gz",
        region="1:1000-5000",
        out="./ld_results",
    )
    
    # Files saved:
    # - ./ld_results/chr1_1000_5000_sumstats.tsv.gz
    # - ./ld_results/chr1_1000_5000_ldmatrix.npy
    ```

!!! example "Output sumstats as VCF"
    ```python
    # Output in GWAS-VCF format
    mysumstats.save(
        out="./output",
        fmt="vcf",
        bgzip=True,
        tabix=True
    )
    
    # Output files:
    # - output.vcf.gz (bgzipped)
    # - output.vcf.gz.tbi (tabix index)
    ```

!!! example "Workflow: VCF to LD matrix for regional plot"
    ```python
    import gwaslab_agent as gl
    
    mysumstats = gl.Sumstats("sumstats.tsv.gz", fmt="gwaslab", build="19")
    
    # The method keeps the variants of the region and detects the VCF chromosome notation
    matched_sumstats, ld_matrix = mysumstats.get_ld_matrix_from_vcf(
        vcf_path="reference.vcf.gz",
        region="6:25000000-35000000",  # HLA region
    )
    
    # matched_sumstats and ld_matrix can be used with visualization functions
    ```

---

## Performance Tips

1. **Use tabix indexing**: For large VCF files, ensure they are indexed with tabix (`.tbi` or `.csi` files) for fast region-based queries.

2. **Filter by region**: When calculating LD matrices, filter your sumstats to the region of interest before calling `get_ld_matrix_from_vcf()` to reduce computation time; the function keeps only the variants inside `region`.

3. **Auto-detect chromosome format**: Use `auto_check_vcf_chr_dict()` to automatically handle different chromosome naming conventions without manual configuration.

4. **Export for reuse**: If you need to reuse LD matrices, use the `out` parameter (`export_path` for `gwaslab_agent.ops.ld.get_ld_matrix_from_vcf`) to save results, avoiding recalculation.

5. **Memory considerations**: LD matrix calculation can be memory-intensive for large numbers of variants. Consider processing in smaller regions if memory is limited.

---

## VCF Format Specification

VCF (Variant Call Format) is a text file format for storing genetic variation data. The format consists of:

1. **Header lines**: Starting with `##`, containing metadata
2. **Column header**: Starting with `#CHROM`, defining column names
3. **Data lines**: Tab-separated variant information

**Standard VCF columns:**
- `#CHROM`: Chromosome
- `POS`: Position (1-based)
- `ID`: Variant identifier
- `REF`: Reference allele
- `ALT`: Alternate allele(s)
- `QUAL`: Quality score
- `FILTER`: Filter status
- `INFO`: Additional information
- `FORMAT`: Format of genotype data
- Sample columns: Genotype data for each sample

**GWAS-VCF format:**
GWASLab outputs summary statistics in GWAS-VCF format, which includes:
- Standard VCF columns
- Allele frequency in INFO field (`AF=...`)
- Summary statistics (BETA, SE, P, etc.) in FORMAT column
- Study metadata in header

For more details, see the [VCF format specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf) and [GWAS-VCF format](https://github.com/MRCIEU/gwas-vcf-spec).


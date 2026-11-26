# HLA region

For post-GWAS analyses, we often exclude the HLA (Human Leukocyte Antigen) region due to its exceptional complexity of linkage disequilibrium (LD). The HLA region on chromosome 6 contains the most polymorphic genes in the human genome, with extensive LD patterns that can confound association analyses.

In GWASLab, `filter_variants(kind="hla")` selects the extended MHC (xMHC) region.

## Exclusion range: chr6:25-34 Mb

`filter_variants(kind="hla", keep=False)` removes variants in **chr6:25,000,000 ~ 34,000,000** (25-34 Mb). The same range is used for every genome build.

### Why 25-34 Mb instead of exact gene boundaries?

The actual gene boundaries for the extended MHC region are:

- **xMHC (HIST1H2AA ~ RPL12P1)**:
  - hg38: 25,726,063 ~ 33,400,644
  - hg19: 25,726,291 ~ 33,368,421

However, GWASLab uses the simplified **25-34 Mb range** for several practical reasons:

1. **Safety margin**: The rounded boundaries ensure complete coverage of the complex LD region, accounting for:
   - Variants near gene boundaries that may still be in strong LD
   - Coordinate differences between genome builds
   - Edge cases where variants might be slightly outside exact gene boundaries

2. **Consistency**: The same range (25-34 Mb) works for both hg19 and hg38, simplifying usage and avoiding build-specific confusion

3. **Standard practice**: Many GWAS analyses and tools use rounded boundaries (e.g., 25-34 Mb) for HLA exclusion, making results more comparable across studies

4. **Practical simplicity**: Round numbers are easier to remember, communicate, and use in analyses

5. **Comprehensive coverage**: The 25-34 Mb range fully encompasses the extended MHC region while providing a conservative buffer zone

## Region definitions

### Extended MHC (xMHC) region

The extended MHC region spans from HIST1H2AA to RPL12P1, covering approximately 7.6 Mb.

**Reference**: Horton, R., Wilming, L., Rand, V., Lovering, R. C., Bruford, E. A., Khodiyar, V. K., ... & Beck, S. (2004). Gene map of the extended human MHC. Nature Reviews Genetics, 5(12), 889-899.

**Exact gene boundaries**:
- Start: [HIST1H2AA](https://www.ncbi.nlm.nih.gov/gene/221613)
- End: [RPL12P1](https://www.ncbi.nlm.nih.gov/gene/729727)
- hg38: 25,726,063 ~ 33,400,644
- hg19: 25,726,291 ~ 33,368,421
- T2T-CHM13v2.0: 25,591,841 ~ 33,222,006

**GWASLab range**: chr6:25,000,000 ~ 34,000,000 (`kind="hla"`)

### Classical HLA region

The classical HLA region spans from GABBR1 to KIFC1, covering approximately 3.78 Mb.

**Reference**: Shiina, T., Hosomichi, K., Inoko, H., & Kulski, J. K. (2009). The HLA genomic loci map: expression, interaction, diversity and disease. Journal of human genetics, 54(1), 15-39.

**Exact gene boundaries**:
- Start: [GABBR1](https://www.ncbi.nlm.nih.gov/gene/2550)
- End: [KIFC1](https://www.ncbi.nlm.nih.gov/gene/3833)
- hg38: 29,602,238 ~ 33,409,896
- hg19: 29,570,015 ~ 33,377,673
- T2T-CHM13v2.0: 29,476,949 ~ 33,231,258

GWASLab has no preset for the classical region. Give it as a region instead (see below).

## Usage

```python
# Remove the extended MHC region (chr6:25-34 Mb)
mysumstats.filter_variants(kind="hla", keep=False)

# Keep only the extended MHC region
mysumstats.filter_variants(kind="hla")

# Remove the classical HLA region only, or any other range (1-based, inclusive)
mysumstats.filter_region(region="6:29500000-33500000", keep=False)
```

`kind="hla"` uses chr6:25-34 Mb for every build. For build-specific boundaries, pass the
coordinates from the tables above to `filter_region`. A BED file of intervals also works:
`filter_region(bed="regions.bed", keep=False)`.

From the command line:

```bash
gwaslab-agent loci filter-variants --in s.gsf --kind hla --no-keep --out no_mhc.gsf
gwaslab-agent loci filter-region --in s.gsf --region 6:29500000-33500000 --no-keep --out no_hla.gsf
```

!!! note "Changed in v5"
    `exclude_hla(mode=..., lower=..., upper=..., build=...)` from GWASLab 4.x is replaced by
    `filter_variants(kind="hla", keep=False)` for the 25-34 Mb range and
    `filter_region(region=..., keep=False)` for any other range.
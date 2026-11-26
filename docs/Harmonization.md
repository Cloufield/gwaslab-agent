# Harmonization

!!! note "v5 workflow"
    The workflow below describes v5. The method sections that follow include v4
    examples. For a worked v5 example, see the
    [harmonization tutorial](tutorial/03-harmonize.md) and the
    [harmonization API and CLI reference](reference/harmonize.md).

See [Allele frequency](calculations/allele-frequency.md) for the frequency comparison and inference rules.

GWASLab provides reference-dependent harmonization functions.

## Harmonization Workflow

`Sumstats.harmonize()` runs the stages below in order on a loaded `Sumstats` object.
Use reference files on the same genome build as the input. Each reference stage runs
when its input is supplied and the required columns are available.

[Open the complete harmonization decision tree](HarmonizationDecisionTree.md){ .md-button }

<ol class="gl-diagram-flow" aria-label="Harmonization stages" role="list">
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">1</em>
    <strong class="gl-diagram-title"><a href="QCDecisionTree.md#basic-qc">Basic QC</a></strong>
    <span class="gl-diagram-meta">Check IDs, standardize coordinates and alleles, then check statistics and normalize indels.</span>
    <span class="glf-tag gl-diagram-label"><code>basic_check=True</code></span>
  </li>
  <li class="glf-node gl-diagram-card gl-diagram-input">
    <em aria-hidden="true">2</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#fasta-alignment">Align to the FASTA</a></strong>
    <span class="gl-diagram-meta">Compare EA and NEA with the reference sequence, then apply supported corrections.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_seq</code></span>
  </li>
  <li class="glf-node gl-diagram-card gl-diagram-input">
    <em aria-hidden="true">3</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#frequency-inference">Resolve orientation with panel frequencies</a></strong>
    <span class="gl-diagram-meta">Infer the strand of palindromic SNPs and the orientation of ambiguous indels, then apply corrections.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_infer</code></span>
  </li>
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">4</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#rsid-assignment">Assign rsIDs</a></strong>
    <span class="gl-diagram-meta">Rebuild SNPIDs after the reference stages, then look up rsIDs by position and alleles.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_rsid_vcf</code></span>
  </li>
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">5</em>
    <strong class="gl-diagram-title"><a href="QCDecisionTree.md#deduplication-and-sorting">Deduplicate and sort</a></strong>
    <span class="gl-diagram-meta">Deduplicate if requested, then sort by genomic coordinates and reorder columns.</span>
    <span class="glf-tag gl-diagram-label"><code>remove=True</code> for deduplication</span>
  </li>
</ol>

```python
mysumstats.harmonize(
    ref_seq="reference.fasta",
    ref_infer="1kg.vcf.gz",
    ref_alt_freq="AF",
    ref_rsid_vcf="dbsnp.vcf.gz",
)
```

The tables use **v5 `STATUS`** field values. Each value is a hex digit in the
per-variant code, for example `align=2 (flip)`. `fixed` records changes as flags
that can be combined, so `0x01 | 0x02` records both an allele swap and a reverse
complement. See the [field layout and all values](StatusCode.md#the-field-code).

### Basic QC

With `basic_check=True` (the default), GWASLab checks IDs, coordinates, alleles and
statistics, normalizes indels, and sorts before the reference stages. Some QC
filters remove rows even with `remove=False`. See the
[QC decision tree](QCDecisionTree.md#basic-qc) for the conditions and
`STATUS` values.

### FASTA alignment

The reference check compares the effect allele (EA), the non-effect allele
(NEA), and their reverse complements with the reference sequence at CHR:POS.
For rows with a recorded FASTA outcome, it writes `source=1 (fasta)`.
The first allele-statistics correction pass then acts on `flip`, `rc`, and
`rc_flip`.

| FASTA result | `align` after the check | Correction and resulting status |
| --- | --- | --- |
| NEA matches REF | `1 match` | Keep alleles and statistics. |
| EA matches REF | `2 flip` | Swap EA/NEA and flip allele-specific statistics. Set `align=1 match` and `fixed=0x01 swapped`. |
| Reverse-complemented NEA matches REF | `3 rc` | Reverse-complement both alleles. Set `align=1 match` and `fixed=0x02 rc`. |
| Reverse-complemented EA matches REF | `4 rc_flip` | Reverse-complement and swap the alleles, then flip the statistics. Set `align=1 match` and both `fixed` flags (`0x03` together). |
| Both unequal-length alleles match | `5 ambiguous` | Keep alleles for possible resolution by panel frequencies. |
| Both unequal-length reverse complements match | `6 rc_ambiguous` | Keep alleles. |
| Neither orientation matches | `7 not_on_ref` | Keep the unresolved status. |
| No FASTA sequence for this chromosome | `8 no_ref` | Keep the unresolved status. |

An allele swap negates signed effects such as BETA and Z, complements the
effect allele frequency (`1 - EAF`), and inverts odds ratios when present.
For example, if FASTA has A and the input has EA=A, NEA=G, BETA=0.20 and
EAF=0.85, the check records `align=2 flip`. The correction yields EA=G, NEA=A,
BETA=−0.20 and EAF=0.15, with `align=1 match` and `fixed=0x01 swapped`.

### Frequency inference

With `ref_infer` and an `EAF` column, GWASLab looks up the panel frequency
(`RAF`, the panel frequency of EA) using the REF/ALT alleles at the site. A
record with REF=NEA and ALT=EA gives its ALT AF. A record with REF=EA and ALT=NEA
gives the NEA frequency, so RAF is `1 - AF`. For an aligned palindromic SNP
(A/T or C/G) that passes both MAF thresholds, it compares EAF with RAF and
`1 - RAF`. The closer frequency determines orientation, with ties classified
as forward. For an indel with `align=5 (ambiguous)`, it uses `daf_tolerance` to
test the possible orientations. When the panel contains both allele orders, it
compares each record using its own ALT frequency. The second correction pass
applies the inferred swaps and reverse-strand statistic flips.

| Outcome | `STATUS` after inference | Correction and resulting status |
| --- | --- | --- |
| Non-palindromic SNP | `strand=1 not_applicable` | No frequency-based correction. |
| Forward palindromic SNP | `strand=2 forward` | Keep alleles and statistics. |
| Reverse palindromic SNP | `strand=3 reverse` | Flip the statistics once while keeping the allele labels. Add `fixed=0x04 strand_flipped`. |
| MAF too high | `strand=4 maf_too_high` | Keep the unresolved orientation. |
| No usable panel AF for a candidate with EAF | `strand=5 not_in_panel` and `panel=4 not_found` | Keep the unresolved orientation. |
| Palindromic SNP blocked by unresolved reference alignment | `strand=6 blocked` | Keep the unresolved orientation. |
| Indel resolves to the current allele order | `align=1 match`, `source=2 panel_af`, `strand=1 not_applicable`, `panel=1 concordant` | Keep alleles and statistics. |
| Indel resolves to the swapped allele order | `align=2 flip`, `source=2 panel_af`, `strand=1 not_applicable`, `panel=1 concordant` | Swap EA/NEA and flip statistics. Set `align=1 match` and add `fixed=0x01 swapped`. |
| Indel found but frequency does not resolve its orientation | `align=5 ambiguous`, `strand=1 not_applicable`, `panel=3 found` | Keep alleles and statistics. |

### rsID assignment

With `ref_rsid_vcf`, GWASLab looks up rsIDs by CHR, POS and the allele pair on
rows with valid coordinates and eligible allele types. If `ref_seq` or
`ref_infer` was supplied, it first rebuilds SNPIDs for rows with valid
coordinates. Rows that meet the `harmonised` status preset get a full
`CHR:POS:NEA:EA` ID (`snpid=3 built_full`); other rows with valid coordinates get
`CHR:POS` (`snpid=4 built_chrpos`).

Among rows selected for lookup, it writes `rsid=2 (assigned)` when the reference
supplies an ID and `rsid=3 (missing)` when the ID is still missing.
`overwrite="empty"` fills missing IDs, `"invalid"` also replaces non-rs IDs, and
`"all"` attempts to reassign all eligible IDs.

### Deduplication and sorting

With `remove=True`, GWASLab deduplicates after the reference stages. It then
sorts coordinates when present and reorders columns. See the
[deduplication and sorting tree](QCDecisionTree.md#deduplication-and-sorting)
for the rules and `STATUS` values.

Use `mysumstats.lookup_status()` to see counts by decoded status. The object's
`is_harmonised` flag is set when the workflow finishes, including when optional
reference stages were skipped. Per-row fields show which outcomes were recorded.

## Methods summary

| Sumstats Methods       | Options                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   | Description                                                                                                                       |
|------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------|
| `.check_ref()`         | `ref_path`                                                                                                                                                                                                                                                                                                                                                                                                                                                                          | Check alignment with a reference genome FASTA file                                                                                |
| `.assign_rsid()`       | `ref_rsid_tsv`,<br /> `ref_rsid_vcf`,<br /> `threads=1`, <br />`chunksize=5000000`, <br />`overwrite="empty"`                                                                                                                                                                                                                                                                                                                                                                       | Annotate **rsID** using a reference tabular file or VCF/BCF file                                                                      |
| `.infer_strand()`      | `ref_infer`,<br />`ref_alt_freq=None`,<br />`maf_threshold=0.40`,<br />`remove_snp=""`,<br />`daf_tolerance=0.2`, ,<br />`mode="pi"`,<br />`threads=1`,<br />`remove_indel=""`                                                                                                                                                                                                                                                                                                                                            | Infer the strand of palindromic variants/indistinguishable indels using reference VCF/BCF files based on allele frequency in **INFO** |
| `.check_af()`         | `ref_infer`,<br />`ref_alt_freq=None`,<br />`maf_threshold=0.40`,<br />`threads=1`                                                                                                                                                                                                                                                                                                                                                                                                                                        | Calculate difference in allele frequencies (**DAF**) between sumstats **EAF** and reference VCF **ALT** frequency                                                         |
| `.flip_allele_stats()` |                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           | After alignment and inferring, flip the alleles and allele-specific statistics to harmonize the variants.                         |
| `.harmonize()`         | `basic_check=True`, <br /> `ref_seq=None`,<br />`ref_rsid_tsv=None`,<br />`ref_rsid_vcf=None`,<br />`ref_infer=None`,<br />`ref_alt_freq=None`,<br />`maf_threshold=0.40`,<br />`threads=1`,<br />`remove=False`,<br />`sweep_mode=False`,<br />`checkref_args={}`,<br />`removedup_args={}`,<br />`assignrsid_args={}`,<br />`inferstrand_args={}`,<br />`flipallelestats_args={}`,<br />`fixid_args={}`,<br />`fixchr_agrs={}`,<br />`fixpos_args={}`,<br />`fixallele_args={}`,<br />`sanitycheckstats_args={}`,<br />`normalizeallele_args={}` | All-in-one function for harmonization                                                                                             |

## Align NEA with REF in the reference genome

`.check_ref()`:  Check if **NEA** is aligned with the reference sequence. After checking, the tracking status code will be changed accordingly.

| `.check_ref()` options                  | DataType   | Description                                                                               | Default                            |
|-----------------------------------------|------------|-------------------------------------------------------------------------------------------|------------------------------------|
| `ref_path`                              | `string`   | path to the reference genome FASTA file.                                                  |                                    |
| `ref_seq_mode` (available since v3.4.42) | `v` or `s` | `v` for vectorized implementation (faster); `s` for single row iteration mode                     | `v` since v3.4.42 (except v3.4.43) |

!!! note "Chromosome Conversion"
    Chromosome format conversion between sumstats and reference files is handled automatically by `ChromosomeMapper` (accessed via `mysumstats.mapper`). No manual `chr_dict` parameter is needed.

!!! example
    ```python
    mysumstats.check_ref(ref_path="ref_genome.fa")
    mysumstats.flip_allele_stats()
    ```
!!! note
    `check_ref()` only change the status code. Use [flip function](#flip-allele-specific-statistics) `.flip_allele_stats()` to flip the allele-specific stats.

## Assign rsID according to CHR, POS, REF/ALT

`.assign_rsid()` : Annotated variants with **rsID** using a reference tsv file (1KG variants) and reference vcf file (tabix indexed, entire dbSNP).

See [https://cloufield.github.io/gwaslab/AssignrsID/](https://cloufield.github.io/gwaslab/AssignrsID/)

!!! warning "gwaslab 4.2.0–4.2.1"
    `.assign_rsid(ref_rsid_vcf=..., threads>1)` could permute rsIDs across variants (issue [#225](https://github.com/Cloufield/gwaslab/issues/225)). Re-run assignment on affected outputs. Details: [AssignrsID.md](AssignrsID.md).

!!! example
    ```python
    mysumstats.assign_rsid(ref_rsid_tsv = gl.get_path("1kg_dbsnp151_hg19_auto"), 
                           ref_rsid_vcf = "/home/user/mydata/d_disk/dbsnp/GCF_000001405.25.vcf.gz",
                           threads=1)
    ```

- For TSV file, variants will be matched using **SNPID** (**CHR**:**POS**:**NEA**:**EA**) for quick assigning.
- For VCF file, GWASLab will first extract all variants in the reference file with matching **CHR** and **POS**. And then compare **EA**/**NEA** in sumstats with **REF**/**ALT** in reference vcf. When matching, it will annotate the variant in sumstats with the matching **rsID** in reference vcf.
- `overwrite` applies to rsIDs already on the object. With both TSV and VCF references, assignment is TSV first then VCF for remaining missing eligible variants (including `overwrite="all"`). See [Assign rsID](AssignrsID.md#overwrite-modes).  

## Check palindromic SNPs or indistinguishable Indels

`.infer_strand()` and `.infer_strand2()`:

- Infer the strand for palindromic SNPs (A/T, T/A, G/C, C/G) with **MAF** ≤ `maf_threshold`. 
- Check the alignment status of indels with the **REF** allele in a reference VCF/BCF file and verify if the allele frequencies are consistent (**DAF** < `daf_tolerance`).
- When both a direct (`REF`=**NEA**, `ALT`=**EA**) and a swapped-allele (`REF`=**EA**, `ALT`=**NEA**) VCF record exist at the same site (typical after `split_norm`), assign the sumstats row to the record with the smaller independent DAF. Digit 7 = `3` keeps alleles; `6` rewrites EA/NEA to the other record’s allele order (`flip_allele_stats` then `6`→`4`). This is record assignment, not strand.
- Update **STATUS** code 7th digit to reflect strand inference results (0=non-palindromic, 1=forward palindrome, 5=reverse palindrome needs flip then 2 after `flip_allele_stats`, 3=indel aligned to this VCF record, 6=indel alleles rewritten to the other record then 4 after `flip_allele_stats`, 7=indistinguishable / **MAF** too high or indel DAF-ambiguous, 8=not found, 9=unchecked).

!!! info "DAF in GWASLab"
    **DAF** in GWASLab: Difference between effect allele frequency (**EAF**) in sumstats and **ALT** frequency in reference VCF/BCF file

!!! note
    This **DAF** in GWASLab is not the derived allele frequency in evolutionary genetics.

| `.infer_strand()` options | DataType          | Description                                                                                                                 | Default                  |
|---------------------------|-------------------|-----------------------------------------------------------------------------------------------------------------------------|--------------------------|
| `ref_infer`               | `string`          | path to the reference VCF/BCF file (must be tabix-indexed for efficient querying).                                                                |                          |
| `ref_alt_freq`            | `string`          | the field for alternative allele frequency in VCF INFO (e.g., "AF", "AF_popmax", "gnomAD_AF"). If None, auto-detection is attempted.                                                                          |                          |
| `maf_threshold`           | `float`          | maximum minor allele frequency threshold. Only palindromic SNPs with **MAF** ≤ `maf_threshold` will be inferred                                                          | `0.4`                    |
| `ref_maf_threshold`       | `float`          | maximum minor allele frequency threshold for reference **RAF**. Used as additional filter for both palindromic SNPs and indels. | `0.4`                    |
| `daf_tolerance`           | `float`          | difference in allele frequency tolerance for indels. One VCF record: \|**EAF** - **RAF**\| or \|**EAF** - (1-**RAF**)\| < `daf_tolerance`. Two records (direct and swapped REF/ALT at the same site): assign by the smaller independent DAF, not first tabix hit. | `0.2`                    |
| `remove_snp`              | ` `, `7` or `8`   | `7` remove palindromic SNPs with **MAF** unable to infer. `8`: remove palindromic SNPs with No information in reference VCF/BCF | ``                       |
| `remove_indel`            | ` ` or `8`        | `8`: indistinguishable indels with No information in reference VCF/BCF                                                      | ``                       |
| `mode`                    | `p`, `i`, or `pi` | `p`: infer palindromic SNPs only. `i`: infer indels only. `pi`: infer both (default).                                                                            | `pi`                     |
| `threads`                 | `int`             | number of CPU threads to use                                                                                                | `1`                      |
| `cache_options` (available since v3.4.42)           | `dict`            | options for using cache to speed up this step                                                                                                     | `None`                   |

| `.infer_strand2()` options | DataType          | Description                                                                                                                 | Default                  |
|----------------------------|-------------------|-----------------------------------------------------------------------------------------------------------------------------|--------------------------|
| `path` / `vcf_path` / `tsv_path` | `string` | path to reference file (VCF/BCF or TSV). `vcf_path` overrides `path`, `tsv_path` overrides both. If TSV not provided, generated from VCF. |                          |
| `assign_cols`              | `tuple` or `str`  | column names to extract from reference (default: ("AF",)). First column will be renamed to RAF.                            | `("AF",)`                |
| `maf_threshold`           | `float`          | maximum minor allele frequency threshold for sumstats EAF                                                          | `0.4`                    |
| `ref_maf_threshold`       | `float`          | maximum minor allele frequency threshold for reference RAF                                 | `0.4`                    |
| `daf_tolerance`           | `float`          | same as `.infer_strand()`: one-record DAF vs RAF; two records at one site assigned by smaller independent DAF | `0.2`                    |
| `threads`                 | `int`             | number of CPU threads for processing                                                                                                | `6`                      |
| `reuse_lookup`            | `bool`            | if True, reuse existing lookup table TSV file if found                                                                     | `True`                   |
| `convert_to_bcf`          | `bool`            | if True, convert VCF to BCF format for faster processing                                                                   | `False`                  |
| `strip_info`              | `bool`            | if True, strip INFO fields from VCF during lookup table generation                                                          | `True`                   |

!!! note "Chromosome Conversion"
    Chromosome format conversion is handled automatically by `ChromosomeMapper`. No manual `chr_dict` parameter is needed.


| `cache_options` | DataType                                  | Description                                                                                                                                                                                                                                             | Default |
|-----------------|-------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------|
| `cache_manager` | CacheManager object or `None`               | If any between cache_loader and cache_process is not None, or use_cache is True, a CacheManager object will be created automatically.                                                                                                                   |         |
| `trust_cache`   | `bool`                                      | Whether to completely trust the cache or not. Trusting the cache means that any key not found inside the cache will be considered as a missing value even in the VCF file.                                                                              | True    |
| `cache_loader`  | Object with a get_cache() method or `None`  | Object with a get_cache() method or None.                                                                                                                                                                                                               |         |
| `cache_process` | Object with an apply_fn() method or `None` | Object with an apply_fn() method or None.                                                                                                                                                                                                               |         |
| `use_cache`     | `bool`                                      | If any of the cache_manager, cache_loader or cache_process is not None, this will be set to True automatically. If set to True and all between cache_manager, cache_loader and cache_process are None, the cache will be loaded (or built) on the spot. | False   |

!!! example
    ```python
    # Old method: per-variant VCF queries (good for small datasets)
    mysumstats.infer_strand(ref_infer=gl.get_path("1kg_eas_hg19"),
                            ref_alt_freq="AF",
                            maf_threshold=0.40,
                            daf_tolerance=0.20,
                            threads=4)
    mysumstats.flip_allele_stats()

    # New optimized method: bulk lookup table (faster for large datasets)
    mysumstats.infer_strand2(vcf_path=gl.get_path("1kg_eas_hg19"),
                             maf_threshold=0.40,
                             ref_maf_threshold=0.40,
                             daf_tolerance=0.20,
                             threads=6)
    mysumstats.flip_allele_stats()

    # Using cache to speed up old method
    mysumstats.infer_strand(ref_infer=gl.get_path("1kg_eas_hg19"),
                            cache_options={"use_cache":True})
    mysumstats.flip_allele_stats()
    ```
    
!!! note
    `infer_strand()` and `infer_strand2()` only change the status code. Use [flip function](#flip-allele-specific-statistics) `.flip_allele_stats()` to flip the allele-specific stats.
    
!!! tip "When to use infer_strand2()"
    Use `.infer_strand2()` for:
    - Large datasets (millions of variants)
    - When you have `bcftools` installed
    - When you want faster processing with reduced I/O operations
    - When you plan to reuse lookup tables for multiple runs
    
    Use `.infer_strand()` for:
    - Small to medium datasets (< 1 million variants)
    - When `bcftools` is not available
    - When you need maximum parallelization across CPU cores


## Check the difference in allele frequency

`.check_af()` : Check the allele frequency discrepancy with a reference VCF/BCF file. This function calculates the difference (**DAF**) between the effect allele frequency (**EAF**) in your sumstats and the alternative allele frequency (**ALT_AF**) in the reference VCF.

**Purpose:**

- Quality control: Identify variants with large differences in allele frequency between sumstats and reference
- Validation: Verify that **EAF** values in sumstats are consistent with reference population frequencies
- Detect potential issues: Large |**DAF**| values (> 0.2) may indicate allele mismatches, strand flips, or data quality issues

**Important:** Please make sure your sumstats are already harmonized, and the variants in reference VCF are also aligned. GWASLab will retrieve information only for matched variants (**CHR**, **POS**, **EA**-**ALT**, and **NEA**-**REF**).

| `.check_af()` options | DataType | Description                                                                                 | Default                  |
|------------------------|----------|---------------------------------------------------------------------------------------------|--------------------------|
| `ref_infer`            | `string` | path to the reference VCF/BCF file (must be tabix-indexed for efficient querying).                                |                          |
| `ref_alt_freq`         | `string` | the field for alternative allele frequency in VCF INFO (e.g., "AF", "AF_popmax", "gnomAD_AF"). If None, auto-detection is attempted.                                          |                          |
| `maf_threshold`        | `float`  | minor allele frequency threshold for filtering variants. Only variants with MAF ≤ threshold in both sumstats and reference are included in DAF statistics. | `0.4`                    |
| `column_name`           | `string` | name of the column to store DAF values                                                      | `"DAF"`                  |
| `suffix`               | `string` | suffix to append to column name (useful when comparing multiple reference populations)      | `""`                     |
| `threads`              | `int`    | number of CPU threads to use                                                                | `1`                      |
| `force`                | `bool`   | if True, check all variants regardless of STATUS codes                                       | `False`                  |

!!! example
    ```python
    mysumstats.check_af(ref_infer=gl.get_path("1kg_eas_hg19"), 
                        ref_alt_freq="AF",
                        threads=2)
    ```

**Terminology:**

- **DAF**: Difference in Allele Frequency = **EAF** (sumstats) - **ALT_AF** (reference VCF)
- **EAF**: Effect allele frequency (from your sumstats)
- **RAF**: Panel frequency of **EA** from the reference VCF/BCF: the ALT AF of a REF=NEA, ALT=EA record, or 1 − ALT AF of a REF=EA, ALT=NEA record (`infer_strand`)

**Interpretation:**

- Positive **DAF**: **EAF** in sumstats is higher than reference
- Negative **DAF**: **EAF** in sumstats is lower than reference
- Large |**DAF**| values (> 0.2) may indicate:
  - Population differences (expected for population-specific variants)
  - Allele mismatches (check **EA**/**NEA** alignment)
  - Strand flips (use `infer_strand()` to resolve)
  - Data quality issues (verify EAF calculation in sumstats)

You may want to check the allele frequency discrepancy with a reference VCF. Just specify the path and the right allele frequency for your target ancestry in INFO field.

## Allele frequency correlation plot

GWASLab will simply calculate DAF = EAF (sumstats) - frequency in VCF file, and store the results in DAF column. 

DAF can then be used for plotting (`.plot_daf()`) or filter variants.

!!! example
    ```python
    fig = mysumstats.plot_daf(daf_threshold=0.12)
    ```
![image](https://github.com/Cloufield/gwaslab/assets/40289485/0c607470-bbb6-4f11-93fe-038a53f6eebb)

## Flip allele-specific statistics

`.flip_allele_stats()` :  Flip allele-specific statistics to harmonize the variants based on the tracking status code in STATUS. 

!!! example
    ```python 
    mysumstats.check_ref(ref_path="ref_genome.fa")
    mysumstats.flip_allele_stats()
    
    mysumstats.infer_strand()
    mysumstats.flip_allele_stats()
    ```

## Sweep Mode for Large Datasets

!!! info "Available since v3.4.42"

Sweep mode is an optimized processing mode designed for large datasets that significantly improves performance when harmonizing summary statistics with reference VCF/BCF files by reducing I/O operations. Sweep mode uses **bcftools** for efficient VCF/BCF processing.

!!! warning "bcftools Required"
    Sweep mode requires **bcftools** to be installed and available in your PATH. If bcftools is not found, GWASLab will raise a `RuntimeError`.
    
    **Verify bcftools installation:**
    ```bash
    bcftools --version
    ```
    
    **Example output:**
    ```
    bcftools 1.19
    Using htslib 1.19
    Copyright (C) 2023 Genome Research Ltd.
    License Expat: The MIT/Expat license
    This is free software: you are free to change and redistribute it.
    There is NO WARRANTY, to the extent permitted by law.
    ```

### How Sweep Mode Works

When `sweep_mode=True`, GWASLab uses a different processing strategy that creates lookup tables instead of querying the reference file per-variant:

- **Normal mode (sweep_mode=False)**: 
  - For **strand inference** (`ref_infer`): Uses `_parallelize_infer_strand` which queries the reference VCF/BCF file using tabix for each variant (or chunk of variants). Each query requires a separate I/O operation to the reference file.
  - For **rsID assignment** (`ref_rsid_vcf`): Uses `_parallelize_assign_rsid` which also performs per-variant or per-chunk tabix queries against the reference VCF/BCF file.

- **Sweep mode (sweep_mode=True)**: 
  - For **strand inference** (`ref_infer`): Uses `_infer_strand_with_annotation` which:
    1. First extracts all needed variants from the reference VCF/BCF in **one pass** using **bcftools** (`bcftools view`, `bcftools query`) to create a lookup table (TSV)
    2. Then annotates all variants in your sumstats using this lookup table (fast in-memory operations)
    3. Finally infers strand orientation using the annotated allele frequencies
  - For **rsID assignment** (`ref_rsid_vcf`): Uses `_assign_rsid` which:
    1. First extracts a lookup table from the reference VCF/BCF in **one pass** using **bcftools** (`bcftools view`, `bcftools query`, `bcftools index`) via `_extract_lookup_table_from_vcf_bcf`
    2. Then assigns rsIDs to all variants using `_assign_from_lookup` (fast in-memory operations)

### Key Advantages of Sweep Mode

- **Reduced I/O operations**: Instead of many tabix queries (one per variant/chunk), sweep mode makes a single pass through the reference file to extract all needed data
- **Better performance for large datasets**: The lookup table approach scales better when processing millions of variants
- **Reusable lookup tables**: The extracted lookup tables can be saved and reused in subsequent runs (if `lookup_path` is specified)
- **Lower overhead**: Fewer file system operations and less network I/O (if using remote files)

### When to Use Sweep Mode

Use sweep mode when:
- Processing **large datasets** (millions of variants)
- Using **large reference VCF/BCF files** (e.g., full dbSNP, 1000 Genomes)
- You want to **minimize I/O operations** and improve throughput
- You plan to **reuse lookup tables** for multiple harmonization runs
- Processing variants from **remote/network-mounted** reference files

Use normal mode when:
- Processing **small to medium datasets** (< 1 million variants)
- You need **maximum parallelization** across CPU cores (normal mode parallelizes tabix queries)
- The reference file is **small or already indexed** in a way that makes per-variant queries efficient
- You prefer **lower memory usage** (sweep mode loads lookup tables into memory)

### Usage Example

!!! example
    ```python
    # Harmonization with sweep mode for large dataset
    mysumstats.harmonize(
        ref_seq="/path/to/reference.fasta",
        ref_rsid_vcf="/path/to/dbsnp.vcf.gz",
        ref_infer="/path/to/reference.vcf.gz",
        ref_alt_freq="AF",
        sweep_mode=True,  # Enable sweep mode
        threads=8
    )
    
    ```

!!! note
    - Sweep mode only affects processing with `ref_rsid_vcf` (VCF/BCF files) and `ref_infer` (for strand inference)
    - TSV-based rsID assignment (`ref_rsid_tsv`) always uses the same efficient method regardless of sweep mode
    - Sweep mode uses **bcftools** for VCF/BCF processing - ensure bcftools is installed and in your PATH (see version info above)
    - Sweep mode creates temporary lookup TSV files that can be reused if you specify `lookup_path` in the kwargs
    - The lookup table extraction step may take some time initially, but subsequent annotation is very fast
    - bcftools operations are parallelized using the `threads` parameter

## Assign CHR and POS according to rsID and reference data

```python
mysumstats.rsid_to_chrpos()  

mysumstats.rsid_to_chrpos2()  
```


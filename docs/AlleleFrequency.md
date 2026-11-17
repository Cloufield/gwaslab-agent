# Scatter & Distribution plot : allele frequency comparison

!! info "Available from v3.4.15"


## .check_af()

Calculate the difference in allele frequency (**DAF**) between the effect allele frequency (**EAF**) in your sumstats and the alternative allele frequency (**ALT_AF**) in a reference VCF/BCF file.

**Purpose:**

- Quality control: Identify variants with large differences in allele frequency
- Validation: Verify **EAF** values are consistent with reference population frequencies
- Detect issues: Large |**DAF**| values (> 0.2) may indicate allele mismatches, strand flips, or data quality issues

**DAF Calculation:**

- **DAF** = **EAF** (sumstats) - **ALT_AF** (reference VCF)
- Positive **DAF**: **EAF** in sumstats is higher than reference
- Negative **DAF**: **EAF** in sumstats is lower than reference

```python
# Check the difference between the EAF in the sumstats and the allele frequency in VCF files
mysumstats.check_af(ref_infer="path/to/reference.vcf.gz",
                  ref_alt_freq="AF",
                  maf_threshold=0.40,
                  threads=2)
```

**Parameters:**

- `ref_infer`: Path to reference VCF/BCF file (must be tabix-indexed)
- `ref_alt_freq`: Field name for ALT frequency in VCF INFO (e.g., "AF", "AF_popmax", "gnomAD_AF")
- `maf_threshold`: **MAF** threshold for filtering variants (default: 0.40)
- `column_name`: Column name to store **DAF** values (default: "DAF")
- `threads`: Number of CPU threads (default: 1)

For more details, see [Harmonization documentation](https://cloufield.github.io/gwaslab/Harmonization/#check-the-difference-in-allele-frequency).

## .plot_daf()

```python
# allele frequency correlation plot
fig = mysumstats.plot_daf(daf_threshold=0.16, out="af_correlation.png")
```

```bash
gwaslab viz plot-daf --in s.gsf --daf-threshold 0.16 --out af_correlation.png
```

Run `check_af()` first (it adds `DAF`); a table with an `RAF` column works too. For check_af(), see [here](https://cloufield.github.io/gwaslab/Harmonization/#check-the-difference-in-allele-frequency). The plot shows EAF against the reference frequency with a regression line and marginal histograms; variants with |DAF| above `daf_threshold` are drawn in `highlight.colors`. It returns the `Figure` only (v4 returned the figure and the outliers; `threshold=` is now `daf_threshold=`, `save=`/`save_kwargs=` are `out=`). Parameters: [viz.plot_daf](reference/viz.md#vizplot_daf).

Style keys: `scatter.*` (points), `highlight.colors`, `highlight.size` (outliers), `regression.*` (fitted line), `thresholds.*` (y = x and threshold guides), `figure.width`.

## Examples

!!! example
    ```python
    mysumstats = gl.Sumstats("t2d_bbj.txt.gz",
                 snpid="SNP",
                 chrom="CHR",
                 pos="POS",
                 ea="ALT",
                 nea="REF",
                 neaf="Frq",
                 beta="BETA",
                 se="SE",
                 p="P",
                 direction="Dir",
                 n="N",nrows=10000)
    
    # harmonize
    mysumstats.harmonize(basic_check = True, 
                         ref_seq=gl.get_path("ucsc_genome_hg19"))
    ```
    <img width=600 src="https://github.com/Cloufield/gwaslab/assets/40289485/dc3716d6-1b85-42dd-99ca-d0a38a3ad6a1">

    ```python
    # check the difference in allele frequency with reference vcf
    mysumstats.check_af(ref_infer=gl.get_path("1kg_eas_hg19"), 
                        ref_alt_freq="AF",
                        threads=2)
    ```
    <img width=600 src="https://github.com/Cloufield/gwaslab/assets/40289485/8cdc53b4-f661-40d6-a61b-ab5f23af6a4c">

    ```python
    # plot, then select the outliers from the table
    fig = mysumstats.plot_daf(daf_threshold=0.12, out="af_correlation.png")
    outliers = mysumstats.data.loc[mysumstats.data["DAF"].abs() > 0.12]
    ```
    <img width=600 src="https://github.com/Cloufield/gwaslab/assets/40289485/0e9c92d4-3bea-4734-8ba6-76f7fc6e329b">

    ```python
    outliers
    ```


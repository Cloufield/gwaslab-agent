---
title: Tutorial
summary: One GWAS from the raw file to publication figures, chapter by chapter.
---

# Tutorial

This tutorial follows one study from the downloaded file to publication figures: load it,
check it, harmonize it, find and plot the associated loci, fine-map one of them, estimate
heritability, compare it with other traits, and save the result. Each chapter ends with the
file the next chapter starts from, so you can stop and resume at any chapter.

The pages use the [v5 development checkout](../get-started/install.md#v5-development-checkout).
For a specific task, see the [guides](../guides/index.md). For op parameters and command
syntax, see [API & CLI](../reference/explorer.md).

| | Chapter | You get |
|---|---|---|
| 0 | [Data](#0-data) (this page) | the sample files |
| 1 | [Load and look](01-load.md) | a `Sumstats` object, a first summary |
| 2 | [Quality control](02-qc.md) | checked sumstats, STATUS codes, a stratified QQ plot |
| 3 | [Harmonize](03-harmonize.md) | build confirmed, rsIDs, alleles aligned to the reference, a DAF plot |
| 4 | [Genome-wide view](04-genome-wide.md) | Manhattan and QQ plots, SNP density |
| 5 | [Loci](05-loci.md) | lead variants, nearest genes, novel loci, phenogram, Sankey |
| 6 | [One locus](06-locus.md) | regional plot with LD, LD heatmap, LD matrix |
| 7 | [Fine-mapping](07-finemap.md) | PIPs and credible sets with ABF and SuSiE, a panel figure |
| 8 | [Heritability and power](08-heritability.md) | SNP heritability and LDSC intercept, trumpet plot, power |
| 9 | [Several studies](09-several-studies.md) | Miami plot, effect comparison, genetic correlation, [two-sample MR](09-several-studies.md#two-sample-mendelian-randomization) |
| 10 | [Compose and save](10-compose-and-save.md) | a vector figure, SSF and GSF exports, a replayable pipeline |

For a shorter run through QC, lead variants and plotting, see the [quick start](../index.md#quick-start).
For a single offline run on the real BBJ T2D summary statistics, see the
[end-to-end GWASLab v5 workflow](../examples/end-to-end.md).

## 0. Data

The study is the BioBank Japan GWAS of type 2 diabetes (Suzuki et al., *Nat Genet* 2019,
191,764 people), coordinates on GRCh37. To keep the download small the file holds the
HapMap3 variants of all chromosomes plus every variant on chromosome 7, 1.1 million rows.

| File | What it is | Used in |
|---|---|---|
| `bbj_t2d_hm3_chr7_variants.txt.gz` | BBJ T2D sumstats | 1–8 and 10 |
| `chr7.fasta.gz` | GRCh37 chromosome 7 | 3 Harmonize |
| `1kg_dbsnp151_hg19_auto_hm3_chr7_variants.txt.gz` | SNPID → rsID table | 3 Harmonize |
| `1kg_eas_hg19.chr7_126253550_128253550.vcf.gz` | 1000 Genomes East Asian genotypes, chr7:126.3–128.3 Mb | 3, 6, 7, 10 |
| Ensembl GRCh37 release 87 GTF | Gene annotations, including the PAX4 subset in Chapter 10 | 5, 6, 10 |
| `eas_ldscores/` | East Asian LD scores | 8, 9 |
| `bbj_bmi.txt.gz`, `bbj_height.txt.gz` | BBJ BMI and height sumstats from the GWAS Catalog | 9 Several studies |

[Study citations](../PaperReference.md#sample-studies) ·
[Reference data citations](../PaperReference.md#reference-data-and-regions) ·
[Data terms](../LICENSE.md#data-and-reference-terms)

The tutorial FASTA and genotype slices cover chromosome 7. With full references the
same code runs genome-wide.

=== "From the repository"

    The files are in `test/ref/` of a GWASLab checkout. The code of every chapter is in
    `examples/tutorial/`; it runs in `examples/tutorial/output/`:

    ```bash
    git clone https://github.com/Cloufield/gwaslab-agent.git
    cd gwaslab-agent/examples/tutorial
    python ch01_load.py
    ```

=== "Sample-data repository"

    ```bash
    git clone https://github.com/Cloufield/gwaslab-sample-data.git
    ```

The BBJ comparison in Chapter 9 uses BMI and height (about 480 MB), downloaded by
`bash examples/0_sample_data/download_sample_data.sh`. The MR example generates
its own data.

In the chapters the sumstats file is called `bbj_t2d.txt.gz`.

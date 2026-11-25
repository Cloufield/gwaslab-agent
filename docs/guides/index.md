# Guides

Choose a task for individual-level phenotypes or GWAS summary statistics. For a first run from sample
data, run the [quick start](../index.md#quick-start) or follow the [v5 tutorial](../tutorial/index.md).
For complete Python and command-line runs, browse the [workflow examples](../examples/index.md).

## Load and export

[Load sumstats](load-save/load.md), [save and export](load-save/save.md), or
[work with multiple studies](load-save/multiple-studies.md). See [VCF I/O](../VCF.md)
for variant files.

## Phenotype processing

Prepare individual-level measurements, covariates and repeated visits for GWAS.
Start with the [phenotype processing guide](../phenotype/index.md) or run the
[504-person blood pressure example](../phenotype/worked-example.md).

## QC

Run a [basic check](qc/basic-check.md) or generate a [QC report](../QC_Report.md).
For individual steps, see [variant standardization](../Standardization.md),
[filtering](../QC&Filtering.md) and [statistics conversion](../Conversion.md).

## Harmonize

Start with the [harmonization and liftover workflow](../examples/harmonization-liftover.md).
For individual steps, see [genome build inference](../InferBuild.md), [study ancestry](../InferAncestry.md),
[allele alignment](../Harmonization.md), [rsID assignment](../AssignrsID.md) and [liftover](../LiftOver.md).

## Loci and LD

[Find lead variants](loci/lead-variants.md), [run COJO](loci/cojo.md), [find novel loci](../ExtractNovel.md),
[clump variants](../Clumping.md), or [find LD proxies](../LDProxy.md).
For fine-mapping, see [how to prepare and validate signed LD](../GenomicIO.md#validate-ld-for-fine-mapping).

## Analysis

Run [Mendelian randomization](analysis/mendelian-randomization.md) and prepare STROBE-MR evidence.
Test molecular QTLs against a GWAS with [SMR and HEIDI](analysis/smr.md) and see the
[numerical and performance comparison with official SMR](analysis/smr.md#compare-with-official-smr-143).
Run [LDSC](../examples/ldsc.md) or [meta-analysis](../examples/meta-analysis.md) on
sample data. See the [Genomic SEM](analysis/genomic-sem.md) and [PRS-CS](analysis/prs.md)
guides for those workflows, or [Calculations](../calculations/index.md) for formulas and assumptions.
For more LDSC options and outputs, see [LDSC methods](../LDSCinGWASLab.md) and
[LDSC logs](../LoadLDSC.md).

## Plotting

Draw a [regional plot](plot/regional-plot.md) or [Manhattan and QQ plots](../Visualization.md).
See [figure styles](../Styles.md) for appearance and the [gallery](../Gallery.md) to find
other plot types by example.

## Reference data

[Download references](../Download.md), look up [variant reference files](../Reference.md),
or [query the GWAS Catalog](../GWASCatalogAPI.md). See [FASTA](../FASTA.md) and
[GTF](../GTF.md) for sequence and annotation files.

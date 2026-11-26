# End-to-end GWASLab v5

Start with the public type 2 diabetes GWAS summary statistics from Suzuki et al.
(2019), which combined BioBank Japan cases with Japanese controls. The checkout
contains a GRCh37 subset with HapMap3 markers across the genome and denser
coverage on chromosome 7. The workflow uses the 1000 Genomes East Asian
reference panel for LD around PAX4. [Original study](https://doi.org/10.1038/s41588-018-0332-4) · [Data and reference citations](../PaperReference.md#sample-studies)

## Run the workflow

From the repository root, install the plotting and reference extras and run the
example. Once installed, it uses only files from the checkout. The default run
needs Python, with no external analysis executables. With the `plink` extra and
PLINK 2 on `PATH`, it also runs [COJO](#select-independent-signals-with-cojo).

```bash
python -m pip install -e '.[viz,ref]'
python examples/workflows/end_to_end.py --out-dir ./gwaslab-demo
```

`gwaslab-demo/run.json` records the source file, build, counts, fine-mapping
results and replay checksums. Results are in `results/` and figures in
`figures/` under the output directory. The [full workflow](#run-the-full-workflow)
adds KoGES comparisons, LD clumping, MR and participant scoring to the same
BBJ analysis.

See [Non-human GWAS](non-human.md) for offline workflows on chicken egg
production and Arabidopsis flowering time.

## Infer the genome build and ancestry

The example starts by omitting the input's cached `STATUS` column and
calling `infer_build()` on its coordinates. After variant QC standardizes
chromosome labels, `infer_ancestry()` compares allele-aligned effect allele
frequencies with the bundled 1000 Genomes HapMap3 panel for the inferred
build. Both checks run offline in the default and full BBJ modes.

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_infer"
```

| Check | BBJ T2D result |
| --- | --- |
| Genome build from HapMap3 coordinate matches | GRCh37, high confidence (1,093,200 GRCh37 matches and 10,807 GRCh38 matches) |
| Closest 1000 Genomes superpopulation | EAS (East Asian), mean \(F_{ST}=0.00350\) |
| Closest 1000 Genomes population | JPT (Japanese in Tokyo), mean \(F_{ST}=0.00145\) |

GWASLab compared 28,255 variants for ancestry. `run.json` records the
inference and reference panel, and `results/inference.log` records the
match counts and scores. Lower scores indicate a closer frequency match.
These comparisons depend on the input allele labels and frequencies.
[Ancestry inference](../InferAncestry.md)

## Clean the summary statistics and find loci

The repository input `test/ref/bbj_t2d_hm3_chr7_variants.txt.gz` uses the
published effect alleles, frequencies, and betas, verified against the NBDC
release by variant ID. [NBDC BBJ release](https://humandbs-production.ddbj.nig.ac.jp/en/dataset/NHA000078)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_qc"
```

QC kept **1,102,246 of 1,103,020** variants. The `status-qc.tsv` table shows
the variant counts by STATUS. `t2d-qc.gsf` also stores the inferred build
and ancestry and the processing history.

The Manhattan plot marks the PAX4 window. The QQ panel splits variants by
minor allele frequency. Both panels reflect the repository subset and its
denser coverage on chromosome 7. `leads.tsv` lists 75 significant lead variants.

![Manhattan and stratified QQ plots from the BioBank Japan type 2 diabetes GWAS](../images/workflows/end-to-end-manhattan-qq.png)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_genome"
```

In full mode, `manhattan-genes.png` labels the 14 most significant BBJ leads
with their nearest Ensembl genes from `leads.tsv`. The colored interval marks
PAX4. A gene label describes proximity to the lead variant.

![Genome-wide BBJ T2D Manhattan plot with nearest Ensembl gene annotations](../images/workflows/end-to-end-manhattan-genes.png)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:gene_manhattan"
```

## Check lead novelty against known loci

`get_novel()` compares the same 75 BBJ leads with the 10 early T2D loci in
`inputs/known-loci.tsv`. Both tables use GRCh37. At a 1 Mb threshold, 10 leads
are within range of a reference locus and the other 65 are flagged in
`results/novelty.tsv`. `run.json` records the threshold and counts. The flag
describes novelty relative to this teaching reference. [Lead variants and known loci](../tutorial/05-loci.md) · [Novelty options](../ExtractNovel.md)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:bbj_novelty"
```

| BBJ lead | `NOVEL` | `DISTANCE_TO_KNOWN` (bp) | `LOCATION_OF_KNOWN` |
| --- | --- | --- | --- |
| `7:127253550_C_T` (PAX4) | `True` | — | `NoneOnThisChr` |
| `11:2858440_G_A` (KCNQ1) | `False` | 0 | `Same` |

PAX4 is flagged because the reference table has no chr7 locus. KCNQ1
matches a reference position exactly.

### Recheck the BBJ leads with GWAS Catalog

Add `--check-catalog` to the default or full workflow to compare the same BBJ
leads against GWAS Catalog. The query uses associations directly mapped to
type 2 diabetes mellitus (`MONDO_0005148`) with P < 5 × 10⁻⁸. The workflow
keeps the exact reference coordinates in `inputs/catalog-t2d-known-grch38.tsv`
and lifts a copy of the leads to GRCh38 to apply the same 1 Mb window.
`results/novelty-catalog.tsv` preserves the original BBJ SNPIDs alongside the
lifted coordinates. The report records the retrieval date, query and counts.
[GWAS Catalog T2D trait](https://www.ebi.ac.uk/gwas/efotraits/MONDO_0005148)

```bash
python examples/workflows/end_to_end.py --out-dir ./gwaslab-demo --check-catalog
```

In the 2026-11-17 Catalog release, 7,488 significant single-variant records
with usable coordinates gave 4,564 distinct reference positions. All 75 BBJ
leads mapped to GRCh38 and fell within 1 Mb of a Catalog position. These
counts come from the official associations export and can change with the
Catalog release. [Catalog downloads](https://www.ebi.ac.uk/gwas/docs/file-downloads/)

The PAX4 lead **rs2233580** lifts to **7:127613496**. GWAS Catalog lists
T2D associations for this exact variant, so its Catalog comparison gives
`NOVEL=False` and a distance of 0 bp. The Catalog includes the study used
for the BBJ example. Mahajan et al. (2018) also reported this variant
with P = 2 × 10⁻¹².
[GWAS Catalog variant](https://www.ebi.ac.uk/gwas/variants/rs2233580) · [BBJ Catalog study](https://www.ebi.ac.uk/gwas/studies/GCST007847) · [Earlier T2D study](https://www.ebi.ac.uk/gwas/studies/GCST007515)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:bbj_catalog_novelty"
```

## Harmonize and fine-map PAX4

Focus on `7:127203550-127303550`. Harmonization uses the local chr7 FASTA,
then GWASLab looks up rsIDs and annotates the lead with the local Ensembl gene
track. `locus-leads.tsv` identifies **rs2233580** in **PAX4**. After aligning
to the FASTA, the T allele has a log odds estimate of 0.2761 (SE 0.0152,
\(P=4.10\times10^{-74}\)) and an effect allele frequency of 0.0919.

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_harmonize"
```

The top panel shows the reported association and colors variants by
reference-panel r² with the lead. The middle panel shows posterior inclusion
probabilities (PIPs) from SuSiE, and the bottom panel shows the genes in the
same window. The analysis passes **signed r** and an ordered effect-allele map
to SuSiE. GWASLab matches the matrix to the harmonized summary statistics.
ABF analyzes 378 variants and SuSiE uses the 372 with matching LD. Both
methods place two variants in their credible sets. The lead's SuSiE PIP
is about 0.716. See `abf.tsv` and `susie.tsv` for variant-level results.
`reference-call.tsv` reports the phased `0|0` call at this site for
`HG00403` in the public LD panel.

![PAX4 regional association plot colored by LD with rs2233580 and aligned to a gene track](../images/workflows/end-to-end-regional-ld.png)

![BBJ T2D associations, SuSiE PIPs and Ensembl gene tracks at PAX4](../images/workflows/end-to-end-locus.png)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_ld"
```

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_panels"
```

### Select independent signals with COJO

The fine-mapping above models one signal in a 100 kb window. Stepwise
conditional and joint analysis (COJO) searches all 2 Mb covered by the regional
1000 Genomes EAS panel. It does not require a fixed number of signals. PLINK 2
converts the VCF to BED and names variants in the summary statistics' ID style.
The step runs when `plink2` is on `PATH` and `pgenlib` is installed
(`gwaslab-agent[plink]`). Otherwise, `run.json` records it as skipped.

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_cojo"
```

Of the 8,083 BBJ variants in the window, 7,172 match the panel by ID and allele
pair. COJO retains four SNPs at \(P<5\times10^{-8}\). `cojo-joint.tsv` lists
their marginal and joint estimates (log odds):

| SNP | EAF (BBJ) | EAF (panel) | Marginal | Joint | Joint SE | Joint P |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7:127058953_C_A | 0.174 | 0.246 | 0.224 | 0.136 | 0.0164 | 1.17 × 10⁻¹⁶ |
| 7:127170600_G_A | 0.0086 | 0.0010 | 0.387 | 0.319 | 0.0557 | 1.04 × 10⁻⁸ |
| 7:127253550_C_T (rs2233580) | 0.0919 | 0.0982 | 0.276 | 0.211 | 0.0171 | 4.67 × 10⁻³⁵ |
| 7:127690907_G_T | 0.0262 | 0.0099 | 0.172 | 0.213 | 0.0301 | 1.35 × 10⁻¹² |

rs2233580 remains the strongest signal. Its joint effect is smaller than its
marginal effect because part of its association overlaps with
7:127058953, about 195 kb away. Only the lead falls inside the 100 kb
fine-mapping window. 7:127170600 is carried by one allele copy among the 504
panel samples, so its LD with the other SNPs is poorly estimated. Treat this
signal with the same caution as the rare-variant credible sets in
[chapter 7 of the tutorial](../tutorial/07-finemap.md#how-to-read-the-result).
[COJO guide and GCTA comparison](../guides/loci/cojo.md)

## Classify variant–gene pairs as cis or trans { #classify-variant-gene-pairs-as-cis-or-trans }

Read the seven `gene` records from the bundled Ensembl GRCh37 GTF and export
them to `inputs/genes-grch37.tsv`. The start and end coordinates are inclusive.

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:bbj_gene_table"
```

| `TARGET_GENE` | `ENSEMBL_GENE_ID` | `CHR` | `START` | `END` |
| --- | --- | ---: | ---: | ---: |
| ZNF800 | ENSG00000048405 | 7 | 126986844 | 127071978 |
| GCC1 | ENSG00000179562 | 7 | 127220672 | 127233665 |
| ARF5 | ENSG00000004059 | 7 | 127228399 | 127231759 |
| FSCN3 | ENSG00000106328 | 7 | 127231463 | 127242198 |
| PAX4 | ENSG00000106331 | 7 | 127250346 | 127255982 |
| SND1 | ENSG00000197157 | 7 | 127292234 | 127732661 |
| LRRC4 | ENSG00000128594 | 7 | 127667124 | 127672160 |

`inputs/variant-gene-pairs.tsv` records the target gene assigned to each lead
for this example. `check_cis()` joins on `TARGET_GENE` and extends each gene
by 50 kb on either side. `Cis` and `Trans` describe the variant's position
relative to that target. The same variant can be checked against several
genes. [Cis/trans operation](../reference/ops.md#opscheck_cis)

| BBJ lead | Target gene | `CIS/TRANS` | Reason |
| --- | --- | --- | --- |
| rs2233580 | PAX4 | `Cis` | Inside PAX4 |
| rs2233580 | SND1 | `Cis` | 38,684 bp before the gene start |
| rs1182389 | PAX4 | `Trans` | Same chromosome, outside the window |
| rs2237896 | PAX4 | `Trans` | Variant on chr11, gene on chr7 |
| rs2237896 | KCNQ1 | `NoReference` | KCNQ1 is outside the bundled annotation |

The plot places the variant on the x-axis and the target gene start on the
y-axis. The two cis points are close on the chromosome scale. All five
rows, including the one without a reference coordinate to plot, are in
`results/cis-trans.tsv`. `run.json` records the counts.

![BBJ T2D lead positions versus the positions of explicitly assigned genes, colored by cis or trans](../images/workflows/end-to-end-cis-trans.png)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:bbj_cis_trans"
```

## Estimate heritability and lift coordinates

Run LDSC on the QC-checked, genome-wide BBJ T2D summary statistics. The
workflow uses the bundled East Asian LD scores for both the reference
and regression weights. [LDSC workflow](ldsc.md)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_heritability"
```

`results/h2.tsv` contains the SNP heritability estimate on the observed
scale for binary T2D and the regression diagnostics. `run.json` records
them under `heritability`.

| LDSC result | Estimate | SE |
| --- | ---: | ---: |
| Observed-scale SNP heritability | **0.10145** | **0.00657** |
| Intercept | 1.10579 | 0.01144 |
| LDSC ratio | 0.21119 | 0.02284 |
| Mean χ² | 1.50091 | — |
| Genomic inflation factor (λGC) | 1.34173 | — |

Next, lift a copy of the harmonized PAX4 interval to GRCh38 using the
bundled UCSC chain. [Liftover guide](../LiftOver.md)

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_liftover"
```

Liftover retained **378 of 378** variants. The lead `rs2233580` moved from
`7:127253550` (GRCh37) to `7:127613496` (GRCh38). The lifted table is in
`results/locus-grch38.gsf` and the counts and lead coordinates are in
`run.json`.

## Validate exports and replay the pipeline

`bbj-t2d.ssf.tsv.gz` contains the QC-checked genome-wide summary statistics.
The validator checks the data and column order with the standard row
minimum. The source variant IDs remain in GSF, and the SSF file uses its
chromosome, position and allele fields. The replay uses the repository BBJ
file to rebuild the QC-and-region-filter checkpoint. The script verifies
that the table checksum matches the saved GSF.

```python
--8<-- "examples/workflows/end_to_end.py:export"
```

```bash
OUT=./gwaslab-demo
gwaslab-agent io history --in "$OUT/results/qc-locus.gsf" --as-pipeline "$OUT/results/steps.yaml"
gwaslab-agent run "$OUT/results/steps.yaml" --in test/ref/bbj_t2d_hm3_chr7_variants.txt.gz --out-dir "$OUT/results/replay"
```

SSF validation returned `valid=true` for **1,102,246 rows**. The saved GSF
and the CLI replay both produced the table checksum
`a25b8adf6870ee754af3f69359e113ce`.

## Compare real BBJ traits

Add the submitted GRCh37 BBJ BMI summary statistics for a chr7 Miami plot,
an effect-size comparison and an ABF colocalization calculation at PAX4. The example treats this as an
exploratory comparison because the studies may share participants. The ABF
model uses a single-signal assumption and a trait SD of 1 for BMI. The
comparison expects the submitted file for [GWAS Catalog GCST90018727](https://www.ebi.ac.uk/gwas/studies/GCST90018727).

```bash
python examples/workflows/end_to_end.py --bmi /path/to/bbj_bmi.txt.gz --out-dir ./gwaslab-demo
```

```python
--8<-- "examples/workflows/_end_to_end_bbj.py:real_compare"
```

The Miami plot shares a chromosome 7 axis, with BBJ T2D above and BMI below.
It shows where associations in the two studies peak.

![Chromosome 7 Miami plot of real BBJ T2D and BMI associations](../images/workflows/end-to-end-bbj-miami.png)

The effect plot compares leads from either trait that are available in both.
The workflow harmonizes both studies to the chr7 FASTA and regenerates their
variant IDs. Each point uses the same effect allele on both axes, and the bars are standard
errors. T2D and BMI effects have different units, so read the plot for direction
and the pattern across variants. PAX4 is labeled.

![Allele-aligned effect sizes for chromosome 7 BBJ T2D and BMI lead variants](../images/workflows/end-to-end-bbj-compare-effects.png)

At PAX4, ABF colocalization used **272 shared variants** and estimated
\(PP(H_4)=0.9976\) under the single-signal model. `coloc.tsv` lists the
posterior probabilities for all five hypotheses.

Run `--section bbj --bmi /path/to/bbj_bmi.txt.gz` to use the existing genome-wide
LDSC workflow and write genetic correlation to `bbj/ldsc/rg.tsv`. That run
reported \(r_g=0.2792\) (SE 0.0494, \(P=1.56\times10^{-8}\)).

### Add BBJ height and systolic blood pressure

Enable the optional BBJ comparisons in full mode. Both use the same QC-checked
BBJ T2D study. The two submitted GRCh37 files add about 463 MiB to the first
download. [Height GCST90018739](https://www.ebi.ac.uk/gwas/studies/GCST90018739) · [Systolic blood pressure GCST90018752](https://www.ebi.ac.uk/gwas/studies/GCST90018752)

```bash
python examples/workflows/end_to_end.py --section full --include-bbj-traits \
  --download-inputs --out-dir ./gwaslab-demo
```

For a local run, add `--include-bbj-traits --bbj-height /path/to/height.tsv.gz
--bbj-sbp /path/to/sbp.tsv.gz` to the [local full-mode command](#run-the-full-workflow).
The workflow reads each file in chunks and keeps chromosome 7 and the variants
at BBJ T2D coordinates. For LDSC, it uses allele-matched HapMap3 SNPs across
the autosomes. The reported sample sizes, 165,056 for height and 145,505 for
systolic blood pressure, fill missing per-variant sample sizes. [Study methods](https://doi.org/10.1038/s41588-021-00931-x)

Each pair produces a chr7 Miami plot and an effect-size scatter with a
table of the shared lead variants. Effects are aligned to the same allele,
with T2D log odds on the horizontal axis and the companion study's reported
beta on the vertical axis. Read the scatter for direction and pattern across
variants. The BBJ studies may share participants.

![Chromosome 7 Miami plot for BBJ T2D and height](../images/workflows/end-to-end-bbj-height-miami.png)

![Allele-aligned effects for BBJ T2D and height](../images/workflows/end-to-end-bbj-height-compare-effects.png)

![Chromosome 7 Miami plot for BBJ T2D and systolic blood pressure](../images/workflows/end-to-end-bbj-sbp-miami.png)

![Allele-aligned effects for BBJ T2D and systolic blood pressure](../images/workflows/end-to-end-bbj-sbp-compare-effects.png)

```python
--8<-- "examples/workflows/_end_to_end_traits.py:bbj_traits_effects"
```

`results/bbj-traits-rg.tsv` contains the cross-trait LDSC estimates with
their standard errors, P values and allele-matched SNP counts. The per-trait
logs record the reference merge and allele checks. `full/run.json` records
download and analysis times separately, together with the exact input files.

| BBJ T2D compared with | Shared chr7 leads | Matched LDSC SNPs | Genetic correlation | SE | P |
| --- | ---: | ---: | ---: | ---: | ---: |
| Height | 10 | 1,057,613 | 0.0115 | 0.0240 | 0.633 |
| Systolic blood pressure | 6 | 1,057,613 | 0.2663 | 0.0416 | 1.49 × 10⁻¹⁰ |

In the verification run, the parallel height and systolic blood pressure
downloads took about 9 minutes each. With those files and the other inputs
on disk, full mode finished in 142 seconds, including 36 seconds for the two
additional comparisons. Reusing the same output directory and annotation
cache took 109 seconds.

```python
--8<-- "examples/workflows/_end_to_end_traits.py:bbj_traits_rg"
```

#### Fit one genetic factor to four traits

Genomic SEM fits a structural model to the genetic covariance matrix of
several traits. This step adds the KoGES BMI HapMap3 table from the
[BBJ–KoGES correlation](#run-fixed-effect-meta-analysis-and-genetic-correlation)
to BBJ T2D, systolic blood pressure and height. Multivariable LDSC estimates the
genetic covariance matrix S and its sampling covariance V from about one
million allele-matched HapMap3 SNPs per pair. T2D is placed on the liability
scale with its sample prevalence (36,614 cases among 191,764 participants) and
an assumed population prevalence of 10 %. Without a model, `fit_sem()` fits
one common factor.

```python
--8<-- "examples/workflows/_end_to_end_traits.py:bbj_traits_sem"
```

![Genetic correlations of BBJ T2D, KoGES BMI, BBJ systolic blood pressure and BBJ height from multivariable LDSC](../images/workflows/end-to-end-gsem-rg.png){ width="420" }

The multivariable LDSC used by Genomic SEM does not reweight iteratively,
so its correlations differ slightly from the table above. For example,
\(r_g\) between T2D and systolic blood pressure is 0.271 here and 0.266 in
the table. `gsem-common-factor.tsv` contains the standardized loadings:

| Trait | Standardized loading | SE | P |
| --- | ---: | ---: | ---: |
| T2D | 0.538 | 0.056 | 4.82 × 10⁻²² |
| BMI | 0.746 | 0.077 | 3.13 × 10⁻²² |
| Systolic blood pressure | 0.481 | 0.050 | 5.74 × 10⁻²² |
| Height | −0.049 | 0.026 | 0.061 |

BMI, T2D and systolic blood pressure load on a shared factor, but height does
not. With four traits, the model has two degrees of freedom: χ² = 5.98
(\(P=0.050\)), CFI 0.981, and SRMR 0.017. The single factor reproduces
the genetic covariances closely, with borderline residual misfit. KoGES BMI
comes from a separate cohort. The cross-trait LDSC intercepts absorb any
sample overlap among the BBJ studies.
[Genomic SEM guide](../guides/analysis/genomic-sem.md)

## Run the full workflow

Install the PRS extra and make PLINK 2 available on `PATH`. The full workflow
starts with the same BBJ file and runs its QC once. It uses the single-cohort
KoGES Diabetes and BMI GWAS from Nam et al. Both use GRCh37. The inherited BBJ
inputs and the regional 1000 Genomes panel come from the checkout. [KoGES study](https://pubmed.ncbi.nlm.nih.gov/36777999/) · [KoGES GRCh37 release and allele convention](https://koges.leelabsg.org/about) · [Diabetes file](https://koges.leelabsg.org/pheno/KoGES_DM) · [BMI file](https://koges.leelabsg.org/pheno/KoGES_BMI)

```bash
python -m pip install -e '.[viz,ref,prs]'
python examples/workflows/end_to_end.py --section full --download-inputs --out-dir ./gwaslab-demo
```

The first download includes about 3.3 GB of East Asian whole-genome VCF data,
its index, the KoGES files and Ensembl GRCh37 release 87. To use local inputs,
give the two downloaded KoGES PheWeb files, an indexed GRCh37 East Asian VCF
covering all 22 autosomes, and a GRCh37 Ensembl GTF. Keep the VCF index next
to the VCF. `--download-inputs` fills in missing files and reuses local ones.
Downloads show the filename and bytes received, with a percentage when the
server supplies the total size. Unreadable inputs report their path and the
reason. `full/run.json` records a failed run with `status: error`.
[Reference directory](../Download.md)

```bash
python examples/workflows/end_to_end.py --section full --out-dir ./gwaslab-demo \
  --koges-dm KoGES_DM.tsv.gz --koges-bmi KoGES_BMI.tsv.gz \
  --ld-vcf EAS.ALL.vcf.gz --gtf Homo_sapiens.GRCh37.87.chr.gtf.gz
```

Read `gwaslab-demo/full/run.json` for the provenance, variant and sample
counts, and result paths. The full results and figures are in the `results/`
and `figures/` directories under `full/`.

### Load KoGES and compare the PAX4 region

The PheWeb releases report beta for ALT. For Diabetes, the example combines
the ALT frequencies for 5,083 cases and 67,127 controls weighted by those
sample counts. For BMI, it reads `af` and uses the published N of 72,282.
The loader keeps KoGES variants at BBJ coordinates across the autosomes and
all genome-wide significant BMI candidates for clumping. [KoGES phenotype counts](https://koges.leelabsg.org/phenotypes)

```python
--8<-- "examples/workflows/_end_to_end_full.py:koges_load"
```

The coordinate and QC filters kept **1,028,410 KoGES Diabetes variants**
and **1,030,550 KoGES BMI variants**. In the PAX4 interval, both KoGES
studies contributed 233 rows and BBJ T2D contributed 378.

The full-mode `leads.tsv` adds the nearest Ensembl gene and its distance for
each BBJ lead. In `pax4-stacked.png`, the three study tracks share the GRCh37
axis with the PIP and gene tracks. In all three association panels, colors
indicate LD with rs2233580 in the 1000 Genomes East Asian panel. The PIP track
comes from SuSiE RSS fitted to the harmonized BBJ T2D PAX4 summary statistics
and the LD matrix from the same East Asian panel. `pax4-daf.tsv` and
`pax4-daf.png` compare BBJ effect allele frequencies with the same allele
in the 1000 Genomes reference.

![PAX4 associations for BBJ T2D, KoGES Diabetes and KoGES BMI colored by LD with rs2233580, with a BBJ T2D SuSiE PIP track and genes](../images/workflows/end-to-end-stacked.png)

In the frequency plot, distance from the diagonal shows the difference in
effect allele frequency between BBJ and the reference panel.

![Comparison of BBJ and 1000 Genomes East Asian effect allele frequencies at PAX4](../images/workflows/end-to-end-pax4-daf.png)

```python
--8<-- "examples/workflows/_end_to_end_full.py:koges_stacked"
```

```python
--8<-- "examples/workflows/_end_to_end_score.py:bbj_daf"
```

The frequency check matched **378 BBJ variants** to the East Asian panel.
For rs2233580, the T allele frequency was 0.0919 in BBJ and 0.0982 in the
reference, giving a difference of −0.0063.

### Run fixed-effect meta-analysis and genetic correlation

The fixed-effect Meta combines the BBJ T2D case-control GWAS with the
KoGES single-cohort GWAS published as **Diabetes**. BBJ uses ICD-10 E11 for
T2D, while KoGES classified disease status by self-report in a baseline
interview. The example reports the two phenotype names and shows heterogeneity alongside the pooled
estimates. `meta.tsv` holds 1,028,406 variants with effects from both studies
and reports (I^2) and the heterogeneity P value. At the top shared lead,
`11:2858440_G_A`, `meta-forest.tsv` shows the two log odds estimates aligned
to A and the pooled estimate of −0.243. The forest plot displays the
corresponding odds ratios with their 95% confidence intervals. [BBJ case definition](https://humandbs-production.ddbj.nig.ac.jp/en/dataset/NHA000078) · [KoGES methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903843/) · [KoGES Diabetes release](https://koges.leelabsg.org/pheno/KoGES_DM)

| Effect for A at `11:2858440_G_A` | Log odds | SE |
| --- | ---: | ---: |
| BBJ T2D | −0.2485 | 0.0094 |
| KoGES Diabetes | −0.2100 | 0.0220 |
| Fixed-effect meta-analysis | −0.2426 | 0.0086 |

![Forest plot comparing aligned BBJ T2D and KoGES Diabetes effects with the pooled estimate](../images/workflows/end-to-end-meta-forest.png)

```python
--8<-- "examples/workflows/_end_to_end_full.py:koges_meta"
```

The cross-trait regression uses 1,023,720 shared HapMap3 variants across all
22 autosomes with the bundled East Asian LD scores. `rg.tsv` reports
\(r_g=0.410\) (SE 0.0535, \(P=1.81\times10^{-14}\)) for BBJ T2D and KoGES BMI.
`rg.log` records the LDSC merge and allele checks.

![Cross-trait LDSC genetic correlation heatmap for BBJ T2D and KoGES BMI](../images/workflows/end-to-end-genetic-correlation.png)

```python
--8<-- "examples/workflows/_end_to_end_full.py:koges_rg"
```

### Clump BMI variants and run two-sample MR

KoGES BMI is the exposure and the same BBJ T2D GWAS supplies the outcome.
The workflow extracts allele-matched BMI variants from the genome-wide LD
panel to prepare a small PLINK working fileset. Clumping uses \(P < 5\times
10^{-8}\), \(r^2 < 0.01\) between retained index variants within 10 Mb, then
matches the clumps to BBJ effects and excludes palindromic SNPs. The MR
workflow reports the results for instruments passing \(F>10\). The audit
table follows 2,595 significant candidates through 2,586 LD matches, 39 clump
index variants and eight instruments retained after matching the outcome and
applying the allele and strength filters. [Two-sample MR guide](../guides/analysis/mendelian-randomization.md)

```python
--8<-- "examples/workflows/_end_to_end_score.py:koges_mr"
```

Read the IVW, weighted median and MR-Egger estimates alongside the heterogeneity
table, leave-one-out plot and partially filled STROBE-MR checklist. The effects
are on the BBJ T2D log odds scale per unit of inverse-normal-transformed KoGES
BMI. The Python bootstrap uses seed `20261124`, which is recorded in
`run.json` and the STROBE-MR checklist. The example reports when fewer than
three instruments pass. [KoGES GWAS methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9903843/)

The first forest plot compares the three fitted MR methods and their 95%
confidence intervals.

| Method (eight instruments) | Estimate | SE | P |
| --- | ---: | ---: | ---: |
| Inverse-variance weighted | 0.783 | 0.128 | 1.03 × 10⁻⁹ |
| Weighted median | 0.591 | 0.119 | 6.31 × 10⁻⁷ |
| MR-Egger | 0.818 | 0.456 | 0.123 |

The IVW heterogeneity test gave \(Q=19.21\) with 7 degrees of freedom
and \(P=0.00757\). The leave-one-out IVW estimates ranged from 0.667
to 0.845.

![Forest plot comparing IVW, weighted median and MR-Egger estimates for KoGES BMI and BBJ T2D](../images/workflows/end-to-end-mr-estimates.png)

The scatter plot uses BMI-increasing alleles on both axes. The slopes are
IVW and MR-Egger. The funnel plot compares each variant's Wald ratio with its
precision.

![MR scatter and funnel plots for the eight retained KoGES BMI instruments](../images/workflows/end-to-end-mr-scatter-funnel.png)

The single-variant forest plot shows how the individual Wald ratios vary.
Each leave-one-out row shows the IVW estimate after dropping the named variant.

![Single-variant Wald ratio estimates and the pooled IVW estimate](../images/workflows/end-to-end-mr-single-snp.png)

![Leave-one-out IVW forest plot for the eight retained instruments](../images/workflows/end-to-end-mr-leave-one-out.png)

```python
--8<-- "examples/workflows/_end_to_end_score.py:koges_mr_figures"
```

### Score real genotypes and evaluate simulated labels

In the bundled interval `7:126253550-128253550`, PLINK 2 clumps the BBJ T2D
variants at \(P < 5\times10^{-8}\), \(r^2 < 0.01\) and 250 kb. The resulting
effect alleles and BBJ betas in `prs-weights.tsv` score the 1000 Genomes East
Asian genotypes. The weights and genotypes are real and the score covers the
chr7 interval. [PRS guide](../guides/analysis/prs.md) · [Reference panel citations](../PaperReference.md#reference-data-and-regions)

```python
--8<-- "examples/workflows/_end_to_end_score.py:bbj_prs"
```

The workflow joins scores, reference-panel IDs and projected PC1/PC2 by IID.
It draws ages uniformly from the integers 40–75 and simulates a binary T2D
label with seed `20261124`. For each scored sample the simulated label is a
Bernoulli draw with probability \(p\), where

\[
\operatorname{logit}(p)=-1.25+0.65\,z(\mathrm{PRS})+0.035(\mathrm{age}-55)
\]

`participant-qc.tsv` and `participant-gwas/` show the sample checks and
complete-case GWAS export. The 15 weights yield 504 scores and 500 participants
with both PCs in the evaluation. Adding the score to the age and PC model
changes AUC from 0.635 to 0.702 and Nagelkerke \(R^2\) by 0.096. The ROC and
quintile plots illustrate the association built into the simulated labels.
Both models are fitted and evaluated within this set. [Longitudinal phenotype example](../phenotype/worked-example.md)

![Distribution of BBJ regional PRS grouped by simulated T2D label](../images/workflows/end-to-end-prs-distribution.png)

![In-sample ROC curves from BBJ regional PRS on real reference genotypes with simulated T2D labels](../images/workflows/end-to-end-prs-roc.png)

![BBJ regional PRS quintiles and simulated T2D outcomes](../images/workflows/end-to-end-prs-quantiles.png)

```python
--8<-- "examples/workflows/_end_to_end_score.py:bbj_participants"
```

## Query and download Catalog data

```bash
python examples/workflows/end_to_end.py --section catalog --out-dir ./gwaslab-demo
```

This mode uses the network. It queries up to 20 GWAS Catalog records for
the PAX4 lead `rs2233580`. The plot shows the smallest P value for each of
up to eight reported traits in the returned records. Bar length shows the
strength of the association on a \(-\log_{10}(P)\) scale. [GWAS Catalog variant](https://www.ebi.ac.uk/gwas/variants/rs2233580)

![GWAS Catalog association P values across reported traits for rs2233580](../images/workflows/end-to-end-catalog-associations.png)

The mode prefers the harmonised GWAS summary statistics for the approximately
12 MiB T1D study `GCST90013445` and requests the GRCh38 scoring file for
`PGS000001`. It detects the T1D file's format, runs basic variant QC and verifies
a GSF round trip. Missing effect allele frequencies are preserved. The checked
file had 703,290 records before QC and 702,663 after QC. [T1D GCST90013445](https://www.ebi.ac.uk/gwas/studies/GCST90013445)

Files are saved under `catalog/downloads/`. The registry under
`catalog/registry/` allows matching files to be reused. `catalog/run.json`
records file version, assembly, cache hits and the download and analysis times.
The mode displays byte progress and keeps successful downloads when one of
the downloads or checks fails. A partial failure returns exit code 5.
In the verification run, both downloads took 34 seconds and the T1D QC and
read-back took 3 seconds. Both files were reused on the second run.

Use `--catalog-sumstats` to select other GWAS studies for download and
registration. The earlier 548 MiB example is available with
`--section catalog --catalog-sumstats GCST90002446`.

```python
--8<-- "examples/workflows/end_to_end.py:catalog"
```

```python
--8<-- "examples/workflows/_end_to_end_catalog.py:catalog_sumstats"
```

```python
--8<-- "examples/workflows/end_to_end.py:catalog_plot"
```

## Audit real files from five sources

Use `sources` to check the publisher's fields against the GWASLab import,
run QC, and verify that the QC table survives a GSF round trip. The first
command downloads about 197 MiB from four sources. Pan-UK Biobank requires
`tabix` with HTTPS support. Use the [OpenGWAS instructions](#audit-the-full-opengwas-bmi-release)
to add the full BMI release as a fifth source.

```bash
python -m pip install -e '.[ref]'
python examples/workflows/end_to_end.py --section sources --download-inputs --out-dir ./gwaslab-demo
python examples/workflows/end_to_end.py --section sources --out-dir ./gwaslab-demo
```

The second command uses `sources/inputs/` and the Catalog registration in
`sources/registry/`. It can run offline. Use `--sources pan-ukb-bmi koges-bmi`
to repeat just those two checks. Each selected input has its own status. Exit
code 5 means at least one check failed. Successful GSF files remain under
`sources/results/`, and the report identifies missing or unreadable inputs.

| Source and selector | Build and scope | Verified import | Rows before QC | Rows after QC |
| --- | --- | --- | ---: | ---: |
| [GIANT Wood 2014 height](https://giant-consortium.web.broadinstitute.org/index.php/File:GIANT_HEIGHT_Wood_et_al_2014_publicrelease_HapMapCeuFreq.txt.gz) · `giant-height` | Unknown, full release with rsIDs | Explicit columns | 2,550,858 | 2,550,858 |
| [Pan-UK Biobank BMI 21001](https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files/index.html) · `pan-ukb-bmi` | GRCh37, `16:53750000-53850000` | Explicit EUR columns | 882 | 748 |
| [KoGES BMI](https://koges.leelabsg.org/pheno/KoGES_BMI) · `koges-bmi` | GRCh37, full release | `fmt="pheweb"` | 7,982,452 | 7,941,604 |
| [GWAS Catalog T1D GCST90013445](https://www.ebi.ac.uk/gwas/studies/GCST90013445) · `catalog-t1d` | GRCh38, full harmonised release | `fmt="auto"` | 703,290 | 702,663 |
| [OpenGWAS Speliotes BMI](https://opengwas.io/datasets/ieu-a-2) · `opengwas-bmi` | GRCh37, full release via local files | `fmt="vcf"` | 2,554,285 | 2,554,285 |

- **GIANT** keeps the published per-variant `N` and
  `Freq.Allele1.HapMapCEU`. The latter is a reference frequency; the release
  has rsIDs and the workflow runs allele, statistics and rsID duplicate checks.
- **Pan-UK Biobank** caches the publisher's header and the 882 raw regional
  records retrieved via the remote index. For EUR, ALT is the effect allele
  and `neglog10_pval_EUR` maps directly to `MLOG10P`. The QC output retains
  the quality flag, including 12 variants marked low confidence.
- **KoGES** maps `alt` to `EA`, `af` to `EAF`, and keeps `ac` as the
  published ALT allele count. On the verification machine the full file
  loaded in 11 seconds, QC took 15 seconds, and the complete audit including
  GSF writing and read-back took 45 seconds. The QC table covers chromosomes
  1–22.
- **GWAS Catalog** verifies the GRCh38 registration and publisher MD5 for
  the harmonised GWAS-SSF file. EAF is missing for every retained variant.

The workflow first tries `fmt="auto"`. It checks up to 32 rows against the
publisher's field definitions, then verifies the mappings again on the
full import. The fallback uses the appropriate Formatbook entry or
specifies the source columns directly.

```python
--8<-- "examples/workflows/_end_to_end_sources.py:sources_auto"
```

`sources/compatibility.tsv` records each source's format, build, coverage,
QC counts and input SHA-256. Its GSF checksum hashes the table's contents
and is checked on read-back. `sources/run.json` adds the exact field
mappings, fallback reasons, chromosome coverage, registry metadata and
load, QC and acquisition times. The results table stays identical on a
successful offline replay.

```python
--8<-- "examples/workflows/_end_to_end_sources.py:sources_readback"
```

### Audit the full OpenGWAS BMI release

The optional `opengwas-bmi` selector verifies the full GRCh37 `ieu-a-2`
release. Use the study page to download `ieu-a-2.vcf.gz` and its `.tbi`
index. Keep both files together. OpenGWAS issues temporary download links,
so the commands below use the downloaded files. [OpenGWAS study](https://opengwas.io/datasets/ieu-a-2)

```bash
mkdir -p ./gwaslab-demo/sources/inputs/opengwas-bmi
cp ieu-a-2.vcf.gz ieu-a-2.vcf.gz.tbi ./gwaslab-demo/sources/inputs/opengwas-bmi/
python examples/workflows/end_to_end.py --section sources --sources opengwas-bmi --out-dir ./gwaslab-demo
```

The VCF study column is `ieu-a-2`. The audit loads it with `fmt="vcf"`
and verifies the Tabix index with a region lookup. The FORMAT fields `ES`,
`SE`, `LP`, `AF`, and `SS` map to `BETA`, `SE`, `MLOG10P`, `EAF`,
and `N`. Effects and frequencies are relative to ALT.
[GWAS-VCF specification](https://github.com/MRCIEU/gwas-vcf-specification)

All 2,554,285 records passed QC, spanning chromosomes 1–22 and X. The
54,864 records with missing `EAF` retained the missing values. The GSF
round trip and an offline replay produced the same table checksum.

## Feature index

| Feature | Where to run it |
| --- | --- |
| Build and ancestry inference | [BBJ T2D inference](#infer-the-genome-build-and-ancestry) |
| Formatbook, QC, Manhattan and QQ, lead variants | [Default BBJ T2D workflow](#clean-the-summary-statistics-and-find-loci) |
| Novelty against a local known-locus table or the GWAS Catalog | [Lead novelty](#check-lead-novelty-against-known-loci) · [Catalog recheck](#recheck-the-bbj-leads-with-gwas-catalog) |
| Gene coordinates, cis/trans classification and position plot | [Variant–gene pairs](#classify-variant-gene-pairs-as-cis-or-trans) |
| Allele harmonization, annotation, Genomic I/O, LD, ABF and SuSiE | [Default PAX4 workflow](#harmonize-and-fine-map-pax4) · [SuSiE via R](../tutorial/07-finemap.md#built-in-or-susier) |
| Stepwise conditional and joint analysis (COJO) | [Independent PAX4-region signals](#select-independent-signals-with-cojo) |
| LDSC, Liftover, SSF, GSF and CLI pipelines | [Default BBJ T2D workflow](#estimate-heritability-and-lift-coordinates) · [CLI and pipelines](../CLI.md#pipelines) |
| Miami plot, aligned effects and cross-trait LDSC | [BBJ height and systolic blood pressure](#add-bbj-height-and-systolic-blood-pressure) |
| Miami plot, aligned effects and colocalization | [BBJ T2D and BMI comparison](#compare-real-bbj-traits) |
| Annotated genome-wide leads, stacked regional plot and frequency QC | [Full BBJ and KoGES comparison](#load-koges-and-compare-the-pax4-region) |
| Fixed-effect meta-analysis and genetic correlation | [Full BBJ and KoGES analysis](#run-fixed-effect-meta-analysis-and-genetic-correlation) |
| Genome-wide clumping and two-sample MR | [KoGES BMI → BBJ T2D](#clump-bmi-variants-and-run-two-sample-mr) |
| Regional PRS, phenotype QC and participant-level evaluation | [BBJ weights and 1000 Genomes genotypes](#score-real-genotypes-and-evaluate-simulated-labels) |
| Multivariable LDSC and a Genomic SEM common factor | [Four-trait factor model](#fit-one-genetic-factor-to-four-traits) · [Genomic SEM guide](../guides/analysis/genomic-sem.md) |
| PRS-CS and external scoring | [Polygenic score guide](../guides/analysis/prs.md) |
| GWAS Catalog lookup and association plot, downloads and local registry | [Catalog extension](#query-and-download-catalog-data) · [Data downloads](../Download.md) |
| Public file acquisition, source-specific imports, QC and GSF read-back | [Cross-source audit](#audit-real-files-from-five-sources) |
| Full OpenGWAS GWAS-VCF and Tabix index | [OpenGWAS BMI](#audit-the-full-opengwas-bmi-release) |

Search the [operation catalog](../reference/explorer.md) for further methods
and their Python and CLI parameters.

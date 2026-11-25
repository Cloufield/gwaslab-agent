# Citation

## GWASLab

He, Y., Koido, M., Shimmori, Y. and Kamatani, Y. (2023). GWASLab: a Python package for processing and visualizing GWAS summary statistics. *Jxiv*. [doi:10.51094/jxiv.370](https://doi.org/10.51094/jxiv.370)

```bibtex
@misc{he2023gwaslab,
  author       = {He, Yunye and Koido, Masaru and Shimmori, Yuka and Kamatani, Yoichiro},
  title        = {{GWASLab}: a {Python} package for processing and visualizing {GWAS} summary statistics},
  year         = {2023},
  howpublished = {Jxiv preprint},
  doi          = {10.51094/jxiv.370},
  url          = {https://doi.org/10.51094/jxiv.370}
}
```

Report the GWASLab version used and cite the methods, software and data that contributed to the analysis. [Licenses and data terms](LICENSE.md)

## Sample studies

| Input | Where used and how prepared | Citation and source |
| --- | --- | --- |
| BioBank Japan type 2 diabetes, GRCh37 | Tutorial Chapters 1–8 and 10, quick start and Gallery. The repository subset contains genome-wide HapMap3 variants and every variant on chromosome 7. | Suzuki et al. (2019), *Nature Genetics* 51, 379–386. [Publication](https://pubmed.ncbi.nlm.nih.gov/30718926/) · [JENGER study listing](https://www.ims.riken.jp/english/databases/ims_db_ct/Case-control_GWAS.php) |
| BioBank Japan BMI, GRCh37 | Chapter 9 and comparative plots including Miami. Chapter 9 retains allele-matched HapMap3 variants after loading the full file. Also used in the PRS-CS guide. | Sakaue et al. (2021), *Nature Genetics* 53, 1415–1424. [Publication](https://doi.org/10.1038/s41588-021-00931-x) · [GCST90018727](https://www.ebi.ac.uk/gwas/studies/GCST90018727) |
| BioBank Japan height, GRCh37 | Chapter 9 and comparative plots including Miami. Chapter 9 retains allele-matched HapMap3 variants after loading the full file. | Sakaue et al. (2021). [Publication](https://doi.org/10.1038/s41588-021-00931-x) · [GCST90018739](https://www.ebi.ac.uk/gwas/studies/GCST90018739) |
| BioBank Japan asthma, atopic dermatitis and allergic rhinitis, GRCh37 | Genomic SEM guide. The example checks the three BBJ files, filters to HapMap3 and matches variants by rsID. | Sakaue et al. (2021). [Publication](https://doi.org/10.1038/s41588-021-00931-x) · [GCST90018575](https://www.ebi.ac.uk/gwas/studies/GCST90018575) · [GCST90018564](https://www.ebi.ac.uk/gwas/studies/GCST90018564) · [GCST90018572](https://www.ebi.ac.uk/gwas/studies/GCST90018572) |

For Catalog downloads, cite the original paper, each accession, the Catalog paper (Cerezo et al., 2025), and the date you downloaded the files. For queried associations, cite the Catalog and the original studies that supplied the associations. Chapter 5 uses a small illustrative list of early T2D loci at positions in the Suzuki dataset and also shows a Catalog query. Gallery figures labelled *illustrative* include simulated inputs. [GWAS Catalog citation guidance](https://www.ebi.ac.uk/gwas/docs/citation/) · [Cerezo et al. (2025)](https://doi.org/10.1093/nar/gkae1070)

## Reference data and regions

| Resource | Where used and how prepared | Citation and source |
| --- | --- | --- |
| Human reference sequence and chromosome bands | GRCh37/hg19 and GRCh38/hg38 FASTA for allele checks and UCSC cytobands for chromosome ideograms. The tutorial fixture provides chr7 sequence and short placeholder records for chr1–6 in the test copy. | Genome Reference Consortium and UCSC Genome Browser. [hg19 assembly](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/) · [hg38 assembly](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) · [UCSC citation guidance](https://genome.ucsc.edu/cite.html) |
| UCSC liftOver chains | GRCh37 ↔ GRCh38 coordinate conversion. The two primary chains ship with GWASLab. The registry also offers the GRCh37 → GRCh38 bridge chain. | [hg19 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) · [hg38 chains](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/) · [UCSC citation guidance](https://genome.ucsc.edu/cite.html) |
| 1000 Genomes Project / IGSR | Normalized, population-specific GRCh37 Phase 3 v5 and GRCh38 30× reference panels; allele frequencies for harmonization and ancestry inference. The tutorial and Gallery use the GRCh37 EAS chr7 slice (126,253,550–128,253,550; 504 samples) for harmonization and LD. The MC4R stacked plot uses polymorphic biallelic variants from the same EAS panel on chr18 (57,600,000–58,100,000). | 1000 Genomes Project Consortium (2015), *Nature* 526, 68–74; Byrska-Bishop et al. (2022), *Cell* 185, 3426–3440.e19. [Phase 3](https://doi.org/10.1038/nature15393) · [30× sequencing](https://doi.org/10.1016/j.cell.2022.08.004) · [IGSR citation guidance](https://www.internationalgenome.org/category/citation/) |
| HapMap3 SNPs and allele-frequency tables | The packaged SNP list comes from LDSC's `w_hm3.snplist` mapped with dbSNP builds 150/151. The EAF tables combine HapMap3 SNPs with 1000 Genomes population frequencies. The wheel includes a 30,000-variant ancestry subset per build. | International HapMap 3 Consortium (2010), *Nature* 467, 52–58; also cite LDSC, dbSNP and 1000 Genomes as applicable. [HapMap3 paper](https://doi.org/10.1038/nature09298) · [GWASLab HapMap3 data](Hapmap3.md) |
| dbSNP | Builds 151 and 157 for rsID and position lookup. The tutorial's dbSNP 151 table combines 1000 Genomes variants and HapMap3 selection. | Sherry et al. (2001), *Nucleic Acids Research* 29, 308–311. [Publication](https://doi.org/10.1093/nar/29.1.308) · [NCBI dbSNP](https://www.ncbi.nlm.nih.gov/snp/) |
| Ensembl | GRCh37 release 87 and GRCh38 release 109 gene models. Chapters 5 and 6 use GRCh37 annotation. The Chapter 10 example includes the protein-coding subset for the PAX4 window. | [Aken et al. (2017)](https://doi.org/10.1093/nar/gkw1104) · [Martin et al. (2023)](https://doi.org/10.1093/nar/gkac958) · [GRCh37 release 87](https://ftp.ensembl.org/pub/grch37/release-87/gtf/homo_sapiens/) · [GRCh38 release 109](https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/) |
| NCBI RefSeq | GRCh37 and GRCh38 GTF alternatives for gene annotation. | O'Leary et al. (2016), *Nucleic Acids Research* 44, D733–D745. [Publication](https://doi.org/10.1093/nar/gkv1189) · [RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) |
| Recombination maps | HapMap-derived hg19 and hg38 maps distributed through the reference registry. The tutorial regional plot uses hg19. | International HapMap Project. Cite the reference build and the map used. [Project archive](https://www.ncbi.nlm.nih.gov/variation/news/NCBI_retiring_HapMap/) · [Processed references](Download.md) |
| East Asian LD scores | The `eas_ldscores/` fixture contains per-chromosome LD scores and SNP counts based on 1000 Genomes EAS for Chapters 8 and 9 and the LDSC and Genomic SEM guides. | Cite the 1000 Genomes reference panel and the LDSC method below. [Distributed files](https://github.com/Cloufield/gwaslab-sample-data/tree/main/eas_ldscores) |
| PRS-CS LD blocks | The PRS guide uses the 1000 Genomes EAS `ldblk_1kg_eas` panel. | Cite 1000 Genomes and Ge et al. (2019). [Panel downloads and instructions](https://github.com/getian107/PRScs#getting-started) |
| gnomAD allele frequencies | Optional harmonization references listed in the [variant reference guide](Reference.md), including v2 and v3. | [Karczewski et al. (2020)](https://doi.org/10.1038/s41586-020-2308-7) · [gnomAD downloads](https://gnomad.broadinstitute.org/downloads) |
| Extended HLA/MHC | Reference interval used to mark or exclude the extended MHC on the two supported human builds. | [Horton et al. (2004)](https://doi.org/10.1038/nrg1489) · [Shiina et al. (2009)](https://doi.org/10.1038/jhg.2008.5) |
| Pseudoautosomal regions and chromosome accessions | GRCh37/hg19 and GRCh38/hg38 PAR intervals and RefSeq chromosome identifier mappings for harmonization. | [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc) · [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) |

See also [reference file registry](Download.md), [tutorial input files](tutorial/index.md#0-data) and [data terms](LICENSE.md#data-and-reference-terms).

## Methods and tools

The [calculations reference](calculations/index.md) lists sources for individual formulas. Use the applicable references below for workflows in which GWASLab implements a method or calls another tool.

| Analysis or tool | References |
| --- | --- |
| [LD Score regression](calculations/ld-score-regression.md) | [Bulik-Sullivan et al. (2015), LD Score regression](https://doi.org/10.1038/ng.3211) · [Bulik-Sullivan et al. (2015), genetic correlations](https://doi.org/10.1038/ng.3406) · [Finucane et al. (2015), partitioned heritability](https://doi.org/10.1038/ng.3404) · [Finucane et al. (2018), tissue-specific enrichment](https://doi.org/10.1038/s41588-018-0081-4) |
| [Genomic SEM](guides/analysis/genomic-sem.md) | [Grotzinger et al. (2019)](https://doi.org/10.1038/s41562-019-0566-x) |
| [ABF and SuSiE fine-mapping](tutorial/07-finemap.md) | [Wakefield (2009), Bayes factors](https://doi.org/10.1002/gepi.20359) · [Wang et al. (2020), SuSiE](https://doi.org/10.1111/rssb.12388) · [Zou et al. (2022), SuSiE RSS](https://doi.org/10.1371/journal.pgen.1010299) · [Gao and Zhou (2024), MESuSiE](https://doi.org/10.1038/s41588-023-01604-7) · [Rossen et al. (2026), MultiSuSiE](https://pmc.ncbi.nlm.nih.gov/articles/PMC13091671/) |
| [Colocalization](calculations/colocalization.md) | [Giambartolomei et al. (2014), coloc](https://doi.org/10.1371/journal.pgen.1004383) · [Wallace (2021), coloc with SuSiE](https://doi.org/10.1371/journal.pgen.1009440) · [Foley et al. (2021), HyPrColoc](https://doi.org/10.1038/s41467-020-20885-8) |
| [Meta-analysis](calculations/meta-analysis.md) and [MR-MEGA](calculations/mr-mega.md) | [Willer et al. (2010), METAL](https://doi.org/10.1093/bioinformatics/btq340) · [Mägi et al. (2017), MR-MEGA](https://doi.org/10.1093/hmg/ddx312) |
| [PRS-CS](guides/analysis/prs.md) | [Ge et al. (2019), PRS-CS](https://doi.org/10.1038/s41467-019-09718-5) · [Devroye (2014), generalized inverse Gaussian sampler](https://doi.org/10.1007/s11222-012-9367-z) |
| [Heritability conversion](HeritabilityConversion.md) and [per-SNP heritability](PerSNPh2.md) | [Lee et al. (2011), liability scale](https://doi.org/10.1016/j.ajhg.2011.02.002) · [Lee et al. (2012), coefficient of determination](https://doi.org/10.1002/gepi.21614) · [Shim et al. (2015), per-SNP variance explained](https://doi.org/10.1371/journal.pone.0120758) |
| [Lead variant extraction](guides/loci/lead-variants.md) | [Zhou et al. (2022), Global Biobank Meta-analysis Initiative](https://doi.org/10.1016/j.xgen.2022.100192) |
| [Statistical power and trumpet plots](TrumpetPlot.md) | [Sham and Purcell (2014)](https://doi.org/10.1038/nrg3706) · [Skol et al. (2006)](https://doi.org/10.1038/ng1706) · [Corte et al. (2023), trumpet plots](https://doi.org/10.46471/gigabyte.89) |
| [Brisbane plot](BrisbanePlot.md) | [Yengo et al. (2022), saturated height map](https://doi.org/10.1038/s41586-022-05275-y) |
| [PLINK clumping and LD](Clumping.md) | [Purcell et al. (2007), PLINK](https://doi.org/10.1086/519795) · [Chang et al. (2015), second-generation PLINK](https://doi.org/10.1186/s13742-015-0047-8) |
| [VCF/BCF and indexed reference access](GenomicIO.md) | [Danecek et al. (2021), SAMtools and BCFtools](https://doi.org/10.1093/gigascience/giab008) · [Li (2011), tabix](https://doi.org/10.1093/bioinformatics/btq671) |
| [Summary-statistics formats](CommonData.md) | [GWAS-SSF specification](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/) · [FormatBook](https://cloufield.github.io/formatbook/) · [Lyon et al. (2021), GWAS-VCF](https://doi.org/10.1186/s13059-020-02248-0) |
| Other optional analyses | [Hemani et al. (2018), MR-Base / TwoSampleMR](https://doi.org/10.7554/eLife.34408) · [Peyrot and Price (2021), CC-GWAS](https://doi.org/10.1038/s41588-021-00787-1) · [de Leeuw et al. (2015), MAGMA](https://doi.org/10.1371/journal.pcbi.1004219) · [Zhang et al. (2022), scDRS](https://doi.org/10.1038/s41588-022-01167-z) |

See [software and tool licenses](LICENSE.md#software-and-tool-licenses) for the source of each implementation.

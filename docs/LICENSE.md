# License

## GWASLab source code

GWASLab v5 source code is licensed under **GPL-3.0-only**. The repository's root
`LICENSE` file and the license metadata in the Python distribution identify the
project license. GWASLab releases before 3.4.39 used the MIT license.
[GNU General Public License v3.0](https://www.gnu.org/licenses/gpl-3.0.html) · [How to cite GWASLab](PaperReference.md)

## Software and tool licenses

### Code shipped with GWASLab

| Upstream project | Use in GWASLab | Upstream license |
| --- | --- | --- |
| LDSC | Adapted LD Score regression code in `extension/ldsc/` | [GPL v3](https://github.com/bulik/ldsc/blob/master/LICENSE) |
| susieR 0.14.2 | NumPy port of SuSiE RSS and its diagnostics. The source retains the original copyright and license text. | [BSD-3-Clause](https://github.com/stephenslab/susieR) |
| coloc 5.2.3 | NumPy port of ABF and SuSiE colocalization. The source credits Chris Wallace and contributors. | [GPL, as declared upstream](https://github.com/chr1swallace/coloc/blob/main/DESCRIPTION); CRAN lists GPL-2 or GPL-3, and GWASLab uses it under GPL v3 |
| GCTA | Native COJO joint and conditional analysis follows GCTA's `joint_meta.cpp`. The source credits Jian Yang and the GCTA contributors. | [GPL v3](https://github.com/jianyangqt/gcta/blob/master/LICENSE) |
| TwoSampleMR 0.7.14 | Native two-sample MR estimators and sensitivity analyses. The source retains Gibran Hemani's copyright and license notice. | [MIT](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.14/LICENSE.md) |
| GenomicSEM 0.0.5 | Ports of multivariate LDSC, SEM fitting and SEM GWAS from commit `da95d43`. | [GPL v3](https://github.com/GenomicSEM/GenomicSEM) |
| sumstats-liftover 1.1.0 | Adapted coordinate conversion code. The source retains Yunye He's MIT notice. | [MIT](https://pypi.org/project/sumstats-liftover/1.1.0/) |
| GWAS SumStats Tools | The bundled SSF validator follows the upstream validation behavior and GWAS-SSF specification. | [Apache-2.0 upstream](https://github.com/gwas-catalog/sumstats-tools/blob/main/LICENSE) |

### Direct Python dependencies

The installer resolves these packages separately. The links point to upstream
license files or project license metadata. Binary distributions can include
additional notices for code their maintainers bundle. See [Install](get-started/install.md#optional-extras)
for the supported dependency groups.

| Package | Use | License |
| --- | --- | --- |
| pandas | Core data frames | [BSD-3-Clause](https://github.com/pandas-dev/pandas/blob/main/LICENSE) |
| NumPy | Core array operations | [BSD-3-Clause for NumPy](https://github.com/numpy/numpy/blob/main/LICENSE.txt) |
| SciPy | Core statistical and numerical routines | [BSD-3-Clause](https://github.com/scipy/scipy/blob/main/LICENSE.txt) |
| PyArrow / Apache Arrow | Core Arrow and Parquet I/O | [Apache-2.0](https://github.com/apache/arrow/blob/main/LICENSE.txt) |
| Polars | Core table operations | [MIT](https://github.com/pola-rs/polars/blob/main/LICENSE) |
| PyYAML | Core YAML parsing | [MIT](https://github.com/yaml/pyyaml/blob/main/LICENSE) |
| Matplotlib | `viz` plotting | [Matplotlib license, based on the PSF license](https://matplotlib.org/stable/project/license.html) |
| seaborn | `viz` styling | [BSD-3-Clause](https://github.com/mwaskom/seaborn/blob/master/LICENSE.md) |
| adjustText | `viz` label placement | [MIT](https://github.com/Phlya/adjustText/blob/master/LICENSE) |
| matplotlib-venn | `viz` Venn diagrams | [MIT](https://github.com/konstantint/matplotlib-venn/blob/master/LICENSE) |
| pysam | `ref` sequence and variant-file access | [MIT for pysam](https://github.com/pysam-developers/pysam/blob/v0.22.1/COPYING) |
| scikit-allel | `ref` genotype data | [MIT](https://github.com/cggh/scikit-allel/blob/master/LICENSE) |
| PyTables (`tables`) | `ref` HDF5 table support | [BSD-3-Clause](https://github.com/PyTables/PyTables/blob/master/LICENSE.txt) |
| Requests | `ref` HTTP downloads | [Apache-2.0](https://github.com/psf/requests/blob/main/LICENSE) |
| pgenlib | `plink` PGEN access | [LGPL v3](https://github.com/chrchang/plink-ng/blob/master/2.0/COPYING.LESSER) |
| zstandard | `plink` compressed metadata and reference I/O | [BSD-3-Clause for the Python package](https://github.com/indygreg/python-zstandard/blob/main/LICENSE) |
| bgen-reader | `bgen` probability and dosage access | [MIT](https://pypi.org/project/bgen-reader/) |
| pyBigWig | Separately installed bigWig and bigBed reader | [MIT](https://github.com/deeptools/pyBigWig/blob/master/LICENSE.txt) |
| cycler | Matplotlib property cycles used by themes | [BSD-3-Clause](https://github.com/matplotlib/cycler/blob/main/LICENSE) |
| docstring-parser | Optional NumPy docstring parsing | [MIT](https://github.com/rr-/docstring_parser/blob/main/LICENSE.md) |
| WeasyPrint | Optional PDF reports | [BSD-3-Clause](https://github.com/Kozea/WeasyPrint/blob/main/LICENSE) |
| IPython and Jupyter | Optional inline results and notebooks | [IPython BSD-3-Clause](https://github.com/ipython/ipython/blob/main/COPYING.rst) · [Project Jupyter BSD-3-Clause](https://jupyter.org/governance/projectlicense.html) |
| gwaslab-alphagenome | Optional provider for [AlphaGenome panels](PanelSystem.md) | MIT, as declared in the companion project's license file |

### External programs and R packages

Install these tools separately for the workflows that call them. Report the
version used alongside the applicable [method or tool citation](PaperReference.md#methods-and-tools).

| Tool | Use | License or terms |
| --- | --- | --- |
| PLINK 1.9 and PLINK 2.0 | Clumping, LD matrices, genotype conversion and scoring. Chapter 7 uses both executables. | [GPL v3](https://github.com/chrchang/plink-ng#license) |
| PRS-CS | Estimation of polygenic score weights. | [MIT](https://github.com/getian107/PRScs/blob/master/LICENSE) |
| MultiSuSiE | Optional Python backend for multi-ancestry fine-mapping. | [GPL v3](https://github.com/jordanero/MultiSuSiE/blob/main/LICENSE) |
| BCFtools | Variant reference processing and lookups, including Chapter 3. | [MIT/Expat](https://github.com/samtools/bcftools/blob/develop/LICENSE) |
| HTSlib (`tabix`, `bgzip`) | Indexed reference access and BGZF compression. | [MIT/Expat](https://github.com/samtools/htslib/blob/develop/LICENSE) |
| UCSC `bedToBigBed` | bigBed export. | [MIT](https://genome.ucsc.edu/license/) |
| R / `Rscript` | Optional analysis backends, including the Chapter 7 comparison. | [GPL v2 or v3](https://www.r-project.org/Licenses/) |
| susieR | R backend for SuSiE fine-mapping and diagnostics. | [BSD-3-Clause](https://cran.r-project.org/package=susieR) |
| coloc | R backend for colocalization. | [GPL, as declared upstream](https://cran.r-project.org/package=coloc) |
| HyPrColoc | Multi-trait colocalization. | [GPL v3](https://github.com/jrs95/hyprcoloc/blob/master/DESCRIPTION) |
| MESuSiE | Cross-ancestry fine-mapping. | [GPL v2-or-later](https://github.com/borangao/MESuSiE/blob/master/DESCRIPTION) |
| TwoSampleMR | Two-sample Mendelian randomization. | [MIT](https://github.com/MRCIEU/TwoSampleMR/blob/master/DESCRIPTION) |
| CCGWAS | Case-case association analysis. | Licence unverified. [Upstream package metadata](https://github.com/wouterpeyrot/CCGWAS/blob/master/DESCRIPTION) |
| data.table and R.utils | Packages loaded by the CC-GWAS wrapper. | [data.table: MPL-2.0 or GPL v2-or-later](https://cran.r-project.org/package=data.table) · [R.utils: LGPL v2.1-or-later](https://cran.r-project.org/package=R.utils) |
| MAGMA | Gene-level and gene-set analysis. | The current download is under standard copyright with restrictions on redistribution and modification. See the [MAGMA download site](https://cncr.nl/research/magma/) for the version used. |
| scDRS | Cell-level disease relevance scoring. | [MIT](https://github.com/martinjzhang/scDRS) |

### Build, test and documentation tools

These tools are used during development, CI or site production. The published
site loads the web fonts and CDN scripts and includes icons from its theme.

| Component | Use | License |
| --- | --- | --- |
| Python and pip | Interpreter and installer | [Python license](https://docs.python.org/3/license.html) · [pip MIT](https://github.com/pypa/pip/blob/main/LICENSE.txt) |
| Bash, curl and Git | Example shell scripts, data downloads and source checkouts | [Bash GPL v3-or-later](https://www.gnu.org/software/bash/) · [curl license](https://curl.se/docs/copyright.html) · [Git GPL v2](https://git-scm.com/about) |
| setuptools, wheel, build | Package building | [setuptools MIT](https://github.com/pypa/setuptools/blob/main/LICENSE) · [wheel MIT](https://github.com/pypa/wheel/blob/main/LICENSE.txt) · [build MIT](https://github.com/pypa/build/blob/main/LICENSE) |
| pytest, pytest-xdist, pytest-cov, pytest-randomly | Test execution, coverage, parallelism and randomized order | [pytest MIT](https://github.com/pytest-dev/pytest/blob/main/LICENSE) · [pytest-xdist MIT](https://github.com/pytest-dev/pytest-xdist/blob/master/LICENSE) · [pytest-cov MIT](https://github.com/pytest-dev/pytest-cov/blob/master/LICENSE) · [pytest-randomly MIT](https://github.com/pytest-dev/pytest-randomly/blob/main/LICENSE) |
| Hypothesis, mutmut | Property tests and mutation testing | [Hypothesis MPL-2.0](https://github.com/HypothesisWorks/hypothesis/blob/master/LICENSE.txt) · [mutmut BSD-3-Clause](https://github.com/boxed/mutmut/blob/main/LICENSE) |
| Ruff, Import Linter | Static and import contract checks | [Ruff MIT](https://github.com/astral-sh/ruff/blob/main/LICENSE) · [Import Linter BSD-2-Clause](https://github.com/seddonym/import-linter/blob/main/LICENSE) |
| GitHub Actions | CI checkout, Python setup and artifact upload, plus Pages upload and deployment | [checkout MIT](https://github.com/actions/checkout/blob/main/LICENSE) · [setup-python MIT](https://github.com/actions/setup-python/blob/main/LICENSE) · [upload-artifact MIT](https://github.com/actions/upload-artifact/blob/main/LICENSE) · [upload-pages-artifact MIT](https://github.com/actions/upload-pages-artifact/blob/main/LICENSE) · [deploy-pages MIT](https://github.com/actions/deploy-pages/blob/main/LICENSE) |
| Zensical and Material for MkDocs | Site build and Material theme configuration | [Zensical MIT](https://zensical.org/license/) · [Material MIT](https://github.com/squidfunk/mkdocs-material/blob/master/LICENSE) |
| MkDocs, PyMdown Extensions, mkdocstrings, mkdocstrings-python | Site configuration, Markdown extensions and API documentation | [MkDocs BSD-2-Clause](https://github.com/mkdocs/mkdocs/blob/master/LICENSE) · [PyMdown Extensions MIT](https://github.com/facelessuser/pymdown-extensions/blob/main/LICENSE.md) · [mkdocstrings ISC](https://github.com/mkdocstrings/mkdocstrings/blob/main/LICENSE) · [mkdocstrings-python ISC](https://github.com/mkdocstrings/python/blob/main/LICENSE) |
| Pillow | Preparation of tutorial and Gallery PNGs | [MIT-CMU](https://github.com/python-pillow/Pillow/blob/main/LICENSE) |
| MathJax 3 | Equation rendering via CDN | [Apache-2.0](https://github.com/mathjax/MathJax/blob/3.2.2/LICENSE) |
| Tablesort 5.3.0 | Sortable tables via CDN | [MIT](https://github.com/tristen/tablesort/blob/master/LICENCE) |
| Inter and JetBrains Mono | Website text and code fonts | [Inter OFL-1.1](https://github.com/rsms/inter/blob/master/LICENSE.txt) · [JetBrains Mono OFL-1.1](https://github.com/JetBrains/JetBrainsMono#license) |
| Material Design Icons | Website icons, including the theme switch | [Apache-2.0](https://github.com/Templarian/MaterialDesign-SVG/blob/master/LICENSE) |

## Data and reference terms

The table records terms for the datasets and their sources. A processed file
retains the applicable upstream terms. The [Citation page](PaperReference.md#sample-studies)
lists publications, accessions and the inputs used by the examples.

| Resource | Distribution and terms |
| --- | --- |
| BBJ type 2 diabetes | The repository tutorial fixture uses the JENGER subset of variants, with effect alleles and frequencies restored from the NBDC release `hum0014.v13.T2DMmeta.v1` NBDC lists the release as unrestricted-access data: anyone may use it for research or development, must not identify individuals, and must cite the accession and the original paper when publishing results. The NBDC terms neither grant nor forbid redistribution, and no open licence covers the data. The same summary statistics are redistributed publicly by the GWAS Catalog as GCST007847 under the EMBL-EBI terms of use, which add no restriction beyond the data owners'. [JENGER listing](https://www.ims.riken.jp/english/databases/ims_db_ct/Case-control_GWAS.php) · [NBDC release](https://humandbs-production.ddbj.nig.ac.jp/en/dataset/NHA000078) · [NBDC data sharing guidelines §5.3.1](https://humandbs.dbcls.jp/en/guidelines/data-sharing-guidelines) · [GWAS Catalog GCST007847](https://www.ebi.ac.uk/gwas/studies/GCST007847) |
| BBJ BMI, height and Genomic SEM examples | The GWAS Catalog archive READMEs for all five accessions identify the study citation. The Catalog records CC0 1.0 as the **Terms/Licence** of all five accessions (checked 2026-12-15). [BMI GCST90018727](https://www.ebi.ac.uk/gwas/studies/GCST90018727) · [Height GCST90018739](https://www.ebi.ac.uk/gwas/studies/GCST90018739) · [Genomic SEM accessions](PaperReference.md#sample-studies) · [Catalog licensing policy](https://www.ebi.ac.uk/gwas/docs/faq/) |
| GWAS Catalog associations and metadata | Catalog API data used in novel-locus queries follow EMBL-EBI service terms. [GWAS Catalog licensing information](https://www.ebi.ac.uk/gwas/docs/about/) · [EMBL-EBI Terms of Use](https://www.ebi.ac.uk/about/terms-of-use/) |
| 1000 Genomes Project / IGSR | The repository includes an EAS chr7 genotype slice. The registry provides processed Phase 3 and high-coverage panels and population frequencies. Consult IGSR's data reuse policy for the underlying collection and cite the source panel. [IGSR data use](https://www.internationalgenome.org/IGSR_disclaimer/) |
| HapMap3 SNP list and EAF tables | Packaged and downloadable subsets combine the LDSC HapMap3 list, dbSNP positions and, for EAF, 1000 Genomes frequencies. The separate license for the derived list and tables is unverified. [LDSC HapMap3 list](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) · [HapMap archive](https://www.ncbi.nlm.nih.gov/variation/news/NCBI_retiring_HapMap/) · [IGSR terms](https://www.internationalgenome.org/IGSR_disclaimer/) |
| EAS LD scores and PRS-CS reference blocks | The tutorial uses EAS LD scores from the GWASLab sample-data repository, which is MIT-licensed. The PRS-CS guide uses the external EAS LD blocks; their licence is unverified. Cite the respective methods and the 1000 Genomes panel. [Tutorial LD score files](https://github.com/Cloufield/gwaslab-sample-data/tree/main/eas_ldscores) · [PRS-CS panel distribution](https://github.com/getian107/PRScs#getting-started) |
| gnomAD | Optional harmonization reference downloaded separately. See the upstream policies and attribution for the release used. [gnomAD policies](https://gnomad.broadinstitute.org/policies) · [Release downloads](https://gnomad.broadinstitute.org/downloads) |
| NCBI dbSNP and RefSeq | Official VCF and GTF downloads, dbSNP lookup fixtures and RefSeq identifiers. NCBI places no reuse or distribution restrictions of its own on molecular database data and notes that source contributors may have rights. [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| Ensembl | Official GTF downloads plus the GRCh37 release 87 gene subset in Chapter 10. See Ensembl's data terms for reuse and attribution. [Ensembl content and data terms](https://www.ensembl.org/about/articles/ensembl-content-disclaimer) |
| UCSC assemblies and cytobands | Downloaded assemblies, a GRCh37 chr7 tutorial fixture and packaged hg19/hg38 cytobands. UCSC provides browser data for reuse subject to any conditions from the original source. See the assembly README and track credits. [UCSC data terms](https://genome.ucsc.edu/license/) · [UCSC credits](https://genome.ucsc.edu/goldenPath/credits.html) |
| UCSC liftOver chains | `hg19ToHg38.over.chain.gz` and `hg38ToHg19.over.chain.gz` are kept in the repository for development and tests but are not in the Python package: an installed package downloads them from UCSC on first use (checked against an MD5), as it does the bridge chain. UCSC provides the chains for noncommercial use by independent researchers and nonprofit organizations. Other uses require a commercial license. Redistributed chains must include the upstream README in the same archive or directory, so each chain in the repository sits beside its README (`<chain>.README.txt`). [hg19 chain terms](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/) · [hg38 chain terms](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/) |
| HapMap recombination maps | The registry offers processed hg19 and hg38 maps, including the map behind the tutorial regional plot. Licence unverified for the processed archives. [HapMap archive](https://www.ncbi.nlm.nih.gov/variation/news/NCBI_retiring_HapMap/) · [Download registry](Download.md) |
| PAR and extended HLA/MHC intervals | Packaged coordinates with source references. [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc) · [HLA/MHC sources](PaperReference.md#reference-data-and-regions) |
| FormatBook | The package includes a snapshot of the companion repository's v5 mappings, released under the MIT License. [FormatBook repository](https://github.com/Cloufield/formatbook) · [MIT License](https://github.com/Cloufield/formatbook/blob/main/LICENSE) |

"""L4 api: analyses that need no loaded sumstats (GWAS Catalog queries, reference conversion)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Literal, Optional

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab_agent.sumstats.sumstats import Sumstats


@op(group="analysis", input="none", output="sumstats", requires=["network"], topic="annotation", cite=("gwas_catalog",))
def gwascatalog_trait(
    efo: str,
    *,
    source: str = "NCBI",
    sig_level: float = 5e-8,
    show_child_traits: bool = True,
    use_cache: bool = True,
    cache_dir: str = "./",
    verbose: bool = True,
) -> Sumstats:
    """Fetch curated GWAS Catalog associations for a trait via REST API v2.

Parameters
----------
efo : str
    Current ontology identifier (for example ``MONDO_0005148``) or trait name.
source : str
    Legacy genomic-context argument. REST API v2 association records provide Catalog
    mapped genes without source-specific genomic contexts.
sig_level : float
    Keep associations with P below this level.
show_child_traits : bool
    Include associations of child traits.
use_cache : bool
    Read a cached response from ``cache_dir`` when available.
cache_dir : str
    Directory of the response cache.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    Reported GRCh38 associations. An invalid trait or failed request raises an error.
"""
    from gwaslab_agent.analysis.gwascatalog import GWASCATALOG_OTHER_COLUMNS
    from gwaslab_agent.analysis.gwascatalog import (
        gwascatalog_trait as _gwascatalog_trait,
    )
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.sumstats.sumstats import Sumstats

    log = Log(verbose=verbose)
    known = _gwascatalog_trait(
        efo, source=source, sig_level=sig_level, show_child_traits=show_child_traits,
        use_cache=use_cache, cache_dir=cache_dir, log=log,
    )
    log.write(" -Loading retrieved data into gwaslab Sumstats object ...", verbose=verbose)
    sigs = Sumstats(known, fmt="gwaslab", build="38", other=GWASCATALOG_OTHER_COLUMNS, verbose=False)
    sigs.log = log
    return sigs


@op(group="analysis", input="none", output="files", requires=["tool:bcftools"], topic="harmonize", cite=("bcftools",))
def process_vcf_to_hfd5(
    vcf: Path,
    *,
    directory: Optional[Path] = None,
    chr_dict: Optional[dict[str, int]] = None,
    complevel: int = 3,
    threads: int = 1,
    chr_list: Optional[list[str]] = None,
    overwrite: bool = False,
    verbose: bool = True,
) -> dict[str, Path]:
    """Convert a reference VCF to per-chromosome HDF5 files for rsID-to-position lookup.

Parameters
----------
vcf : Path
    Indexed reference VCF/BCF (``.tbi`` or ``.csi`` next to it).
directory : Path, optional
    Output directory; defaults to the directory of ``vcf``.
chr_dict : dict, optional
    Map from VCF chromosome notation to chromosome numbers; detected when omitted.
complevel : int
    HDF5 compression level (0-9).
threads : int
    Number of chromosomes processed in parallel.
chr_list : list of str, optional
    Chromosomes to process (standard notation); all of 1-25 when omitted.
overwrite : bool
    Overwrite existing HDF5 files instead of skipping them.
verbose : bool
    Write progress to the log.

Returns
-------
dict
    ``{"directory": Path}``, the directory holding ``<vcf>.chr<N>.rsID_CHR_POS_mod10.h5``.
"""
    from gwaslab_agent.analysis.process_h5 import (
        process_vcf_to_hfd5 as _process_vcf_to_hfd5,
    )
    from gwaslab_agent.common.log import Log

    h5_dir = _process_vcf_to_hfd5(
        str(vcf), directory=None if directory is None else str(directory), chr_dict=chr_dict,
        complevel=complevel, threads=threads, chr_list=chr_list, overwrite=overwrite,
        log=Log(verbose=verbose),
    )
    return {"directory": Path(h5_dir)}


@op(group="analysis", input="none", output="table", requires=["extra:pgenlib"], topic="h2_rg", cite=("ldsc",))
def compute_ld_scores(
    bfile: Path,
    *,
    fmt: Optional[Literal["bfile", "pfile"]] = None,
    out: Optional[str] = None,
    window_cm: Optional[float] = None,
    window_kb: Optional[float] = None,
    window_snps: Optional[int] = None,
    window_mode: Literal["exact", "ldsc"] = "exact",
    annot: Optional[str] = None,
    thin_annot: bool = False,
    extract: Optional[Path] = None,
    keep: Optional[Path] = None,
    maf: Optional[float] = None,
    print_snps: Optional[Path] = None,
    pq_exp: Optional[float] = None,
    ldcts: Optional[Path] = None,
    control: Optional[str] = None,
    chunk_size: int = 512,
    precision: Literal["double", "single"] = "double",
    verbose: bool = True,
) -> pd.DataFrame:
    """Compute LD scores from a PLINK reference panel for LD score regression.

Parameters
----------
bfile : Path
    PLINK prefix (``.bed/.bim/.fam`` or ``.pgen/.pvar/.psam``). ``@`` in the file name
    stands for chromosomes 1-22, one fileset each; a single fileset may hold several chromosomes.
fmt : {'bfile', 'pfile'}, optional
    Fileset format when both exist for the prefix.
out : str, optional
    Output prefix. Each chromosome writes ``<out><chr>.l2.ldscore.gz``, ``.l2.M`` and
    ``.l2.M_5_50`` (``@`` in ``out`` is replaced by the chromosome instead), the files
    ``ref_ld_chr=``/``w_ld_chr=`` of the LDSC ops read.
window_cm : float, optional
    Window half-width in centimorgans (LDSC usually uses 1); needs a genetic map in the
    ``CM`` column of the variant table. Give exactly one window.
window_kb : float, optional
    Window half-width in kilobases.
window_snps : int, optional
    Window half-width in SNPs.
window_mode : {'exact', 'ldsc'}
    ``exact`` pairs SNPs whose distance is at most the window. ``ldsc`` reproduces LDSC
    1.0.1 ``--l2``, whose chunks of 50 SNPs count some pairs just outside the window.
annot : str, optional
    LDSC ``.annot`` file (CHR, BP, SNP, CM, then annotation columns) listing the panel SNPs
    in file order; ``@`` in the file name gives one file per chromosome. Omit for the
    single all-SNP LD score ``L2``.
thin_annot : bool
    ``annot`` holds annotation columns only, one row per panel SNP.
extract : Path, optional
    SNP IDs (first column) to keep; other SNPs neither get LD scores nor contribute to them.
keep : Path, optional
    Samples to keep: IID, or FID and IID, per line.
maf : float, optional
    Keep SNPs with MAF strictly above this value; monomorphic SNPs are always dropped.
print_snps : Path, optional
    SNP IDs (first column) to report; all SNPs still contribute to the LD scores. Only
    these SNPs are computed, which is faster when they are a small part of the panel.
pq_exp : float, optional
    Weight each SNP's annotation by ``(p(1-p))^pq_exp``, with ``p`` its allele frequency
    (LDSC ``--pq-exp``; 1 gives per-allele LD scores, ``--per-allele``). Columns get the
    suffix ``_S<pq_exp>`` and ``.M`` sums the weights.
ldcts : Path, optional
    Write an LDSC ``.ldcts`` file for ``estimate_h2_cts_by_ldsc``: each annotation column
    is a cell type, written as its own file set ``<out><name>.<chr>.l2.*`` (``@`` in ``out``
    becomes ``<name>.@``) and listed on one line. All cell types are computed in one pass
    over the panel. Needs ``out`` and ``annot``.
control : str, optional
    Annotation column that is the control of every cell type (for LDSC-SEG, all genes);
    it is listed after each cell type in ``ldcts`` instead of on its own line.
chunk_size : int
    SNPs per matrix product; affects speed and memory, not the result.
precision : {'double', 'single'}
    Floating precision of the correlations; ``single`` is faster with about 1e-4 relative error.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    ``CHR``, ``SNP``, ``BP`` and one ``L2`` column per annotation (``<name>L2``; ``L2``
    alone for a single annotation, as LDSC writes it).

Notes
-----
``L2_j = sum_k r2_jk`` over SNPs ``k`` in the window of SNP ``j`` (including ``j``), with the
unbiased ``r2 - (1 - r2) / (n - 2)``; partitioned scores weight each ``r2_jk`` by the
annotation of ``k``. Genotypes are hardcalls standardized per SNP with missing calls set to
the mean. ``.M`` sums each annotation over the SNPs kept, ``.M_5_50`` over those with MAF
above 0.05. When the SNPs to report or the annotated SNPs are few, only those pairs are
correlated; the scores are the same.

References
----------
Bulik-Sullivan, B. K., et al. (2015). LD Score regression distinguishes confounding from
polygenicity in genome-wide association studies. Nature Genetics, 47(3), 291-295.

Finucane, H. K., et al. (2015). Partitioning heritability by functional annotation using
genome-wide association summary statistics. Nature Genetics, 47(11), 1228-1235.
"""
    from gwaslab_agent.analysis.ldscore import compute_ld_scores as _compute_ld_scores
    from gwaslab_agent.common.log import Log

    return _compute_ld_scores(
        str(bfile), fmt=fmt, out=out, window_cm=window_cm, window_kb=window_kb, window_snps=window_snps,
        window_mode=window_mode, annot=annot, thin_annot=thin_annot,
        extract=None if extract is None else str(extract), keep=None if keep is None else str(keep),
        maf=maf, print_snps=None if print_snps is None else str(print_snps), pq_exp=pq_exp,
        ldcts=None if ldcts is None else str(ldcts), control=control, chunk_size=chunk_size,
        precision=precision, log=Log(verbose=verbose),
    )


@op(group="analysis", input="none", output="table", requires=["extra:pgenlib"], topic="h2_rg", cite=("ldsc_partitioned",))
def make_ld_annotations(
    bfile: Path,
    *,
    fmt: Optional[Literal["bfile", "pfile"]] = None,
    out: Optional[str] = None,
    bed: Optional[list[str]] = None,
    gene_sets: Optional[list[str]] = None,
    gene_coord: Optional[Path] = None,
    window_kb: float = 0.0,
    merge: bool = True,
    names: Optional[list[str]] = None,
    cts: Optional[list[str]] = None,
    cts_breaks: Optional[list[str]] = None,
    verbose: bool = True,
) -> pd.DataFrame:
    """Make LDSC annotation files for a PLINK panel from BED regions, gene sets or binned values.

Parameters
----------
bfile : Path
    PLINK prefix whose variants are annotated (``.bim`` or ``.pvar`` is read). ``@`` in the
    file name stands for chromosomes 1-22, one fileset each.
fmt : {'bfile', 'pfile'}, optional
    Fileset format when both exist for the prefix.
out : str, optional
    Output prefix. Each chromosome writes ``<out><chr>.annot.gz`` (``@`` in ``out`` is
    replaced by the chromosome instead) with CHR, BP, SNP, CM and one column per
    annotation, the file ``compute_ld_scores(annot=...)`` reads.
bed : list of str, optional
    BED files; each gives one annotation, 1 for SNPs inside a region. Chromosome names may
    carry ``chr``.
gene_sets : list of str, optional
    Gene set files with one gene per line; each gives one annotation, 1 for SNPs within
    ``window_kb`` of a gene in the set (LDSC-SEG). Needs ``gene_coord``.
gene_coord : Path, optional
    Whitespace-separated table with columns GENE, CHR, START and END (1-based gene start
    and end), for example the ``ENSG_coord.txt`` of LDSC ``make_annot.py``.
window_kb : float
    Kilobases added on each side of every gene (LDSC-SEG uses 100).
merge : bool
    Annotate overlap with 1. ``False`` gives the number of BED regions or genes that
    contain the SNP.
names : list of str, optional
    Annotation names for the ``bed`` files followed by the ``gene_sets`` files; the file
    names without extensions by default.
cts : list of str, optional
    Files of a continuous value per SNP (SNP ID and value, comma- or space-separated, no
    header; ``@`` for one file per chromosome) to bin as LDSC ``--cts-bin`` does. Every
    panel SNP needs a value. Several files give one annotation per combination of bins.
cts_breaks : list of str, optional
    Comma-separated break points for each ``cts`` file, such as ``"0.05,0.1,0.2"``. Bins are right-closed; values above the last break
    or below the first form the outer bins, named ``min`` and ``max``.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    ``CHR``, ``BP``, ``SNP``, ``CM`` and one integer column per annotation, one row per
    panel SNP in file order: BED and gene set annotations first, then the cts bins named
    ``<file>_<lower>_<upper>`` (joined with ``_`` across files).

Notes
-----
A SNP at position ``p`` is inside the BED region ``[start, end)`` when
``start < p <= end``, as ``bedtools intersect`` in LDSC ``make_annot.py``; a gene covers
``max(1, START - window)`` to ``END + window``. Unlike ``make_annot.py``, overlaps are
matched by chromosome and position, so a fileset may hold several chromosomes and SNPs
sharing a position are each annotated once. cts bin edges come from the values of the whole
panel, so every chromosome has the same columns; LDSC bins each chromosome by its own
range.

References
----------
Finucane, H. K., et al. (2015). Partitioning heritability by functional annotation using
genome-wide association summary statistics. Nature Genetics, 47(11), 1228-1235.

Finucane, H. K., et al. (2018). Heritability enrichment of specifically expressed genes
identifies disease-relevant tissues and cell types. Nature Genetics, 50(4), 621-629.
"""
    from gwaslab_agent.analysis.ldscore import (
        make_ld_annotations as _make_ld_annotations,
    )
    from gwaslab_agent.common.log import Log

    return _make_ld_annotations(
        str(bfile), fmt=fmt, out=out, bed=bed, gene_sets=gene_sets,
        gene_coord=None if gene_coord is None else str(gene_coord), window_kb=window_kb, merge=merge,
        names=names, cts=cts, cts_breaks=cts_breaks, log=Log(verbose=verbose),
    )


@op(group="analysis", input="none", output="table", requires=["tool:plink2"], topic="prs", cite=("plink2", "pgs_catalog"))
def score_pgs(
    path: Path,
    *,
    target_build: str,
    score_build: Optional[str] = None,
    bfile: Optional[Path] = None,
    pfile: Optional[Path] = None,
    vcf: Optional[Path] = None,
    allow_partial: bool = False,
    out: Optional[Path] = None,
):
    """Score target genotypes using a local additive PGS Catalog scoring file.

    Parameters
    ----------
    path : Path
        Local original or harmonized PGS Catalog scoring file.
    target_build : str
        Genome assembly of the target genotypes.
    score_build : str, optional
        Assembly for the coordinates used in the scoring file if undeclared.
    bfile : Path, optional
        Target BED fileset prefix. Specify one of bfile, pfile, and vcf.
    pfile : Path, optional
        Target PGEN fileset prefix.
    vcf : Path, optional
        Target VCF path.
    allow_partial : bool
        Skip missing, unmatched or ambiguous variants if at least one variant matches.
    out : Path, optional
        Write the per-sample score table as TSV, CSV or Parquet.

    Returns
    -------
    pandas.DataFrame
        Per-sample PLINK 2 score sums, average and allele counts.
    """
    from gwaslab_agent.analysis.pgs import score_catalog_file
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io import write_table

    log = Log()
    result = score_catalog_file(
        path, target_build=target_build, score_build=score_build, bfile=bfile, pfile=pfile, vcf=vcf,
        allow_partial=allow_partial, log=log,
    )
    if out is not None:
        write_table(result, out)
    return result


@op(group="analysis", input="none", output="files", requires=["extra:statsmodels"], topic="prs", cite_when={"nagelkerke1991": "binary traits (Nagelkerke R²)", "robin2011": "binary traits (ROC AUC)", "lee2012": "binary traits with a prevalence (liability-scale R²)"})
def evaluate_prs(data: Path, *, scores: list[str], traits: dict[str, str],
                 phenotypes: Optional[Path] = None, covariates: Optional[Path] = None,
                 covars: Optional[list[str]] = None, cases: Optional[dict[str, str]] = None,
                 id_map: Optional[Path] = None, prevalence: Optional[dict[str, float]] = None,
                 standardize: bool = True, groups: Optional[int] = None,
                 probabilities: Optional[list[float]] = None, reference_group: int = 1,
                 out: Optional[Path] = None):
    """Evaluate individual polygenic scores against quantitative or binary traits.

    Parameters
    ----------
    data : Path
        Score file or joined sample table. Python also accepts a DataFrame.
    scores : list of str
        Score columns to compare on the same sample.
    traits : dict
        Phenotype names mapped to quantitative or binary.
    phenotypes : Path, optional
        Separate phenotype table keyed by IID and optional FID, or DataFrame in Python.
    covariates : Path, optional
        Separate covariate table with sample IDs, or DataFrame in Python.
    covars : list of str, optional
        Numeric adjustment columns. Omit for an intercept-only baseline.
    cases : dict, optional
        Case label per binary phenotype. Default encoding is 1 for cases and 0 for controls.
    id_map : Path, optional
        Score IDs mapped to TARGET_IID and optional TARGET_FID in the trait tables.
    prevalence : dict, optional
        Population prevalence per binary trait for liability-scale R².
    standardize : bool
        Express continuous score effects per population SD within the analysis sample.
    groups : int, optional
        Number of equal-frequency score groups.
    probabilities : list of float, optional
        Custom quantile boundaries including 0 and 1.
    reference_group : int
        One-based reference group for adjusted categorical contrasts.
    out : Path, optional
        Output directory for metrics.tsv, quantiles.tsv and roc.tsv. Required for file input.

    Returns
    -------
    PRSEvaluation or dict
        Named DataFrames in memory, or a mapping of table names to published paths when out is given.
    """
    from pandas import DataFrame

    from gwaslab_agent.analysis.prs_evaluation import evaluate_prs as evaluate
    from gwaslab_agent.common.errors import UsageError
    from gwaslab_agent.io.prs import write_prs_evaluation
    from gwaslab_agent.phenotype import Phenotype

    if isinstance(phenotypes, Phenotype):
        if any(phenotypes.traits.get(name) != kind for name, kind in traits.items()):
            raise UsageError("PRS trait types must agree with the Phenotype declarations")
        if cases and any(str(label) != "1" for label in cases.values()):
            raise UsageError("Phenotype objects already encode cases as 1")
        if covariates is None and covars and set(covars) <= phenotypes.covariates.keys():
            covariates = phenotypes.data
        phenotypes = phenotypes.data
    if isinstance(covariates, Phenotype):
        covariates = covariates.data
    if out is None and not isinstance(data, DataFrame):
        raise UsageError("Supply out for file input, or pass a DataFrame for in-memory evaluation")
    result = evaluate(data, scores=scores, traits=traits, covars=covars, phenotypes=phenotypes,
                      covariates=covariates, cases=cases, id_map=id_map, prevalence=prevalence,
                      standardize=standardize, groups=groups, probabilities=probabilities,
                      reference_group=reference_group)
    return result if out is None else write_prs_evaluation(result._asdict(), out)

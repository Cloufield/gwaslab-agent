"""L4 api: analyses that need no loaded sumstats (GWAS Catalog queries, reference conversion)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Optional

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats


@op(group="analysis", input="none", output="sumstats", requires=["network"], topic="annotation")
def gwascatalog_trait(
    efo: str,
    *,
    source: str = "NCBI",
    sig_level: float = 5e-8,
    show_child_traits: bool = True,
    use_cache: bool = True,
    cache_dir: str = "./",
    verbose: bool = True,
) -> "Sumstats":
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
    from gwaslab_agent.analysis.gwascatalog import gwascatalog_trait as _gwascatalog_trait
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


@op(group="analysis", input="none", output="files", requires=["tool:bcftools"], topic="harmonize")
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
    from gwaslab_agent.analysis.process_h5 import process_vcf_to_hfd5 as _process_vcf_to_hfd5
    from gwaslab_agent.common.log import Log

    h5_dir = _process_vcf_to_hfd5(
        str(vcf), directory=None if directory is None else str(directory), chr_dict=chr_dict,
        complevel=complevel, threads=threads, chr_list=chr_list, overwrite=overwrite,
        log=Log(verbose=verbose),
    )
    return {"directory": Path(h5_dir)}


@op(group="analysis", input="none", output="table", requires=["tool:plink2"], topic="prs")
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


@op(group="analysis", input="none", output="files", requires=["extra:statsmodels"], topic="prs")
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

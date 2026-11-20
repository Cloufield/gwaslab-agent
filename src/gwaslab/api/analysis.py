"""L4 api: analyses that need no loaded sumstats (GWAS Catalog queries, reference conversion)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Optional

from gwaslab.common.registry import op

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats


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
    """Fetch the associations reported in the GWAS Catalog for an EFO trait.

Parameters
----------
efo : str
    EFO trait identifier (for example ``EFO_0001360``).
source : str
    Source of the genomic contexts used for gene names (``NCBI`` or ``Ensembl``).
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
    Reported associations (empty when the GWAS Catalog request fails).
"""
    from gwaslab.analysis.gwascatalog import GWASCATALOG_OTHER_COLUMNS
    from gwaslab.analysis.gwascatalog import gwascatalog_trait as _gwascatalog_trait
    from gwaslab.common.log import Log
    from gwaslab.sumstats.sumstats import Sumstats

    log = Log()
    known = _gwascatalog_trait(
        efo, source=source, sig_level=sig_level, show_child_traits=show_child_traits,
        use_cache=use_cache, cache_dir=cache_dir, log=log,
    )
    log.write(" -Loading retrieved data into gwaslab Sumstats object ...", verbose=verbose)
    sigs = Sumstats(known, fmt="gwaslab", other=GWASCATALOG_OTHER_COLUMNS, verbose=False)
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
    from gwaslab.analysis.process_h5 import process_vcf_to_hfd5 as _process_vcf_to_hfd5
    from gwaslab.common.log import Log

    h5_dir = _process_vcf_to_hfd5(
        str(vcf), directory=None if directory is None else str(directory), chr_dict=chr_dict,
        complevel=complevel, threads=threads, chr_list=chr_list, overwrite=overwrite,
        log=Log(),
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
    from gwaslab.analysis.pgs import score_catalog_file
    from gwaslab.common.log import Log
    from gwaslab.io import write_table

    log = Log()
    result = score_catalog_file(
        path, target_build=target_build, score_build=score_build, bfile=bfile, pfile=pfile, vcf=vcf,
        allow_partial=allow_partial, log=log,
    )
    if out is not None:
        write_table(result, out)
    return result

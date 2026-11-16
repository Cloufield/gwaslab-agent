"""L4 api: I/O ops that create objects or tables from files."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, List, Optional

from gwaslab.common.registry import op
from gwaslab.sumstats.sumstats import Sumstats

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab.common.log import Log


@op(group="io", input="none", output="sumstats", params_from=Sumstats.__init__)
def load(path: str, fmt: str = "auto", **kwargs: Any) -> Sumstats:
    """Load summary statistics from a file into a Sumstats object.

Parameters
----------
path : str
    Input file (text, gzip-compressed text or other formats readable with ``fmt``).
fmt : str
    Formatbook format name (``gwaslab list formats``) or ``auto``.
"""
    return Sumstats(path, fmt=fmt, **kwargs)


@op(group="io", input="none", output="table")
def read_ldsc(filelist: Optional[List[str]] = None, mode: str = "h2") -> "pd.DataFrame":
    """Read LDSC log files and parse heritability or genetic correlation results.

Parameters
----------
filelist : list of str, optional
    LDSC ``.log`` files to parse.
mode : str
    ``h2`` for heritability logs or ``rg`` for genetic correlation logs.

Returns
-------
pandas.DataFrame
    One row per file (``h2``) or per trait pair (``rg``).
"""
    from gwaslab.io.formats.ldsc_results import read_ldsc as _read_ldsc

    return _read_ldsc(filelist=filelist, mode=mode)


@op(group="io", input="none", output="table")
def read_popcorn(filelist: Optional[List[str]] = None) -> "pd.DataFrame":
    """Read Popcorn output files and parse cross-population genetic correlation results.

Parameters
----------
filelist : list of str, optional
    Popcorn output files to parse.

Returns
-------
pandas.DataFrame
    One row per file.
"""
    from gwaslab.io.formats.ldsc_results import read_popcorn as _read_popcorn

    return _read_popcorn(filelist=filelist)


@op(group="io", input="none", output="table")
def read_greml(filelist: Optional[List[str]] = None) -> "pd.DataFrame":
    """Read GCTA GREML ``.hsq`` files and parse heritability estimates.

Parameters
----------
filelist : list of str, optional
    GREML ``.hsq`` files to parse.

Returns
-------
pandas.DataFrame
    One row per file.
"""
    from gwaslab.io.formats.ldsc_results import read_greml as _read_greml

    return _read_greml(filelist=[] if filelist is None else filelist)


@op(group="io", input="none", output="table")
def read_gtf(
    filepath_or_buffer: str,
    usecols: Optional[List[str]] = None,
    features: Optional[List[str]] = None,
    chrom: Optional[str] = None,
    expand_attribute_column: bool = True,
    infer_biotype_column: bool = False,
) -> "pd.DataFrame":
    """Read a GTF gene annotation file into a table.

Parameters
----------
filepath_or_buffer : str
    Path to the GTF file (may be gzip compressed) or a buffer object.
usecols : list of str, optional
    Columns to load (for example ``seqname``, ``start``, ``end``, ``gene_name``); all when None.
features : list of str, optional
    Keep only rows whose feature is in this set (for example ``gene``, ``exon``).
chrom : str, optional
    Load only this chromosome (``1``, ``X``, ``chrX`` or ``23``); all when None.
expand_attribute_column : bool
    Expand the ``attribute`` column into separate columns.
infer_biotype_column : bool
    Infer the biotype from the ``source`` column when biotype columns are missing.

Returns
-------
pandas.DataFrame
    Parsed GTF records.
"""
    from gwaslab.io.formats.gtf import read_gtf as _read_gtf

    return _read_gtf(
        filepath_or_buffer,
        usecols=usecols,
        features=features,
        chrom=chrom,
        expand_attribute_column=expand_attribute_column,
        infer_biotype_column=infer_biotype_column,
    )


@op(group="io", input="none", output="table")
def read_bed(
    bed_path: str,
    usecols: Optional[List[int]] = None,
    header: Optional[bool] = None,
    comment: Optional[str] = None,
    verbose: bool = False,
    log: Optional["Log"] = None,
) -> "pd.DataFrame":
    """Read a BED file into a table.

Parameters
----------
bed_path : str
    Path to the BED file (may be gzip compressed).
usecols : list of int, optional
    0-based column indices to load; all when None.
header : bool, optional
    Whether the first line is a header; detected when None.
comment : str, optional
    Prefix of comment lines to skip.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    BED records.
"""
    from gwaslab.io.formats.bed import read_bed as _read_bed

    return _read_bed(bed_path, usecols=usecols, header=header, comment=comment, verbose=verbose, log=log)


@op(group="io", input="none", output="table")
def read_bedpe(
    bedpe_path: str,
    usecols: Optional[List[int]] = None,
    header: Optional[bool] = None,
    comment: Optional[str] = None,
    verbose: bool = False,
    log: Optional["Log"] = None,
) -> "pd.DataFrame":
    """Read a BEDPE file of paired genomic intervals into a table.

Parameters
----------
bedpe_path : str
    Path to the BEDPE file (may be gzip compressed).
usecols : list of int, optional
    0-based column indices to load; all when None.
header : bool, optional
    Whether the first line is a header; detected when None.
comment : str, optional
    Prefix of comment lines to skip.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    BEDPE records.
"""
    from gwaslab.io.formats.bedpe import read_bedpe as _read_bedpe

    return _read_bedpe(bedpe_path, usecols=usecols, header=header, comment=comment, verbose=verbose, log=log)

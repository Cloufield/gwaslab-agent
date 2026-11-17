"""L2 harmonize: chromosome mapper and reference path resolution shared by harmonize functions."""

from __future__ import annotations

from typing import Any, Optional

import pandas as pd

from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper


def resolve_mapper(
    sumstats: pd.DataFrame,
    mapper: Optional[ChromosomeMapper],
    *,
    species: str = "homo sapiens",
    build: Optional[str] = None,
    log: Log,
    verbose: bool = True,
) -> ChromosomeMapper:
    """Return ``mapper``, or a new one with the chromosome notation detected from ``sumstats``.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics; ``chrom`` is used to detect the notation.
mapper : ChromosomeMapper or None
    Mapper supplied by the caller (the L4 op passes the object's mapper).
species : str
    Species of a new mapper.
build : str, optional
    Genome build of a new mapper.
log : Log
    Logger.
verbose : bool
    Write progress to the log.
"""
    chrom = "CHR"
    if mapper is not None:
        return mapper
    mapper = ChromosomeMapper(species=species, build=build, log=log, verbose=verbose)
    if chrom in sumstats.columns and not sumstats.empty:
        try:
            mapper.detect_sumstats_format(sumstats[chrom])
        except (ValueError, TypeError, KeyError):
            pass
    return mapper


def resolve_reference(
    ref_path: Optional[Any],
    ref_name: Optional[str],
    *,
    log: Log,
    verbose: bool = True,
    required: bool = True,
) -> Optional[str]:
    """Return the reference file path from exactly one of ``ref_path`` or ``ref_name``.

Parameters
----------
ref_path : path-like, optional
    Reference file given as a path.
ref_name : str, optional
    Reference registry name, resolved with ``gwaslab.reference.download.get_path``.
log : Log
    Logger.
verbose : bool
    Write progress to the log.
required : bool
    Raise ``ValueError`` when neither is given; otherwise return ``None``.
"""
    if ref_path is not None and ref_name is not None:
        raise ValueError("Give either ref_path or ref_name, not both.")
    if ref_path is not None:
        return str(ref_path)
    if ref_name is not None:
        from gwaslab.reference.download import get_path

        return str(get_path(ref_name, log=log, verbose=verbose, raise_on_missing=True))
    if required:
        raise ValueError("A reference is required: give ref_path or ref_name.")
    return None

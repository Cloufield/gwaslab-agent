"""L2 harmonize: chromosome mapper and reference path resolution shared by harmonize functions."""

from __future__ import annotations

from typing import Any, Optional

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper


def resolve_mapper(
    sumstats: pd.DataFrame,
    mapper: Optional[ChromosomeMapper],
    *,
    species: str = "homo sapiens",
    build: Optional[str] = None,
    log: Log,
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
"""
    chrom = "CHR"
    if mapper is not None:
        return mapper
    mapper = ChromosomeMapper(species=species, build=build, log=log)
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
    required: bool = True,
) -> Optional[str]:
    """Return the reference file path from exactly one of ``ref_path`` or ``ref_name``.

Parameters
----------
ref_path : path-like, optional
    Reference file given as a path.
ref_name : str, optional
    Reference registry name, resolved with ``gwaslab_agent.reference.download.get_path``.
log : Log
    Logger.
required : bool
    Raise ``UsageError`` when neither is given; otherwise return ``None``.
"""
    if ref_path is not None and ref_name is not None:
        raise UsageError("Give either ref_path or ref_name, not both.")
    if ref_path is not None:
        return str(ref_path)
    if ref_name is not None:
        from gwaslab_agent.common.registry import record_input
        from gwaslab_agent.reference.download import get_path

        path = str(get_path(ref_name, log=log, raise_on_missing=True))
        record_input("ref_path", path)  # the step record shows which file the name resolved to
        return path
    if required:
        raise UsageError("A reference is required: give ref_path or ref_name.")
    return None

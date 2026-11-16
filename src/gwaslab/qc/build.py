"""L2 qc: write the genome build into STATUS and check a table's build against a target build."""
from typing import Optional
import pandas as pd
from gwaslab.schema.status import vchange_status
from gwaslab.common.log import Log
from gwaslab.schema.build import _process_build


def _apply_build_status(
    sumstats: pd.DataFrame,
    processed_build: str,
    status: str = "STATUS",
) -> None:
    """Write build digits 1-2 into STATUS column (in place) when build is known.
"""
    if status not in sumstats.columns:
        return
    if len(processed_build) == 2 and processed_build != "99":
        if processed_build[0].isdigit() and processed_build[1].isdigit():
            sumstats[status] = vchange_status(sumstats[status], 1, "139", int(processed_build[0]) * 3)
            sumstats[status] = vchange_status(sumstats[status], 2, "89", int(processed_build[1]) * 3)


def set_build(
    sumstats: pd.DataFrame,
    *,
    build: str,
    species: str = "homo sapiens",
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Write the genome build into STATUS digits 1-2.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics; unchanged when it has no STATUS column.
build : str
    Genome build ("19", "38", "hg19", "GRCh38", ...); normalised with the species.
species : str
    Species the build refers to.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with updated STATUS.
"""
    processed_build = _process_build(build, log=log, verbose=verbose, species=species)
    sumstats = sumstats.copy(deep=False)  # STATUS is written in place below
    _apply_build_status(sumstats, processed_build)
    return sumstats


def _check_build(
    target_build: str,
    *,
    build: str = "99",
    species: Optional[str] = None,
    log: Log,
    verbose: bool = True,
) -> bool:
    """Check if sumstats build matches target build.

Parameters
----------
target_build : str
    Target genome build identifier
build : str, default "99"
    Current sumstats build identifier
species : str, optional
    Species name. If None, defaults to "homo sapiens".
log : Log
    Logging object
verbose : bool, default True
    Whether to print log messages
Returns
-------
bool
    True if builds match

Raises
------
ValueError
    If builds are unknown or don't match
"""
    if species is None:
        species = "homo sapiens"

    target_build = _process_build(target_build, log=log, verbose=verbose, species=species)
    processed_build = _process_build(build, log=log, verbose=verbose, species=species)

    if processed_build == "99":
        raise ValueError("Sumstats build is unknown. Please run infer_build() or set_build()")

    if target_build == "99":
        raise ValueError("Target build is unknown.")

    if processed_build != target_build:
        raise ValueError(f"Please make sure sumstats build is {target_build} (current: {processed_build})")
    else:
        log.write(" -Sumstats build matches target build", verbose=verbose)

    return True

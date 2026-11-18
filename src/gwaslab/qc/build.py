"""L2 qc: write the genome build into STATUS and check a table's build against a target build."""
from typing import Optional
import pandas as pd
from gwaslab.schema.status import build_value, set_status_build, shadow_set
from gwaslab.common.log import Log
from gwaslab.schema.build import _process_build


def _apply_build_status(
    sumstats: pd.DataFrame,
    processed_build: str,
    status: str = "STATUS",
) -> None:
    """Write build digits 1-2 into STATUS column (in place) when build is known.

    Every row gets the build except rows marked unmapped by liftover (``97``), which keep it.
"""
    if status not in sumstats.columns:
        return
    if len(processed_build) == 2 and processed_build != "99" and processed_build.isdigit():
        not_unmapped = tuple(f"{b:02d}" for b in range(100) if b != 97)
        rows = (sumstats[status] // 10 ** 5 != 97).fillna(False)
        sumstats[status] = set_status_build(sumstats[status], processed_build, only=not_unmapped)
        shadow_set(sumstats, rows, build=build_value(processed_build))


def set_build(
    sumstats: pd.DataFrame,
    *,
    build: str,
    species: str = "homo sapiens",
    log: Log,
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

Returns
-------
pd.DataFrame
    A new table with updated STATUS.
"""
    processed_build = _process_build(build, log=log, species=species)
    sumstats = sumstats.copy(deep=False)  # STATUS is written in place below
    _apply_build_status(sumstats, processed_build)
    return sumstats


def _check_build(
    target_build: str,
    *,
    build: str = "99",
    species: Optional[str] = None,
    log: Log,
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

    target_build = _process_build(target_build, log=log, species=species)
    processed_build = _process_build(build, log=log, species=species)

    if processed_build == "99":
        raise ValueError("Sumstats build is unknown. Please run infer_build() or set_build()")

    if target_build == "99":
        raise ValueError("Target build is unknown.")

    if processed_build != target_build:
        raise ValueError(f"Please make sure sumstats build is {target_build} (current: {processed_build})")
    else:
        log.write(" -Sumstats build matches target build")

    return True

"""L2 qc: write the genome build into STATUS."""
import pandas as pd
from gwaslab_agent.schema.status import build_value, is_status, write_status
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.build import _process_build


def _apply_build_status(
    sumstats: pd.DataFrame,
    processed_build: str,
    status: str = "STATUS",
) -> None:
    """Write the STATUS ``build`` field (in place) when the build is known.

    Every row gets the build except rows marked unmapped by liftover, which keep it.
"""
    if status in sumstats.columns and build_value(processed_build):
        write_status(sumstats, ~is_status(sumstats[status], build="unmapped"), col=status,
                     build=build_value(processed_build))


def set_build(
    sumstats: pd.DataFrame,
    *,
    build: str,
    species: str = "homo sapiens",
    log: Log,
) -> pd.DataFrame:
    """Write the genome build into the STATUS ``build`` field.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics; unchanged when it has no STATUS column.
build : str
    Genome build ("19", "38", "hg19", "GRCh38", ...); normalised with the species. A name
    the species does not define raises ``UsageError`` ("99" or "unknown" sets it unknown).
species : str
    Species the build refers to.
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new table with updated STATUS.
"""
    _require_known_build(build, species)
    processed_build = _process_build(build, log=log, species=species)
    sumstats = sumstats.copy(deep=False)  # STATUS is written in place below
    _apply_build_status(sumstats, processed_build)
    return sumstats


def _require_known_build(build: str, species: str) -> None:
    """Raise for a build name the species defines no alias for (an explicit request must not
    silently become unknown); species without a build table are not checked."""
    from gwaslab_agent.common.errors import UsageError
    from gwaslab_agent.schema.build import BUILD_MAPPINGS

    mappings = BUILD_MAPPINGS.get(species.lower())
    name = str(build).lower()
    if mappings is None or name in ("99", "unknown", ""):
        return
    known = sorted({str(a) for aliases in mappings for a in aliases})
    if name not in {a.lower() for a in known}:
        raise UsageError(f"unknown genome build {build!r} for {species}; known: {', '.join(known)}")


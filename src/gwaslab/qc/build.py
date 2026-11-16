from typing import TYPE_CHECKING, Optional, Union, List, Tuple
import re
import gc
import pandas as pd
import numpy as np
from itertools import repeat
from multiprocessing import Pool
from functools import partial
from gwaslab.schema.status import vchange_status
from gwaslab.common.log import Log
from gwaslab.schema.build import _process_build, _build_to_assembly

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats


def _apply_build_status(
    sumstats: pd.DataFrame,
    processed_build: str,
    status: str = "STATUS",
) -> None:
    """Write build digits 1-2 into STATUS column when build is known.
"""
    if status not in sumstats.columns:
        return
    if len(processed_build) == 2 and processed_build != "99":
        if processed_build[0].isdigit() and processed_build[1].isdigit():
            sumstats[status] = vchange_status(sumstats[status], 1, "139", int(processed_build[0]) * 3)
            sumstats[status] = vchange_status(sumstats[status], 2, "89", int(processed_build[1]) * 3)


def _sync_build(
    sumstats_obj: "Sumstats",
    build: Union[str, int],
    *,
    update_status: bool = True,
    status: str = "STATUS",
    source: str = "manual",
    confidence: Optional[str] = None,
    log: Log = Log(),
    verbose: bool = False,
) -> str:
    """Single entry point to synchronize build across _build, meta, SSF genome_assembly, and STATUS.

Parameters
----------
sumstats_obj : Sumstats
    Target object whose build fields are updated in place.
build : str or int
    Raw or normalized build identifier.
update_status : bool, default True
    If True and STATUS column exists, update digits 1-2.
status : str, default "STATUS"
    Status column name.
source : str, default "manual"
    Provenance label stored in meta (e.g. manual, infer, load).
confidence : str or None
    Optional confidence level (high, low, unknown) for inferred builds.
    log, verbose
    Logging controls passed to _process_build.
Returns
-------
str
    Normalized two-digit build code ("99" when unknown).
"""
    if "gwaslab" not in sumstats_obj.meta:
        sumstats_obj.meta["gwaslab"] = {}
    species = sumstats_obj.meta.get("gwaslab", {}).get("species", "homo sapiens")
    processed_build = _process_build(build, log=log, verbose=verbose, species=species)

    if update_status and hasattr(sumstats_obj, "data") and sumstats_obj.data is not None:
        _apply_build_status(sumstats_obj.data, processed_build, status=status)

    sumstats_obj._build = processed_build
    sumstats_obj.meta["gwaslab"]["genome_build"] = processed_build
    sumstats_obj.meta["genome_assembly"] = _build_to_assembly(species, processed_build)
    sumstats_obj.meta["gwaslab"]["genome_build_source"] = source
    if confidence is not None:
        sumstats_obj.meta["gwaslab"]["genome_build_confidence"] = confidence
    elif processed_build == "99":
        sumstats_obj.meta["gwaslab"]["genome_build_confidence"] = "unknown"

    if hasattr(sumstats_obj, "mapper") and sumstats_obj.mapper is not None:
        sumstats_obj.mapper.build = processed_build
        sumstats_obj.mapper._build_nc_mappings()

    return processed_build

def _set_build(
    sumstats_or_dataframe: Union['Sumstats', pd.DataFrame],
    build: str = "99",
    status: str = "STATUS",
    verbose: bool = True,
    log: Log = Log(),
    species: Optional[str] = None
) -> Tuple[pd.DataFrame, str]:
    """Set genome build in sumstats status column.
    
Parameters
----------
sumstats_or_dataframe : pd.DataFrame or Sumstats object
    Sumstats data or object
build : str, default "99"
    Genome build identifier
status : str, default "STATUS"
    Status column name
verbose : bool, default True
    Whether to print log messages
log : Log, optional
    Logging object
species : str, optional
    Species name. If None, will try to extract from Sumstats object metadata.
Returns
-------
tuple
    (sumstats DataFrame, processed_build)
    When called via :meth:`Sumstats.set_build()`, updates the Sumstats object in place
    (modifies ``self.data`` and ``self.build``) and the method returns ``None``.
"""
    import pandas as pd
    
    # Handle both DataFrame and Sumstats object
    if isinstance(sumstats_or_dataframe, pd.DataFrame):
        sumstats = sumstats_or_dataframe
        # If species not provided and we have a DataFrame, default to "homo sapiens"
        if species is None:
            species = "homo sapiens"
    else:
        sumstats = sumstats_or_dataframe.data
        # Try to extract species from Sumstats object metadata
        if species is None:
            try:
                species = sumstats_or_dataframe.meta.get("gwaslab", {}).get("species", "homo sapiens")
            except (AttributeError, KeyError):
                species = "homo sapiens"
    
    processed_build = _process_build(build, log=log, verbose=verbose, species=species)
    _apply_build_status(sumstats, processed_build, status=status)

    if not isinstance(sumstats_or_dataframe, pd.DataFrame):
        _sync_build(
            sumstats_or_dataframe,
            processed_build,
            update_status=False,
            status=status,
            source="set_build",
            log=log,
            verbose=verbose,
        )

    return sumstats, processed_build

def _check_build(
    target_build: str,
    build: str = "99",
    status: str = "STATUS",
    verbose: bool = True,
    log: Log = Log(),
    species: Optional[str] = None
) -> bool:
    """Check if sumstats build matches target build.
    
Parameters
----------
target_build : str
    Target genome build identifier
build : str, default "99"
    Current sumstats build identifier
status : str, default "STATUS"
    Status column name (unused, kept for compatibility)
verbose : bool, default True
    Whether to print log messages
log : Log, optional
    Logging object
species : str, optional
    Species name. If None, defaults to "homo sapiens".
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

    

"""L2 ops: infer the genome build (hg19 or hg38) from the overlap of CHR:POS with HapMap3."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab.common.decorators import with_logging
from gwaslab.common.errors import InputError
from gwaslab.common.frames import to_pandas
from gwaslab.common.log import Log
from gwaslab.reference.hapmap3 import _get_hapmap_df_polars
from gwaslab.schema.status import vchange_status

_POS_FACTOR = 10_000_000_000
#: Fewer matching variants than this give a low-confidence inference.
MIN_CONFIDENT_MATCHES = 10_000


def _keys(chrom: pd.Series, pos: pd.Series) -> np.ndarray:
    from gwaslab.ops.filter import chrom_as_number, pos_as_number

    c = chrom_as_number(chrom)
    p = pos_as_number(pos)
    key = c * _POS_FACTOR + p
    return key.dropna().astype("int64").to_numpy()


def match_build_from_hapmap3(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> tuple[str, str, int, int]:
    """Count CHR:POS matches with the hg19 and hg38 HapMap3 panels.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    tuple
        ``(build, confidence, matches_hg19, matches_hg38)``; ``build`` is ``"19"``, ``"38"``
        or ``"Unknown"`` on a tie, ``confidence`` is ``"high"``, ``"low"`` or ``"unknown"``.
    """
    if "CHR" not in sumstats.columns or "POS" not in sumstats.columns:
        raise InputError("inferring the build needs CHR and POS", hint_op="qc.fix_chr")
    log.write(" -Loading HapMap3 variants data...", verbose=verbose)
    keys = _keys(sumstats["CHR"], sumstats["POS"])
    counts = {}
    for build in ("19", "38"):
        ref = to_pandas(_get_hapmap_df_polars(build))
        counts[build] = int(np.isin(keys, _keys(ref["CHR"], ref["POS"])).sum())
    n19, n38 = counts["19"], counts["38"]
    log.write(f" -Matching variants for hg19: num_hg19 = {n19}", verbose=verbose)
    log.write(f" -Matching variants for hg38: num_hg38 = {n38}", verbose=verbose)
    confidence = "high"
    if max(n19, n38) < MIN_CONFIDENT_MATCHES:
        log.warning("Please be cautious due to the limited number of variants.", verbose=verbose)
        confidence = "low"
    if n19 > n38:
        log.write(" -Since num_hg19 >> num_hg38, set the genome build to hg19 for the STATUS code....", verbose=verbose)
        return "19", confidence, n19, n38
    if n19 < n38:
        log.write(" -Since num_hg19 << num_hg38, set the genome build to hg38 for the STATUS code....", verbose=verbose)
        return "38", confidence, n19, n38
    log.write(" -Since num_hg19 = num_hg38, unable to infer genome build (tie). Build remains unknown.", verbose=verbose)
    return "Unknown", "unknown", n19, n38


@with_logging("infer genome build version using hapmap3 SNPs", "inferring genome build version using hapmap3 SNPs")
def infer_build(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> tuple[pd.DataFrame, str, str]:
    """Infer the genome build from HapMap3 overlap and write it into STATUS digits 1-2.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS (STATUS is updated when present).
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    tuple
        ``(sumstats, build, confidence)``: the table with STATUS updated, ``"19"``, ``"38"`` or
        ``"99"`` when unknown, and ``"high"``, ``"low"`` or ``"unknown"``.
    """
    build, confidence, _, _ = match_build_from_hapmap3(sumstats, log=log, verbose=verbose)
    if build == "Unknown":
        return sumstats, "99", "unknown"
    if "STATUS" in sumstats.columns:
        status = sumstats["STATUS"]
        if build == "19":
            status = vchange_status(status, 1, "9", "1")
        else:
            status = vchange_status(vchange_status(status, 1, "9", "3"), 2, "9", "8")
        sumstats = sumstats.assign(STATUS=status)
    return sumstats, build, confidence

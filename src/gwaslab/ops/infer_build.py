"""L2 ops: infer the genome build (hg19 or hg38) from the overlap of CHR:POS with HapMap3."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.frames import to_pandas
from gwaslab.common.log import Log
from gwaslab.reference.hapmap3 import _get_hapmap_df_polars
from gwaslab.schema.status import build_value, set_status_build, shadow_set

_POS_FACTOR = 10_000_000_000
#: Fewer matching variants than this give a low-confidence inference.
MIN_CONFIDENT_MATCHES = 10_000


def _keys(chrom: pd.Series, pos: pd.Series) -> np.ndarray:
    from gwaslab.ops.filter import chrom_as_number, pos_as_number

    c = chrom_as_number(chrom)
    p = pos_as_number(pos)
    key = c * _POS_FACTOR + p
    return key.dropna().astype("int64").to_numpy()


def match_build_from_hapmap3(sumstats: pd.DataFrame, *, log: Log) -> tuple[str, str, int, int]:
    """Count CHR:POS matches with the hg19 and hg38 HapMap3 panels.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS.
    log : Log
        Log to write to.

    Returns
    -------
    tuple
        ``(build, confidence, matches_hg19, matches_hg38)``; ``build`` is ``"19"``, ``"38"``
        or ``"Unknown"`` on a tie, ``confidence`` is ``"high"``, ``"low"`` or ``"unknown"``.
    """
    if "CHR" not in sumstats.columns or "POS" not in sumstats.columns:
        raise InputError("inferring the build needs CHR and POS", hint_op="qc.fix_chr")
    log.write(" -Loading HapMap3 variants data...")
    keys = _keys(sumstats["CHR"], sumstats["POS"])
    counts = {}
    for build in ("19", "38"):
        ref = to_pandas(_get_hapmap_df_polars(build))
        counts[build] = int(np.isin(keys, _keys(ref["CHR"], ref["POS"])).sum())
    n19, n38 = counts["19"], counts["38"]
    log.write(f" -Matching variants for hg19: num_hg19 = {n19}")
    log.write(f" -Matching variants for hg38: num_hg38 = {n38}")
    confidence = "high"
    if max(n19, n38) < MIN_CONFIDENT_MATCHES:
        log.warning("Please be cautious due to the limited number of variants.")
        confidence = "low"
    if n19 > n38:
        log.write(" -More variants match hg19 than hg38: genome build set to hg19.")
        return "19", confidence, n19, n38
    if n19 < n38:
        log.write(" -More variants match hg38 than hg19: genome build set to hg38.")
        return "38", confidence, n19, n38
    log.write(" -Since num_hg19 = num_hg38, unable to infer genome build (tie). Build remains unknown.")
    return "Unknown", "unknown", n19, n38


def infer_build(sumstats: pd.DataFrame, *, log: Log) -> tuple[pd.DataFrame, str, str]:
    """Infer the genome build from HapMap3 overlap and write it into STATUS digits 1-2.

    Only rows whose STATUS build is unknown (``98``) or unchecked (``99``) are changed; rows
    with a known build or marked unmapped by liftover (``97``) keep theirs.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS (STATUS is updated when present).
    log : Log
        Log to write to.

    Returns
    -------
    tuple
        ``(sumstats, build, confidence)``: the table with STATUS updated, ``"19"``, ``"38"`` or
        ``"99"`` when unknown, and ``"high"``, ``"low"`` or ``"unknown"``.
    """
    build, confidence, _, _ = match_build_from_hapmap3(sumstats, log=log)
    if build == "Unknown":
        return sumstats, "99", "unknown"
    if "STATUS" in sumstats.columns:
        # only rows whose build is unknown (98) or unchecked (99); unmapped (97) and known builds stay
        rows = (sumstats["STATUS"] // 10 ** 5).isin([98, 99]).fillna(False)
        status = set_status_build(sumstats["STATUS"], build, only=("98", "99"))
        sumstats = sumstats.assign(STATUS=status.astype("Int64"))
        shadow_set(sumstats, rows, build=build_value(build))
    return sumstats, build, confidence

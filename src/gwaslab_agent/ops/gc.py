"""L2 ops: genomic inflation factor (lambda GC) from P, MLOG10P, Z or CHISQ."""

from __future__ import annotations

from typing import Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log

_AUTO_ORDER = ("P", "Z", "CHISQ", "MLOG10P")


def get_gc(
    sumstats: pd.DataFrame,
    *,
    mode: Optional[Literal["P", "MLOG10P", "Z", "CHISQ"]] = None,
    level: float = 0.5,
    include_xymt: bool = True,
    species: Optional[str] = None,
    log: Log,
) -> float:
    """Calculate the genomic inflation factor lambda GC (Devlin & Roeder 1999).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and the statistic column.
    mode : {"P", "MLOG10P", "Z", "CHISQ"}, optional
        Statistic to use; by default the first present of P, Z, CHISQ, MLOG10P.
    level : float
        Quantile of the observed and the null chi-square distribution (0.5 is the median);
        strictly between 0 and 1.
    include_xymt : bool
        Include the sex chromosomes and MT.
    species : str, optional
        Species whose sex-chromosome and MT numbers are left out; human by default.
    log : Log
        Log to write to.

    Returns
    -------
    float
        Lambda GC; NaN when no statistic or variant is available.

    Raises
    ------
    UsageError
        ``mode`` is not one of P, MLOG10P, Z, CHISQ, or ``level`` is not in (0, 1).
    InputError
        The ``mode`` column, or CHR with ``include_xymt=False``, is missing.
    """
    if not 0 < level < 1:
        raise UsageError(f"level must be strictly between 0 and 1, got {level}")
    if mode is None:
        mode = next((m for m in _AUTO_ORDER if m in sumstats.columns), None)
        if mode is None:
            log.write("  -No available columns (P, Z, CHISQ, or MLOG10P) for calculation.")
            return np.nan
    mode = str(mode).upper()
    if mode not in _AUTO_ORDER:
        raise UsageError(f"mode must be one of {', '.join(_AUTO_ORDER)}, got {mode}")
    if mode not in sumstats.columns:
        raise InputError(f"lambda GC in {mode} mode needs the {mode} column")
    values = sumstats[mode]
    if not include_xymt:
        if "CHR" not in sumstats.columns:
            raise InputError("include_xymt=False needs the CHR column", hint_op="qc.basic_check")
        from gwaslab_agent.ops.filter import chrom_as_number
        from gwaslab_agent.schema.chromosomes import non_autosome_numbers

        log.write(" -Excluding the sex chromosomes and MT from lambda GC calculation.")
        on_sex = chrom_as_number(sumstats["CHR"], species).isin(non_autosome_numbers(species))
        values = values.loc[~on_sex.fillna(False).to_numpy(dtype=bool)]
    data = values.to_numpy()
    if len(data) == 0:
        log.write("  -No available variants to use for calculation.")
        return np.nan

    from gwaslab_agent.algorithm.core.genomic_control import (
        lambda_gc_from_chisq,
        lambda_gc_from_mlog10p,
        lambda_gc_from_p,
        lambda_gc_from_z,
    )

    compute = {
        "P": lambda_gc_from_p,
        "MLOG10P": lambda_gc_from_mlog10p,
        "Z": lambda_gc_from_z,
        "CHISQ": lambda_gc_from_chisq,
    }[mode]
    lambdagc = compute(data, quantile=level)
    log.write(f" -Lambda GC ({mode} mode) at quantile {level} is {lambdagc:.5f}")
    return lambdagc

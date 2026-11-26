"""L2 ops: effective sample size (N_EFF) of case-control studies."""

from __future__ import annotations

import math
from typing import Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log


def get_ess(
    sumstats: pd.DataFrame,
    *,
    value: Optional[float] = None,
    log: Log,
) -> pd.DataFrame:
    """Add N_EFF = 4 * N_CASE * N_CONTROL / (N_CASE + N_CONTROL) (METAL; Willer et al. 2010).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with N_CASE and N_CONTROL.
    value : float, optional
        Use this constant N_EFF (finite, > 0) instead of the METAL formula.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The input with N_EFF added. A row with zero cases or controls gets N_EFF 0; a row
        with a missing count gets NaN.

    Raises
    ------
    UsageError
        ``value`` is not a finite number greater than 0.
    InputError
        N_CASE or N_CONTROL is missing and no ``value`` is given.
    """
    if value is not None:
        if isinstance(value, bool) or not isinstance(value, (int, float, np.number)) or not (
            math.isfinite(value) and value > 0
        ):
            raise UsageError(f"value must be a finite number greater than 0, got {value!r}")
        return sumstats.assign(N_EFF=value)
    missing = [c for c in ("N_CASE", "N_CONTROL") if c not in sumstats.columns]
    if missing:
        raise InputError(f"get_ess needs {', '.join(missing)}")
    from gwaslab_agent.algorithm.core.ess import metal_effective_sample_size

    log.write(" - Method: metal")
    log.write(" - Reference: Willer, C. J., Li, Y., & Abecasis, G. R. (2010)")
    log.write(" - Equation:  N_EFF = 4 * N_CASE * N_CONTROL / (N_CASE + N_CONTROL)")
    with np.errstate(divide="ignore"):  # a zero count gives 1/0 = inf and N_EFF = 0
        n_eff = metal_effective_sample_size(
            sumstats["N_CASE"].to_numpy(dtype=float, na_value=np.nan),
            sumstats["N_CONTROL"].to_numpy(dtype=float, na_value=np.nan),
        )
    return sumstats.assign(N_EFF=n_eff)

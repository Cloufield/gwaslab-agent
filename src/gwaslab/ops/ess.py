"""L2 ops: effective sample size (N_EFF) of case-control studies."""

from __future__ import annotations

from typing import Optional

import pandas as pd

from gwaslab.common.decorators import with_logging
from gwaslab.common.errors import InputError
from gwaslab.common.log import Log


@with_logging("estimate effective sample size (N_EFF)", "estimating effective sample size (N_EFF)")
def get_ess(
    sumstats: pd.DataFrame,
    *,
    value: Optional[float] = None,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Add N_EFF = 4 * N_CASE * N_CONTROL / (N_CASE + N_CONTROL) (METAL; Willer et al. 2010).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with N_CASE and N_CONTROL.
    value : float, optional
        Use this constant N_EFF instead of the METAL formula.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    pd.DataFrame
        The input with N_EFF added.
    """
    if value is not None:
        return sumstats.assign(N_EFF=value)
    missing = [c for c in ("N_CASE", "N_CONTROL") if c not in sumstats.columns]
    if missing:
        raise InputError(f"get_ess needs {', '.join(missing)}")
    from gwaslab.algorithm.core.ess import metal_effective_sample_size

    log.write(" - Method: metal", verbose=verbose)
    log.write(" - Reference: Willer, C. J., Li, Y., & Abecasis, G. R. (2010)", verbose=verbose)
    log.write(" - Equation:  N_EFF = 4 * N_CASE * N_CONTROL / (N_CASE + N_CONTROL)", verbose=verbose)
    return sumstats.assign(N_EFF=metal_effective_sample_size(
        sumstats["N_CASE"].to_numpy(), sumstats["N_CONTROL"].to_numpy()
    ))

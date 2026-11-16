"""L2 ops: approximate Bayes factor (ABF) fine-mapping of one locus, assuming one causal variant."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab.algorithm.finemapping.abf import log_abf_from_summary, pip_from_log_abf
from gwaslab.common.decorators import with_logging
from gwaslab.common.errors import InputError
from gwaslab.common.log import Log


def make_credible_set(locus: pd.DataFrame, *, coverage: float = 0.95, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Return the smallest set of variants whose PIPs sum above ``coverage``.

    Parameters
    ----------
    locus : pd.DataFrame
        Variants with PIP.
    coverage : float
        Credible-set coverage.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    pd.DataFrame
        Credible-set variants by decreasing PIP.
    """
    ranked = locus.sort_values(by="PIP", ascending=False)
    n = int(np.searchsorted(ranked["PIP"].cumsum().to_numpy(), coverage, side="right")) + 1
    cs = ranked.iloc[:min(n, len(ranked))]
    log.write(f"Finished constructing a {coverage * 100}% credible set with {len(cs)} variant(s)", verbose=verbose)
    return cs


@with_logging("run ABF fine-mapping", "running ABF fine-mapping")
def run_abf_finemapping(
    locus: pd.DataFrame,
    *,
    w: float = 0.2,
    coverage: float = 0.95,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Compute log ABF and PIP for the variants of one locus (Wakefield 2009).

    Parameters
    ----------
    locus : pd.DataFrame
        Variants of one locus with BETA and SE (select them with ``filter_region`` or
        ``filter_flanking`` first).
    w : float
        Prior standard deviation W of the effect size.
    coverage : float
        Coverage of the credible set marked in CREDIBLE_SET.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    pd.DataFrame
        The locus with log_ABF, PIP, log_PIP and CREDIBLE_SET (True for variants of the
        ``coverage`` credible set).
    """
    missing = [c for c in ("BETA", "SE") if c not in locus.columns]
    if missing:
        raise InputError(f"ABF fine-mapping needs {', '.join(missing)}")
    log.write(f" -Calculating approximate Bayesian factor for {len(locus)} variants", verbose=verbose)
    log.write(f" -Prior standard deviation W of the effect size: {w}", verbose=verbose)
    log_abf = log_abf_from_summary(locus["BETA"].to_numpy(), locus["SE"].to_numpy(), w=w)
    pip = pip_from_log_abf(log_abf)
    out = locus.assign(log_ABF=log_abf, PIP=pip, log_PIP=np.log(np.clip(pip, np.finfo(float).tiny, None)))
    cs = make_credible_set(out, coverage=coverage, log=log, verbose=verbose)
    return out.assign(CREDIBLE_SET=out.index.isin(cs.index))

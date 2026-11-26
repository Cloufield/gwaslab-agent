"""L2 ops: approximate Bayes factor (ABF) fine-mapping of one locus, assuming one causal variant."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.finemapping.abf import (
    log_abf_from_summary,
    pip_from_log_abf,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log


def make_credible_set(locus: pd.DataFrame, *, coverage: float = 0.95, log: Log) -> pd.DataFrame:
    """Return the smallest set of variants whose PIPs sum above ``coverage``.

    Parameters
    ----------
    locus : pd.DataFrame
        Variants with PIP; variants with a missing PIP are never in the set.
    coverage : float
        Credible-set coverage, in (0, 1].
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Credible-set variants by decreasing PIP: the top variants up to and including the
        first whose cumulative PIP exceeds ``coverage`` (all variants if none does).
    """
    if not 0 < coverage <= 1:
        raise UsageError(f"coverage must be in (0, 1], got {coverage}")
    ranked = locus.loc[locus["PIP"].notna()].sort_values(by="PIP", ascending=False)
    n = int(np.searchsorted(ranked["PIP"].cumsum().to_numpy(), coverage, side="right")) + 1
    cs = ranked.iloc[:min(n, len(ranked))]
    log.write(f" -Constructed a {coverage * 100}% credible set with {len(cs)} variant(s)")
    return cs


def run_abf_finemapping(
    locus: pd.DataFrame,
    *,
    w: float = 0.2,
    coverage: float = 0.95,
    log: Log,
) -> pd.DataFrame:
    """Compute log ABF and PIP for the variants of one locus (Wakefield 2009).

    Parameters
    ----------
    locus : pd.DataFrame
        Variants of one locus with BETA and SE (select them with ``filter_region`` or
        ``filter_flanking`` first).
    w : float
        Prior standard deviation W of the effect size; finite and > 0.
    coverage : float
        Coverage of the credible set marked in CREDIBLE_SET, in (0, 1].
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The locus with log_ABF, PIP, log_PIP and CREDIBLE_SET (True for variants of the
        ``coverage`` credible set). Variants with a missing or non-finite BETA, or an SE
        that is missing, non-finite or <= 0, are left out with a warning: their log_ABF,
        PIP and log_PIP are NaN and CREDIBLE_SET is False; the PIPs of the other variants
        sum to 1.

    Raises
    ------
    InputError
        BETA or SE is missing, or the locus has no variant with a valid BETA and SE.
    UsageError
        ``w`` is not finite and > 0, or ``coverage`` is not in (0, 1].
    """
    missing = [c for c in ("BETA", "SE") if c not in locus.columns]
    if missing:
        raise InputError(f"ABF fine-mapping needs {', '.join(missing)}")
    if isinstance(w, bool) or not isinstance(w, (int, float, np.number)) or not (math.isfinite(w) and w > 0):
        raise UsageError(f"w must be a finite number greater than 0, got {w!r}")
    beta = pd.to_numeric(locus["BETA"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    se = pd.to_numeric(locus["SE"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    valid = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    if len(locus) == 0:
        raise InputError("ABF fine-mapping needs at least one variant in the locus")
    if not valid.any():
        raise InputError(f"ABF fine-mapping found no variant with a finite BETA and SE > 0 among {len(locus)}")
    if not valid.all():
        log.warning(f" -Excluded {int((~valid).sum())} variant(s) with missing or non-finite BETA or SE <= 0 / "
                    "non-finite: their PIP is NaN")
    log.write(f" -Calculating approximate Bayesian factor for {int(valid.sum())} variants")
    log.write(f" -Prior standard deviation W of the effect size: {w}")
    log_abf = np.full(len(locus), np.nan)
    pip = np.full(len(locus), np.nan)
    log_pip = np.full(len(locus), np.nan)
    log_abf[valid] = log_abf_from_summary(beta[valid], se[valid], w=w)
    pip[valid] = pip_from_log_abf(log_abf[valid])
    log_pip[valid] = np.log(np.clip(pip[valid], np.finfo(float).tiny, None))
    out = locus.assign(log_ABF=log_abf, PIP=pip, log_PIP=log_pip)
    cs = make_credible_set(out, coverage=coverage, log=log)
    return out.assign(CREDIBLE_SET=out.index.isin(cs.index))

"""L2 ops: per-variant variance explained (SNPR2) and F statistics (scale conversions: ``algorithm/core/h2``)."""

from __future__ import annotations

from typing import Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.core.h2 import (
    per_snp_r2_from_se,
    per_snp_r2_quantitative,
    population_allele_frequency,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log

__all__ = ["get_per_snp_r2"]


def get_per_snp_r2(
    sumstats: pd.DataFrame,
    *,
    mode: Literal["q", "b"] = "q",
    var_y: float = 1.0,
    estimate_var_y: bool = False,
    n_case: Optional[int] = None,
    n_control: Optional[int] = None,
    prevalence: Optional[float] = None,
    k: Optional[int] = 1,
    adjusted: bool = False,
    log: Log,
) -> pd.DataFrame:
    r"""Add per-variant variance explained (SNPR2) and the F statistic (F).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with BETA and EAF (and N for F; SE for ``estimate_var_y``).
    mode : {"q", "b"}
        ``q``: quantitative trait, SNPR2 = 2·BETA²·EAF(1-EAF)/Var(Y) (Shim et al. 2015);
        ``b``: binary trait, liability-scale R² as TwoSampleMR ``get_r_from_lor``.
    var_y : float
        Phenotype variance Var(Y) for ``q``.
    estimate_var_y : bool
        Estimate Var(Y) from SE, N and EAF (Shim et al. 2015, S1 eq. 4) instead of ``var_y``.
    n_case : int, optional
        Cases for ``b`` when there is no N_CASE column.
    n_control : int, optional
        Controls for ``b`` when there is no N_CONTROL column.
    prevalence : float, optional
        Population prevalence for ``b``.
    k : int, optional
        Number of instruments in F = (N-k-1)/k · R²/(1-R²); ``None`` uses the number of variants.
    adjusted : bool
        Also add the adjusted R² (ADJUSTED_SNPR2) and use it for F.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The input with SNPR2 and, when N is present, F (and ADJUSTED_SNPR2).

    Raises
    ------
    InputError
        BETA or EAF is missing; SE or N is missing with ``estimate_var_y``; N is missing
        with ``adjusted``.
    UsageError
        Unknown ``mode``, or ``mode="b"`` without complete case/control counts and prevalence.

    Notes
    -----
    $$
    \begin{aligned}
    R^2_{\mathrm{adj}} &= 1-\frac{(1-R^2)(N-1)}{N-k-1} \\
    F &= \frac{(N-k-1)R^2}{k(1-R^2)}
    \end{aligned}
    $$

    Here $N$ is the sample size and $k$ the number of predictors.
    The regression F uses unadjusted $R^2$ and has degrees of
    freedom $k,N-k-1$. F is NA, with a warning, where $R^2 \ge 1$: a bad BETA or EAF, or a `var_y`
    off the trait's scale (`var_y=1` assumes a standardised trait). When `adjusted=True`, GWASLab substitutes
    $R^2_{\mathrm{adj}}$ into the same expression. That output differs from
    the ordinary regression F. Both formulas require $N>k+1$, and the F
    denominator vanishes at $R^2=1$.

    References
    ----------
    [R stats documentation for linear-model R² and F](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/summary.lm.html).
    """
    if k is None:
        k = len(sumstats)
    missing = [c for c in ("BETA", "EAF") if c not in sumstats.columns]
    if missing:
        raise InputError(f"get_per_snp_r2 needs {', '.join(missing)}", hint_op="qc.fill_data")
    needs = [c for c in (["SE", "N"] if mode == "q" and estimate_var_y else []) + (["N"] if adjusted else [])
             if c not in sumstats.columns]
    if needs:
        raise InputError(f"get_per_snp_r2 with estimate_var_y/adjusted needs {', '.join(dict.fromkeys(needs))}")
    beta = sumstats["BETA"].to_numpy(dtype=float)
    eaf = sumstats["EAF"].to_numpy(dtype=float)
    if mode == "q":
        if estimate_var_y:
            log.write(" -Var(y) is estimated from VAR(BETA * X), N, MAF, SE...")
            snpr2 = per_snp_r2_from_se(beta, sumstats["SE"].to_numpy(dtype=float),
                                       sumstats["N"].to_numpy(dtype=float), eaf)
        else:
            log.write(f" -Calculating per-SNP rsq by 2 * (BETA**2) * AF * (1-AF) / Var(y), Var(y) = {var_y}")
            snpr2 = per_snp_r2_quantitative(beta, eaf, float(var_y))
    elif mode == "b":
        cases = sumstats["N_CASE"] if "N_CASE" in sumstats.columns else pd.Series(n_case, index=sumstats.index)
        controls = (sumstats["N_CONTROL"] if "N_CONTROL" in sumstats.columns
                    else pd.Series(n_control, index=sumstats.index))
        if cases.isna().any() or controls.isna().any() or prevalence is None:
            raise UsageError("mode='b' needs N_CASE/N_CONTROL (columns or n_case/n_control) and prevalence")
        prop = (cases / (cases + controls)).to_numpy(dtype=float)
        # Liability-scale R² as TwoSampleMR get_r_from_lor (Lee et al. 2012); V_E = pi^2 / 3.
        pop_af = np.array([
            population_allele_frequency(af=a, prop=p, odds_ratio=np.exp(b), prevalence=prevalence)
            for a, p, b in zip(eaf, prop, beta)
        ], dtype=float)
        vg = beta ** 2 * pop_af * (1 - pop_af)
        snpr2 = vg / (vg + np.pi ** 2 / 3)
    else:
        raise UsageError(f"mode must be 'q' or 'b', got {mode!r}")
    out = sumstats.assign(SNPR2=snpr2)
    beyond = int((out["SNPR2"] >= 1).sum())
    if beyond:
        log.warning(f"{beyond} variants have SNPR2 >= 1 (check BETA, EAF and var_y); F is NA there.")
    r2_col = "SNPR2"
    if adjusted:
        out = out.assign(ADJUSTED_SNPR2=1 - (1 - out["SNPR2"]) * (out["N"] - 1) / (out["N"] - 1 - k))
        r2_col = "ADJUSTED_SNPR2"
    if "N" in out.columns:
        log.write(f" -Calculating F-statistic: F = [(N-k-1)/k] * (r2/1-r2)... where k = {k}")
        out = out.assign(F=(out[r2_col] * (out["N"] - 1 - k) / ((1 - out[r2_col]) * k)).where(out[r2_col] < 1))
    return out

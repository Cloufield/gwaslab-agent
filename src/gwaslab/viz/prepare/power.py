"""Power curves: effect size at a target power across MAF, and power across one variable.

pandas/numpy only (statistics from :mod:`gwaslab.algorithm.core.power`). Used by
``plot_power``, ``plot_power_x`` and ``plot_trumpet``.

Every quantity may be a list; at most one list may hold more than one value — it is the
variable that changes between curves (``swept``).
"""

from __future__ import annotations

from typing import Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab.common.errors import UsageError

#: Display names of the quantities (legend titles, axis labels).
LABELS = {
    "power": "Power", "n": "N", "n_case": "Number of cases", "n_control": "Number of controls",
    "prevalence": "Prevalence", "sig_level": "Significance level", "maf": "MAF", "beta": "Effect size",
}


def swept(values: Mapping[str, Sequence[float]]) -> Tuple[Optional[str], Dict[str, float]]:
    """Split ``{name: [values]}`` into the swept name (or None) and the fixed scalars.

    Raises
    ------
    UsageError
        More than one quantity has several values, or a list is empty.
    """
    multi = [k for k, v in values.items() if len(v) > 1]
    empty = [k for k, v in values.items() if len(v) == 0]
    if empty:
        raise UsageError(f"{', '.join(empty)} must hold at least one value")
    if len(multi) > 1:
        raise UsageError(f"only one quantity may hold several values (one curve each); got {', '.join(multi)}")
    fixed = {k: float(v[0]) for k, v in values.items() if k not in multi}
    return (multi[0] if multi else None), fixed


def power_contour(*, binary: bool, power: float, sig_level: float, maf_range: Tuple[float, float],
                  beta_range: Tuple[float, float], n: float = 0, n_case: float = 0, n_control: float = 0,
                  prevalence: float = 0.1, n_grid: int = 500) -> pd.DataFrame:
    """Effect size reaching ``power`` at each MAF (the trumpet curve).

    The power grid is log-spaced in MAF and effect (even on the plots' log axes); at each
    MAF the effect is interpolated where power crosses ``power`` (power grows with the
    effect), so the curve has no grid steps.

    Returns
    -------
    DataFrame
        ``MAF``, ``BETA`` (positive branch), sorted by MAF; empty when ``power`` <= 0.
    """
    from gwaslab.algorithm.core.power import power_grid_binary, power_grid_quantitative

    if power <= 0:
        return pd.DataFrame(columns=["MAF", "BETA"])
    if binary:
        grid, eafs, betas = power_grid_binary(eaf_range=maf_range, beta_range=beta_range, ncase=n_case,
                                              ncontrol=n_control, prevalence=prevalence, sig_level=sig_level,
                                              n_matrix=n_grid, use_or_to_rr=False, scale="log")
    else:
        grid, eafs, betas = power_grid_quantitative(eaf_range=maf_range, beta_range=beta_range, n=n,
                                                    sig_level=sig_level, phenotypic_variance=1,
                                                    n_matrix=n_grid, scale="log")
    log_beta = np.log(betas)
    rows = []
    for maf, row in zip(eafs, grid):
        row = np.maximum.accumulate(np.nan_to_num(row, nan=0.0))
        if row[-1] < power or row[0] >= power:
            continue
        k = int(np.searchsorted(row, power))  # first grid effect with power >= target
        p0, p1 = row[k - 1], row[k]
        f = (power - p0) / (p1 - p0) if p1 > p0 else 0.0
        rows.append((float(maf), float(np.exp(log_beta[k - 1] + f * (log_beta[k] - log_beta[k - 1])))))
    df = pd.DataFrame(rows, columns=["MAF", "BETA"], dtype=float)
    return df.sort_values("MAF", ignore_index=True)


def power_curves(*, binary: bool, values: Mapping[str, Sequence[float]],
                 maf_range: Tuple[float, float] = (1e-3, 0.5), beta_range: Tuple[float, float] = (1e-4, 3.0),
                 n_grid: int = 500) -> pd.DataFrame:
    """Trumpet curves for every value of the swept quantity.

    Parameters
    ----------
    binary : bool
        Case-control trait (``n_case``, ``n_control``, ``prevalence``) instead of
        quantitative (``n``).
    values : mapping
        ``power``, ``sig_level`` and ``n`` or ``n_case``/``n_control``/``prevalence``,
        each a list (one of them may hold several values).
    maf_range, beta_range : (float, float)
        Grid limits.
    n_grid : int
        Grid resolution per axis.

    Returns
    -------
    DataFrame
        ``CURVE`` (value of the swept quantity, or the power when nothing is swept),
        ``MAF``, ``BETA``. ``attrs["swept"]`` names the swept quantity.
    """
    name, fixed = swept(values)
    sweep = list(values[name]) if name else [fixed["power"]]
    out = []
    for v in sweep:
        p = dict(fixed)
        p[name or "power"] = float(v)
        c = power_contour(binary=binary, power=p["power"], sig_level=p["sig_level"], maf_range=maf_range,
                          beta_range=beta_range, n=p.get("n", 0), n_case=p.get("n_case", 0),
                          n_control=p.get("n_control", 0), prevalence=p.get("prevalence", 0.1), n_grid=n_grid)
        out.append(c.assign(CURVE=v))
    res = pd.concat(out, ignore_index=True)[["CURVE", "MAF", "BETA"]] if out else pd.DataFrame(
        columns=["CURVE", "MAF", "BETA"])
    res.attrs["swept"] = name or "power"
    return res


#: x-axis variables of ``power_x_curves`` and their default ranges.
X_RANGES = {"n": (1.0, 50000.0), "n_case": (1.0, 50000.0), "n_control": (1.0, 50000.0),
            "maf": (1e-4, 0.5), "beta": (1e-4, 3.0), "prevalence": (0.01, 0.99)}


def power_x_curves(*, binary: bool, x: str, values: Mapping[str, Sequence[float]],
                   x_range: Optional[Tuple[float, float]] = None, n_points: int = 500) -> pd.DataFrame:
    """Power as a function of one variable, one curve per value of the swept quantity.

    Parameters
    ----------
    binary : bool
        Case-control trait.
    x : str
        ``n``, ``maf`` or ``beta`` (quantitative); ``n_case``, ``n_control``, ``maf``,
        ``beta`` or ``prevalence`` (binary).
    values : mapping
        The other quantities (lists; one may hold several values). ``x`` itself is ignored.
    x_range : (float, float), optional
        Range of ``x``; :data:`X_RANGES` by default.
    n_points : int
        Points per curve.

    Returns
    -------
    DataFrame
        ``CURVE``, ``X``, ``POWER``; ``attrs["swept"]`` names the swept quantity.
    """
    from gwaslab.algorithm.core.power import power_binary, power_quantitative, resolve_genotype_rr

    allowed = ("n_case", "n_control", "maf", "beta", "prevalence") if binary else ("n", "maf", "beta")
    if x not in allowed:
        raise UsageError(f"x must be one of {', '.join(allowed)} for a "
                         f"{'binary' if binary else 'quantitative'} trait; got {x!r}")
    lo, hi = x_range if x_range is not None else X_RANGES[x]
    xs = np.linspace(lo, hi, n_points)
    name, fixed = swept({k: v for k, v in values.items() if k != x})
    sweep = list(values[name]) if name else [None]
    out = []
    for v in sweep:
        p = dict(fixed)
        if name:
            p[name] = float(v)
        pw = []
        for xv in xs:
            q = dict(p)
            q[x] = float(xv)
            if binary:
                rr = resolve_genotype_rr(genotype_rr=None, genotype_or=None, beta=q["beta"],
                                         prevalence=q["prevalence"], use_or_to_rr=False)
                pw.append(power_binary(genotype_rr=rr, daf=q["maf"], ncase=q["n_case"], ncontrol=q["n_control"],
                                       prevalence=q["prevalence"], sig_level=q["sig_level"]))
            else:
                pw.append(power_quantitative(beta=q["beta"], eaf=q["maf"], n=q["n"], sig_level=q["sig_level"],
                                             phenotypic_variance=1))
        out.append(pd.DataFrame({"CURVE": v if name else np.nan, "X": xs, "POWER": np.asarray(pw, dtype=float)}))
    res = pd.concat(out, ignore_index=True)
    res.attrs["swept"] = name
    return res

"""Power curves: effect size at a target power across MAF, and power across one variable.

pandas/numpy only (statistics from :mod:`gwaslab_agent.algorithm.core.power`). Used by
``plot_power``, ``plot_power_x`` and ``plot_trumpet``.

Every quantity may be a list; at most one list may hold more than one value — it is the
variable that changes between curves (``swept``).
"""

from __future__ import annotations

from typing import Dict, Mapping, Optional, Sequence, Tuple
from gwaslab_agent.ops.power import power_input_errors

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import UsageError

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


def _contour_grids(*, binary, sig_level, maf_range, beta_range, n=0, n_case=0,
                   n_control=0, prevalence=0.1, n_grid=500):
    from gwaslab_agent.algorithm.core.power import power_grid_binary, power_grid_quantitative

    args = dict(eaf_range=maf_range, sig_level=sig_level, n_matrix=n_grid, scale="log")
    if not binary:
        return [(1, power_grid_quantitative(beta_range=beta_range, n=n, **args))]

    return [
        (sign, power_grid_binary(beta_range=bounds, ncase=n_case, ncontrol=n_control,
                                 prevalence=prevalence, **args))
        for sign, bounds in ((1, beta_range), (-1, (-beta_range[1], -beta_range[0])))
    ]


def _contour_frame(grids, target):
    from gwaslab_agent.algorithm.core.power import power_contour_effects

    rows = []
    for sign, (grid, eafs, betas) in grids:
        effects = power_contour_effects(grid, betas, target, interpolate=True)
        # Keep unreachable frequencies as NaN so Matplotlib breaks the curve.
        rows.append(pd.DataFrame({"MAF": eafs[::-1], "BETA": effects[::-1], "SIGN": sign}))
    return pd.concat(rows, ignore_index=True)


@power_input_errors()
def power_contour(*, binary: bool, power: float, sig_level: float, maf_range: Tuple[float, float],
                  beta_range: Tuple[float, float], n: float = 0, n_case: float = 0, n_control: float = 0,
                  prevalence: float = 0.1, n_grid: int = 500) -> pd.DataFrame:
    """Return interpolated effect thresholds, with separate binary effect branches."""
    grids = _contour_grids(binary=binary, sig_level=sig_level, maf_range=maf_range, beta_range=beta_range,
                           n=n, n_case=n_case, n_control=n_control, prevalence=prevalence, n_grid=n_grid)
    return _contour_frame(grids, power)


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
        Columns ``CURVE``, ``MAF``, ``BETA`` and ``SIGN``.
        ``attrs["swept"]`` names the swept quantity.
    """
    name, fixed = swept(values)
    sweep = list(values[name]) if name else [fixed["power"]]
    args = dict(binary=binary, maf_range=maf_range, beta_range=beta_range, n_grid=n_grid)
    out = []
    if name == "power":
        grids = _contour_grids(**args, **fixed)
        out = [_contour_frame(grids, float(target)).assign(CURVE=target) for target in sweep]
    else:
        for v in sweep:
            p = dict(fixed)
            p[name or "power"] = float(v)
            out.append(power_contour(**args, **p).assign(CURVE=v))
    res = pd.concat(out, ignore_index=True)[["CURVE", "MAF", "BETA", "SIGN"]]
    res.attrs["swept"] = name or "power"
    return res


#: x-axis variables of ``power_x_curves`` and their default ranges.
X_RANGES = {"n": (1.0, 50000.0), "n_case": (1.0, 50000.0), "n_control": (1.0, 50000.0),
            "maf": (1e-4, 0.5), "beta": (1e-4, 3.0), "prevalence": (0.01, 0.99)}


@power_input_errors()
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
    from gwaslab_agent.algorithm.core.power import power_binary_values, power_quantitative_values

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
        p[x] = xs
        if binary:
            pw = power_binary_values(
                beta=p["beta"], daf=p["maf"], ncase=p["n_case"], ncontrol=p["n_control"],
                prevalence=p["prevalence"], sig_level=p["sig_level"],
            )
        else:
            pw = power_quantitative_values(p["beta"], p["maf"], p["n"], p["sig_level"])
        out.append(pd.DataFrame({"CURVE": v if name else np.nan, "X": xs, "POWER": pw}))
    res = pd.concat(out, ignore_index=True)
    res.attrs["swept"] = name
    return res

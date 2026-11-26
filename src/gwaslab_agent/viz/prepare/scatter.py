"""Generic two-column scatter (``gl.plot_scatter``): numeric x and y, optional standard
errors and groups.

pandas/numpy only. The regression fit is :func:`gwaslab_agent.viz.prepare.compare.fit_line`.
"""

from __future__ import annotations

from typing import List, Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError


def scatter_points(data: pd.DataFrame, *, x: str, y: str, x_se: Optional[str] = None,
                   y_se: Optional[str] = None, hue: Optional[str] = None) -> Tuple[pd.DataFrame, List[str]]:
    """Plot-ready points of ``data[y]`` against ``data[x]``.

    Parameters
    ----------
    data : DataFrame
        Any table.
    x, y : str
        Numeric columns (values that are not numbers are dropped).
    x_se, y_se : str, optional
        Standard-error columns of ``x`` and ``y`` (missing or negative values: no bar).
    hue : str, optional
        Column whose values get one colour each, in first-seen order (missing values
        form the group ``NA``).

    Returns
    -------
    points : DataFrame
        ``X``, ``Y``, ``X_SE``, ``Y_SE`` (0 where absent) and ``GROUP`` (integer code
        into ``groups``), for rows with finite ``x`` and ``y``.
    groups : list of str
        Group names; ``[]`` without ``hue``.

    Raises
    ------
    InputError
        A named column is missing, or no row has finite ``x`` and ``y``.
    """
    named = [c for c in (x, y, x_se, y_se, hue) if c is not None]
    missing = [c for c in named if c not in data.columns]
    if missing:
        raise InputError(f"scatter table has no column(s) {', '.join(missing)}; "
                         f"columns: {', '.join(map(str, data.columns))}")

    def num(col: Optional[str]) -> np.ndarray:
        if col is None:
            return np.zeros(len(data))
        return pd.to_numeric(data[col], errors="coerce").to_numpy(dtype=float)

    xs, ys = num(x), num(y)
    ok = np.isfinite(xs) & np.isfinite(ys)
    if not ok.any():
        raise InputError(f"scatter table has no row with numeric {x} and {y}")

    def se(col: Optional[str]) -> np.ndarray:
        v = num(col)[ok]
        return np.where(np.isfinite(v) & (v > 0), v, 0.0)

    points = pd.DataFrame({"X": xs[ok], "Y": ys[ok], "X_SE": se(x_se), "Y_SE": se(y_se)})
    if hue is None:
        points["GROUP"] = 0
        return points, []
    labels = data[hue].astype("string").fillna("NA").to_numpy()[ok]
    groups = [str(g) for g in pd.unique(labels)]
    points["GROUP"] = pd.Categorical(labels, categories=groups).codes.astype("int64")
    return points, groups


def fit_text(fit: Mapping[str, float]) -> Optional[str]:
    """``y = a + bx, r = .., P = ..`` for a :func:`~gwaslab_agent.viz.prepare.compare.fit_line` result;
    None when the slope is not finite (fewer than 3 points, or constant x)."""
    from gwaslab_agent.viz.prepare.compare import format_p

    if not np.isfinite(fit.get("slope", np.nan)):
        return None
    # two decimals with a true minus sign; adding 0.0 turns a rounded -0.00 into 0.00
    a, b, r = (f"{round(float(v), 2) + 0.0:.2f}".replace("-", "\u2212")
               for v in (fit["intercept"], abs(fit["slope"]), fit["r"]))
    sign = "+" if fit["slope"] >= 0 else "\u2212"
    return f"y = {a} {sign} {b}x, r = {r}, P = {format_p(fit['p'])}"


__all__ = ["fit_text", "scatter_points"]

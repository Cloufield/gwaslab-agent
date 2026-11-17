"""Deterministic thinning of non-significant points (ARCHITECTURE.md §3 L3 viz, rule 9).

Points at or above ``floor`` (``thinning.floor``, in MLOG10P) are always kept. Below it,
the plotting area ``[xmin, xmax] x [0, floor]`` is cut into ``x_bins`` by ``y_bins``
cells (``thinning.x_bins``, ``thinning.y_bins``) and one point per occupied cell is kept:
the one with the largest y, ties broken by the original row order. A Manhattan plot then
draws at most ``n_significant + x_bins * y_bins`` markers (10^5 with the academic theme)
whatever the input size, and the result does not depend on row order or randomness.

At 2000 x-bins a 183 mm wide figure has ~2 px per bin at 600 dpi, so thinned and full
plots are visually identical.
"""

from __future__ import annotations

from typing import Mapping, Optional, Union

import numpy as np
import pandas as pd


def thin_mask(x, y, *, floor: float, x_bins: int, y_bins: int, keep=None) -> np.ndarray:
    """Boolean mask of the points to draw.

    Parameters
    ----------
    x, y : array-like
        Point coordinates (genome x and MLOG10P). NaN points are never kept.
    floor : float
        Points with ``y >= floor`` are all kept.
    x_bins, y_bins : int
        Cells below ``floor``; one point per occupied cell is kept.
    keep : array-like of bool, optional
        Points kept regardless of thinning (highlighted, annotated, leads).

    Returns
    -------
    numpy.ndarray of bool
    """
    x = np.asarray(x, dtype="float64")
    y = np.asarray(y, dtype="float64")
    if x.shape != y.shape:
        raise ValueError("x and y must have the same length")
    if x_bins < 1 or y_bins < 1:
        raise ValueError("x_bins and y_bins must be >= 1")
    valid = ~(np.isnan(x) | np.isnan(y))
    mask = valid & (y >= floor)
    low = np.flatnonzero(valid & (y < floor))
    if low.size:
        xl, yl = x[low], y[low]
        x0, x1 = x[valid].min(), x[valid].max()
        span = x1 - x0
        if span > 0:
            bx = np.minimum(((xl - x0) / span * x_bins).astype(np.int64), x_bins - 1)
        else:
            bx = np.zeros(low.size, dtype=np.int64)
        if floor > 0:
            by = np.clip((yl / floor * y_bins).astype(np.int64), 0, y_bins - 1)
        else:
            by = np.zeros(low.size, dtype=np.int64)
        cell = bx * y_bins + by
        # sort by cell, then y descending, then original order; first of each cell wins
        order = np.lexsort((low, -yl, cell))
        cell_sorted = cell[order]
        first = np.ones(order.size, dtype=bool)
        first[1:] = cell_sorted[1:] != cell_sorted[:-1]
        mask[low[order[first]]] = True
    if keep is not None:
        mask |= np.asarray(keep, dtype=bool) & valid
    return mask


def thin(df: pd.DataFrame, x: str = "i", y: str = "MLOG10P", *,
         style_section: Optional[Mapping[str, Union[int, float]]] = None,
         floor: Optional[float] = None, x_bins: Optional[int] = None, y_bins: Optional[int] = None,
         keep: Optional[Union[pd.Series, np.ndarray]] = None) -> pd.DataFrame:
    """Rows of ``df`` to draw (original order, ``df`` not modified).

    Parameters
    ----------
    df : DataFrame
    x, y : str
        Columns with genome x and MLOG10P.
    style_section : mapping, optional
        ``Style.section("thinning")`` (``floor``, ``x_bins``, ``y_bins``); explicit
        arguments win.
    floor, x_bins, y_bins : optional
        See :func:`thin_mask`.
    keep : boolean Series or array, optional
        Rows kept regardless of thinning.

    Returns
    -------
    pandas.DataFrame
    """
    section = dict(style_section or {})
    floor = section.get("floor") if floor is None else floor
    x_bins = section.get("x_bins") if x_bins is None else x_bins
    y_bins = section.get("y_bins") if y_bins is None else y_bins
    if floor is None or x_bins is None or y_bins is None:
        raise ValueError("thin() needs floor, x_bins and y_bins (or style_section)")
    if isinstance(keep, pd.Series):
        keep = keep.reindex(df.index, fill_value=False).to_numpy(dtype=bool)
    mask = thin_mask(pd.to_numeric(df[x], errors="coerce").to_numpy(dtype="float64", na_value=np.nan),
                     pd.to_numeric(df[y], errors="coerce").to_numpy(dtype="float64", na_value=np.nan),
                     floor=floor, x_bins=int(x_bins), y_bins=int(y_bins), keep=keep)
    return df.loc[mask]

"""1-D label placement shared by every plot: labels at least ``min_gap`` apart, near their wanted spot.

Used by the label layer (labels along x above Manhattan points) and the phenogram (labels
along y beside chromosomes).
"""

from __future__ import annotations

from typing import List, Sequence

import numpy as np


def spread_positions(x: Sequence[float], min_gap: float, lo: float = -np.inf, hi: float = np.inf) -> np.ndarray:
    """Positions closest to ``x`` that are at least ``min_gap`` apart and inside ``[lo, hi]``.

    Labels keep their order. Overlapping labels are merged into clusters centred on the mean
    of their wanted positions (deterministic), then shifted inside ``[lo, hi]``; when the range
    is too short for all labels they are spaced evenly in it.

    Parameters
    ----------
    x : array-like
        Wanted positions, any order.
    min_gap : float
        Minimum distance between neighbours.
    lo, hi : float
        Bounds of the label row.

    Returns
    -------
    numpy.ndarray
        New positions, in input order.
    """
    x = np.asarray(x, dtype="float64")
    n = x.size
    if n == 0 or min_gap <= 0:
        return x.copy()
    order = np.argsort(x, kind="stable")
    v = x[order]
    if np.isfinite(lo) and np.isfinite(hi) and (n - 1) * min_gap > hi - lo:
        v = np.linspace(lo, hi, n) if n > 1 else np.array([(lo + hi) / 2])
    else:
        clusters: List[List[int]] = []
        for i in range(n):
            clusters.append([i])
            while len(clusters) > 1:  # merge the new cluster leftwards while they overlap
                right, left = clusters[-1], clusters[-2]
                if _cluster(v, right, min_gap)[0] - _cluster(v, left, min_gap)[-1] >= min_gap - 1e-12:
                    break
                clusters[-2:] = [left + right]
        v = np.concatenate([_cluster(v, c, min_gap) for c in clusters])
        for i in range(n):  # keep inside [lo, hi] without breaking the spacing
            v[i] = max(v[i], lo + i * min_gap)
        for i in range(n - 1, -1, -1):
            v[i] = min(v[i], hi - (n - 1 - i) * min_gap)
    out = np.empty(n)
    out[order] = v
    return out


def spread_intervals(x: Sequence[float], sizes: Sequence[float], gap: float = 0.0, lo: float = -np.inf,
                     hi: float = np.inf) -> np.ndarray:
    """Centres closest to ``x`` (least squares) for boxes of ``sizes`` that do not overlap.

    Like :func:`spread_positions`, for boxes of different sizes: neighbouring boxes are at
    least ``gap`` apart and every box stays inside ``[lo, hi]``. Boxes keep their order.
    When the range is too short, the spacing shrinks evenly (boxes then overlap as little
    as the range allows).

    Parameters
    ----------
    x : array-like
        Wanted centres, any order.
    sizes : array-like
        Box sizes along the axis (same units as ``x``).
    gap : float
        Space between neighbouring boxes.
    lo, hi : float
        Bounds of the boxes' edges.

    Returns
    -------
    numpy.ndarray
        Centres, in input order.
    """
    x = np.asarray(x, dtype="float64")
    h = np.broadcast_to(np.asarray(sizes, dtype="float64"), x.shape)
    n = x.size
    if n == 0:
        return x.copy()
    order = np.argsort(x, kind="stable")
    v, h = x[order], h[order]
    offset = np.concatenate([[0.0], np.cumsum((h[:-1] + h[1:]) / 2 + gap)])  # minimum centre distances
    q_lo, q_hi = lo + h[0] / 2, hi - h[-1] / 2 - offset[-1]
    if q_lo <= q_hi:
        p = np.clip(_isotonic(v - offset), q_lo, q_hi) + offset
    elif offset[-1] > 0:
        p = lo + h[0] / 2 + offset * ((hi - h[-1] / 2) - (lo + h[0] / 2)) / offset[-1]
    else:
        p = np.full(n, (lo + hi) / 2)
    out = np.empty(n)
    out[order] = p
    return out


def _isotonic(z: np.ndarray) -> np.ndarray:
    """Least-squares non-decreasing fit of ``z`` (pool adjacent violators)."""
    means: List[float] = []
    counts: List[int] = []
    for value in z:
        means.append(float(value))
        counts.append(1)
        while len(means) > 1 and means[-2] > means[-1]:
            m, c = means.pop(), counts.pop()
            means[-1] = (means[-1] * counts[-1] + m * c) / (counts[-1] + c)
            counts[-1] += c
    return np.repeat(means, counts)


def _cluster(x: np.ndarray, members: List[int], gap: float) -> np.ndarray:
    m = len(members)
    return float(np.mean(x[members])) + (np.arange(m) - (m - 1) / 2) * gap

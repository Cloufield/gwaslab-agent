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


def _cluster(x: np.ndarray, members: List[int], gap: float) -> np.ndarray:
    m = len(members)
    return float(np.mean(x[members])) + (np.arange(m) - (m - 1) / 2) * gap

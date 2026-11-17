"""Label layer: variant labels above their points without overlap (one placement for all plots).

Replaces the v4 placement in ``components/annotate_plot.py`` (``anno_style``
right/expand/tight, arm lengths, ``repel_force``) and ``components/reposition_text.py``
(``adjust_text_position``): labels sit on one row at ``y_text`` and are spread
horizontally by :func:`spread_positions` so neighbouring labels are at least one text
line apart; a leader line runs from each point up to an elbow and then to its label.
Font, colour, angle and line width come from the ``labels`` style section.

``corner_text`` writes one short note in the top-left corner of the axes (lambda GC).
"""

from __future__ import annotations

from typing import List, Optional

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer

#: Text line height as a multiple of the font size (spacing between labels).
LINE_HEIGHT = 1.25
#: Elbow of the leader lines, as a fraction of the y range below the label row.
ELBOW_FRACTION = 0.06


def spread_positions(x, min_gap: float, lo: float = -np.inf, hi: float = np.inf) -> np.ndarray:
    """Positions closest to ``x`` (sorted ascending) that are at least ``min_gap`` apart.

    Overlapping labels are merged into clusters centred on the mean of their wanted
    positions (deterministic, order preserving), then shifted inside ``[lo, hi]``.

    Parameters
    ----------
    x : array-like
        Wanted positions, sorted ascending.
    min_gap : float
        Minimum distance between neighbours.
    lo, hi : float
        Bounds of the label row.

    Returns
    -------
    numpy.ndarray
    """
    x = np.asarray(x, dtype="float64")
    n = x.size
    if n == 0 or min_gap <= 0:
        return x.copy()
    clusters: List[List[int]] = []
    for i in range(n):
        clusters.append([i])
        while len(clusters) > 1:  # merge the new cluster leftwards while they overlap
            right, left = clusters[-1], clusters[-2]
            lpos = _cluster_positions(x, left, min_gap)
            rpos = _cluster_positions(x, right, min_gap)
            if rpos[0] - lpos[-1] >= min_gap - 1e-12:
                break
            clusters[-2:] = [left + right]
    out = np.concatenate([_cluster_positions(x, c, min_gap) for c in clusters])
    for i in range(n):  # keep inside [lo, hi] without breaking the spacing
        out[i] = max(out[i], lo + i * min_gap)
    for i in range(n - 1, -1, -1):
        out[i] = min(out[i], hi - (n - 1 - i) * min_gap)
    return out


def _cluster_positions(x: np.ndarray, members: List[int], gap: float) -> np.ndarray:
    m = len(members)
    centre = float(np.mean(x[members]))
    return centre + (np.arange(m) - (m - 1) / 2) * gap


def _data_per_point_x(ax) -> float:
    """Data units along x of one typographic point."""
    dpi = ax.figure.dpi
    inv = ax.transData.inverted()
    (x0, _), (x1, _) = inv.transform([(0, 0), (dpi / 72.0, 0)])
    return abs(x1 - x0)


@register_layer("labels")
def labels(ax, data: pd.DataFrame, style_section: dict, *, y_text: float, x: str = "x", y: str = "y",
           text: str = "label") -> None:
    """Label rows of ``data`` on one row at ``y_text`` with leader lines.

    Call after the x limits are set (spacing is computed in points from the axes size).

    Parameters
    ----------
    data : DataFrame
        Points to label: ``x``, ``y`` and the label ``text`` column.
    style_section : dict
        ``Style.section("labels")``: ``fontsize``, ``fontstyle``, ``color``, ``rotation``,
        ``arrow_linewidth``, ``arrow_color``, ``max`` (the most significant ``max`` rows
        are labelled).
    y_text : float
        Data y of the label row (above every labelled point; on an inverted y axis the
        labels hang below it).
    """
    if len(data) == 0 or style_section["max"] == 0:
        return
    rows = data.loc[data[text].notna()]
    rows = rows.loc[rows[text].astype("string").str.len() > 0]
    if len(rows) > style_section["max"]:
        rows = rows.nlargest(int(style_section["max"]), y)
    rows = rows.sort_values(x)
    if len(rows) == 0:
        return
    xs = rows[x].to_numpy(dtype="float64")
    ys = rows[y].to_numpy(dtype="float64")
    rotation = float(style_section["rotation"])
    fontsize = float(style_section["fontsize"])
    # vertical labels need one line height between them; horizontal ones their length
    gap = fontsize * LINE_HEIGHT * _data_per_point_x(ax)
    if rotation < 45:
        widest = max(len(str(t)) for t in rows[text])
        gap *= max(1.0, 0.6 * widest)
    lo, hi = sorted(ax.get_xlim())
    xl = spread_positions(xs, gap, lo, hi)
    ylo, yhi = ax.get_ylim()
    elbow = y_text - ELBOW_FRACTION * abs(yhi - ylo)
    inverted = ax.yaxis_inverted()
    for xi, yi, xt, label in zip(xs, ys, xl, rows[text].astype("string")):
        y_elbow = max(elbow, yi)
        ax.plot([xi, xi, xt], [yi, y_elbow, y_text], color=style_section["arrow_color"],
                linewidth=style_section["arrow_linewidth"], clip_on=False, zorder=4)
        ax.text(xt, y_text, label, rotation=rotation, rotation_mode="anchor" if rotation < 90 else "default",
                ha="center" if rotation >= 90 else "left", va="top" if inverted else "bottom",
                fontsize=fontsize, fontstyle=style_section["fontstyle"], color=style_section["color"],
                clip_on=False, zorder=4)


@register_layer("corner_text")
def corner_text(ax, data: Optional[str], style_section: dict) -> None:
    """Write ``data`` in the top-left corner of the axes (``labels`` style section)."""
    if not data:
        return
    ax.text(0.03, 0.97, data, transform=ax.transAxes, ha="left", va="top",
            fontsize=style_section["fontsize"], color=style_section["color"])

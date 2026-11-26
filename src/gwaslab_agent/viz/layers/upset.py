"""UpSet membership matrix: one column per intersection, one row per set (lead overlap).

``style_section`` is ``Style.section("upset")``: ``color`` (members and the line joining
them), ``inactive_color`` (non-members), ``dot_size`` (diameter, pt) and ``linewidth``.
The intersection sizes above it are drawn with the ``bar`` layer.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np

from gwaslab_agent.viz.layers import register_layer


@register_layer("upset_matrix")
def upset_matrix(ax: Any, data: np.ndarray, style_section: Dict[str, Any]) -> None:
    """Draw a dot per (intersection, set) cell and a line through the members of each column.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : numpy.ndarray of bool
        ``(n_intersections, n_sets)`` membership; column ``i`` is drawn at x = ``i``, set
        ``j`` at y = ``n_sets - 1 - j`` (the first set on top).
    style_section : dict
        ``color``, ``inactive_color``, ``dot_size``, ``linewidth``.
    """
    member = np.asarray(data, dtype=bool)
    if member.size == 0:
        return
    n_cols, n_sets = member.shape
    xs, js = np.meshgrid(np.arange(n_cols), np.arange(n_sets), indexing="ij")
    ys = n_sets - 1 - js
    s = style_section
    on = member.ravel()
    area = float(s["dot_size"]) ** 2
    ax.scatter(xs.ravel()[~on], ys.ravel()[~on], s=area, c=s["inactive_color"], linewidths=0, zorder=1)
    ax.scatter(xs.ravel()[on], ys.ravel()[on], s=area, c=s["color"], linewidths=0, zorder=3)
    for i in range(n_cols):
        rows = ys[i][member[i]]
        if len(rows) > 1:
            ax.vlines(i, rows.min(), rows.max(), colors=s["color"], linewidth=s["linewidth"], zorder=2)

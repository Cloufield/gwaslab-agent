"""Heatmap cells on a diverging scale (genetic correlations, association effects).

``style_section`` is built by the plot::

    {**style.section("diverging"),            # colors: low, middle, high
     "missing_color": style["thresholds.color"],
     "linewidth": style["axes.linewidth"],
     "fontsize": style["font.size"], "text_color": style["labels.color"]}

``data`` has one row per cell: integer ``x``/``y`` positions, the ``value`` mapped to the
scale, and optionally a ``size`` (side as a fraction of the cell, 0-1) and a ``text``
column drawn at the cell centre. Cells whose value is missing are crossed out.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer


def diverging_cmap(colors: Sequence[str]):
    """Linear colour map through the three ``diverging.colors`` (low, middle, high)."""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("gwaslab_diverging", list(colors))


@register_layer("heatmap")
def heatmap(ax: Any, data: pd.DataFrame, style_section: Dict[str, Any], *, value: str,
            x: str = "x", y: str = "y", size: Optional[str] = None, text: Optional[str] = None,
            vmin: float = -1.0, vmax: float = 1.0) -> None:
    """Draw one square per row, coloured by ``value`` on the diverging scale.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : DataFrame
        Cell table.
    style_section : dict
        ``colors`` (3), ``missing_color``, ``linewidth``, ``fontsize``, ``text_color``.
    value : str
        Column mapped to colour (clipped to ``[vmin, vmax]``).
    x, y : str
        Integer cell positions.
    size : str, optional
        Column with the square side as a fraction of the cell (full cell when omitted).
    text : str, optional
        Column with text drawn at the cell centre (empty strings are skipped).
    vmin, vmax : float
        Ends of the colour scale.
    """
    from matplotlib.collections import PatchCollection
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle

    cmap = diverging_cmap(style_section["colors"])
    norm = Normalize(vmin=vmin, vmax=vmax, clip=True)
    squares, colours, crosses = [], [], []
    for _, row in data.iterrows():
        cx, cy = float(row[x]), float(row[y])
        v = row[value]
        if v is None or pd.isna(v):
            crosses.append((cx, cy))
            continue
        w = 1.0 if size is None or pd.isna(row[size]) else float(np.clip(row[size], 0.0, 1.0))
        squares.append(Rectangle((cx - w / 2, cy - w / 2), w, w))
        colours.append(cmap(norm(float(v))))
    if squares:
        ax.add_collection(PatchCollection(squares, facecolors=colours, edgecolors="none", linewidths=0))
    for cx, cy in crosses:
        ax.plot([cx - 0.5, cx + 0.5], [cy - 0.5, cy + 0.5], color=style_section["missing_color"],
                linewidth=style_section["linewidth"])
        ax.plot([cx - 0.5, cx + 0.5], [cy + 0.5, cy - 0.5], color=style_section["missing_color"],
                linewidth=style_section["linewidth"])
    if text is not None:
        for _, row in data.iterrows():
            t = row[text]
            if isinstance(t, str) and t:
                ax.text(float(row[x]), float(row[y]), t, ha="center", va="center",
                        fontsize=style_section["fontsize"], color=style_section["text_color"])

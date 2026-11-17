"""Scatter layer: one marker per row (Manhattan, Miami, QQ, SNP density).

Marker size, shape, opacity, edge and rasterisation come from the ``scatter`` style
section; colours are passed by the plot from the theme (``chromosome.colors`` for
alternating chromosomes, ``palette`` otherwise) and indexed by an integer ``hue`` column.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer


@register_layer("scatter")
def scatter(ax, data: pd.DataFrame, style_section: dict, *, colors: Sequence[str], x: str = "x",
            y: str = "y", hue: Optional[str] = None, label: Optional[str] = None,
            zorder: float = 2, sizes: Optional[str] = None) -> None:
    """Draw ``data[x]`` against ``data[y]``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : DataFrame
    style_section : dict
        ``Style.section("scatter")``: ``size`` (diameter, pt), ``marker``, ``alpha``,
        ``edgewidth``, ``rasterized``.
    colors : sequence of str
        Colours from the theme; ``colors[data[hue] % len(colors)]`` (or ``colors[0]``).
    x, y : str
        Columns.
    hue : str, optional
        Integer column selecting the colour of each row.
    label : str, optional
        Legend label (one collection).
    zorder : float
        Drawing order.
    sizes : str, optional
        Column of per-row marker diameters (pt); ``size`` for every row when omitted.
    """
    if len(data) == 0:
        return
    colors = list(colors)
    if hue is not None:
        idx = data[hue].to_numpy(dtype="int64") % len(colors)
        c = np.asarray(colors, dtype=object)[idx]
    else:
        c = colors[0]
    ax.scatter(data[x].to_numpy(dtype="float64"), data[y].to_numpy(dtype="float64"), c=c,
               s=(data[sizes].to_numpy(dtype="float64") ** 2 if sizes is not None
                  else float(style_section["size"]) ** 2), marker=style_section["marker"],
               alpha=style_section["alpha"], linewidths=style_section["edgewidth"],
               edgecolors="face", rasterized=bool(style_section["rasterized"]), label=label,
               zorder=zorder)

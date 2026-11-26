"""Highlight layer: variants of highlighted loci drawn over the scatter.

Colours, marker and size come from the ``highlight`` style section
(``highlight.colors`` in order; ``group`` selects the colour).
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer


@register_layer("highlight")
def highlight(ax, data: pd.DataFrame, style_section: dict, *, x: str = "x", y: str = "y",
              group: Optional[str] = None, sizes: Optional[str] = None) -> None:
    """Draw the highlighted rows of ``data``.

    Parameters
    ----------
    data : DataFrame
        Only the rows to highlight.
    style_section : dict
        ``Style.section("highlight")``: ``colors``, ``size``, ``marker``.
    group : str, optional
        Integer column; ``colors[group % len(colors)]``. All rows use ``colors[0]`` when
        omitted.
    sizes : str, optional
        Column of per-row diameters (pt); markers are at least ``size``.
    """
    if len(data) == 0:
        return
    colors = list(style_section["colors"])
    if group is not None:
        c = np.asarray(colors, dtype=object)[data[group].to_numpy(dtype="int64") % len(colors)]
    else:
        c = colors[0]
    ax.scatter(data[x].to_numpy(dtype="float64"), data[y].to_numpy(dtype="float64"), c=c,
               s=(np.maximum(data[sizes].to_numpy(dtype="float64"), float(style_section["size"])) ** 2
                  if sizes is not None else float(style_section["size"]) ** 2),
               marker=style_section["marker"], linewidths=0,
               zorder=3)

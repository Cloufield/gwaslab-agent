"""Scatter layer: one marker per row (Manhattan, Miami, QQ, SNP density).

Marker size, shape, opacity, edge and rasterisation come from the ``scatter`` style
section; colours are passed by the plot from the theme (``chromosome.colors`` for
alternating chromosomes, ``palette`` otherwise) and indexed by an integer ``hue`` column.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer

#: Size legends show at most this many example sizes.
SIZE_STEPS = 3


@register_layer("scatter")
def scatter(ax, data: pd.DataFrame, style_section: dict, *, colors: Sequence[str], x: str = "x",
            y: str = "y", hue: Optional[str] = None, label: Optional[str] = None,
            zorder: float = 2, sizes: Optional[str] = None, keep_empty: bool = False) -> None:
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
    keep_empty : bool, optional
        Create an empty collection when a group needs a legend entry but has no points.
    """
    if len(data) == 0 and not keep_empty:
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


def area_sizes(values, small: float, large: float, lo: Optional[float] = None,
               hi: Optional[float] = None) -> np.ndarray:
    """Diameters from ``small`` (at ``lo``, default the minimum) to ``large`` (at ``hi``):
    marker area grows linearly with the value."""
    v = pd.to_numeric(pd.Series(values), errors="coerce").to_numpy(float)
    lo = float(np.nanmin(v)) if lo is None else lo
    hi = float(np.nanmax(v)) if hi is None else hi
    frac = np.zeros_like(v) if not hi > lo else np.clip((v - lo) / (hi - lo), 0.0, 1.0)
    return np.sqrt(small ** 2 + np.nan_to_num(frac) * (large ** 2 - small ** 2))


def size_handles(values, small: float, large: float, *, color, marker: str, steps: int = SIZE_STEPS):
    """Legend handles and texts of example marker sizes for ``values`` scaled by :func:`area_sizes`
    (draw them with :func:`gwaslab_agent.viz.layers.legend.draw_key`).

    The examples are ``steps`` evenly spaced values over the range, rounded to the decimal
    unit of their spacing and kept inside the range.
    """
    from matplotlib.lines import Line2D

    v = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    lo, hi = float(v.min()), float(v.max())
    ticks = _even_round(lo, hi, steps)
    diam = area_sizes(ticks, small, large, lo=lo, hi=hi)
    keys = [Line2D([], [], linestyle="none", marker=marker, markersize=d, color=color) for d in diam]
    return keys, [f"{t:g}" for t in ticks]


def _even_round(lo: float, hi: float, steps: int) -> list:
    """``steps`` values from ``lo`` to ``hi``, rounded to the decimal unit of their spacing
    (the ends rounded inwards); fewer when they coincide."""
    if not hi > lo or steps < 2:
        return [lo]
    unit = 10.0 ** np.floor(np.log10((hi - lo) / (steps - 1)))
    raw = np.linspace(lo, hi, steps)
    out = np.round(raw / unit) * unit
    out[0], out[-1] = np.ceil(lo / unit - 1e-9) * unit, np.floor(hi / unit + 1e-9) * unit
    out = np.round(out, 12)
    return sorted({float(x) for x in out if lo - 1e-9 <= x <= hi + 1e-9})


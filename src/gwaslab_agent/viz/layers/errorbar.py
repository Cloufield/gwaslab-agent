"""Point estimates with error bars (forest, effect-size and effect-comparison plots).

``style_section`` is built by the plot from ``errorbar.*`` (``linewidth``, ``capsize``)
plus the marker keys of ``scatter.*`` (``size``, ``marker``, ``alpha``, ``edgewidth``) and
the series ``color`` chosen from the palette::

    {**style.section("errorbar"), **style.section("scatter"), "color": style["palette"][i]}

Optional ``edgecolor`` (marker edge, e.g. heterogeneous variants) and ``marker``
override per series; optional ``bar_color`` draws the bars in another colour than the
markers (``errorbar.dense_color`` behind dense point clouds).
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer

Err = Union[None, str, Tuple[str, str]]


def _err(data: pd.DataFrame, err: Err) -> Optional[np.ndarray]:
    """Column name -> symmetric errors; ``(low, high)`` columns -> 2xN distances."""
    if err is None:
        return None
    if isinstance(err, str):
        return data[err].to_numpy(dtype=float)
    low, high = err
    return np.vstack([data[low].to_numpy(dtype=float), data[high].to_numpy(dtype=float)])


@register_layer("errorbar")
def errorbar(ax: Any, data: pd.DataFrame, style_section: Dict[str, Any], *, x: str, y: str,
             xerr: Err = None, yerr: Err = None, label: Optional[str] = None,
             sizes: Optional[Sequence[float]] = None) -> None:
    """Draw one series: error bars then markers.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : DataFrame
        One row per point.
    style_section : dict
        ``linewidth``, ``capsize``, ``size``, ``marker``, ``alpha``, ``edgewidth``,
        ``color``; optional ``edgecolor`` and ``bar_color``.
    x, y : str
        Columns with the point positions.
    xerr, yerr : str or (str, str), optional
        Symmetric error column, or ``(low, high)`` distance columns.
    label : str, optional
        Legend label of the series.
    sizes : sequence of float, optional
        Per-point marker diameters (pt), e.g. inverse-variance weights; ``size`` otherwise.
    """
    if len(data) == 0:
        return
    s = style_section
    xs = data[x].to_numpy(dtype=float)
    ys = data[y].to_numpy(dtype=float)
    ax.errorbar(xs, ys, xerr=_err(data, xerr), yerr=_err(data, yerr), fmt="none",
                ecolor=s.get("bar_color") or s["color"], elinewidth=s["linewidth"], capsize=s["capsize"],
                alpha=s.get("alpha", 1.0), zorder=1.5 if s.get("bar_color") else 2)
    diam = np.asarray(sizes, dtype=float) if sizes is not None else np.full(len(xs), float(s["size"]))
    ax.scatter(xs, ys, s=diam ** 2, c=s["color"], marker=s.get("marker", "o"),
               linewidths=s.get("edgewidth", 0), edgecolors=s.get("edgecolor", "face"),
               alpha=s.get("alpha", 1.0), label=label, zorder=3)

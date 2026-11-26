"""Fitted regression line and reference lines (effect and allele-frequency comparisons).

The fit is computed by the plot's prepare step (``gwaslab_agent.viz.prepare.compare.fit_line``);
these layers only draw it.

- ``regression`` — ``style_section`` is ``Style.section("regression")`` (``color``,
  ``linestyle``, ``linewidth``) plus ``fontsize`` for the optional fit text.
- ``reference_lines`` — ``style_section`` is ``Style.section("thresholds")`` (``color``,
  ``linestyle``, ``linewidth``): x = c, y = c and diagonal (y = x or y = -x) guides.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence

from gwaslab_agent.viz.layers import register_layer


@register_layer("regression")
def regression(ax: Any, data: Mapping[str, float], style_section: Dict[str, Any], *,
               text: Optional[str] = None, through: Optional[Sequence[float]] = None) -> None:
    """Draw ``y = intercept + slope * x`` across the axes, with optional fit text.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : mapping
        ``slope`` and ``intercept`` (``fit_line`` output). Nothing is drawn when the
        slope is not finite.
    style_section : dict
        ``color``, ``linestyle``, ``linewidth``; ``fontsize`` when ``text`` is given.
    text : str, optional
        Fit summary written at the lower right of the axes.
    through : (float, float), optional
        Point the line passes through; ``(0, intercept)`` by default.
    """
    import math

    slope = float(data.get("slope", float("nan")))
    intercept = float(data.get("intercept", float("nan")))
    if not math.isfinite(slope) or not math.isfinite(intercept):
        return
    xy1 = tuple(through) if through is not None else (0.0, intercept)
    ax.axline(xy1, slope=slope, color=style_section["color"], linestyle=style_section["linestyle"],
              linewidth=style_section["linewidth"], zorder=1)
    if text:
        ax.text(0.98, 0.02, text, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=style_section.get("fontsize"))


@register_layer("reference_lines")
def reference_lines(ax: Any, data: Any, style_section: Dict[str, Any], *,
                    x: Sequence[float] = (), y: Sequence[float] = (),
                    diagonal: Optional[float] = None, origin: Sequence[float] = (0.0, 0.0)) -> None:
    """Vertical lines at ``x``, horizontal lines at ``y`` and an optional diagonal.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : ignored
    style_section : dict
        ``color``, ``linestyle``, ``linewidth`` (the ``thresholds`` section).
    x, y : sequence of float
        Positions of vertical and horizontal guides.
    diagonal : float, optional
        Slope of a guide through ``origin`` (1 for y = x, -1 for y = -x).
    origin : (float, float)
        Point the diagonal passes through.
    """
    kw = dict(color=style_section["color"], linestyle=style_section["linestyle"],
              linewidth=style_section["linewidth"], zorder=0)
    for v in x:
        ax.axvline(v, **kw)
    for h in y:
        ax.axhline(h, **kw)
    if diagonal is not None:
        ax.axline(tuple(origin), slope=float(diagonal), **kw)

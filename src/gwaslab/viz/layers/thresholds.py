"""Threshold layers: significance lines and the QQ diagonal (``thresholds`` style section)."""

from __future__ import annotations

from typing import Sequence

from gwaslab.viz.layers import register_layer


@register_layer("thresholds")
def thresholds(ax, data: Sequence[float], style_section: dict, *,
               suggestive: Sequence[float] = ()) -> None:
    """Horizontal lines at the significance levels.

    Parameters
    ----------
    data : sequence of float
        Significance levels on the plotted scale (-log10(P)); ``thresholds.linestyle``.
    style_section : dict
        ``Style.section("thresholds")``: ``color``, ``linestyle``, ``linewidth``,
        ``suggestive_linestyle``.
    suggestive : sequence of float
        Suggestive levels; ``thresholds.suggestive_linestyle``.
    """
    lines = [(v, style_section["linestyle"]) for v in data]
    lines += [(v, style_section["suggestive_linestyle"]) for v in suggestive]
    for value, linestyle in lines:
        ax.axhline(float(value), color=style_section["color"], linestyle=linestyle,
                   linewidth=style_section["linewidth"], zorder=1)


@register_layer("diagonal")
def diagonal(ax, data: float, style_section: dict, *, start: float = 0.0) -> None:
    """The line y = x from ``start`` to ``data`` (QQ plots), drawn in the threshold style.

    Parameters
    ----------
    data : float
        Upper end of the line.
    style_section : dict
        ``Style.section("thresholds")``.
    start : float
        Lower end of the line (negative for z scores).
    """
    end = float(data)
    ax.plot([start, end], [start, end], color=style_section["color"], linestyle=style_section["linestyle"],
            linewidth=style_section["linewidth"], zorder=1)

"""Heatmap cells on a diverging scale (genetic correlations, association effects).

``style_section`` is built by the plot::

    {**style.section("diverging"),            # colors: low, middle, high
     "missing_color": style["thresholds.color"],
     "linewidth": style["axes.linewidth"],
     "fontsize": style["font.size"], "text_color": style["labels.color"],
     **style.section("heatmap")}             # grid_color, grid_linewidth, value_fontweight

``data`` has one row per cell: integer ``x``/``y`` positions, the ``value`` mapped to the
scale, and optionally a ``size`` (side as a fraction of the cell, 0-1), a ``text`` column
drawn at the cell centre and a bool ``square`` column (False = text only, no square).
Cells whose value is missing are crossed out.

Text colour (``text_color`` argument):

- ``"contrast"``: white on a dark full-size square, else ``text_color``;
- ``"value"``: the cell's scale colour, darkened towards ``text_color`` near the middle of
  the scale so values near 0 stay readable; bold (``value_fontweight``).
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer


def diverging_cmap(colors: Sequence[str]):
    """Linear colour map through the three ``diverging.colors`` (low, middle, high)."""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("gwaslab_diverging", list(colors))


#: Squares at least this large (fraction of the cell) take white text when dark.
CONTRAST_MIN_SIZE = 0.6
#: Downward shift of star-only text, in font sizes.
STAR_DROP = 0.3


def _luminance(rgba) -> float:
    r, g, b = rgba[:3]
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


@register_layer("heatmap")
def heatmap(ax: Any, data: pd.DataFrame, style_section: Dict[str, Any], *, value: str,
            x: str = "x", y: str = "y", size: Optional[str] = None, text: Optional[str] = None,
            square: Optional[str] = None, text_color: str = "contrast",
            vmin: float = -1.0, vmax: float = 1.0) -> None:
    """Draw one square per row, coloured by ``value`` on the diverging scale.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    data : DataFrame
        Cell table.
    style_section : dict
        ``colors`` (3), ``missing_color``, ``linewidth``, ``fontsize``, ``text_color``,
        ``value_fontweight``.
    value : str
        Column mapped to colour (clipped to ``[vmin, vmax]``).
    x, y : str
        Integer cell positions.
    size : str, optional
        Column with the square side as a fraction of the cell (full cell when omitted).
    text : str, optional
        Column with text drawn at the cell centre (empty strings are skipped).
    square : str, optional
        Bool column; False draws the text only (no square).
    text_color : {"contrast", "value"}
        Text colour rule (module docstring).
    vmin, vmax : float
        Ends of the colour scale.
    """
    from matplotlib.collections import PatchCollection
    from matplotlib.colors import Normalize, to_rgba
    from matplotlib.patches import Rectangle

    cmap = diverging_cmap(style_section["colors"])
    norm = Normalize(vmin=vmin, vmax=vmax, clip=True)
    base = to_rgba(style_section["text_color"])
    squares, colours, crosses, texts = [], [], [], []
    for _, row in data.iterrows():
        cx, cy = float(row[x]), float(row[y])
        v = row[value]
        t = row[text] if text is not None else None
        if v is None or pd.isna(v):
            crosses.append((cx, cy))
            continue
        c = cmap(norm(float(v)))
        w = 1.0 if size is None or pd.isna(row[size]) else float(np.clip(row[size], 0.0, 1.0))
        drawn = square is None or bool(row[square])
        if drawn:
            squares.append(Rectangle((cx - w / 2, cy - w / 2), w, w))
            colours.append(c)
        if not (isinstance(t, str) and t):
            continue
        if text_color == "value":
            k = np.sqrt(abs(float(norm(float(v))) - 0.5) * 2)  # 0 at the middle, 1 at the ends
            tc = tuple(k * c[i] + (1 - k) * base[i] for i in range(3)) + (1.0,)
            texts.append((cx, cy, t, tc, style_section.get("value_fontweight", "bold")))
        else:
            dark = drawn and w >= CONTRAST_MIN_SIZE and _luminance(c) < 0.45
            texts.append((cx, cy, t, "white" if dark else style_section["text_color"], "normal"))
    if squares:
        ax.add_collection(PatchCollection(squares, facecolors=colours, edgecolors="none", linewidths=0))
    for cx, cy in crosses:
        ax.plot([cx - 0.5, cx + 0.5], [cy - 0.5, cy + 0.5], color=style_section["missing_color"],
                linewidth=style_section["linewidth"])
        ax.plot([cx - 0.5, cx + 0.5], [cy + 0.5, cy - 0.5], color=style_section["missing_color"],
                linewidth=style_section["linewidth"])
    fs = style_section["fontsize"]
    for cx, cy, t, tc, weight in texts:
        # "*" sits at the top of its line: shift it down to centre the glyph itself
        dy = -STAR_DROP * fs if set(t) == {"*"} else 0.0
        ax.annotate(t, (cx, cy), xytext=(0, dy), textcoords="offset points", ha="center", va="center",
                    fontsize=fs, color=tc, fontweight=weight)


def cell_grid(ax: Any, nx: int, ny: int, style_section: Dict[str, Any]) -> None:
    """Thin lines between the cells (``grid_color``, ``grid_linewidth``; 0 = none)."""
    lw = float(style_section.get("grid_linewidth", 0) or 0)
    if lw <= 0:
        return
    ax.set_xticks(np.arange(nx + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(ny + 1) - 0.5, minor=True)
    ax.grid(True, which="minor", color=style_section["grid_color"], linewidth=lw)
    ax.grid(False, which="major")
    ax.tick_params(which="minor", length=0)

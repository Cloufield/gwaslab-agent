"""Ideogram layers: one chromosome drawn from its cytobands (``ideogram``, section
``ideogram``) and variants marked on a chromosome grid (``phenogram_marks``, section
``phenogram``).

Coordinates: x in points from the left of the axes, y = -Mb from the top of each
chromosome. Data comes from :mod:`gwaslab_agent.viz.prepare.phenogram`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer


def _data_aspect(ax) -> float:
    """y data units per x data unit at equal display length (for round chromosome ends)."""
    bbox = ax.get_position()
    fig_w, fig_h = ax.figure.get_size_inches()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    width_in, height_in = bbox.width * fig_w, bbox.height * fig_h
    if width_in <= 0 or height_in <= 0 or x1 == x0:
        return 1.0
    return abs((y1 - y0) / height_in) / abs((x1 - x0) / width_in)


def stain_colors(style_section: Dict[str, Any]) -> Dict[str, Any]:
    stains, colors = style_section["stains"], style_section["stain_colors"]
    if len(stains) != len(colors):
        from gwaslab_agent.common.errors import UsageError

        raise UsageError(f"ideogram.stains has {len(stains)} names but ideogram.stain_colors has "
                         f"{len(colors)} colours")
    return dict(zip(stains, colors))


@register_layer("ideogram")
def ideogram(ax, data: pd.DataFrame, style_section: Dict[str, Any], *, x: float, size: float,
             centromere: Tuple[float, float], name: Optional[str] = None) -> None:
    """Draw one chromosome with its bands (``START, END, STAIN`` in bp).

    Parameters
    ----------
    x : float
        Left edge of the chromosome (points); width is ``ideogram.width`` (points).
    size : float
        Chromosome length (bp); the chromosome spans ``y = 0 .. -size / 1e6``.
    centromere : tuple of float
        ``(start, end)`` bp of the centromere, drawn as a constriction.
    name : str, optional
        Written above the chromosome.
    """
    from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

    w = float(style_section["width"])
    colors = stain_colors(style_section)
    cen_top, cen_bottom = -centromere[0] / 1e6, -centromere[1] / 1e6
    cen_mid = (cen_top + cen_bottom) / 2
    bottom = -size / 1e6
    aspect = _data_aspect(ax)
    lw, edge = style_section["outline_width"], style_section["outline_color"]
    arms = []
    for top, low in ((0.0, cen_mid), (cen_mid, bottom)):
        rounding = min(w / 2, abs(top - low) / aspect / 2)
        arm = FancyBboxPatch((x, low), w, top - low, boxstyle=f"round,pad=0,rounding_size={rounding}",
                             mutation_aspect=aspect, facecolor="none", edgecolor=edge, linewidth=lw, zorder=3)
        ax.add_patch(arm)
        arms.append((arm, top, low))
    for r in data.itertuples():
        if r.STAIN == "acen":
            continue
        y_top, y_low = -r.START / 1e6, -r.END / 1e6
        for arm, top, low in arms:
            a, b = min(y_top, top), max(y_low, low)
            if a > b:
                band = Rectangle((x, b), w, a - b, facecolor=colors.get(r.STAIN, colors.get("gneg")),
                                 edgecolor="none", linewidth=0, zorder=2)
                band.set_clip_path(arm)
                ax.add_patch(band)
    acen = colors.get("acen", edge)
    for y_edge in (cen_top, cen_bottom):
        ax.add_patch(Polygon([(x, y_edge), (x + w, y_edge), (x + w / 2, cen_mid)], closed=True,
                             facecolor=acen, edgecolor=edge, linewidth=lw, zorder=3))
    if name is not None:
        ax.text(x + w / 2, 0.0, name, ha="center", va="bottom", fontsize=style_section["fontsize"],
                clip_on=False)


@register_layer("phenogram_marks")
def phenogram_marks(ax, data: pd.DataFrame, style_section: Dict[str, Any]) -> None:
    """Mark variants and their annotation blocks; x in points, y in -Mb.

    One row per variant: ``x0, x1`` (the chromosome; a line across it at ``y``),
    ``block``, ``xb, yb`` (where the block starts and its centre), ``label`` (block
    label, lines separated by newlines) and ``groups`` (tuple of ``(shape_index,
    color_index)`` pairs: one marker each, empty for none). A leader runs from the
    chromosome edge to the block; a block holds its markers (``phenogram.markers`` x
    ``phenogram.colors``, edged with ``phenogram.marker_edgecolor``) and then its label
    (``phenogram.fontweight``, with a ``phenogram.halo_width`` outline),
    ``phenogram.marker_gap`` apart.
    """
    from matplotlib.collections import LineCollection

    if data is None or len(data) == 0:
        return
    lw = style_section["linewidth"]
    y, yb = data["y"].to_numpy(float), data["yb"].to_numpy(float)
    x0, x1, xb = (data[c].to_numpy(float) for c in ("x0", "x1", "xb"))
    ax.add_collection(LineCollection([[(a, v), (b, v)] for a, b, v in zip(x0, x1, y)],
                                     colors=style_section["line_color"], linewidths=lw, zorder=4))
    reach = xb - x1
    leaders = [[(a, v), (a + 0.3 * d, v), (a + 0.7 * d, w), (a + d, w)] for a, d, v, w in zip(x1, reach, y, yb)]
    ax.add_collection(LineCollection(leaders, colors=style_section["leader_color"],
                                     linewidths=style_section["leader_linewidth"],
                                     zorder=4, capstyle="butt", joinstyle="round"))
    size, gap = float(style_section["marker_size"]), float(style_section["marker_gap"])
    colors, shapes = style_section["colors"], style_section["markers"]
    points: Dict[Tuple[str, Any], list] = {}
    halo = label_halo(style_section)
    for r in data.drop_duplicates("block").itertuples():
        groups = tuple(r.groups) if isinstance(r.groups, (tuple, list)) else ()
        for k, (s, c) in enumerate(groups):
            key = (shapes[s % len(shapes)], colors[c % len(colors)])
            points.setdefault(key, []).append((r.xb + gap + size / 2 + k * (size + gap), r.yb))
        if str(r.label):
            ax.text(r.xb + gap + len(groups) * (size + gap), r.yb, str(r.label), ha="left", va="center",
                    fontsize=style_section["fontsize"], fontstyle=style_section["fontstyle"],
                    fontweight=style_section["fontweight"], linespacing=LINE_PITCH, clip_on=False, zorder=6,
                    path_effects=halo)
    for (shape, color), xy in points.items():
        xy = np.asarray(xy)
        ax.scatter(xy[:, 0], xy[:, 1], s=size ** 2, c=[color], marker=shape,
                   edgecolors=style_section["marker_edgecolor"], linewidths=style_section["marker_edgewidth"],
                   zorder=5, clip_on=False)


def label_halo(style_section: Dict[str, Any]) -> list:
    """Path effects outlining label text (``halo_width`` pt of ``halo_color``); none at width 0."""
    from matplotlib import patheffects

    width = float(style_section["halo_width"])
    if width <= 0:
        return []
    return [patheffects.withStroke(linewidth=width, foreground=style_section["halo_color"])]


#: Line pitch of multi-line labels, in units of the font size.
LINE_PITCH = 1.15


ideogram.default_section = "ideogram"  # type: ignore[attr-defined]
phenogram_marks.default_section = "phenogram"  # type: ignore[attr-defined]

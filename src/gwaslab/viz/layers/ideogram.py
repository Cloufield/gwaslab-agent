"""Ideogram layers: one chromosome drawn from its cytobands (``ideogram``, section
``ideogram``) and variants marked on a chromosome grid (``phenogram_marks``, section
``phenogram``).

Coordinates: x in grid-column units (column ``c`` spans ``[c, c + 1]``), y = -Mb from the
top of each chromosome. Data comes from :mod:`gwaslab.viz.prepare.phenogram`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer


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
        from gwaslab.common.errors import UsageError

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
        Left edge of the chromosome (grid-column units); width is ``ideogram.width``.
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
    """Mark variants: a line across the chromosome, a group-coloured marker, a label.

    Columns ``x0, x1`` (line across the chromosome), ``xm`` (marker), ``xl`` (label
    start), ``y``, ``label_y``, ``label``, ``group_index``. Labels moved away from their
    variant get a leader line (``phenogram.leader_color``).
    """
    from matplotlib.collections import LineCollection

    if data is None or len(data) == 0:
        return
    lw = style_section["linewidth"]
    y = data["y"].to_numpy(float)
    ax.add_collection(LineCollection(np.stack([data[["x0"]].assign(y=y).to_numpy(float),
                                               data[["x1"]].assign(y=y).to_numpy(float)], axis=1),
                                     colors=style_section["line_color"], linewidths=lw, zorder=4))
    colors = style_section["colors"]
    face = [colors[int(i) % len(colors)] for i in data["group_index"]]
    ax.scatter(data["xm"], y, s=float(style_section["marker_size"]) ** 2, c=face,
               marker=style_section["marker"], linewidths=0, zorder=5)
    labelled = data.loc[data["label"].astype("string").fillna("") != ""]
    moved = labelled.loc[(labelled["label_y"] - labelled["y"]).abs() > 1e-9]
    if len(moved):
        segs = [[(r.xm, r.y), (r.xl, r.label_y)] for r in moved.itertuples()]
        ax.add_collection(LineCollection(segs, colors=style_section["leader_color"], linewidths=lw, zorder=4))
    for r in labelled.itertuples():
        ax.text(r.xl, r.label_y, r.label, ha="left", va="center", fontsize=style_section["fontsize"],
                clip_on=False, zorder=6)


ideogram.default_section = "ideogram"  # type: ignore[attr-defined]
phenogram_marks.default_section = "phenogram"  # type: ignore[attr-defined]

"""Label layer: variant labels above their points without overlap (one placement for all plots).

Replaces the v4 placement in ``components/annotate_plot.py`` (``anno_style``
right/expand/tight, arm lengths, ``repel_force``) and ``components/reposition_text.py``
(``adjust_text_position``): labels sit on one row at ``y_text`` and are spread
horizontally by :func:`spread_positions` so neighbouring labels are at least one text
line apart; a leader arrow runs from each label down to an elbow and then to its point,
with a small gap at both ends (``text_gap``, ``point_gap``) as in v4. Font, colour,
angle, line width and arrow head come from the ``labels`` style section.

``side_labels`` is the same layer for labels beside their points (region, trumpet, effect
comparisons): each label takes the first free slot beside its point (preferred side, a
few lines up or down, then the other side), never over another label or the legend, and
uses the same arrow, gaps and font.

``corner_text`` writes one short note in the top-left corner of the axes (lambda GC).
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch
from matplotlib.path import Path

from gwaslab_agent.viz.layers import register_layer
from gwaslab_agent.viz.prepare.label_positions import spread_positions

#: Text line height as a multiple of the font size (spacing between labels).
LINE_HEIGHT = 1.25
#: Elbow of the leader lines, as a fraction of the y range below the label row.
ELBOW_FRACTION = 0.06
#: Horizontal distance from a point to its side label, as a multiple of the font size.
SIDE_OFFSET = 1.5
#: Side labels move at most this many text lines up or down to find a free slot.
SIDE_STEPS = 4
#: ``side="auto"``: points right of this axes fraction are labelled on their left.
AUTO_SIDE_SPLIT = 0.7


def _shrink(ax, pts, gap_start: float, gap_end: float) -> np.ndarray:
    """Shorten a data-space polyline by ``gap_start`` / ``gap_end`` points at its two ends."""
    disp = ax.transData.transform(pts)
    px = ax.figure.dpi / 72.0
    for idx, nb, gap in ((0, 1, gap_start), (-1, -2, gap_end)):
        d = disp[idx] - disp[nb]
        n = float(np.hypot(*d))
        if n > 0 and gap > 0:
            disp[idx] = disp[idx] - d / n * min(gap * px, 0.9 * n)
    return ax.transData.inverted().transform(disp)


@register_layer("labels")
def labels(ax, data: pd.DataFrame, style_section: dict, *, y_text: float, x: str = "x", y: str = "y",
           text: str = "label", below: bool = False) -> None:
    """Label rows of ``data`` on one row at ``y_text`` with leader lines.

    Call after the x limits are set (spacing is computed in points from the axes size).

    Parameters
    ----------
    data : DataFrame
        Points to label: ``x``, ``y`` and the label ``text`` column.
    style_section : dict
        ``Style.section("labels")``: ``fontsize``, ``fontstyle``, ``color``, ``rotation``,
        ``arrow_linewidth``, ``arrow_color``, ``arrow_style``, ``arrow_head_size``,
        ``text_gap``, ``point_gap``, ``max`` (the most significant ``max`` rows are
        labelled).
    y_text : float
        Data y of the label row (above every labelled point; on an inverted y axis the
        labels hang below it).
    below : bool
        The row is below every labelled point (``y_text`` < their y) and the labels hang
        down from it (negative effects of a trumpet plot).
    """
    if len(data) == 0 or style_section["max"] == 0:
        return
    rows = _label_rows(data, text)
    if len(rows) > style_section["max"]:
        rows = rows.loc[rows[y].abs().nlargest(int(style_section["max"])).index]
    rows = rows.sort_values(x)
    if len(rows) == 0:
        return
    xs = rows[x].to_numpy(dtype="float64")
    ys = rows[y].to_numpy(dtype="float64")
    rotation = float(style_section["rotation"])
    fontsize = float(style_section["fontsize"])
    # vertical labels need one line height between them; horizontal ones their length
    gap = fontsize * LINE_HEIGHT * ax.figure.dpi / 72.0  # display units, so log axes space evenly too
    if rotation < 45:
        widest = max(len(str(t)) for t in rows[text])
        gap *= max(1.0, 0.6 * widest)
    to_disp = ax.transData.transform
    xd = to_disp(np.column_stack([xs, np.full(len(xs), y_text)]))[:, 0]
    lo, hi = sorted(to_disp([(v, y_text) for v in ax.get_xlim()])[:, 0])
    xl = ax.transData.inverted().transform(np.column_stack([spread_positions(xd, gap, lo, hi),
                                                            np.full(len(xs), 0.0)]))[:, 0]
    ylo, yhi = ax.get_ylim()
    step = ELBOW_FRACTION * abs(yhi - ylo)
    elbow = y_text + step if below else y_text - step
    inverted = ax.yaxis_inverted()
    for xi, yi, xt, label in zip(xs, ys, xl, rows[text].astype("string")):
        y_elbow = min(elbow, yi) if below else max(elbow, yi)
        # label -> elbow -> point, so the arrow head ("-|>") lands on the variant
        pts = np.array([[xt, y_text], [xi, y_elbow], [xi, yi]], dtype="float64")
        if y_elbow == yi:
            pts = pts[[0, 2]]
        pts = _shrink(ax, pts, float(style_section["text_gap"]), float(style_section["point_gap"]))
        ax.add_patch(FancyArrowPatch(path=Path(pts), arrowstyle=style_section["arrow_style"],
                                     mutation_scale=float(style_section["arrow_head_size"]),
                                     color=style_section["arrow_color"],
                                     linewidth=style_section["arrow_linewidth"],
                                     clip_on=False, zorder=4))
        # a row hanging down slants down (negative angle) so its text runs away from the points
        angle = -rotation if (inverted != below) and rotation < 90 else rotation
        ax.text(xt, y_text, label, rotation=angle, rotation_mode="anchor" if rotation < 90 else "default",
                ha="center" if rotation >= 90 else "left", va="top" if inverted != below else "bottom",
                fontsize=fontsize, fontstyle=style_section["fontstyle"], color=style_section["color"],
                clip_on=False, zorder=4)


def _arrowprops(style_section) -> dict:
    """Leader arrow of one label: style, head, line and the gaps at both ends (points)."""
    return dict(arrowstyle=style_section["arrow_style"], mutation_scale=float(style_section["arrow_head_size"]),
                color=style_section["arrow_color"], linewidth=style_section["arrow_linewidth"],
                shrinkA=float(style_section["text_gap"]), shrinkB=float(style_section["point_gap"]))


def _label_rows(data: pd.DataFrame, text: str) -> pd.DataFrame:
    rows = data.loc[data[text].notna()]
    return rows.loc[rows[text].astype("string").str.len() > 0]


@register_layer("side_labels")
def side_labels(ax, data: pd.DataFrame, style_section: dict, *, x: str = "x", y: str = "y",
                text: str = "label", side: str = "auto") -> int:
    """Label rows of ``data`` beside their points without overlapping each other or the legend.

    Call after the axes limits and scales are set (placement is computed in points).
    Rows are placed in order (callers sort ``data`` by priority), at most ``labels.max``.
    Each label tries its preferred side level with the point, then up to
    ``SIDE_STEPS`` text lines above or below, then the other side, and takes the first
    slot inside the axes clear of placed labels, the legend and the labelled points; a
    label with no free slot is left out.

    Parameters
    ----------
    data : DataFrame
        Points to label: ``x``, ``y`` and the label ``text`` column.
    style_section : dict
        ``Style.section("labels")``: ``fontsize``, ``fontstyle``, ``color``, ``max`` and
        the arrow keys (``arrow_style``, ``arrow_head_size``, ``arrow_linewidth``,
        ``arrow_color``, ``text_gap``, ``point_gap``). Side labels are horizontal
        (``rotation`` applies to the label row of :func:`labels`).
    side : str
        Preferred side: ``"right"``, ``"left"``, ``"auto"`` (right, or left for points in
        the right 30% of the axes) or the name of a column holding ``"right"``/``"left"``.

    Returns
    -------
    int
        Number of labels drawn.
    """
    rows = _label_rows(data, text).head(int(style_section["max"]))
    if len(rows) == 0:
        return 0
    fontsize = float(style_section["fontsize"])
    ax.get_xlim(), ax.get_ylim()  # apply pending autoscaling before reading transData
    per_pt = 72.0 / ax.figure.dpi
    xy = rows[[x, y]].to_numpy(dtype="float64")
    disp = ax.transData.transform(xy) * per_pt  # points from the figure's lower left
    if side in rows.columns:
        sides = rows[side].astype("string").to_numpy()
    elif side == "auto":
        frac = ax.transAxes.inverted().transform(disp / per_pt)[:, 0]
        sides = np.where(frac > AUTO_SIDE_SPLIT, "left", "right")
    else:
        sides = np.full(len(rows), side)
    box = ax.get_window_extent()
    frame = (box.x0 * per_pt, box.y0 * per_pt, box.x1 * per_pt, box.y1 * per_pt)
    taken = [_box_pt(leg, per_pt) for leg in _legends(ax)] + _keys_pt(ax, per_pt)
    # labels do not cover the labelled points either
    r = fontsize / 2
    taken += [(px - r, py - r, px + r, py + r) for px, py in disp]
    line = fontsize * LINE_HEIGHT
    offset = SIDE_OFFSET * fontsize
    shifts = [0.0] + [sign * k * line for k in range(1, SIDE_STEPS + 1) for sign in (1, -1)]
    drawn = 0
    for (xi, yi), (px, py), label, prefer in zip(xy, disp, rows[text].astype("string"), sides):
        width = _text_width_pt(ax, str(label), fontsize, style_section["fontstyle"], per_pt)
        other = "left" if prefer == "right" else "right"
        for which, dy in [(w, d) for w in (prefer, other) for d in shifts]:
            x0 = px + offset if which == "right" else px - offset - width
            cand = (x0, py + dy - line / 2, x0 + width, py + dy + line / 2)
            if _inside(cand, frame) and not any(_overlap(cand, t) for t in taken):
                break
        else:
            continue
        taken.append(cand)
        drawn += 1
        dx = offset if which == "right" else -offset
        ax.annotate(str(label), xy=(xi, yi), xytext=(dx, dy), textcoords="offset points",
                    ha="left" if which == "right" else "right", va="center", fontsize=fontsize,
                    fontstyle=style_section["fontstyle"], color=style_section["color"],
                    arrowprops=_arrowprops(style_section), annotation_clip=False, zorder=5)
    return drawn


def _legends(ax):
    from matplotlib.legend import Legend

    return [a for a in [ax.get_legend(), *ax.artists] if isinstance(a, Legend)]


def _keys_pt(ax, per_pt: float) -> list:
    """Boxes of keys drawn inside ``ax`` that are not legends: inset axes (colour bars, the
    multi-lead grid, with their tick labels) and text placed in axes coordinates."""
    boxes = [inset.get_tightbbox() for inset in ax.child_axes]
    boxes += [t.get_window_extent() for t in ax.texts if t.get_transform() == ax.transAxes]
    return [(b.x0 * per_pt, b.y0 * per_pt, b.x1 * per_pt, b.y1 * per_pt) for b in boxes if b is not None]


def _box_pt(artist, per_pt: float):
    b = artist.get_window_extent()
    return (b.x0 * per_pt, b.y0 * per_pt, b.x1 * per_pt, b.y1 * per_pt)


def _text_width_pt(ax, label: str, fontsize: float, fontstyle: str, per_pt: float) -> float:
    """Rendered width of ``label`` in points (measured, then removed)."""
    t = ax.text(0, 0, label, fontsize=fontsize, fontstyle=fontstyle, transform=None)
    width = t.get_window_extent().width * per_pt
    t.remove()
    return width


def _inside(b, frame) -> bool:
    return b[0] >= frame[0] and b[1] >= frame[1] and b[2] <= frame[2] and b[3] <= frame[3]


def _overlap(a, b) -> bool:
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


@register_layer("corner_text")
def corner_text(ax, data: Optional[str], style_section: dict) -> None:
    """Write ``data`` in the top-left corner of the axes (``labels`` style section)."""
    if not data:
        return
    ax.text(0.03, 0.97, data, transform=ax.transAxes, ha="left", va="top",
            fontsize=style_section["fontsize"], color=style_section["color"])

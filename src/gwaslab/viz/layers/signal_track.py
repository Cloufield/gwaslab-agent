"""Track layers: continuous signal (bigWig, predicted tracks), stacked intervals (BED, bigBed,
GTF genes) and vertical variant lines. Style section ``tracks``.

Data comes from :mod:`gwaslab.viz.prepare.tracks` (x in 1-based bp).
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, Optional

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer

_STRAND_MARK = {"+": "→", "-": "←"}


def _series_colors(names, style_section: Dict[str, Any]):
    if len(names) == 1 and names[0] in ("", None):
        return {names[0]: style_section["color"]}
    colors = style_section["series_colors"]
    return {name: colors[i % len(colors)] for i, name in enumerate(names)}


@register_layer("signal_track")
def signal_track(ax, data: pd.DataFrame, style_section: Dict[str, Any], *,
                 ylabel: Optional[str] = None) -> None:
    """Draw signal values (``x, value[, series]``) as a line with a filled area below.

    Several ``series`` (e.g. REF and ALT) are drawn in ``tracks.series_colors`` order and
    named in a legend; a single unnamed series uses ``tracks.color``.

    Parameters
    ----------
    ylabel : str, optional
        Y-axis label (track name).
    """
    if data is None or len(data) == 0:
        ax.set_yticks([])
    else:
        series = data["series"] if "series" in data.columns else pd.Series("", index=data.index)
        names = list(dict.fromkeys(series.fillna("").tolist()))
        colors = _series_colors(names, style_section)
        for name in names:
            sub = data.loc[series.fillna("") == name].sort_values("x")
            x, y = sub["x"].to_numpy(float), sub["value"].to_numpy(float)
            if style_section["fill_alpha"] > 0:
                ax.fill_between(x, 0, y, color=colors[name], alpha=style_section["fill_alpha"], linewidth=0)
            ax.plot(x, y, color=colors[name], linewidth=style_section["linewidth"], label=name or None)
        ymax = float(np.nanmax(data["value"])) if len(data) else 1.0
        ymin = min(0.0, float(np.nanmin(data["value"])))
        ax.set_ylim(ymin, ymax if ymax > ymin else ymin + 1.0)
        ax.yaxis.set_major_locator(_two_ticks())
        if len(names) > 1:
            ax.legend(loc="upper right")
    if ylabel:
        ax.set_ylabel(ylabel)


def _two_ticks():
    from matplotlib.ticker import MaxNLocator

    return MaxNLocator(nbins=2)


@register_layer("feature_track")
def feature_track(ax, data: pd.DataFrame, style_section: Dict[str, Any], *,
                  labels: bool = True, ylabel: Optional[str] = None) -> None:
    """Draw stacked intervals (``name, start, end, strand, kind, row, highlight``).

    A ``feature`` is a line along its extent (a box when it has no ``part`` rows, e.g.
    BED intervals); ``part`` rows (exons) are boxes of ``tracks.feature_height``. Names,
    with a strand arrow, are written above each feature. Rows go downwards from 0; the
    panel shows at least ``tracks.min_rows`` rows.

    Parameters
    ----------
    labels : bool
        Write feature names.
    ylabel : str, optional
        Y-axis label (track name).
    """
    from matplotlib.collections import LineCollection, PatchCollection
    from matplotlib.patches import Rectangle

    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    n_rows = int(style_section["min_rows"])
    if data is not None and len(data) > 0:
        n_rows = max(n_rows, int(data["row"].max()) + 1)
    h = float(style_section["feature_height"])
    ax.set_ylim(-(n_rows - 1) - h, 1.0 + h / 2)  # names sit above each row
    if ylabel:
        ax.set_ylabel(ylabel)
    if data is None or len(data) == 0:
        return

    def color(highlight: bool) -> str:
        return style_section["highlight_color"] if highlight else style_section["color"]

    feats = data.loc[data["kind"] == "feature"]
    parts = data.loc[data["kind"] == "part"]
    with_parts = set(parts["name"])
    line_rows = feats.loc[feats["name"].isin(with_parts)]
    box_rows = pd.concat([feats.loc[~feats["name"].isin(with_parts)], parts])
    if len(line_rows):
        segs = [[(r.start, -r.row), (r.end, -r.row)] for r in line_rows.itertuples()]
        ax.add_collection(LineCollection(segs, colors=[color(r.highlight) for r in line_rows.itertuples()],
                                         linewidths=style_section["feature_linewidth"], capstyle="butt"))
    if len(box_rows):
        boxes = [Rectangle((r.start, -r.row - h / 2), r.end - r.start, h) for r in box_rows.itertuples()]
        ax.add_collection(PatchCollection(boxes, facecolors=[color(r.highlight) for r in box_rows.itertuples()],
                                          edgecolors="none", linewidths=0))
    if labels:
        for r in feats.itertuples():
            mark = _STRAND_MARK.get(str(r.strand)[:1], "")
            text = f"{r.name}{mark}" if mark == _STRAND_MARK["+"] else f"{mark}{r.name}"
            ax.text((r.start + r.end) / 2, -r.row + h / 2, text, ha="center", va="bottom",
                    fontsize=style_section["fontsize"], fontstyle=style_section["fontstyle"],
                    color=style_section["label_color"], clip_on=True)
    ax.autoscale_view(scaley=False)


@register_layer("variant_lines")
def variant_lines(ax, data: Iterable[float], style_section: Dict[str, Any]) -> None:
    """Vertical lines at variant positions (bp), e.g. a lead variant across stacked panels."""
    for x in data or ():
        ax.axvline(float(x), color=style_section["variant_color"], linestyle=style_section["variant_linestyle"],
                   linewidth=style_section["variant_linewidth"], zorder=0)


# Style section each layer reads (plot_panels passes it when a layout names the layer).
signal_track.default_section = "tracks"  # type: ignore[attr-defined]
feature_track.default_section = "tracks"  # type: ignore[attr-defined]
variant_lines.default_section = "tracks"  # type: ignore[attr-defined]

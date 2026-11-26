"""Arc layers: chromatin contacts / splice junctions (``arcs``, section ``arcs``) and LD links
between variant pairs (``ld_links``, section ``ld``).

Data comes from :mod:`gwaslab_agent.viz.prepare.tracks` (``arcs_table``, ``junction_arcs``).
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer

# A cubic Bezier with both control points at height c peaks at 0.75 c.
_BEZIER_PEAK = 0.75


def arc_peak_height(height: float) -> float:
    """Control-point height that makes a cubic Bezier arc peak at ``height``."""
    return height / _BEZIER_PEAK


def _arc_paths(r) -> tuple:
    from matplotlib.path import Path

    c = arc_peak_height(float(r.height))
    curve = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]
    outer = Path([(r.start1, 0), (r.start1, c), (r.end2, c), (r.end2, 0)], curve)
    inner = Path([(r.end1, 0), (r.end1, c), (r.start2, c), (r.start2, 0)], curve)
    band = Path([(r.start1, 0), (r.start1, c), (r.end2, c), (r.end2, 0), (r.start2, 0),
                 (r.start2, c), (r.end1, c), (r.end1, 0), (r.start1, 0)],
                curve + [Path.LINETO] + curve[1:] + [Path.CLOSEPOLY])
    return outer, inner, band


def arc_colors(data: pd.DataFrame, style_section: Dict[str, Any]) -> list:
    """Colour per arc: ``arcs.cmap`` at ``score`` when scored, else ``arcs.color``."""
    import matplotlib

    if "score" in data.columns and data["score"].notna().any():
        cmap = matplotlib.colormaps[style_section["cmap"]]
        return [cmap(float(s)) if pd.notna(s) else style_section["color"] for s in data["score"]]
    return [style_section["color"]] * len(data)


@register_layer("arcs")
def arcs(ax, data: pd.DataFrame, style_section: Dict[str, Any]) -> None:
    """Draw each contact as a filled band between two arcs over the x axis.

    Columns ``start1, end1, start2, end2`` (bp), ``height`` (0..1, peak of the arc) and
    optional ``score`` (0..1, colour from ``arcs.cmap``). The y axis spans 0..1.
    """
    from matplotlib.patches import PathPatch

    ax.set_ylim(0, 1.05)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    if data is None or len(data) == 0:
        return
    colors = arc_colors(data, style_section)
    for r, c in zip(data.itertuples(), colors):
        outer, inner, band = _arc_paths(r)
        ax.add_patch(PathPatch(band, facecolor=c, edgecolor="none", alpha=style_section["alpha"], zorder=1))
        for path in (outer, inner):
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=c, linewidth=style_section["linewidth"],
                                   alpha=style_section["outline_alpha"], zorder=2))
    ax.autoscale_view(scaley=False)


def ld_bin_index(r2: np.ndarray, bins) -> np.ndarray:
    """Index of the LD bin (upper edges ``ld.bins``) of each r2; -1 for NaN."""
    r2 = np.asarray(r2, dtype=float)
    idx = np.searchsorted(np.asarray(bins, dtype=float), r2, side="left")
    idx = np.clip(idx, 0, len(bins) - 1)
    return np.where(np.isnan(r2), -1, idx)


@register_layer("ld_links")
def ld_links(ax, data: pd.DataFrame, style_section: Dict[str, Any]) -> None:
    """Straight lines between variant pairs in LD (``x1, y1, x2, y2, r2``).

    Colour is the pair's r2 bin (``ld.bins`` / ``ld.colors``); opacity is
    ``ld.link_alpha`` x r2, so weak links fade out.
    """
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_rgba

    if data is None or len(data) == 0:
        return
    idx = ld_bin_index(data["r2"].to_numpy(), style_section["bins"])
    rgba = []
    for i, r2 in zip(idx, data["r2"].to_numpy(float)):
        base = style_section["missing_color"] if i < 0 else style_section["colors"][i]
        rgba.append(to_rgba(base, alpha=float(style_section["link_alpha"]) * (0.0 if np.isnan(r2) else r2)))
    segs = np.stack([data[["x1", "y1"]].to_numpy(float), data[["x2", "y2"]].to_numpy(float)], axis=1)
    ax.add_collection(LineCollection(segs, colors=rgba, linewidths=style_section["link_linewidth"], zorder=0))


# Style section each layer reads (plot_panels passes it when a layout names the layer).
arcs.default_section = "arcs"  # type: ignore[attr-defined]
ld_links.default_section = "ld"  # type: ignore[attr-defined]

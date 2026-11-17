"""Sankey / alluvial diagram of rows across ordered categorical stages (``plot_sankey``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.sankey.prepare_sankey_data`) -> draw ->
layout. Ribbons and node bands take palette colours in the order of the first stage's
categories (:func:`gwaslab.viz.prepare.sankey.flow_keys`). Ops: ``Sumstats.plot_sankey``,
``gl.plot_sankey``.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.sankey import flow_keys, prepare_sankey_data
from gwaslab.viz.themes import Style, resolve_style, style_context

NODE_WIDTH = 0.025  # axes units
RIBBON_ALPHA = 0.5
CURVATURE = 0.5


def _ribbon_path(x0: float, x1: float, sy0: float, sy1: float, ty0: float, ty1: float):
    """Closed path with cubic Bezier top and bottom edges from a source to a target node."""
    from matplotlib.path import Path

    left = x0 + NODE_WIDTH / 2.0
    right = max(x1 - NODE_WIDTH / 2.0, left + 1e-6)
    cx = left + (right - left) * CURVATURE
    verts = [(left, sy0), (left, sy1), (cx, sy1), (cx, ty1), (right, ty1), (right, ty0), (cx, ty0), (cx, sy0),
             (left, sy0)]
    codes = [Path.MOVETO, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4,
             Path.CURVE4, Path.CURVE4]
    return Path(verts, codes)


def plot_sankey(data: pd.DataFrame, *, columns: Sequence[str], weight: Optional[str] = None,
                color_by: str = "first", style: Union[str, Style] = "academic",
                style_overrides: Optional[Dict[str, Any]] = None):
    """Draw the Sankey diagram.

    Parameters
    ----------
    data : DataFrame
        Input table.
    columns : sequence of str
        Ordered stages: presets ``MAF`` (from EAF), ``P``, ``BETA``, ``STATUS`` or
        categorical column names (at least two).
    weight : str, optional
        Column with row weights; each row counts 1 otherwise.
    color_by : {"first", "source", "target"}
        Ribbon colour from the first stage, the source node or the target node.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure

    Raises
    ------
    InputError
        No rows left after dropping missing stage values.
    """
    from matplotlib.patches import PathPatch, Rectangle

    st = resolve_style(style, style_overrides)
    try:
        nodes, links, bands, stage_names, work = prepare_sankey_data(
            data, columns, weight=weight if weight is not None else "count", color_by=color_by)
    except ValueError as e:
        raise InputError(str(e)) from None
    if nodes is None or nodes.empty:
        raise InputError("no rows available to plot after dropping missing stage values")
    palette = st["palette"]
    keys = flow_keys(stage_names, work)
    colour = {k: palette[i % len(palette)] for i, k in enumerate(keys)}
    for k in pd.unique(pd.concat([links["color_key"].astype("string"), bands["color_key"].astype("string")])):
        colour.setdefault(k, palette[len(colour) % len(palette)])
    xs = nodes.set_index("node_id")["x"].to_dict()
    n_stages = len(stage_names)
    max_nodes = int(nodes.groupby("stage_idx").size().max())
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=min(1.2, 0.45 + 0.05 * max_nodes))
        for _, link in links.iterrows():
            ax.add_patch(PathPatch(_ribbon_path(xs[link["source"]], xs[link["target"]], link["sy0"], link["sy1"],
                                                link["ty0"], link["ty1"]),
                                   facecolor=colour[str(link["color_key"])], edgecolor="none", alpha=RIBBON_ALPHA,
                                   zorder=1))
        for _, band in bands.iterrows():
            x = xs[band["node_id"]]
            ax.add_patch(Rectangle((x - NODE_WIDTH / 2, band["y0"]), NODE_WIDTH, band["y1"] - band["y0"],
                                   facecolor=colour[str(band["color_key"])], edgecolor="none", zorder=2))
        for _, node in nodes.iterrows():
            if node["y1"] - node["y0"] <= 0.02:
                continue
            first = int(node["stage_idx"]) == 0
            x = node["x"] + (-1 if first else 1) * NODE_WIDTH * 1.25
            ax.text(x, (node["y0"] + node["y1"]) / 2, str(node["category"]), ha="right" if first else "left",
                    va="center", zorder=3)
        for i, name in enumerate(stage_names):
            ax.text(i / max(n_stages - 1, 1), -0.04, name, ha="center", va="top", fontweight="bold")
        ax.set_xlim(-0.3, 1.3)
        ax.set_ylim(-0.1, 1.02)
        ax.set_axis_off()
    return fig

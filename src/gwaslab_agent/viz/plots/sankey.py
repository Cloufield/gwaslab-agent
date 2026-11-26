"""Sankey / alluvial diagram of rows across ordered categorical stages (``plot_sankey``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.sankey.prepare_sankey_data`) -> draw ->
layout. Category colours: presets use ordered scales (``sankey.maf_colors``,
``sankey.p_colors``, ``sankey.beta_colors``), other stages the palette in category order;
``colors`` overrides single categories. Ops: ``Sumstats.plot_sankey``, ``gl.plot_sankey``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.prepare.sankey import DEFAULT_BETA_BINS, preset_order, prepare_sankey_data
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

PRESET_COLORS = {"MAF": "sankey.maf_colors", "P": "sankey.p_colors", "BETA": "sankey.beta_colors"}


def _scale(colors: Sequence[str], n: int) -> List[str]:
    """``n`` colours along ``colors`` (the list itself when the lengths match)."""
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    if n == len(colors):
        return list(colors)
    cmap = LinearSegmentedColormap.from_list("sankey", list(colors))
    return [to_hex(cmap(i / max(n - 1, 1))) for i in range(n)]


def category_colours(st: Style, stage_names: Sequence[str], nodes: pd.DataFrame,
                     beta_bins: Sequence[float] = DEFAULT_BETA_BINS,
                     colors: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """Colour of every category: preset scales, then palette colours in stage order."""
    out: Dict[str, str] = {}
    palette = st["palette"]
    n_pal = 0
    for i, name in enumerate(stage_names):
        cats = [str(c) for c in nodes.loc[nodes["stage_idx"] == i, "category"]]
        order = preset_order(name, beta_bins)
        if order is not None:
            scale = _scale(st[PRESET_COLORS[name.upper()]], len(order))
            out.update({c: scale[order.index(c)] for c in cats if c in order and c not in out})
        for c in cats:
            if c not in out:
                out[c] = palette[n_pal % len(palette)]
                n_pal += 1
    if colors:
        out.update({str(k): v for k, v in colors.items()})
    return out


def _ribbon_path(x0: float, x1: float, sy0: float, sy1: float, ty0: float, ty1: float, *,
                 node_width: float, curvature: float):
    """Closed path with cubic Bezier top and bottom edges from a source to a target node."""
    from matplotlib.path import Path as MplPath

    left = x0 + node_width / 2.0
    right = max(x1 - node_width / 2.0, left + 1e-6)
    c0 = left + (right - left) * curvature
    c1 = right - (right - left) * curvature
    verts = [(left, sy0), (left, sy1), (c0, sy1), (c1, ty1), (right, ty1), (right, ty0), (c1, ty0), (c0, sy0),
             (left, sy0)]
    codes = [MplPath.MOVETO, MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4, MplPath.LINETO,
             MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4]
    return MplPath(verts, codes)


def plot_sankey(data: pd.DataFrame, *, columns: Sequence[str], weight: Optional[str] = None,
                color_by: str = "first", stage_labels: Optional[Sequence[str]] = None,
                colors: Optional[Dict[str, str]] = None, beta_bins: Sequence[float] = DEFAULT_BETA_BINS,
                style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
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
    stage_labels : sequence of str, optional
        Titles under the stages (default: the stage names).
    colors : dict, optional
        Category -> colour, overriding the scale and palette colours.
    beta_bins : sequence of float
        |BETA| thresholds of the ``BETA`` preset.
    style, style_overrides
        Theme and dotted style keys (``sankey.*``).

    Returns
    -------
    matplotlib.figure.Figure

    Raises
    ------
    InputError
        No rows left after dropping missing stage values.
    UsageError
        ``stage_labels`` length differs from ``columns``.
    """
    from matplotlib.patches import PathPatch, Rectangle

    if stage_labels is not None and len(stage_labels) != len(columns):
        raise UsageError(f"stage_labels needs one label per stage ({len(columns)}); got {len(stage_labels)}")
    st = resolve_style(style, style_overrides)
    sk = st.section("sankey")
    try:
        nodes, links, bands, stage_names, work = prepare_sankey_data(
            data, columns, weight=weight if weight is not None else "count", color_by=color_by,
            beta_bins=tuple(beta_bins), gap_frac=sk["node_gap"])
    except ValueError as e:
        raise InputError(str(e)) from None
    if nodes is None or nodes.empty:
        raise InputError("no rows available to plot after dropping missing stage values")
    colour = category_colours(st, stage_names, nodes, beta_bins, colors)
    xs = nodes.set_index("node_id")["x"].to_dict()
    n_stages = len(stage_names)
    max_nodes = int(nodes.groupby("stage_idx").size().max())
    w = sk["node_width"]
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=min(1.2, 0.45 + 0.05 * max_nodes))
        for _, link in links.iterrows():
            ax.add_patch(PathPatch(_ribbon_path(xs[link["source"]], xs[link["target"]], link["sy0"], link["sy1"],
                                                link["ty0"], link["ty1"], node_width=w, curvature=sk["curvature"]),
                                   facecolor=colour[str(link["color_key"])], edgecolor="none",
                                   alpha=sk["link_alpha"], zorder=1))
        for _, band in bands.iterrows():
            x = xs[band["node_id"]]
            ax.add_patch(Rectangle((x - w / 2, band["y0"]), w, band["y1"] - band["y0"],
                                   facecolor=colour[str(band["color_key"])], edgecolor=sk["separator_color"],
                                   linewidth=sk["separator_width"], zorder=2))
        for _, node in nodes.iterrows():
            if node["y1"] - node["y0"] <= 0.02:
                continue
            first = int(node["stage_idx"]) == 0
            x = node["x"] + (-1 if first else 1) * w * 1.25
            ax.text(x, (node["y0"] + node["y1"]) / 2, str(node["category"]), ha="right" if first else "left",
                    va="center", zorder=3)
        labels = list(stage_labels) if stage_labels is not None else stage_names
        for i, name in enumerate(labels):
            ax.text(i / max(n_stages - 1, 1), -0.04, name, ha="center", va="top", fontweight="bold")
        ax.set_xlim(-0.3, 1.3)
        ax.set_ylim(-0.1, 1.02)
        ax.set_axis_off()
    return fig


def sankey_figure(data: pd.DataFrame, *, out: Optional[Path] = None, style: Union[str, Style] = "gwaslab",
                  style_overrides: Optional[Dict[str, Any]] = None, title: Optional[str] = None,
                  xlabel: Optional[str] = None, ylabel: Optional[str] = None, **kwargs: Any):
    """:func:`plot_sankey` with the user's titles and, with ``out``, saved (the ``plot_sankey`` ops)."""
    from gwaslab_agent.viz.layout.save import save_figure

    from gwaslab_agent.viz.layout.titles import label_figure

    st = resolve_style(style, style_overrides)
    fig = label_figure(plot_sankey(data, style=st, **kwargs), st, title=title, xlabel=xlabel, ylabel=ylabel)
    if out is not None:
        save_figure(fig, out, st)
    return fig

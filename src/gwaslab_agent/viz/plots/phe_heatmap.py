"""Genome-wide heatmap: association position against target-gene position (``plot_gwheatmap``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.gwheatmap.gwheatmap_points`, shared
chromosome offsets from :mod:`gwaslab_agent.viz.prepare.genome`) -> panel core (one column sharing
the variant-position x). Points are coloured by ``CIS/TRANS`` (``gwheatmap.colors``) and
sized by ``MLOG10P`` (area from ``scatter.size`` to ``scatter.size_max``), with a legend for
each. ``manhattan=True`` adds a panel of MLOG10P against variant position above the heatmap
(v4 ``add_b``), ``gwheatmap.top_ratio`` of its height.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab_agent.schema.chromosomes import get_number_to_chr
from gwaslab_agent.viz.layers.scatter import area_sizes, size_handles
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab_agent.viz.prepare.gwheatmap import gwheatmap_points
from gwaslab_agent.viz.themes import Style, resolve_style, style_context


#: Tick labels: width of a character and height of a line, in font sizes; least gap (pt).
CHAR_EM, LINE_EM, TICK_GAP = 0.62, 1.0, 1.0


def _thin(labels, centres, span: float, length_pt: float, extent) -> list:
    """``labels`` with those that would touch the previous kept one blanked (``extent(label)``
    is its size in points along the axis of ``length_pt`` points for ``span`` data units)."""
    out, last = [], None
    for text, c in zip(labels, centres):
        at = c / span * length_pt
        half = extent(text) / 2
        if last is None or at - half >= last + TICK_GAP:
            out.append(text)
            last = at + half
        else:
            out.append("")
    return out


def plot_gwheatmap(data: pd.DataFrame, *, manhattan: bool = False, style: Union[str, Style] = "gwaslab",
                   style_overrides: Optional[Dict[str, Any]] = None, species: Optional[str] = None):
    """Draw variant genome position (x) against target-gene genome position (y).

    Parameters
    ----------
    data : DataFrame
        ``CHR``, ``POS``, ``REF_CHR``, ``REF_START``, ``CIS/TRANS``, ``MLOG10P``.
    manhattan : bool
        Add a panel of MLOG10P against variant position above the heatmap.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    pts, offsets = gwheatmap_points(data)
    sc = st.section("scatter")
    palette = st["gwheatmap.colors"]
    sizes = pd.Series(area_sizes(pts["MLOG10P"], sc["size"], sc["size_max"]), index=pts.index)
    chroms = sorted(offsets)
    ends = [offsets[c] for c in chroms[1:]] + [max(pts["X"].max(), pts["Y"].max())]
    centres = [(offsets[c] + e) / 2 for c, e in zip(chroms, ends)]
    names = get_number_to_chr(species=species or "homo sapiens")
    labels = [str(names.get(c, c)) for c in chroms]

    def draw_heat(ax, st):
        fig = ax.figure
        for i, (group, g) in enumerate(pts.groupby("GROUP", sort=True)):
            ax.scatter(g["X"], g["Y"], s=sizes.loc[g.index] ** 2, c=palette[i % len(palette)], marker=sc["marker"],
                       alpha=sc["dense_alpha"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"], label=group,
                       zorder=2)
        for c in chroms[1:]:
            ax.axvline(offsets[c], color=st["thresholds.color"], linewidth=st["axes.linewidth"], zorder=1)
            ax.axhline(offsets[c], color=st["thresholds.color"], linewidth=st["axes.linewidth"], zorder=1)
        side_pt = ax.get_position().width * fig.get_figwidth() * 72.0  # the axes are square
        font = float(st["font.size"])  # tick labels
        ax.set_xticks(centres, _thin(labels, centres, ends[-1], side_pt, lambda s: len(s) * CHAR_EM * font))
        ax.set_yticks(centres, _thin(labels, centres, ends[-1], side_pt, lambda s: LINE_EM * font))
        ax.tick_params(length=0)
        ax.set_xlim(0, ends[-1])
        ax.set_ylim(0, ends[-1])
        ax.set_xlabel("Variant position")
        ax.set_ylabel("Target gene position")
        handles, texts = ax.get_legend_handles_labels()
        draw_key(ax, handles, texts, name="group", style=st)
        if len(pts):  # the size key beside the CIS/TRANS key
            keys, ticks = size_handles(pts["MLOG10P"], sc["size"], sc["size_max"], color=st["thresholds.color"],
                                       marker=sc["marker"])
            draw_key(ax, keys, ticks, name="size", title=MLOG10P_LABEL, style=st)

    def draw_top(ax, st):
        for i, (group, g) in enumerate(pts.groupby("GROUP", sort=True)):
            ax.scatter(g["X"], g["MLOG10P"], s=float(sc["size"]) ** 2, c=palette[i % len(palette)],
                       marker=sc["marker"], alpha=sc["dense_alpha"], linewidths=sc["edgewidth"],
                       rasterized=sc["rasterized"], zorder=2)
        for c in chroms[1:]:
            ax.axvline(offsets[c], color=st["thresholds.color"], linewidth=st["axes.linewidth"], zorder=1)
        ax.set_ylim(0, None)
        ax.set_ylabel(MLOG10P_LABEL)

    ratio = float(st["gwheatmap.top_ratio"])
    panels = ([Panel(draw=draw_top, aspect=ratio, marks=False)] if manhattan else []) + [
        Panel(draw=draw_heat, aspect=1.0, marks=False)]  # a square heatmap
    grid = Grid(rows=[[p] for p in panels], columns=[Column()], hspace=0.06 if manhattan else None)
    with style_context(st):
        fig, axes = compose_grid(grid, st)
    fig._gwaslab_primary = [axes[-1][0]]  # ylabel= renames the heatmap's y title
    return fig

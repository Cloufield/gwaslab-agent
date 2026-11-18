"""Genome-wide heatmap: association position against target-gene position (``plot_gwheatmap``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.gwheatmap.gwheatmap_points`, shared
chromosome offsets from :mod:`gwaslab.viz.prepare.genome`) -> draw -> layout. Points are
coloured by ``CIS/TRANS`` (``gwheatmap.colors``) and sized by ``MLOG10P`` (area from
``scatter.size`` to ``scatter.size_max``), with a legend for each.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab.schema.chromosomes import get_number_to_chr
from gwaslab.viz.layers.scatter import area_sizes, size_legend
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab.viz.prepare.gwheatmap import gwheatmap_points
from gwaslab.viz.themes import Style, resolve_style, style_context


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


def plot_gwheatmap(data: pd.DataFrame, *, style: Union[str, Style] = "academic",
                   style_overrides: Optional[Dict[str, Any]] = None, species: Optional[str] = None):
    """Draw variant genome position (x) against target-gene genome position (y).

    Parameters
    ----------
    data : DataFrame
        ``CHR``, ``POS``, ``REF_CHR``, ``REF_START``, ``CIS/TRANS``, ``MLOG10P``.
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
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=1.0)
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
        groups = ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
        if len(pts):  # the size legend under the CIS/TRANS legend
            ax.add_artist(groups)
            box = groups.get_window_extent(fig._get_renderer()).transformed(ax.transAxes.inverted())
            size_legend(ax, pts["MLOG10P"], sc["size"], sc["size_max"], title=MLOG10P_LABEL,
                        color=st["thresholds.color"], marker=sc["marker"], loc="upper left",
                        bbox_to_anchor=(1.0, box.y0))
    return fig

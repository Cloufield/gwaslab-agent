"""Genome-wide heatmap: association position against target-gene position (``plot_gwheatmap``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.gwheatmap.gwheatmap_points`, shared
chromosome offsets from :mod:`gwaslab.viz.prepare.genome`) -> draw -> layout. Points are
coloured by ``CIS/TRANS`` (palette order) and sized by ``MLOG10P``.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab.schema.chromosomes import get_number_to_chr
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.gwheatmap import gwheatmap_points
from gwaslab.viz.themes import Style, resolve_style, style_context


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
    palette = st["palette"]
    m = pts["MLOG10P"]
    span = float(m.max() - m.min()) or 1.0
    sizes = sc["size"] + (st["highlight.lead_size"] - sc["size"]) * (m - m.min()) / span
    chroms = sorted(offsets)
    ends = [offsets[c] for c in chroms[1:]] + [max(pts["X"].max(), pts["Y"].max())]
    centres = [(offsets[c] + e) / 2 for c, e in zip(chroms, ends)]
    names = get_number_to_chr(species=species or "homo sapiens")
    labels = [str(names.get(c, c)) for c in chroms]
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=1.0)
        for i, (group, g) in enumerate(pts.groupby("GROUP", sort=True)):
            ax.scatter(g["X"], g["Y"], s=sizes.loc[g.index] ** 2, c=palette[i % len(palette)], marker=sc["marker"],
                       alpha=sc["alpha"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"], label=group,
                       zorder=2)
        for c in chroms[1:]:
            ax.axvline(offsets[c], color=st["chromosome.colors"][1], linewidth=st["axes.linewidth"], zorder=1)
            ax.axhline(offsets[c], color=st["chromosome.colors"][1], linewidth=st["axes.linewidth"], zorder=1)
        ax.set_xticks(centres, labels)
        ax.set_yticks(centres, labels)
        ax.tick_params(length=0)
        ax.set_xlim(0, ends[-1])
        ax.set_ylim(0, ends[-1])
        ax.set_xlabel("Variant position")
        ax.set_ylabel("Target gene position")
        ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    return fig

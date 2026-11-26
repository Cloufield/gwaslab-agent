"""Lead-locus overlap of several studies as an UpSet plot (``SumstatsMulti.plot_lead_overlap``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.overlap.lead_overlap`) -> layers ``bar``
(intersection sizes) and ``upset_matrix`` -> layout (the panel core: one column, the bar
panel above the membership matrix, sharing x).
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Union

import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from gwaslab_agent.viz.layers.distribution import bar
from gwaslab_agent.viz.layers.upset import upset_matrix
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.panel import LayerCall, Panel
from gwaslab_agent.viz.prepare.overlap import LeadOverlap, lead_overlap
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

#: Height of the intersection-size panel relative to one study row of the matrix.
BAR_ROWS = 4.0
#: Figure height / width per matrix row (studies) plus the bar panel.
ROW_ASPECT = 0.08


def upset_panels(overlap: LeadOverlap) -> list:
    """The two panels of the UpSet plot: intersection sizes above the membership matrix."""
    n_cols, n_sets = len(overlap.size), len(overlap.studies)
    xlim = (-0.6, max(n_cols, 1) - 0.4)
    sizes = pd.DataFrame({"X": np.arange(n_cols), "SIZE": overlap.size})

    def draw_bars(ax, st: Style) -> None:
        bar(ax, sizes, {**st.section("distribution"), "color": st["upset.color"]}, position="X", value="SIZE")
        for x, n in zip(sizes["X"], sizes["SIZE"]):
            ax.text(x, n, f"{n:d}", ha="center", va="bottom", fontsize=st["font.size"])
        ax.set_ylim(0, max(int(sizes["SIZE"].max()) if n_cols else 1, 1) * 1.15)
        ax.set_xlim(*xlim)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        ax.set_ylabel("Lead loci")

    def draw_matrix(ax, st: Style) -> None:
        ax.set_yticks(np.arange(n_sets)[::-1])
        ax.set_yticklabels([f"{name} ({n:d})" for name, n in zip(overlap.studies, overlap.set_size)])
        ax.set_ylim(-0.5, n_sets - 0.5)
        ax.set_xlim(*xlim)
        ax.set_xticks([])
        ax.tick_params(axis="y", length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)

    return [Panel(draw=draw_bars, height_ratio=BAR_ROWS, marks=False),
            Panel(layers=[LayerCall(upset_matrix, data=overlap.matrix, section="upset")], draw=draw_matrix,
                  height_ratio=max(n_sets, 1), marks=False)]


def plot_lead_overlap(leads: Mapping[str, pd.DataFrame], *, window_kb: float = 500,
                      studies: Optional[Sequence[str]] = None, style: Union[str, Style] = "gwaslab",
                      style_overrides: Optional[Dict[str, Any]] = None):
    """UpSet plot of the lead loci shared by studies.

    Parameters
    ----------
    leads : mapping of str to DataFrame
        Study name -> lead variants (``CHR``, ``POS``).
    window_kb : float
        Leads of different studies this close (kb) on one chromosome are one locus.
    studies : sequence of str, optional
        Study order (matrix rows, top to bottom); the keys of ``leads`` by default.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    overlap = lead_overlap(leads, window_kb=window_kb, studies=studies or ())
    panels = upset_panels(overlap)
    aspect = ROW_ASPECT * (BAR_ROWS + max(len(overlap.studies), 1))
    with style_context(st):
        fig, _ = compose_grid(Grid(rows=[[p] for p in panels], columns=[Column(None)], aspect=aspect), st)
    return fig

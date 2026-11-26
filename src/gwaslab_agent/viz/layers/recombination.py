"""Recombination-rate line (cM/Mb) of a regional plot.

Layer ``recombination`` (contract in :mod:`gwaslab_agent.viz.layers`); style section
``recombination`` (color, linewidth, alpha, ylim). The plot passes the twin Axes it created
(``ax.twinx()``); the layer draws only on that Axes.
"""

from __future__ import annotations

from typing import Mapping

import pandas as pd

from gwaslab_agent.viz.layers import register_layer

RECOMBINATION_LABEL = "Recombination (cM/Mb)"


@register_layer("recombination")
def recombination(ax, data: pd.DataFrame, style_section: Mapping, *, x: str = "POS", y: str = "RATE",
                  ylabel: bool = True) -> None:
    """Draw the recombination rate as a line; the axis runs from 0 to the highest rate, or
    over ``recombination.ylim``.

    Parameters
    ----------
    data : pandas.DataFrame
        ``POS`` (bp) and ``RATE`` (cM/Mb), sorted by position
        (``gwaslab_agent.io.formats.regional.recombination_table``).
    ylabel : bool
        Write the axis label.
    """
    ax.plot(data[x].to_numpy(), data[y].to_numpy(), color=style_section["color"],
            linewidth=style_section["linewidth"], alpha=style_section["alpha"], zorder=1)
    if style_section.get("ylim") is not None:
        ax.set_ylim(*style_section["ylim"])
    else:
        top = float(data[y].max()) if len(data) else 0.0
        ax.set_ylim(0, top * 1.05 if top > 0 else 1.0)
    if ylabel:
        ax.set_ylabel(RECOMBINATION_LABEL)

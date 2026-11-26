"""Manhattan plot (L3): genome-wide -log10(P) with thresholds, highlights and lead labels.

One :func:`gwaslab_agent.viz.panels.association.manhattan_panel` on the study's
:class:`~gwaslab_agent.viz.coords.GenomeCoord`, drawn by ``layout.compose``. The builders
(``prepare_manhattan``, ``draw_manhattan``, ``y_limits``) are re-exported here for the
MQQ, Miami and stacked plots.
"""

from __future__ import annotations

from dataclasses import replace

from typing import Any, Dict, Mapping, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.panels.association import (HEADROOM, ManhattanData, draw_manhattan, manhattan_panel,
                                            prepare_manhattan, study_rows, y_limits)
from gwaslab_agent.viz.themes import Style, genome_wide, resolve_style, style_context

#: Default height / width of a Manhattan plot.
ASPECT = 0.4


def plot_manhattan(
    sumstats: pd.DataFrame,
    *,
    sig_level: float = 5e-8,
    suggestive_level: Optional[float] = None,
    anno: Optional[str] = None,
    anno_set: Optional[Sequence[str]] = None,
    anno_alias: Optional[Mapping[str, str]] = None,
    window_kb: float = 500,
    highlight: Optional[Sequence[str]] = None,
    highlight_window_kb: float = 500,
    build: Optional[str] = None,
    species: Optional[str] = None,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
):
    """Manhattan plot of one study.

    Parameters
    ----------
    sumstats : DataFrame
        ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``); ``SNPID``/``rsID`` for ``highlight``.
    sig_level, suggestive_level : float
        Threshold lines (P scale); leads are found at ``sig_level``.
    anno : str, optional
        Column with the label text of lead variants (``GENENAME``: nearest gene;
        ``CHR:POS``: position).
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead of the lead variants.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    window_kb : float
        Distance separating two loci when finding leads.
    highlight : sequence of str, optional
        Variant IDs; their loci (``highlight_window_kb``) use ``highlight.colors``.
    build : str
        Genome build for ``anno="GENENAME"``.
    species : str, optional
        Chromosome map for text ``CHR`` and tick names; human by default.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write(" -Creating Manhattan plot...")
    with style_context(genome_wide(resolve_style(style, style_overrides))) as st:
        data = prepare_manhattan(sumstats, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                anno_set=anno_set, anno_alias=anno_alias,
                                 highlight=highlight, highlight_window_kb=highlight_window_kb, build=build,
                                 species=species, log=log)
        panel = manhattan_panel(data, sig_level=sig_level, suggestive_level=suggestive_level)
        fig, _ = compose(Stack([replace(panel, aspect=ASPECT)], data.coord), st)
    return fig


__all__ = ["ASPECT", "HEADROOM", "ManhattanData", "draw_manhattan", "plot_manhattan", "prepare_manhattan",
           "study_rows", "y_limits"]

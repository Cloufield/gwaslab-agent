"""Arc figure: cis contacts of a BEDPE file (loops, promoter-capture Hi-C) over a region.

``plot_arc`` is the L3 function behind ``gl.plot_arc``; the op reads the file
(``gwaslab_agent.io.formats.tracks.read_arcs``) and prepares it
(``gwaslab_agent.viz.prepare.tracks.arcs_table``).
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd

from gwaslab_agent.viz.plots.panels import plot_panels, single_panel
from gwaslab_agent.viz.themes import Style

RegionTuple = Tuple[int, int, int]


def plot_arc(
    arcs: pd.DataFrame,
    region: RegionTuple,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    variant_positions: Optional[Sequence[float]] = None,
):
    """Draw contacts (``start1, end1, start2, end2, height, score``) as arcs over ``region``.

    Arcs coloured by score (``score`` not NaN) get a colour bar of the raw score range.

    Returns
    -------
    matplotlib.figure.Figure
    """
    return plot_panels([single_panel("arcs", arcs)], region, style, style_overrides,
                       variant_positions=variant_positions)

"""Single track figure: one GTF/BED/bigBed feature track or one bigWig signal over a region.

``plot_track`` is the L3 function behind ``gl.plot_track``; the op reads the file
(``gwaslab_agent.io.formats.tracks.read_track``) and prepares it (``gwaslab_agent.viz.prepare.tracks``).
"""

from typing import Any, Mapping, Optional, Sequence, Tuple, Union

import matplotlib.pyplot as plt
import pandas as pd

from gwaslab_agent.viz.plots.panels import plot_panels, single_panel
from gwaslab_agent.viz.themes import Style

RegionTuple = Tuple[int, int, int]


def plot_track(
    data: pd.DataFrame,
    region: RegionTuple,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    ylabel: Optional[str] = None,
    variant_positions: Optional[Sequence[float]] = None,
):
    """Draw one prepared track over ``region``.

    Parameters
    ----------
    data : pandas.DataFrame
        A signal table (``x, value``; ``prepare.tracks.track_signal``) drawn by the
        ``signal_track`` layer, or a feature table (``name, start, end, ..., row``;
        ``prepare.tracks.track_features``) drawn by ``feature_track``.
    region : tuple
        ``(chromosome, start, end)``.
    style, style_overrides
        Theme and dotted overrides (section ``tracks``).
    ylabel : str, optional
        Track name on the y axis.
    variant_positions : sequence of float, optional
        bp positions marked by vertical lines.

    Returns
    -------
    matplotlib.figure.Figure
    """
    layer = "signal_track" if "value" in data.columns else "feature_track"
    panel = single_panel(layer, data, ylabel=ylabel)
    return plot_panels([panel], region, style, style_overrides, variant_positions=variant_positions)


# --------------------------------------------------------------------------- v4 helpers
# Used by the v4 regional plot (plots/regional.py) until plot_region is rebuilt (§8 step 8b.2).


def _ylim_pad_data(
    ax: plt.Axes,
    fig: plt.Figure,
    pad_points: float = 2.0,
    renderer=None,
) -> float:
    """Convert a vertical padding (points) to data-axis units.
"""
    if renderer is None:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
    bbox = ax.get_window_extent(renderer)
    inv = ax.transData.inverted()
    cx = 0.5 * (bbox.x0 + bbox.x1)
    cy = 0.5 * (bbox.y0 + bbox.y1)
    _, y0 = inv.transform((cx, cy))
    _, y1 = inv.transform((cx, cy + pad_points))
    return abs(y1 - y0)

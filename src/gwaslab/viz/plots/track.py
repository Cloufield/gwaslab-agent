"""Single track figure: one GTF/BED/bigBed feature track or one bigWig signal over a region.

``plot_track`` is the L3 function behind ``gl.plot_track``; the op reads the file
(``gwaslab.io.formats.tracks.read_track``) and prepares it (``gwaslab.viz.prepare.tracks``).
"""

from typing import Any, List, Mapping, Optional, Sequence, Tuple, Union

import matplotlib.pyplot as plt
import pandas as pd
from adjustText import adjust_text

from gwaslab.viz.plots.panels import plot_panels, single_panel
from gwaslab.viz.themes import Style

RegionTuple = Tuple[int, int, int]


def plot_track(
    data: pd.DataFrame,
    region: RegionTuple,
    style: Union[str, Style] = "academic",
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

_MIDDLE_LABEL_ADJUST_KW = dict(
    autoalign=False,
    only_move={'points': 'x', 'text': 'x', 'objects': 'x'},
    precision=0,
    force_text=(0.1, 0),
    expand_text=(1, 1),
    expand_objects=(1, 1),
    expand_points=(1, 1),
    va="center",
    ha='center',
    avoid_points=False,
    lim=1000,
)


def _adjust_middle_track_labels(texts: List[plt.Text], ax: plt.Axes) -> None:
    """Spread overlapping middle labels horizontally; keep vertical taf offset.
"""
    if not texts:
        return
    label_y = [t.get_position()[1] for t in texts]
    adjust_text(texts, ax=ax, **_MIDDLE_LABEL_ADJUST_KW)
    for text_obj, y in zip(texts, label_y):
        text_obj.set_y(y)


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


def _expand_ylim_for_gene_labels(
    ax: plt.Axes,
    fig: plt.Figure,
    label_texts: List[plt.Text],
    ymin_floor: float,
    ymax_floor: float,
    pad_points: float = 4.0,
) -> None:
    """Expand ylim so gene-name labels are fully inside the panel.
"""
    ymin, ymax = ymin_floor, ymax_floor
    if not label_texts:
        ax.set_ylim(ymin, ymax)
        return

    # Two passes: bbox can grow after ylim is widened (labels were clipped).
    for _ in range(2):
        ax.set_ylim(ymin, ymax)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        inv = ax.transData.inverted()
        pad = _ylim_pad_data(ax, fig, pad_points, renderer=renderer)
        ymin_next, ymax_next = ymin_floor, ymax_floor
        for text in label_texts:
            if not text.get_text().strip():
                continue
            bb = text.get_window_extent(renderer).transformed(inv)
            ymin_next = min(ymin_next, bb.y0 - pad)
            ymax_next = max(ymax_next, bb.y1 + pad)
        ymin, ymax = ymin_next, ymax_next

    ax.set_ylim(ymin, ymax)

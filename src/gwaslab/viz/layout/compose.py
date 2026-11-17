"""One vertical stack of panels on one x coordinate (ARCHITECTURE.md §3 L3 viz, rule 8).

Every genomic figure is drawn here: Manhattan, Miami, regional, stacked (genome-wide and
regional) and ``plot_panels`` layouts. :func:`compose`

1. creates the axes (a new figure, or a GridSpec cell of an existing one), sharing x;
2. sets the x axis from the coordinate (``gwaslab.viz.coords``) *before* drawing, so
   layers that place text in display space (lead labels) see the final x range; tick
   labels and the x title appear on one panel only (the bottom one by default);
3. draws each :class:`~gwaslab.viz.layout.panel.Panel` (layers, then its draw step);
4. draws the figure-wide vertical lines on every panel with ``marks=True``;
5. aligns the y-axis titles and adds panel letters when asked.

The gap between panels leaves room for the labels drawn above them (:func:`label_hspace`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, List, Optional, Sequence

import numpy as np

from gwaslab.viz.coords.genome import GLYPH_WIDTH
from gwaslab.viz.layout.figure import add_panel_labels, figure_size, make_figure
from gwaslab.viz.layout.panel import Panel, draw_panel
from gwaslab.viz.themes import Style


@dataclass
class Stack:
    """Panels drawn top to bottom on one coordinate.

    Attributes
    ----------
    panels : sequence of Panel
    coord : Coordinate
        ``GenomeCoord`` or ``RegionCoord`` (any object with ``decorate``).
    aspect : float, optional
        Default height / width of the figure (the theme's ``figure.height`` /
        ``figure.aspect`` win).
    hspace : float, optional
        Gap between panels; room for the panels' labels, else ``figure.panel_hspace``.
    marks : callable, optional
        ``marks(ax)`` draws the figure-wide vertical lines on each panel with ``marks=True``.
    xaxis_panel : int
        Panel carrying the x tick labels (``-1``: bottom; Miami: ``0``).
    xlabel : bool
        Draw the x title (``Chromosome``, ``Chromosome 7 (Mb)``).
    panel_letters : bool
        Label panels a, b, ... (``font.panel_labels``).
    """

    panels: Sequence[Panel]
    coord: Any
    aspect: Optional[float] = None
    hspace: Optional[float] = None
    marks: Optional[Callable[[Any], None]] = None
    xaxis_panel: int = -1
    xlabel: bool = True
    panel_letters: bool = False


def label_hspace(style: Style, labels: Sequence[str], aspect: Optional[float], n_panels: int) -> Optional[float]:
    """Grid ``hspace`` leaving room above each panel for its labels.

    Labels sit on a row at the top of their panel (layer ``labels``), rotated by
    ``labels.rotation``; the space is the height of the longest one (``GLYPH_WIDTH`` em per
    character), as a fraction of a panel's height. ``None`` (the theme's
    ``figure.panel_hspace``) without labels.
    """
    from gwaslab.viz.layers.labels import LINE_HEIGHT

    if not labels:
        return None
    fs = float(style["labels.fontsize"])
    angle = np.deg2rad(float(style["labels.rotation"]))
    text = max(len(t) for t in labels) * GLYPH_WIDTH * fs
    height_pt = text * abs(np.sin(angle)) + LINE_HEIGHT * fs * (1 + abs(np.cos(angle)))
    panel_pt = figure_size(style, aspect=aspect)[1] * 72.0 / n_panels
    return max(float(style["figure.panel_hspace"]), height_pt / panel_pt)


def _axes_in_cell(cell, ratios: Sequence[float], hspace: Optional[float], style: Style):
    fig = cell.get_gridspec().figure
    grid = cell.subgridspec(len(ratios), 1, height_ratios=ratios,
                            hspace=style["figure.panel_hspace"] if hspace is None else hspace)
    axes: List = []
    for r in range(len(ratios)):
        axes.append(fig.add_subplot(grid[r, 0], sharex=axes[0] if axes else None))
    return fig, axes


def compose(stack: Stack, style: Style, *, cell=None):
    """Draw ``stack``; call inside :func:`gwaslab.viz.themes.style_context`.

    Parameters
    ----------
    stack : Stack
    style : Style
    cell : matplotlib.gridspec.SubplotSpec, optional
        Place the stack in this cell of an existing figure instead of a new figure.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
        One per panel, top to bottom.
    """
    panels = list(stack.panels)
    if not panels:
        raise ValueError("compose needs at least one panel")
    ratios = [p.height_ratio for p in panels]
    hspace = stack.hspace
    if hspace is None:
        hspace = label_hspace(style, [t for p in panels for t in p.labels], stack.aspect, len(panels))
    if cell is None:
        fig, axes = make_figure(style, height_ratios=ratios, aspect=stack.aspect, sharex=True, hspace=hspace)
    else:
        fig, axes = _axes_in_cell(cell, ratios, hspace, style)
    tick_axis = range(len(axes))[stack.xaxis_panel]
    # the tick-label panel last: the shared x keeps its tick labels
    for i in [j for j in range(len(axes)) if j != tick_axis] + [tick_axis]:
        stack.coord.decorate(axes[i], fontsize=style["font.size"], show_labels=i == tick_axis,
                             xlabel=stack.xlabel)
    for ax, panel in zip(axes, panels):
        draw_panel(ax, panel, style)
        if stack.marks is not None and panel.marks:
            stack.marks(ax)
    if len(axes) > 1:
        fig.align_ylabels(axes)
    if stack.panel_letters:
        add_panel_labels(axes, style)
    return fig, axes


__all__ = ["Stack", "compose", "label_hspace"]

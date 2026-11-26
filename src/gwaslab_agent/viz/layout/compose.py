"""The panel core: every multi-panel figure is a grid of panels (ARCHITECTURE.md §3 L3 viz,
rule 8).

A :class:`Grid` is rows x columns of :class:`~gwaslab_agent.viz.layout.panel.Panel` (a cell may
be empty). Panels in one column share x; a :class:`Column` names that x coordinate
(``gwaslab_agent.viz.coords``: genome, region) or none, when its panels set their own x (a QQ
panel beside a Manhattan panel). Panels in one row that show the same y range are given the
same :class:`~gwaslab_agent.viz.coords.yaxis.YAxis` by the plot that builds them. A
:class:`Stack` is the one-column grid: Manhattan, Miami, regional, stacked and
``plot_panels`` figures. :func:`compose_grid` (and :func:`compose` for a stack)

1. creates the axes (a new figure, or a GridSpec cell of an existing one), sharing x down
   each column;
2. sets each column's x axis from its coordinate *before* drawing, so layers that place
   text in display space (lead labels) see the final x range; tick labels and the x title
   appear on one panel per column only (the bottom one by default);
3. draws each panel (layers, then its draw step), row by row;
   Panels in a row with a row coordinate (:class:`~gwaslab_agent.viz.coords.category.CategoryCoord`)
   share its y scale, set before and after drawing;
4. draws the figure-wide vertical lines on every panel with ``marks=True`` in a column
   with a coordinate;
5. aligns the y-axis titles down each column and adds panel letters when asked.

Size: a plot gives the figure's height / width (``aspect``), or its panels declare their own
(:attr:`Panel.aspect`). With no figure aspect and a declared panel in every row, a row's
height is the largest ``panel.aspect`` x column share of the width in it; the rows' heights
are the height ratios and their sum is the figure aspect (:func:`panel_sizes`).

The gap between rows leaves room for the labels drawn above the panels below the top row
(:func:`label_hspace`); the top row's labels sit in the top margin.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, List, Optional, Sequence, Tuple

import numpy as np

from gwaslab_agent.viz.coords.genome import GLYPH_WIDTH
from gwaslab_agent.viz.layout.figure import add_panel_labels, check_ratios, figure_size
from gwaslab_agent.viz.layout.keys import place_keys
from gwaslab_agent.viz.layout.panel import Panel, draw_panel
from gwaslab_agent.viz.themes import Style


@dataclass
class Stack:
    """Panels drawn top to bottom on one coordinate: the one-column :class:`Grid`.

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

    Panels with a ``side`` panel put it in a second column (``figure.side_ratio`` :
    1 wide, ``figure.side_wspace`` apart), on its own x shared down that column; rows without one leave the
    cell empty, so the main column keeps one width.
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
    from gwaslab_agent.viz.layers.labels import LINE_HEIGHT

    if not labels:
        return None
    fs = float(style["labels.fontsize"])
    angle = np.deg2rad(float(style["labels.rotation"]))
    text = max(len(t) for t in labels) * GLYPH_WIDTH * fs
    height_pt = text * abs(np.sin(angle)) + LINE_HEIGHT * fs * (1 + abs(np.cos(angle)))
    panel_pt = figure_size(style, aspect=aspect)[1] * 72.0 / n_panels
    return max(float(style["figure.panel_hspace"]), height_pt / panel_pt)


@dataclass
class Column:
    """One grid column.

    Attributes
    ----------
    coord : Coordinate, optional
        Shared x coordinate (any object with ``decorate``); ``None``: each panel sets its own x.
    width_ratio : float
    xaxis_panel : int
        Panel carrying the x tick labels, counted over the column's non-empty cells
        (``-1``: bottom; Miami: ``0``).
    xlabel : bool
        Draw the x title (``Chromosome``, ``Chromosome 7 (Mb)``).
    shared : bool
        Panels of the column share x (default). False for a column of unrelated panels
        (one histogram per covariate): each keeps its own x, tick labels and title.
    """

    coord: Any = None
    width_ratio: float = 1.0
    xaxis_panel: int = -1
    xlabel: bool = True
    shared: bool = True


@dataclass
class Grid:
    """Rows of panels in columns.

    Attributes
    ----------
    rows : sequence of sequence of Panel or None
        One entry per column in every row; ``None`` leaves the cell empty. A row's height
        ratio is the largest ``height_ratio`` of its panels.
    columns : sequence of Column
    aspect : float, optional
        Default height / width of the figure (the theme's ``figure.height`` /
        ``figure.aspect`` win).
    hspace, wspace : float, optional
        Gaps between rows / columns; ``hspace`` defaults to room for the panels' labels,
        else ``figure.panel_hspace``.
    marks : callable, optional
        ``marks(ax)`` draws the figure-wide vertical lines on each panel with ``marks=True``.
    panel_letters : bool
        Label panels a, b, ... row by row (``font.panel_labels``).
    row_coords : sequence of CategoryCoord or None, optional
        One per row: panels of a row with a coordinate share its y scale
        (:class:`~gwaslab_agent.viz.coords.category.CategoryCoord`); the first panel carries the
        category names, the others no y axis.
    margins : tuple of float, optional
        ``(left, right, bottom, top)`` of the grid in figure fractions, for a figure whose
        panels fill it (the phenogram); matplotlib's subplot margins otherwise. Ignored when
        the grid is placed in a cell of another figure.
    """

    rows: Sequence[Sequence[Optional[Panel]]]
    columns: Sequence[Column]
    aspect: Optional[float] = None
    hspace: Optional[float] = None
    wspace: Optional[float] = None
    marks: Optional[Callable[[Any], None]] = None
    panel_letters: bool = False
    row_coords: Optional[Sequence[Any]] = None
    margins: Optional[Tuple[float, float, float, float]] = None

    def row_coord(self, r: int):
        return self.row_coords[r] if self.row_coords is not None else None


def panel_sizes(grid: Grid) -> Optional[List[float]]:
    """Row heights (as fractions of the figure width) from the panels' ``aspect``, or ``None``
    when a row has no panel declaring one."""
    widths = [c.width_ratio for c in grid.columns]
    total = float(sum(widths))
    heights = []
    for row in grid.rows:
        own = [p.aspect * widths[c] / total for c, p in enumerate(row) if p is not None and p.aspect is not None]
        if not own:
            return None
        heights.append(max(own))
    return heights


def _grid_axes(grid: Grid, ratios: Sequence[float], hspace: Optional[float], style: Style, cell,
               aspect: Optional[float]):
    """Axes for the non-empty cells (``None`` elsewhere), sharing x down each column."""
    from matplotlib.figure import Figure

    nrows, ncols = len(ratios), len(grid.columns)
    widths = [c.width_ratio for c in grid.columns] if ncols > 1 else None
    check_ratios("panel height ratios", list(ratios))
    check_ratios("column width ratios", widths)
    hspace = style["figure.panel_hspace"] if hspace is None else hspace
    if cell is None:
        fig = Figure(figsize=figure_size(style, aspect=aspect))
        margins = dict(zip(("left", "right", "bottom", "top"), grid.margins)) if grid.margins else {}
        spec = fig.add_gridspec(nrows, ncols, height_ratios=ratios, width_ratios=widths, hspace=hspace,
                                wspace=grid.wspace, **margins)
    else:
        fig = cell.get_gridspec().figure
        spec = cell.subgridspec(nrows, ncols, height_ratios=ratios, width_ratios=widths, hspace=hspace,
                                wspace=grid.wspace)
    axes: List[List] = [[None] * ncols for _ in range(nrows)]
    first: List = [None] * ncols
    for r, row in enumerate(grid.rows):
        row_first = None
        for c, panel in enumerate(row):
            if panel is not None:
                sharey = row_first if grid.row_coord(r) is not None else None
                sharex = first[c] if grid.columns[c].shared else None
                axes[r][c] = fig.add_subplot(spec[r, c], sharex=sharex, sharey=sharey)
                first[c] = first[c] or axes[r][c]
                row_first = row_first or axes[r][c]
    return fig, axes


def compose_grid(grid: Grid, style: Style, *, cell=None):
    """Draw ``grid``; call inside :func:`gwaslab_agent.viz.themes.style_context`.

    Parameters
    ----------
    grid : Grid
    style : Style
    cell : matplotlib.gridspec.SubplotSpec, optional
        Place the grid in this cell of an existing figure instead of a new figure.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of list of matplotlib.axes.Axes
        Rows of axes, ``None`` for empty cells.
    """
    rows = [list(r) for r in grid.rows]
    if not rows or not any(p is not None for r in rows for p in r):
        raise ValueError("compose needs at least one panel")
    if any(len(r) != len(grid.columns) for r in rows):
        raise ValueError(f"every grid row needs {len(grid.columns)} cells (one per column)")
    if grid.row_coords is not None and len(grid.row_coords) != len(rows):
        raise ValueError(f"row_coords needs {len(rows)} entries (one per row)")
    ratios = [max(p.height_ratio for p in r if p is not None) if any(p is not None for p in r) else 1.0
              for r in rows]
    aspect = grid.aspect
    sized = panel_sizes(grid) if aspect is None else None
    if sized is not None:  # the panels' own sizes
        ratios, aspect = sized, float(sum(sized))
    hspace = grid.hspace
    if hspace is None:
        # labels above the top row go in the top margin; only lower rows need a gap for theirs
        below = [t for r in rows[1:] for p in r if p is not None for t in p.labels]
        hspace = label_hspace(style, below, aspect, len(rows))
    fig, axes = _grid_axes(grid, ratios, hspace, style, cell, aspect)
    for c, column in enumerate(grid.columns):
        if column.coord is None:
            continue
        cells = [axes[r][c] for r in range(len(rows)) if axes[r][c] is not None]
        tick_axis = range(len(cells))[column.xaxis_panel]
        # the tick-label panel last: the shared x keeps its tick labels
        for i in [j for j in range(len(cells)) if j != tick_axis] + [tick_axis]:
            column.coord.decorate(cells[i], fontsize=style["font.size"], show_labels=i == tick_axis,
                                  xlabel=column.xlabel)
    def decorate_row(r: int) -> None:
        coord = grid.row_coord(r)
        if coord is not None:
            cells = [a for a in axes[r] if a is not None]
            for i, ax in enumerate(cells):
                coord.decorate_y(ax, show_labels=i == 0)

    for r, row in enumerate(rows):
        decorate_row(r)  # before drawing: layers placed in points see the final y range
        for c, panel in enumerate(row):
            if panel is None:
                continue
            draw_panel(axes[r][c], panel, style)
            if grid.marks is not None and panel.marks and grid.columns[c].coord is not None:
                grid.marks(axes[r][c])
        decorate_row(r)
    for c, column in enumerate(grid.columns):
        cells = [axes[r][c] for r in range(len(rows)) if axes[r][c] is not None]
        if len(cells) > 1:
            fig.align_ylabels(cells)
            if column.coord is None and column.shared:  # one shared x: tick labels and title on the bottom panel only
                for ax in cells[:-1]:
                    ax.tick_params(axis="x", labelbottom=False)
                    ax.set_xlabel("")
    if grid.panel_letters:
        add_panel_labels([a for r in axes for a in r if a is not None], style)
    place_keys(fig, rows, axes, style)
    fig._gwaslab_primary = [r[0] for r in axes if r[0] is not None]  # main panels (layout.titles)
    return fig, axes


def compose(stack: Stack, style: Style, *, cell=None):
    """Draw ``stack`` (a one-column :class:`Grid`); call inside
    :func:`gwaslab_agent.viz.themes.style_context`.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
        One per panel, top to bottom.
    """
    main = Column(stack.coord, xaxis_panel=stack.xaxis_panel, xlabel=stack.xlabel)
    if any(p.side is not None for p in stack.panels):
        columns, rows = [main, Column(None)], [[p, p.side] for p in stack.panels]
        main.width_ratio = float(style["figure.side_ratio"])  # main : side (Manhattan : QQ)
        wspace = float(style["figure.side_wspace"])
    else:
        columns, rows, wspace = [main], [[p] for p in stack.panels], None
    grid = Grid(rows=rows, columns=columns, aspect=stack.aspect, hspace=stack.hspace, wspace=wspace,
                marks=stack.marks, panel_letters=stack.panel_letters)
    fig, axes = compose_grid(grid, style, cell=cell)
    return fig, [r[0] for r in axes]


__all__ = ["Column", "Grid", "Stack", "compose", "compose_grid",
           "label_hspace", "panel_sizes"]

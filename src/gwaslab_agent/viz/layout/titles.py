"""Figure title and axis titles given by the user (ARCHITECTURE.md §3 L3 viz, rule 8).

Every plot op takes ``title``, ``xlabel`` and ``ylabel`` and passes them to
:func:`label_figure` once the figure is drawn, so the placement is one rule for every plot:

- ``title`` sits above everything drawn (labels above the panels included), left-aligned
  with the leftmost text of the figure, in ``font.title_size``;
- ``xlabel`` replaces the x title of the main panels (the one panel that shows it);
- ``ylabel`` replaces the y title of every main panel that has one (not a gene track); in
  a multi-line title (a study name over ``-log10(P)``) it replaces the last line, so the
  study names stay.

Main panels are the first column of a panel-core grid (``compose_grid`` records them),
else the figure's first axes.
"""

from __future__ import annotations

from typing import List, Optional

from gwaslab_agent.viz.themes import Style, style_context

#: Gap between the top of the drawing and the title, in title font sizes.
TITLE_GAP_EM = 0.5


def main_axes(fig) -> List:
    """The figure's main panels: the grid's first column, else its first axes."""
    primary = getattr(fig, "_gwaslab_primary", None)
    return list(primary) if primary else fig.axes[:1]


def _replace_last_line(text: str, new: str) -> str:
    lines = text.split("\n")
    return "\n".join(lines[:-1] + [new]) if len(lines) > 1 else new


def label_figure(fig, style: Style, *, title: Optional[str] = None, xlabel: Optional[str] = None,
                 ylabel: Optional[str] = None):
    """Set the user's figure title and axis titles on ``fig`` and return it."""
    axes = main_axes(fig)
    if not axes:
        return fig
    if ylabel is not None:
        titled = [ax for ax in axes if ax.yaxis.label.get_text()]
        for ax in titled:
            ax.yaxis.label.set_text(_replace_last_line(ax.yaxis.label.get_text(), ylabel))
        if not titled:
            axes[0].set_ylabel(ylabel)
    if xlabel is not None:
        shown = [ax for ax in axes if ax.xaxis.label.get_text()]
        for ax in shown or axes[-1:]:
            if ax.xaxis.label.get_text():
                ax.xaxis.label.set_text(xlabel)
            else:
                ax.set_xlabel(xlabel)
    if title:
        _add_title(fig, style, title)
    return fig


def _add_title(fig, style: Style, title: str) -> None:
    renderer = fig._get_renderer()
    boxes = [ax.get_tightbbox(renderer) for ax in fig.axes if ax.get_visible() and ax.axison]
    boxes = [b for b in boxes if b is not None] or [ax.get_window_extent(renderer) for ax in fig.axes]
    to_fig = fig.transFigure.inverted()
    size = float(style["font.title_size"])
    gap_px = TITLE_GAP_EM * size * fig.dpi / 72.0
    x, _ = to_fig.transform((min(b.x0 for b in boxes), 0))
    _, y = to_fig.transform((0, max(b.y1 for b in boxes) + gap_px))
    with style_context(style):
        fig.text(x, y, title, ha="left", va="bottom", fontsize=size)


__all__ = ["TITLE_GAP_EM", "label_figure", "main_axes"]

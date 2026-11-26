"""Figure and grid from the style (ARCHITECTURE.md §3 L3 viz, "Visual style": Size).

Widths come from ``figure.width`` (``single`` 89 mm, ``onehalf`` 120 mm, ``double``
183 mm, or a number of mm); the height from ``figure.height`` (mm), else
``figure.aspect``, else the plot's own aspect. No free inch sizes.

Figures are ``matplotlib.figure.Figure`` objects, not pyplot-managed ones: nothing is
registered in pyplot's global figure list, so plot ops leak nothing and need no
``plt.close``. Jupyter still displays a returned Figure.
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple, Union

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.themes import FIGURE_WIDTHS_MM, Style

MM_PER_INCH = 25.4


def mm_to_inch(mm: float) -> float:
    return float(mm) / MM_PER_INCH


def width_mm(width: Union[str, float, int]) -> float:
    """Figure width in mm from a width keyword or a number of mm."""
    if isinstance(width, str):
        try:
            return FIGURE_WIDTHS_MM[width]
        except KeyError:
            raise UsageError(f"figure.width must be one of {', '.join(FIGURE_WIDTHS_MM)} or mm; "
                             f"got {width!r}") from None
    return float(width)


def figure_size(style: Style, aspect: Optional[float] = None) -> Tuple[float, float]:
    """Figure size in inches ``(width, height)``.

    Parameters
    ----------
    style : Style
        Resolved style (``figure.width``, ``figure.height``, ``figure.aspect``).
    aspect : float, optional
        The plot's default height / width, used when the style sets neither
        ``figure.height`` nor ``figure.aspect``. Defaults to 0.5.

    Returns
    -------
    tuple of float
    """
    w = width_mm(style["figure.width"])
    if style["figure.height"] is not None:
        h = float(style["figure.height"])
    else:
        a = style["figure.aspect"] if style["figure.aspect"] is not None else (aspect if aspect is not None else 0.5)
        h = w * float(a)
    return mm_to_inch(w), mm_to_inch(h)


def check_ratios(name: str, ratios: Optional[Sequence[float]]) -> None:
    """Raise :class:`UsageError` unless every value of ``ratios`` is a positive finite number."""
    if ratios is None:
        return
    import math
    from numbers import Real

    bad = [r for r in ratios if isinstance(r, bool) or not isinstance(r, Real) or not math.isfinite(r) or r <= 0]
    if bad:
        raise UsageError(f"{name} must be positive numbers; got {list(ratios)!r}")


def make_figure(
    style: Style,
    *,
    nrows: Optional[int] = None,
    ncols: int = 1,
    height_ratios: Optional[Sequence[float]] = None,
    width_ratios: Optional[Sequence[float]] = None,
    aspect: Optional[float] = None,
    sharex: bool = False,
    hspace: Optional[float] = None,
    wspace: Optional[float] = None,
):
    """Create a figure and a grid of axes sized by the style.

    Call it inside :func:`gwaslab_agent.viz.themes.style_context` so the axes pick up the
    theme's rcParams.

    Parameters
    ----------
    style : Style
    nrows : int, optional
        Rows; ``len(height_ratios)`` or 1 when omitted.
    ncols : int
    height_ratios, width_ratios : sequence of float, optional
    aspect : float, optional
        The plot's default height / width (see :func:`figure_size`).
    sharex : bool
        Share the x axis down each column (stacked panels on one genome axis).
    hspace, wspace : float, optional
        Grid spacing; ``hspace`` defaults to ``figure.panel_hspace``.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
        Row-major.
    """
    from matplotlib.figure import Figure

    if nrows is None:
        nrows = len(height_ratios) if height_ratios is not None else 1
    if height_ratios is not None and len(height_ratios) != nrows:
        raise UsageError(f"height_ratios has {len(height_ratios)} values for {nrows} rows")
    if width_ratios is not None and len(width_ratios) != ncols:
        raise UsageError(f"width_ratios has {len(width_ratios)} values for {ncols} columns")
    check_ratios("height_ratios", height_ratios)
    check_ratios("width_ratios", width_ratios)
    fig = Figure(figsize=figure_size(style, aspect=aspect))
    grid = fig.add_gridspec(nrows, ncols, height_ratios=height_ratios, width_ratios=width_ratios,
                            hspace=style["figure.panel_hspace"] if hspace is None else hspace,
                            wspace=wspace)
    axes: List = []
    for r in range(nrows):
        for c in range(ncols):
            share = axes[c] if (sharex and r > 0) else None
            axes.append(fig.add_subplot(grid[r, c], sharex=share))
    return fig, axes


def add_panel_labels(axes: Sequence, style: Style) -> None:
    """Label panels ``a``, ``b``, ... (``font.panel_labels``) at the top-left of each axes."""
    case = style["font.panel_labels"]
    if case == "none":
        return
    for i, ax in enumerate(axes):
        letter = chr(ord("a") + i)
        ax.text(0.0, 1.0, letter.upper() if case == "upper" else letter, transform=ax.transAxes,
                ha="right", va="bottom", fontsize=style["font.panel_label_size"],
                fontweight=style["font.panel_label_weight"])

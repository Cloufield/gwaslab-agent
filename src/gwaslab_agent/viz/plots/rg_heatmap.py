"""Genetic-correlation heatmap (``plot_rg``).

L3 plot: prepare (:mod:`gwaslab_agent.viz.prepare.rg`) -> layer ``heatmap`` (diverging scale
from ``diverging.colors``) -> layout. Op: :func:`gwaslab_agent.api.viz.plot_rg`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.layers.heatmap import cell_grid, diverging_cmap, heatmap
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.prepare.rg import STAR_RULES, rg_cells
from gwaslab_agent.viz.themes import Style, resolve_style, style_context


def heatmap_section(st: Style) -> Dict[str, Any]:
    """Style section of the ``heatmap`` layer (shared with the association heatmap)."""
    return {**st.section("diverging"), "missing_color": st["thresholds.color"], "linewidth": st["axes.linewidth"],
            "fontsize": st["font.size"], "text_color": st["labels.color"], **st.section("heatmap")}


def add_colorbar(fig: Any, ax: Any, st: Style, *, vmin: float, vmax: float, label: str) -> None:
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    cb = fig.colorbar(ScalarMappable(norm=Normalize(vmin=vmin, vmax=vmax), cmap=diverging_cmap(st["diverging.colors"])),
                      ax=ax, shrink=0.8)
    cb.set_label(label)
    cb.ax.set_gid("gl-key:colorbar")
    cb.outline.set_linewidth(st["axes.linewidth"])


SHOW_RG = ("none", "upper", "all")
#: Width of a bold digit, in font sizes, and the share of a cell a value may fill.
CHAR_EM = 0.62
VALUE_FILL = 0.9


def cell_points(ax: Any, nx: int, ny: int) -> float:
    """Side of one cell in points, after the equal aspect is applied."""
    ax.apply_aspect()
    pos = ax.get_position()
    w, h = ax.figure.get_size_inches()
    return min(pos.width * w * 72.0 / nx, pos.height * h * 72.0 / ny)


def plot_rg(table: pd.DataFrame, *, p1: str = "p1", p2: str = "p2", rg: str = "rg", p: str = "p",
            sig_level: float = 0.05, correction: str = "fdr", show_rg: str = "none",
            stars: Sequence[str] = STAR_RULES, order: Optional[Sequence[str]] = None,
            style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw the rg matrix: colour = rg, cell size = significance, stars = significance rules.

    Parameters
    ----------
    table : DataFrame
        LDSC rg results, one row per trait pair.
    p1, p2, rg, p : str
        Column names.
    sig_level : float
        Significance level for stars and full-size cells.
    correction : {"fdr", "bonferroni", "none"}
        P correction deciding the cell size.
    show_rg : {"none", "upper", "all"}
        Where rg values are written, in their scale colour, instead of squares: nowhere;
        the upper triangle (squares with stars below the diagonal; needs a square matrix,
        e.g. from ``order``); every off-diagonal cell (stars after the value).
    stars : sequence of str
        Star rules: the k-th correction passed at ``sig_level`` gives k stars.
    order : sequence of str, optional
        Traits of both axes (see :func:`gwaslab_agent.viz.prepare.rg.rg_cells`).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if show_rg not in SHOW_RG:
        raise UsageError(f"show_rg must be one of {', '.join(SHOW_RG)}; got {show_rg!r}")
    st = resolve_style(style, style_overrides)
    cells = rg_cells(table, p1=p1, p2=p2, rg=rg, p=p, sig_level=sig_level, correction=correction, order=order,
                     stars=stars)
    nx, ny = int(cells["x"].max()) + 1, int(cells["y"].max()) + 1
    if show_rg == "upper" and list(dict.fromkeys(cells["ROW_TRAIT"])) != list(dict.fromkeys(cells["COL_TRAIT"])):
        raise UsageError("show_rg='upper' needs the same traits on both axes; pass order=[...]")
    value_cells = cells["TRIANGLE"].eq("upper") if show_rg == "upper" else (
        cells["TRIANGLE"].ne("diagonal") if show_rg == "all" else pd.Series(False, index=cells.index))
    rg_text = [f"{v:.2f}" if pd.notna(v) else "" for v in cells["RG"]]
    cells["SQUARE"] = ~value_cells
    cells["TEXT"] = cells["STARS"]
    cells.loc[value_cells, "TEXT"] = [rg_text[i] + (cells["STARS"].iat[i] if show_rg == "all" else "")
                                      for i in range(len(cells)) if value_cells.iat[i]]
    sec = heatmap_section(st)
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=min(1.5, max(0.6, ny / (nx + 1.5))))
        cols = cells.drop_duplicates("x").sort_values("x")
        rows = cells.drop_duplicates("y").sort_values("y")
        ax.xaxis.tick_top()
        ax.set_xticks(cols["x"].to_numpy(), cols["COL_TRAIT"].tolist(), rotation=45, ha="left")
        ax.set_yticks(rows["y"].to_numpy(), rows["ROW_TRAIT"].tolist())
        ax.set_xlim(-0.5, nx - 0.5)
        ax.set_ylim(-0.5, ny - 0.5)
        ax.set_aspect("equal")
        for side in ("left", "bottom", "top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=0)
        heatmap(ax, cells.loc[~value_cells], sec, value="RG", size="SIZE", text="TEXT")
        if value_cells.any():
            longest = max(len(s) - 0.4 * s.count("*") for s in cells.loc[value_cells, "TEXT"])  # stars are narrow
            fit = {**sec, "fontsize": min(sec["fontsize"], VALUE_FILL * cell_points(ax, nx, ny) / (CHAR_EM * longest))}
            heatmap(ax, cells.loc[value_cells], fit, value="RG", text="TEXT", square="SQUARE", text_color="value")
        cell_grid(ax, nx, ny, sec)
        add_colorbar(fig, ax, st, vmin=-1, vmax=1, label="Genetic correlation")
    return fig

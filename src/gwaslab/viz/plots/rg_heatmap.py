"""Genetic-correlation heatmap (``plot_rg``).

L3 plot: prepare (:mod:`gwaslab.viz.prepare.rg`) -> layer ``heatmap`` (diverging scale
from ``diverging.colors``) -> layout. Op: :func:`gwaslab.api.viz.plot_rg`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd

from gwaslab.viz.layers.heatmap import diverging_cmap, heatmap
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.rg import rg_cells
from gwaslab.viz.themes import Style, resolve_style, style_context


def heatmap_section(st: Style) -> Dict[str, Any]:
    """Style section of the ``heatmap`` layer (shared with the association heatmap)."""
    return {**st.section("diverging"), "missing_color": st["thresholds.color"], "linewidth": st["axes.linewidth"],
            "fontsize": st["font.size"], "text_color": st["labels.color"]}


def add_colorbar(fig: Any, ax: Any, st: Style, *, vmin: float, vmax: float, label: str) -> None:
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    cb = fig.colorbar(ScalarMappable(norm=Normalize(vmin=vmin, vmax=vmax), cmap=diverging_cmap(st["diverging.colors"])),
                      ax=ax, shrink=0.8)
    cb.set_label(label)
    cb.outline.set_linewidth(st["axes.linewidth"])


def plot_rg(table: pd.DataFrame, *, p1: str = "p1", p2: str = "p2", rg: str = "rg", p: str = "p",
            sig_level: float = 0.05, correction: str = "fdr", show_rg: bool = False,
            order: Optional[Sequence[str]] = None,
            style: Union[str, Style] = "academic", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw the rg matrix: colour = rg, cell size = significance, stars = raw/FDR/Bonferroni.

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
    show_rg : bool
        Write the rg value in each cell instead of the stars.
    order : sequence of str, optional
        Trait order of both axes (see :func:`gwaslab.viz.prepare.rg.rg_cells`).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    cells = rg_cells(table, p1=p1, p2=p2, rg=rg, p=p, sig_level=sig_level, correction=correction, order=order)
    if show_rg:
        cells["TEXT"] = [f"{v:.2f}" if pd.notna(v) else "" for v in cells["RG"]]
    else:
        cells["TEXT"] = cells["STARS"]
    nx, ny = int(cells["x"].max()) + 1, int(cells["y"].max()) + 1
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=min(1.5, max(0.6, ny / (nx + 1.5))))
        heatmap(ax, cells, heatmap_section(st), value="RG", size="SIZE", text="TEXT")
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
        add_colorbar(fig, ax, st, vmin=-1, vmax=1, label="Genetic correlation")
    return fig

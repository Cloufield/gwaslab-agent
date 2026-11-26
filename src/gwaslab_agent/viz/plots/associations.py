"""Heatmap of GWAS Catalog associations of lead variants across traits (``plot_associations``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.associations.association_cells`) -> layer
``heatmap`` (diverging scale, symmetric around 0) -> layout.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.layers.heatmap import heatmap
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.plots.rg_heatmap import add_colorbar, heatmap_section
from gwaslab_agent.viz.prepare.associations import association_cells
from gwaslab_agent.viz.themes import Style, resolve_style, style_context


def plot_associations(table: pd.DataFrame, *, value: str = "BETA_GCV2", show_values: bool = True,
                      style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw traits (rows) x variants (columns), coloured by the association effect.

    Parameters
    ----------
    table : DataFrame
        GCV2 association table.
    value : str
        Column mapped to colour.
    show_values : bool
        Write the value in each cell.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    cells = association_cells(table, value=value, decimals=int(st["heatmap.value_decimals"]))
    lim = float(np.nanmax(np.abs(cells["VALUE"]))) or 1.0
    # colour range: heatmap.vmin / vmax, else symmetric around 0
    vmin = -lim if st["heatmap.vmin"] is None else float(st["heatmap.vmin"])
    vmax = lim if st["heatmap.vmax"] is None else float(st["heatmap.vmax"])
    if vmin >= vmax:
        raise UsageError(f"heatmap.vmin ({vmin:g}) must be below heatmap.vmax ({vmax:g})")
    nx, ny = int(cells["x"].max()) + 1, int(cells["y"].max()) + 1
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=min(1.5, max(0.4, ny / (nx + 2))))
        heatmap(ax, cells.dropna(subset=["VALUE"]), heatmap_section(st), value="VALUE",
                text="TEXT" if show_values else None, vmin=vmin, vmax=vmax)
        cols = cells.drop_duplicates("x").sort_values("x")
        rows = cells.drop_duplicates("y").sort_values("y")
        ax.set_xticks(cols["x"].to_numpy(), cols["VARIANT"].tolist(), rotation=90)
        ax.set_yticks(rows["y"].to_numpy(), rows["TRAIT"].tolist())
        ax.set_xlim(-0.5, nx - 0.5)
        ax.set_ylim(-0.5, ny - 0.5)
        for side in ("left", "bottom", "top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=0)
        ax.set_xlabel("Variant")
        ax.set_ylabel("Trait")
        add_colorbar(fig, ax, st, vmin=vmin, vmax=vmax, label="Effect size")
    return fig

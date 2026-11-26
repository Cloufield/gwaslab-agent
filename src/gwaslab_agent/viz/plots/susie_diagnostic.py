"""SuSiE-RSS LD-consistency plot (L3): observed z against the z expected from the LD matrix.

The figure ``susieR::kriging_rss`` draws, from the ``kriging_rss`` output of
:mod:`gwaslab_agent.algorithm.finemapping.susie`: one point per variant, the line y = x, and the
variants with ``logLR > 2`` and ``|z| > 2`` (possible allele flips or LD mismatch) in the
lead colour. ``run_susie_rss`` (python backend) saves it next to the PIP table of a locus.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layers.labels import corner_text
from gwaslab_agent.viz.layers.scatter import scatter as scatter_layer
from gwaslab_agent.viz.layers.thresholds import diagonal
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

#: Default height / width of the plot.
ASPECT = 1.0
#: Legend text of the flagged variants (as in susieR).
FLAGGED = "logLR > 2 and |z| > 2"


def _draw(ax, table: pd.DataFrame, lam: float | None, style: Style) -> None:
    from gwaslab_agent.viz.layers.legend import draw_key

    flagged = (table["logLR"] > 2) & (table["z"].abs() > 2)
    pts = table.rename(columns={"condmean": "x", "z": "y"})
    scatter_layer(ax, pts.loc[~flagged], style.section("scatter"), colors=[style["chromosome.colors"][0]])
    scatter_layer(ax, pts.loc[flagged], style.section("scatter"), colors=[style["highlight.lead_color"]],
                  label=FLAGGED, zorder=3)
    values = np.concatenate([pts["x"].to_numpy(dtype=float), pts["y"].to_numpy(dtype=float)])
    lo, hi = float(np.nanmin(values)), float(np.nanmax(values))
    pad = 0.05 * max(hi - lo, 1.0)
    diagonal(ax, hi + pad, style.section("thresholds"), start=lo - pad)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlabel("Expected z")
    ax.set_ylabel("Observed z")
    if lam is not None and np.isfinite(lam):
        corner_text(ax, r"$\lambda$" + f" = {lam:.3g}", style.section("labels"))
    if flagged.any():
        handles, labels = ax.get_legend_handles_labels()
        draw_key(ax, handles, labels, name="flagged", style=style, markerscale=1.5)


def plot_susie_diagnostic(
    table: pd.DataFrame,
    *,
    lam: float | None = None,
    style: str | Style = "gwaslab",
    style_overrides: dict[str, Any] | None = None,
    log: Log | None = None,
):
    """Observed z against the z expected from the neighbours through the LD matrix.

    Parameters
    ----------
    table : DataFrame
        ``z`` (observed), ``condmean`` (expected) and ``logLR`` of each variant
        (:func:`gwaslab_agent.algorithm.finemapping.susie.kriging_rss`).
    lam : float, optional
        Estimated LD-mismatch parameter, written in the corner.
    style, style_overrides
        Theme and dotted style keys.
    log : Log, optional
        Logger.

    Returns
    -------
    matplotlib.figure.Figure
    """
    missing = {"z", "condmean", "logLR"} - set(table.columns)
    if missing:
        raise InputError(f"plot_susie_diagnostic needs columns {sorted(missing)}")
    if log is None:
        log = Log()
    log.write(" -Creating SuSiE LD-consistency plot...")
    with style_context(resolve_style(style, style_overrides)) as st:
        panel = Panel(draw=lambda ax, s: _draw(ax, table, lam, s), aspect=ASPECT)
        fig, _ = compose_grid(Grid(rows=[[panel]], columns=[Column(None)]), st)
    return fig


__all__ = ["ASPECT", "plot_susie_diagnostic"]

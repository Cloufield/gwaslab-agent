"""QQ panel: observed against expected -log10(P), the y = x line and lambda GC.

``prepare_qq`` + ``qq_panel`` (``draw_qq``) are used by ``plot_qq``, the MQQ layout and the
QQ beside an ``association`` panel. Points below ``thinning.floor`` (expected and observed)
are thinned like a Manhattan plot; the stratified version draws one colour per MAF bin,
light (rare) to dark (common).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords.yaxis import YAxis
from gwaslab_agent.viz.layers.labels import corner_text
from gwaslab_agent.viz.layers.scatter import scatter as scatter_layer
from gwaslab_agent.viz.layers.thresholds import diagonal
from gwaslab_agent.viz.layout.genome_axis import EXPECTED_LABEL, OBSERVED_LABEL
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.qq import lambda_gc, maf_from_eaf, qq_points
from gwaslab_agent.viz.prepare.significance import thin
from gwaslab_agent.viz.prepare.variants import plottable
from gwaslab_agent.viz.themes import Style


@dataclass
class QQData:
    """Plot-ready QQ data: thinned points (``expected``, ``observed``, ``hue``), legend
    labels per hue, lambda GC and the largest expected value."""

    points: pd.DataFrame
    groups: list
    lambda_gc: float
    max_expected: float
    max_observed: float


def maf_bins(style: Style):
    """MAF bins of the stratified QQ plot from ``qq.maf_edges`` (the default is ``prepare.qq.MAF_BINS``)."""
    edges = [float(e) for e in style["qq.maf_edges"]]
    if len(edges) < 2 or any(b <= a for a, b in zip(edges, edges[1:])) or edges[0] < 0 or edges[-1] > 0.5:
        raise UsageError(f"qq.maf_edges must increase within [0, 0.5] with at least two values; got {edges}")
    return tuple(zip(edges[:-1], edges[1:]))


def prepare_qq(sumstats: pd.DataFrame, style: Style, *, stratified: bool = False,
               species: Optional[str] = None, log: Optional[Log] = None,
               op_name: str = "viz.plot_qq") -> QQData:
    """QQ points of one study (``sumstats`` is not modified).

    Rows go through ``prepare.variants.plottable`` (P = 0 at the top, duplicates once),
    with CHR/POS checked when the sumstats have them.
    """
    if stratified and "EAF" not in sumstats.columns:
        raise InputError(f"{op_name}(stratified=True) needs column EAF", hint_op="qc.fill_data")
    has_pos = "CHR" in sumstats.columns and "POS" in sumstats.columns
    res = plottable(sumstats, species=species, positions=has_pos, columns=["EAF"] if stratified else [],
                    op_name=op_name)
    if log is not None:
        res.log_to(log)
    rows = res.frame
    y = rows["y"].to_numpy()
    maf = maf_from_eaf(rows["EAF"]) if stratified else None
    pts = qq_points(y, maf=maf, bins=maf_bins(style))
    if pts.empty:
        raise InputError(f"{op_name}: no finite P/MLOG10P to plot", hint_op="qc.basic_check")
    groups = list(dict.fromkeys(pts["group"]))
    pts = pts.assign(hue=pts["group"].map({g: i for i, g in enumerate(groups)}).astype("int64"))
    lam = lambda_gc(y, rows["CHR"].to_numpy(dtype="float64") if has_pos else None, species=species)
    shown = pd.concat([thin(g, x="expected", y="observed", style_section=style.section("thinning"))
                       for _, g in pts.groupby("hue", sort=True)])
    return QQData(points=shown, groups=groups, lambda_gc=lam, max_expected=float(pts["expected"].max()),
                  max_observed=float(pts["observed"].max()))


def draw_qq(ax, data: QQData, style: Style, *, ylim: Optional[YAxis] = None, show_ylabel: bool = True,
            xmax: Optional[float] = None) -> None:
    """Draw the QQ panel on ``ax``.

    ``ylim`` is the y axis shared with a Manhattan panel; by default the observed range
    (``axes.ylim``, ``axes.cut`` and ``axes.skip`` apply). ``xmax`` is the largest expected
    value shown (several QQ panels in one column share it); this study's by default.
    """
    if ylim is None:
        ylim = YAxis.from_style(style, max(data.max_observed, data.max_expected), headroom=0.05)
    stratified = data.groups != ["all"]
    # one series in the Manhattan colour; MAF bins in qq.maf_colors, rare to common
    maf = style["qq.maf_colors"]
    colors = [maf[i % len(maf)] for i in range(len(data.groups))] if stratified else [style["chromosome.colors"][0]]
    for hue, group in enumerate(data.groups):
        rows = data.points.loc[(data.points["hue"] == hue) & ylim.visible(data.points["observed"])]
        scatter_layer(ax, rows, style.section("scatter"), colors=[colors[hue]],
                      x="expected", y="observed", label=group if stratified else None)
    end = max(data.max_expected if xmax is None else xmax, 1.0)
    diagonal(ax, end, style.section("thresholds"))
    ax.set_xlim(0, end * 1.05)  # room for the last marker
    ylim.apply(ax, style)
    ax.set_xlabel(EXPECTED_LABEL)
    if show_ylabel:
        ax.set_ylabel(OBSERVED_LABEL)
    if np.isfinite(data.lambda_gc):
        corner_text(ax, r"$\lambda_{GC}$" + f" = {data.lambda_gc:.3f}", style.section("labels"))
    if stratified:
        from gwaslab_agent.viz.layers.legend import draw_key

        handles, labels = ax.get_legend_handles_labels()
        draw_key(ax, handles, labels, name="maf", title="MAF", style=style, markerscale=1.5)


def qq_panel(data: QQData, *, ylim: Optional[YAxis] = None, show_ylabel: bool = True,
             xmax: Optional[Callable[[], float]] = None, height_ratio: float = 1.0) -> Panel:
    """A QQ panel of :func:`prepare_qq` output (its own x: expected -log10(P)).

    ``xmax`` returns the largest expected value to show, read when the panel is drawn (QQ
    panels of several studies in one column share the largest).
    """
    def draw(ax, style):
        draw_qq(ax, data, style, ylim=ylim, show_ylabel=show_ylabel, xmax=None if xmax is None else xmax())

    return Panel(draw=draw, height_ratio=height_ratio)


__all__ = ["QQData", "draw_qq", "prepare_qq", "qq_panel"]

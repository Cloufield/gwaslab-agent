"""QQ plot (L3): observed against expected -log10(P), the y = x line and lambda GC.

``prepare_qq`` + ``draw_qq`` are reused by the MQQ layout. Points below
``thinning.floor`` (expected and observed) are thinned like a Manhattan plot; the
stratified version draws one colour per MAF bin, light (rare) to dark (common).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.viz.coords.yaxis import YAxis
from gwaslab.viz.layers.labels import corner_text
from gwaslab.viz.layers.scatter import scatter as scatter_layer
from gwaslab.viz.layers.thresholds import diagonal
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.layout.genome_axis import EXPECTED_LABEL, OBSERVED_LABEL
from gwaslab.viz.prepare.qq import MAF_BINS, lambda_gc, maf_from_eaf, qq_points
from gwaslab.viz.prepare.significance import thin
from gwaslab.viz.prepare.variants import plottable
from gwaslab.viz.themes import Style, ordered_colors, resolve_style, style_context

#: Default height / width of a QQ plot.
ASPECT = 1.0


@dataclass
class QQData:
    """Plot-ready QQ data: thinned points (``expected``, ``observed``, ``hue``), legend
    labels per hue, lambda GC and the largest expected value."""

    points: pd.DataFrame
    groups: list
    lambda_gc: float
    max_expected: float
    max_observed: float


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
    pts = qq_points(y, maf=maf, bins=MAF_BINS)
    if pts.empty:
        raise InputError(f"{op_name}: no finite P/MLOG10P to plot", hint_op="qc.basic_check")
    groups = list(dict.fromkeys(pts["group"]))
    pts = pts.assign(hue=pts["group"].map({g: i for i, g in enumerate(groups)}).astype("int64"))
    lam = lambda_gc(y, rows["CHR"].to_numpy(dtype="float64") if has_pos else None, species=species)
    shown = pd.concat([thin(g, x="expected", y="observed", style_section=style.section("thinning"))
                       for _, g in pts.groupby("hue", sort=True)])
    return QQData(points=shown, groups=groups, lambda_gc=lam, max_expected=float(pts["expected"].max()),
                  max_observed=float(pts["observed"].max()))


def draw_qq(ax, data: QQData, style: Style, *, ylim: Optional[YAxis] = None, show_ylabel: bool = True) -> None:
    """Draw the QQ panel on ``ax``.

    ``ylim`` is the y axis shared with a Manhattan panel; by default the observed range
    (``axes.ylim``, ``axes.cut`` and ``axes.skip`` apply).
    """
    if ylim is None:
        ylim = YAxis.from_style(style, max(data.max_observed, data.max_expected), headroom=0.05)
    stratified = data.groups != ["all"]
    # one series in the Manhattan colour; MAF bins are ordered: light (rare) to dark (common)
    colors = ordered_colors(style, len(data.groups)) if stratified else [style["chromosome.colors"][0]]
    for hue, group in enumerate(data.groups):
        rows = data.points.loc[(data.points["hue"] == hue) & ylim.visible(data.points["observed"])]
        scatter_layer(ax, rows, style.section("scatter"), colors=[colors[hue]],
                      x="expected", y="observed", label=group if stratified else None)
    end = max(data.max_expected, 1.0)
    diagonal(ax, end, style.section("thresholds"))
    ax.set_xlim(0, end * 1.05)  # room for the last marker
    ylim.apply(ax, style)
    ax.set_xlabel(EXPECTED_LABEL)
    if show_ylabel:
        ax.set_ylabel(OBSERVED_LABEL)
    if np.isfinite(data.lambda_gc):
        corner_text(ax, r"$\lambda_{GC}$" + f" = {data.lambda_gc:.3f}", style.section("labels"))
    if stratified:
        # under the lambda GC text in the top-left corner
        top = 0.90 if np.isfinite(data.lambda_gc) else 0.99
        ax.legend(title="MAF", loc="upper left", bbox_to_anchor=(0.0, top), markerscale=1.5)


def qq_panel(data: QQData, *, ylim: Optional[YAxis] = None, show_ylabel: bool = True,
             height_ratio: float = 1.0) -> Panel:
    """A QQ panel of :func:`prepare_qq` output (its own x: expected -log10(P))."""
    return Panel(draw=lambda ax, style: draw_qq(ax, data, style, ylim=ylim, show_ylabel=show_ylabel),
                 height_ratio=height_ratio)


def plot_qq(
    sumstats: pd.DataFrame,
    *,
    stratified: bool = False,
    species: Optional[str] = None,
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
):
    """QQ plot of one study.

    Parameters
    ----------
    sumstats : DataFrame
        ``MLOG10P`` (or ``P``); ``CHR`` to leave X/Y/MT out of lambda GC; ``EAF`` when
        ``stratified``.
    stratified : bool
        One curve per minor-allele-frequency bin.
    species : str, optional
        Chromosome map for text ``CHR``; human by default.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write(" -Creating QQ plot...")
    with style_context(resolve_style(style, style_overrides)) as st:
        data = prepare_qq(sumstats, st, stratified=stratified, species=species, log=log)
        log.write(f" -Lambda GC: {data.lambda_gc:.4f}")
        fig, (ax,) = make_figure(st, aspect=ASPECT)
        draw_qq(ax, data, st)
    return fig

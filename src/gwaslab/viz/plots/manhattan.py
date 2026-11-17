"""Manhattan plot (L3): genome-wide -log10(P) with thresholds, highlights and lead labels.

``prepare_manhattan`` + ``draw_manhattan`` are reused by the MQQ and Miami layouts.
Rows below ``thinning.floor`` are thinned (``prepare.significance.thin``; highlighted and
labelled rows are always kept) and the scatter is rasterised in vector output
(``scatter.rasterized``). Every visual value comes from the resolved theme.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Mapping, Optional, Sequence, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.viz.layers.highlight import highlight as highlight_layer
from gwaslab.viz.layers.labels import labels as labels_layer
from gwaslab.viz.layers.scatter import scatter as scatter_layer
from gwaslab.viz.layers.thresholds import thresholds as thresholds_layer
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.genome_axis import MLOG10P_LABEL, genome_axis
from gwaslab.viz.prepare.genome import chromosome_spans
from gwaslab.viz.prepare.manhattan import ID_COLUMNS, genome_points, highlight_mask, lead_rows
from gwaslab.viz.prepare.significance import thin
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Default height / width of a Manhattan plot.
ASPECT = 0.4
#: Space above the highest point (or threshold) where the label row sits, fraction of it.
HEADROOM = 0.08


@dataclass
class ManhattanData:
    """Plot-ready data of one genome-wide panel.

    Attributes
    ----------
    points : DataFrame
        Thinned points (``x``, ``y``, ``tone``, ``CHR``, ``POS``).
    highlighted : DataFrame
        Points of highlighted loci.
    labels : DataFrame
        Lead variants to label (``x``, ``y``, ``label``).
    spans : DataFrame
        Chromosome spans of all (unthinned) points.
    ymax : float
        Largest y.
    n_total : int
        Plottable variants before thinning.
    """

    points: pd.DataFrame
    highlighted: pd.DataFrame
    labels: pd.DataFrame
    spans: pd.DataFrame
    ymax: float
    n_total: int


def _label_text(leads: pd.DataFrame, sumstats: pd.DataFrame, anno: str, build: str, log: Log,
                verbose: bool, op_name: str) -> pd.Series:
    if anno in sumstats.columns:
        return sumstats.loc[leads.index, anno].astype("string")
    if anno == "GENENAME":
        from gwaslab.ops.signals import annotate_genes

        if len(leads) == 0:
            return pd.Series(dtype="string")
        genes = annotate_genes(leads[["CHR", "POS"]], build=build, log=log, verbose=verbose)
        return genes["GENE"].astype("string")
    raise InputError(f"{op_name}: anno column {anno!r} is not in the sumstats",
                     hint_op="ops.annotate_genes" if anno.upper().startswith("GENE") else None)


def prepare_manhattan(sumstats: pd.DataFrame, style: Style, *, sig_level: float = 5e-8,
                      anno: Optional[str] = None, window_kb: float = 500,
                      highlight: Optional[Sequence[str]] = None, highlight_window_kb: float = 500,
                      offsets: Optional[Mapping[int, float]] = None, build: str = "19",
                      thin_points: bool = True, log: Optional[Log] = None, verbose: bool = True,
                      op_name: str = "viz.plot_manhattan") -> ManhattanData:
    """Genome-wide points, highlights and labels of one study (``sumstats`` is not modified)."""
    if log is None:
        log = Log()
    keep_cols = [c for c in ID_COLUMNS if c in sumstats.columns]
    pts = genome_points(sumstats, offsets=offsets, keep_columns=keep_cols)
    if pts.empty:
        raise InputError(f"{op_name}: no variant with valid CHR, POS and P/MLOG10P to plot",
                         hint_op="qc.basic_check")
    log.write(f" -Variants to plot: {len(pts)}", verbose=verbose)
    hl = highlight_mask(pts, highlight, highlight_window_kb)
    leads = lead_rows(pts, sig_level, window_kb) if anno else pts.iloc[0:0]
    lab = leads.assign(label=_label_text(leads, sumstats, anno, build, log, verbose, op_name)
                       if anno else pd.Series(dtype="string"))
    if anno:
        log.write(f" -Lead variants labelled with {anno}: {len(lab)}", verbose=verbose)
    keep = hl | pts.index.isin(lab.index)
    shown = thin(pts, x="x", y="y", style_section=style.section("thinning"), keep=keep) if thin_points else pts
    if thin_points:
        log.write(f" -Markers drawn after thinning: {len(shown)}", verbose=verbose)
    return ManhattanData(points=shown, highlighted=pts.loc[hl], labels=lab,
                         spans=chromosome_spans(pts["CHR"], pts["x"]), ymax=float(pts["y"].max()),
                         n_total=len(pts))


def y_limits(style: Style, ymax: float, sig_level: Optional[float]) -> tuple:
    """``axes.ylim`` or ``(0, top)`` with room for the label row above the top."""
    if style["axes.ylim"] is not None:
        return tuple(float(v) for v in style["axes.ylim"])
    top = max(ymax, -np.log10(sig_level) if sig_level else 0.0, 1.0)
    return 0.0, top * (1 + HEADROOM)


def draw_manhattan(ax, data: ManhattanData, style: Style, *, sig_level: Optional[float],
                   suggestive_level: Optional[float] = None, ylim: Optional[tuple] = None,
                   show_xlabels: bool = True, ylabel: str = MLOG10P_LABEL, invert: bool = False) -> None:
    """Draw one genome-wide panel on ``ax`` (scatter, thresholds, highlights, labels).

    ``invert`` turns the y axis upside down (lower panel of a Miami plot); labels then
    hang below the panel.
    """
    scatter_layer(ax, data.points, style.section("scatter"), colors=style["chromosome.colors"], hue="tone")
    thresholds_layer(ax, [-np.log10(sig_level)] if sig_level else [], style.section("thresholds"),
                     suggestive=[-np.log10(suggestive_level)] if suggestive_level else [])
    highlight_layer(ax, data.highlighted, style.section("highlight"))
    genome_axis(ax, data.spans, fontsize=style["font.size"], show_labels=show_xlabels)
    ylim = ylim or y_limits(style, data.ymax, sig_level)
    ax.set_ylim(*ylim)
    if invert:
        ax.invert_yaxis()
    ax.set_ylabel(ylabel)
    if len(data.labels):
        lab = data.labels.assign(y=data.labels["y"].clip(upper=ylim[1]))
        labels_layer(ax, lab, style.section("labels"), y_text=ylim[1])


def plot_manhattan(
    sumstats: pd.DataFrame,
    *,
    sig_level: float = 5e-8,
    suggestive_level: Optional[float] = None,
    anno: Optional[str] = None,
    window_kb: float = 500,
    highlight: Optional[Sequence[str]] = None,
    highlight_window_kb: float = 500,
    build: str = "19",
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
    verbose: bool = True,
):
    """Manhattan plot of one study.

    Parameters
    ----------
    sumstats : DataFrame
        ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``); ``SNPID``/``rsID`` for ``highlight``.
    sig_level, suggestive_level : float
        Threshold lines (P scale); leads are found at ``sig_level``.
    anno : str, optional
        Column with the label text of lead variants (``GENENAME``: nearest gene).
    window_kb : float
        Distance separating two loci when finding leads.
    highlight : sequence of str, optional
        Variant IDs; their loci (``highlight_window_kb``) use ``highlight.colors``.
    build : str
        Genome build for ``anno="GENENAME"``.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write("Start to create Manhattan plot...", verbose=verbose)
    with style_context(resolve_style(style, style_overrides)) as st:
        data = prepare_manhattan(sumstats, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                 highlight=highlight, highlight_window_kb=highlight_window_kb, build=build,
                                 log=log, verbose=verbose)
        fig, (ax,) = make_figure(st, aspect=ASPECT)
        draw_manhattan(ax, data, st, sig_level=sig_level, suggestive_level=suggestive_level)
    log.write("Finished creating Manhattan plot.", verbose=verbose)
    return fig

"""Genome-wide association panel (Manhattan; each half of a Miami plot; stacked studies).

:func:`prepare_manhattan` turns one study into plot-ready :class:`ManhattanData` on a
:class:`~gwaslab_agent.viz.coords.GenomeCoord` (shared by every study of the figure);
:func:`manhattan_panel` wraps it as a :class:`~gwaslab_agent.viz.layout.panel.Panel`. Rows
below ``thinning.floor`` are thinned (``prepare.significance.thin``; highlighted and
labelled rows are always kept). Every visual value comes from the resolved theme.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import GenomeCoord
from gwaslab_agent.viz.coords.yaxis import YAxis
from gwaslab_agent.viz.layers.highlight import highlight as highlight_layer
from gwaslab_agent.viz.layers.labels import labels as labels_layer
from gwaslab_agent.viz.layers.scatter import scatter as scatter_layer
from gwaslab_agent.viz.layers.thresholds import thresholds as thresholds_layer
from gwaslab_agent.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.labels import check_anno, select_labels
from gwaslab_agent.viz.prepare.manhattan import ID_COLUMNS, highlight_groups, lead_rows, significance_sizes
from gwaslab_agent.viz.prepare.significance import thin
from gwaslab_agent.viz.prepare.variants import Plottable, plottable
from gwaslab_agent.viz.themes import Style

#: Space above the highest point (or threshold) where the label row sits, fraction of the axis.
HEADROOM = 0.08


@dataclass
class ManhattanData:
    """Plot-ready data of one genome-wide panel.

    Attributes
    ----------
    points : DataFrame
        Thinned points (``x``, ``y``, ``tone``, ``CHR``, ``POS``).
    highlighted : DataFrame
        Points of highlighted loci; ``HL_GROUP`` is the locus index (``highlight.colors``).
    labels : DataFrame
        Lead variants to label (``x``, ``y``, ``label``).
    coord : GenomeCoord
        The figure's x axis (one study, or the union of the studies sharing it).
    ymax : float
        Largest y.
    n_total : int
        Plottable variants before thinning.
    gene_labels : bool
        Labels are gene names (drawn in ``genes.fontstyle``).
    """

    points: pd.DataFrame
    highlighted: pd.DataFrame
    labels: pd.DataFrame
    coord: GenomeCoord
    ymax: float
    n_total: int
    gene_labels: bool = False


def prepare_manhattan(sumstats: pd.DataFrame, style: Style, *, sig_level: float = 5e-8,
                      anno: Optional[str] = None, window_kb: float = 500,
                      anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                      highlight: Optional[Sequence[str]] = None, highlight_window_kb: float = 500,
                      coord: Optional[GenomeCoord] = None, rows: Optional[Plottable] = None,
                      build: Optional[str] = None, species: Optional[str] = None, thin_points: bool = True,
                      log: Optional[Log] = None, op_name: str = "viz.plot_manhattan") -> ManhattanData:
    """Genome-wide points, highlights and labels of one study (``sumstats`` is not modified).

    Parameters
    ----------
    coord : GenomeCoord, optional
        Shared axis of a multi-study figure (:func:`study_rows` + ``GenomeCoord.from_frames``);
        built from this study alone when omitted.
    rows : Plottable, optional
        :func:`study_rows` of ``sumstats`` when already computed (multi-study figures).
    anno, anno_set, anno_alias
        Labels (:func:`gwaslab_agent.viz.prepare.labels.select_labels`): the lead variants by
        default, the ``anno_set`` variants when given.
    """
    if log is None:
        log = Log()
    check_anno(anno, sumstats.columns, op_name=op_name, genename=True, anno_set=anno_set, anno_alias=anno_alias)
    if rows is None:
        rows = study_rows(sumstats, species=species, log=log, op_name=op_name)
    if rows.frame.empty:
        raise InputError(f"{op_name}: no variant with valid CHR, POS and P/MLOG10P to plot",
                         hint_op="qc.basic_check")
    if coord is None:
        coord = GenomeCoord.from_frames(rows.frame, species=species)
    pts = coord.place(rows.frame)
    log.write(f" -Variants to plot: {len(pts)}")
    pts = pts.assign(HL_GROUP=highlight_groups(pts, highlight, highlight_window_kb))
    hl = pts["HL_GROUP"] >= 0
    if anno:
        leads = pts.index.isin(lead_rows(pts, sig_level, window_kb).index) if anno_set is None else None
        lab = select_labels(pts, anno=anno, default=pd.Series(leads, index=pts.index) if leads is not None
                            else pd.Series(False, index=pts.index), rank="y", max_rows=int(style["labels.max"]),
                            anno_set=anno_set, anno_alias=anno_alias, source=sumstats, build=build, log=log,
                            what="Lead variants", op_name=op_name)
    else:
        lab = pts.iloc[0:0].assign(label=pd.Series(dtype="string"))
    keep = hl | pts.index.isin(lab.index)
    # points below the axis start (axes.skip) are never drawn: leave them out before thinning
    low = YAxis.start(style)
    drawn = pts.loc[pts["y"] >= low] if low > 0 else pts
    shown = thin(drawn, x="x", y="y", style_section=style.section("thinning"), keep=keep) if thin_points else drawn
    if thin_points:
        log.write(f" -Markers drawn after thinning: {len(shown)}")
    return ManhattanData(points=shown, highlighted=pts.loc[hl], labels=lab, coord=coord,
                         ymax=float(pts["y"].max()), n_total=len(pts), gene_labels=anno == "GENENAME")


def study_rows(sumstats: pd.DataFrame, *, species: Optional[str] = None, log: Optional[Log] = None,
               op_name: str = "viz.plot_manhattan") -> Plottable:
    """Plottable rows of one study for a genome-wide panel (IDs kept for highlights)."""
    rows = plottable(sumstats, species=species, columns=[c for c in ID_COLUMNS if c in sumstats.columns],
                     op_name=op_name)
    if log is not None:
        rows.log_to(log)
    return rows


def y_limits(style: Style, ymax: float, sig_level: Optional[float]) -> YAxis:
    """y axis of a panel: ``axes.ylim``, or 0 (``axes.skip``) to the top plus room for the
    label row, compressed above ``axes.cut`` (:class:`~gwaslab_agent.viz.coords.yaxis.YAxis`)."""
    return YAxis.from_style(style, ymax, sig_level, headroom=HEADROOM)


def draw_manhattan(ax, data: ManhattanData, style: Style, *, sig_level: Optional[float],
                   suggestive_level: Optional[float] = None, ylim: Optional[YAxis] = None,
                   ylabel: str = MLOG10P_LABEL, invert: bool = False) -> None:
    """Draw one genome-wide panel on ``ax`` (scatter, thresholds, highlights, labels).

    The x axis is set beforehand (``data.coord.decorate``, or ``layout.compose``).
    ``invert`` turns the y axis upside down (lower panel of a Miami plot); labels then
    hang below the panel. ``ylim`` is the panel's y axis (:func:`y_limits` of the data
    when omitted); points below its start (``axes.skip``) are not drawn.
    """
    ylim = ylim or y_limits(style, data.ymax, sig_level)

    def sized(frame):
        frame = frame.loc[ylim.visible(frame["y"])]
        return frame.assign(SIZE=significance_sizes(frame["y"], style["scatter.size"],
                                                    style["scatter.significant_scale"], sig_level, suggestive_level))

    scatter_layer(ax, sized(data.points), style.section("scatter"), colors=style["chromosome.colors"], hue="tone",
                  sizes="SIZE")
    thresholds_layer(ax, [-np.log10(sig_level)] if sig_level else [], style.section("thresholds"),
                     suggestive=[-np.log10(suggestive_level)] if suggestive_level else [],
                     extra=[-np.log10(float(v)) for v in style["thresholds.extra_levels"] if 0 < float(v) < 1])
    highlight_layer(ax, sized(data.highlighted), style.section("highlight"),
                    group="HL_GROUP" if "HL_GROUP" in data.highlighted.columns else None, sizes="SIZE")
    ylim.apply(ax, style, invert=invert)
    ax.set_ylabel(ylabel)
    if len(data.labels):
        lab = data.labels.assign(y=data.labels["y"].clip(upper=ylim.high))
        section = style.section("labels")
        if data.gene_labels:
            section = {**section, "fontstyle": style["genes.fontstyle"]}
        labels_layer(ax, lab, section, y_text=ylim.high)


def manhattan_panel(data: ManhattanData, *, sig_level: Optional[float], suggestive_level: Optional[float] = None,
                    ylim: Optional[YAxis] = None, ylabel: str = MLOG10P_LABEL, invert: bool = False,
                    height_ratio: float = 1.0) -> Panel:
    """A genome-wide panel of :func:`prepare_manhattan` output."""
    def draw(ax, style):
        draw_manhattan(ax, data, style, sig_level=sig_level, suggestive_level=suggestive_level, ylim=ylim,
                       ylabel=ylabel, invert=invert)

    labels = [str(t) for t in data.labels.get("label", [])]
    return Panel(draw=draw, height_ratio=height_ratio, labels=labels)


__all__ = ["HEADROOM", "ManhattanData", "draw_manhattan", "manhattan_panel", "prepare_manhattan", "study_rows",
           "y_limits"]

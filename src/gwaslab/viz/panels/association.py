"""Genome-wide association panel (Manhattan; each half of a Miami plot; stacked studies).

:func:`prepare_manhattan` turns one study into plot-ready :class:`ManhattanData` on a
:class:`~gwaslab.viz.coords.GenomeCoord` (shared by every study of the figure);
:func:`manhattan_panel` wraps it as a :class:`~gwaslab.viz.layout.panel.Panel`. Rows
below ``thinning.floor`` are thinned (``prepare.significance.thin``; highlighted and
labelled rows are always kept). Every visual value comes from the resolved theme.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.viz.coords import GenomeCoord
from gwaslab.viz.layers.highlight import highlight as highlight_layer
from gwaslab.viz.layers.labels import labels as labels_layer
from gwaslab.viz.layers.scatter import scatter as scatter_layer
from gwaslab.viz.layers.thresholds import thresholds as thresholds_layer
from gwaslab.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.prepare.manhattan import ID_COLUMNS, highlight_groups, lead_rows, significance_sizes
from gwaslab.viz.prepare.significance import thin
from gwaslab.viz.prepare.variants import Plottable, plottable
from gwaslab.viz.themes import Style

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


def _label_text(leads: pd.DataFrame, sumstats: pd.DataFrame, anno: str, build: str, log: Log,
                op_name: str) -> pd.Series:
    if anno in sumstats.columns:
        return sumstats.loc[leads.index, anno].astype("string")
    if anno == "GENENAME":
        from gwaslab.ops.signals import annotate_genes

        if len(leads) == 0:
            return pd.Series(dtype="string")
        genes = annotate_genes(leads[["CHR", "POS"]], build=build, log=log)
        return genes["GENE"].astype("string")
    raise InputError(f"{op_name}: anno column {anno!r} is not in the sumstats",
                     hint_op="ops.annotate_genes" if anno.upper().startswith("GENE") else None)


def prepare_manhattan(sumstats: pd.DataFrame, style: Style, *, sig_level: float = 5e-8,
                      anno: Optional[str] = None, window_kb: float = 500,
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
    """
    if log is None:
        log = Log()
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
    leads = lead_rows(pts, sig_level, window_kb) if anno else pts.iloc[0:0]
    lab = leads.assign(label=_label_text(leads, sumstats, anno, build, log, op_name)
                       if anno else pd.Series(dtype="string"))
    if anno:
        log.write(f" -Lead variants labelled with {anno}: {len(lab)}")
        lab = lab.loc[lab["label"].notna() & (lab["label"].astype("string").str.len() > 0)]
        cap = int(style["labels.max"])
        if len(lab) > cap:
            log.write(f" -Only the {cap} most significant are labelled (labels.max); "
                      f"{len(lab) - cap} not labelled")
            lab = lab.nlargest(cap, "y")
    keep = hl | pts.index.isin(lab.index)
    shown = thin(pts, x="x", y="y", style_section=style.section("thinning"), keep=keep) if thin_points else pts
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


def y_limits(style: Style, ymax: float, sig_level: Optional[float]) -> tuple:
    """``axes.ylim`` or ``(0, top)`` with room for the label row above the top."""
    if style["axes.ylim"] is not None:
        return tuple(float(v) for v in style["axes.ylim"])
    top = max(ymax, -np.log10(sig_level) if sig_level else 0.0, 1.0)
    return 0.0, top * (1 + HEADROOM)


def draw_manhattan(ax, data: ManhattanData, style: Style, *, sig_level: Optional[float],
                   suggestive_level: Optional[float] = None, ylim: Optional[tuple] = None,
                   ylabel: str = MLOG10P_LABEL, invert: bool = False) -> None:
    """Draw one genome-wide panel on ``ax`` (scatter, thresholds, highlights, labels).

    The x axis is set beforehand (``data.coord.decorate``, or ``layout.compose``).
    ``invert`` turns the y axis upside down (lower panel of a Miami plot); labels then
    hang below the panel.
    """
    def sized(frame):
        return frame.assign(SIZE=significance_sizes(frame["y"], style["scatter.size"],
                                                    style["scatter.significant_scale"], sig_level, suggestive_level))

    scatter_layer(ax, sized(data.points), style.section("scatter"), colors=style["chromosome.colors"], hue="tone",
                  sizes="SIZE")
    thresholds_layer(ax, [-np.log10(sig_level)] if sig_level else [], style.section("thresholds"),
                     suggestive=[-np.log10(suggestive_level)] if suggestive_level else [])
    highlight_layer(ax, sized(data.highlighted), style.section("highlight"),
                    group="HL_GROUP" if "HL_GROUP" in data.highlighted.columns else None, sizes="SIZE")
    ylim = ylim or y_limits(style, data.ymax, sig_level)
    ax.set_ylim(*ylim)
    if invert:
        ax.invert_yaxis()
    ax.set_ylabel(ylabel)
    if len(data.labels):
        lab = data.labels.assign(y=data.labels["y"].clip(upper=ylim[1]))
        section = style.section("labels")
        if data.gene_labels:
            section = {**section, "fontstyle": style["genes.fontstyle"]}
        labels_layer(ax, lab, section, y_text=ylim[1])


def manhattan_panel(data: ManhattanData, *, sig_level: Optional[float], suggestive_level: Optional[float] = None,
                    ylim: Optional[tuple] = None, ylabel: str = MLOG10P_LABEL, invert: bool = False,
                    height_ratio: float = 1.0) -> Panel:
    """A genome-wide panel of :func:`prepare_manhattan` output."""
    def draw(ax, style):
        draw_manhattan(ax, data, style, sig_level=sig_level, suggestive_level=suggestive_level, ylim=ylim,
                       ylabel=ylabel, invert=invert)

    labels = [str(t) for t in data.labels.get("label", [])]
    return Panel(draw=draw, height_ratio=height_ratio, labels=labels)


__all__ = ["HEADROOM", "ManhattanData", "draw_manhattan", "manhattan_panel", "prepare_manhattan", "study_rows",
           "y_limits"]

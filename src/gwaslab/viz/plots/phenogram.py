"""Phenogram: chromosomes drawn from cytobands in a grid, with variants (e.g. lead variants
of one or more traits) marked on them.

``plot_phenogram`` is the L3 function behind ``Sumstats.plot_phenogram``; the op extracts
leads and reads the cytoband table (``gwaslab.io.formats.tracks.read_cytobands``).
Layers: ``ideogram`` and ``phenogram_marks`` (:mod:`gwaslab.viz.layers.ideogram`).
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Union

import pandas as pd

from gwaslab.viz.layers.ideogram import ideogram, phenogram_marks
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.phenogram import (
    chromosome_bands,
    chromosome_table,
    chromosome_x,
    grid_positions,
    hit_coordinates,
    marker_slots,
    phenogram_hits,
    place_labels,
)
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Figure height / width per Mb of the longest chromosome, per grid row (before padding).
ASPECT_PER_ROW = 0.4
#: Space above (chromosome names) and below each row, as fractions of the longest chromosome.
PAD_TOP, PAD_BOTTOM = 0.1, 0.03
#: Gap between a chromosome, its markers and labels (pt).
GAP_PT = 1.5
#: Label line pitch, in units of the label font size.
LINE_PITCH = 1.15


def _units_per_pt(ax):
    """(x, y) data units per point of the axes."""
    bbox = ax.get_position()
    w_in, h_in = ax.figure.get_size_inches()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    return (x1 - x0) / (bbox.width * w_in * 72), (y1 - y0) / (bbox.height * h_in * 72)


def plot_phenogram(
    cytobands: pd.DataFrame,
    variants: Optional[pd.DataFrame],
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    label_col: Optional[str] = None,
    group_col: Optional[str] = None,
    include_sex_chr: bool = False,
    only_annotated_chr: bool = False,
):
    """Draw the karyotype of ``cytobands`` and mark ``variants`` (``CHR``, ``POS``) on it.

    Parameters
    ----------
    cytobands : pandas.DataFrame
        ``CHR, START, END, ARM, STAIN`` (``read_cytobands``).
    variants : pandas.DataFrame, optional
        Variants to mark (``CHR``, ``POS``, plus ``label_col`` / ``group_col``).
    style, style_overrides
        Theme and dotted overrides (sections ``ideogram`` and ``phenogram``;
        ``phenogram.ncols`` chromosomes per row).
    label_col : str, optional
        Column with label text (labels are spread apart along each chromosome).
    group_col : str, optional
        Column grouping variants (e.g. trait); groups get ``phenogram.colors`` and a legend.
    include_sex_chr : bool
        Draw X and Y.
    only_annotated_chr : bool
        Draw only chromosomes with a variant (all when none has one).

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    chroms = chromosome_table(cytobands, include_sex_chr=include_sex_chr)
    if len(chroms) == 0:
        raise ValueError("the cytoband table has no chromosome 1-22/X/Y")
    ncols = int(st["phenogram.ncols"])
    hits = phenogram_hits(variants, grid_positions(chroms, ncols), label_col=label_col, group_col=group_col)
    if only_annotated_chr and len(hits):
        chroms = chroms.loc[chroms["chrom"].isin(set(hits["chrom"]))]
    grid = grid_positions(chroms, ncols)
    hits = phenogram_hits(variants, grid, label_col=label_col, group_col=group_col)
    gmax = float(grid["size"].max()) / 1e6
    row_max = (grid.groupby("row")["size"].max() / 1e6).to_dict()
    pad_top, pad_bottom = PAD_TOP * gmax, PAD_BOTTOM * gmax
    ratios = [row_max[r] + pad_top + pad_bottom for r in sorted(row_max)]
    aspect = ASPECT_PER_ROW * sum(ratios) / gmax
    with style_context(st):
        fig, axes = make_figure(st, height_ratios=ratios, aspect=aspect, hspace=0.0)
        ylims = {}
        for row, ax in enumerate(axes):
            ax.set_xlim(0, ncols)
            ax.set_ylim(-row_max[row] - pad_bottom, pad_top)
            ax.set_axis_off()
            ylims[row] = (-row_max[row] - pad_bottom, 0.0)
        ux, uy = _units_per_pt(axes[0])
        marker_pt = float(st["phenogram.marker_size"])
        if len(hits):
            hits["slot"] = marker_slots(hits, tol=marker_pt * uy)
            hits = place_labels(hits, LINE_PITCH * float(st["phenogram.fontsize"]) * uy, ylims)
            hits = hit_coordinates(hits, chrom_width=float(st["ideogram.width"]), marker_step=marker_pt * ux,
                                   gap=GAP_PT * ux)
        sec_ideo, sec_marks = st.section("ideogram"), st.section("phenogram")
        for row, ax in enumerate(axes):
            for c in grid.loc[grid["row"] == row].itertuples():
                ideogram(ax, chromosome_bands(cytobands, c.chrom), sec_ideo, x=chromosome_x(c.col), size=c.size,
                         centromere=(c.cen_start, c.cen_end), name=c.chrom)
            if len(hits):
                phenogram_marks(ax, hits.loc[hits["row"] == row], sec_marks)
        if group_col is not None and len(hits):
            _group_legend(fig, hits, st)
    return fig


def _group_legend(fig, hits: pd.DataFrame, st: Style) -> None:
    from matplotlib.lines import Line2D

    colors = st["phenogram.colors"]
    groups = hits.drop_duplicates("group_index").sort_values("group_index")
    handles = [Line2D([], [], linestyle="none", marker=st["phenogram.marker"],
                      markersize=st["phenogram.marker_size"], markerfacecolor=colors[int(g.group_index) % len(colors)],
                      markeredgewidth=0, label=g.group or "-")
               for g in groups.itertuples()]
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 6), bbox_to_anchor=(0.5, 1.0))


__all__ = ["plot_phenogram"]

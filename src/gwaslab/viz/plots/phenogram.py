"""Phenogram: chromosomes drawn from cytobands in a grid, with variants (e.g. lead variants
of one or more traits) marked on them.

``plot_phenogram`` is the L3 function behind ``Sumstats.plot_phenogram``; the op extracts
leads and reads the cytoband table (``gwaslab.io.formats.tracks.read_cytobands``).
Layers: ``ideogram`` and ``phenogram_marks`` (:mod:`gwaslab.viz.layers.ideogram`).

Layout (all horizontal sizes in points, so markers and labels keep their size at any
figure width):

1. Variants of one chromosome become blocks (``phenogram_blocks``): one label and one
   marker per group for a locus, however many traits or variants it has.
2. Each block is measured (markers, then the wrapped label). A chromosome needs its own
   width, a leader and its widest block; the number of chromosomes per row is the most,
   up to ``phenogram.ncols``, whose rows fit the figure width (``choose_ncols``).
3. Blocks of one chromosome are stacked without overlapping, as close to their variants
   as possible (``stack_blocks``). When they cannot fit the row, the figure grows taller
   (unless ``figure.height`` or ``figure.aspect`` is set).
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.viz.layers.ideogram import LINE_PITCH, ideogram, phenogram_marks
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.phenogram import (
    block_table,
    choose_ncols,
    chromosome_bands,
    chromosome_table,
    column_x,
    grid_positions,
    phenogram_blocks,
    phenogram_hits,
    stack_blocks,
    stack_overflow,
    wrap_label,
)
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Figure height / width per Mb of the longest chromosome, per grid row (before padding).
ASPECT_PER_ROW = 0.4
#: Space above (chromosome names) and below each row, as fractions of the longest chromosome.
PAD_TOP, PAD_BOTTOM = 0.1, 0.03
#: Horizontal margin of the figure on each side, fraction of its width.
MARGIN = 0.01


def _text_width_pt(lines: str, st: Style) -> float:
    """Width in points of the widest line of ``lines`` in the label font."""
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.font_manager import FontProperties

    if not lines:
        return 0.0
    prop = FontProperties(family=st["font.family"], size=float(st["phenogram.fontsize"]),
                          style=st["phenogram.fontstyle"], weight=st["phenogram.fontweight"])
    renderer = RendererAgg(1, 1, 72)  # 72 dpi: pixels are points
    return max(renderer.get_text_width_height_descent(line, prop, ismath=False)[0] for line in lines.split("\n"))


def _measure_blocks(blocks: pd.DataFrame, st: Style) -> pd.DataFrame:
    """Add ``label`` (wrapped), ``width`` and ``height`` (points) of each block."""
    size, gap = float(st["phenogram.marker_size"]), float(st["phenogram.marker_gap"])
    font = float(st["phenogram.fontsize"])
    out = blocks.copy()
    out["label"] = [wrap_label(t, int(st["phenogram.wrap_chars"])) if t else "" for t in out["label"]]
    n_marks = out["groups"].map(len).to_numpy()
    n_lines = np.array([t.count("\n") + 1 if t else 0 for t in out["label"]])
    text_w = np.array([_text_width_pt(t, st) for t in out["label"]])
    out["width"] = gap + n_marks * (size + gap) + text_w
    out["height"] = np.maximum(np.where(n_marks > 0, size, 0.0), n_lines * font * LINE_PITCH)
    return out


def plot_phenogram(
    cytobands: pd.DataFrame,
    variants: Optional[pd.DataFrame],
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    label_col: Optional[str] = None,
    group_col: Optional[str] = None,
    shape_col: Optional[str] = None,
    color_col: Optional[str] = None,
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
        ``phenogram.ncols`` is the most chromosomes per row).
    label_col : str, optional
        Column with label text. Variants of one chromosome with the same label, or within
        ``phenogram.merge_kb`` of each other, share one label.
    group_col : str, optional
        Column grouping variants (e.g. trait); each group gets its own marker shape and
        colour (``phenogram.markers``, ``phenogram.colors``) and a legend entry. Sets both
        ``shape_col`` and ``color_col``.
    shape_col, color_col : str, optional
        Columns encoded by marker shape and by marker colour (e.g. trait and study); a
        variant gets one marker per (shape, colour) pair, and the legend has a ``Shape`` and
        a ``Color`` row. Without either, markers are drawn only where a label is missing.
    include_sex_chr : bool
        Draw X and Y.
    only_annotated_chr : bool
        Draw only chromosomes with a variant (all when none has one).

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    shape_col, color_col = _encoded_columns(group_col, shape_col, color_col)
    encoded = shape_col is not None or color_col is not None
    chroms = chromosome_table(cytobands, include_sex_chr=include_sex_chr)
    if len(chroms) == 0:
        raise ValueError("the cytoband table has no chromosome 1-22/X/Y")
    if only_annotated_chr:
        drawn = set(phenogram_hits(variants, grid_positions(chroms, len(chroms)))["chrom"])
        if drawn:
            chroms = chroms.loc[chroms["chrom"].isin(drawn)].reset_index(drop=True)

    # 1. blocks, measured once (their sizes in points do not depend on the grid)
    flat = grid_positions(chroms, len(chroms))
    hits = phenogram_blocks(phenogram_hits(variants, flat, label_col=label_col, shape_col=shape_col,
                                           color_col=color_col),
                            merge_bp=float(st["phenogram.merge_kb"]) * 1e3)
    blocks = block_table(hits)
    if not encoded and label_col is not None:  # labels alone; a marker only where the label is missing
        blocks["groups"] = [() if label else ((0, 0),) for label in blocks["label"]]
    blocks = _measure_blocks(blocks, st)

    # 2. chromosomes per row from the widths they need
    chrom_w, leader = float(st["ideogram.width"]), float(st["phenogram.leader_length"])
    widest = blocks.groupby("chrom")["width"].max() if len(blocks) else pd.Series(dtype=float)
    need = (chrom_w + float(st["phenogram.column_gap"])
            + chroms["chrom"].map(widest).fillna(-leader).to_numpy(float) + leader)
    width_pt = st_width_pt(st)
    available = width_pt * (1 - 2 * MARGIN)
    ncols = choose_ncols(need, available, int(st["phenogram.ncols"]))
    grid = grid_positions(chroms, ncols)
    grid["x"] = column_x(grid, need, available, ncols)
    for table in (hits, blocks):
        table["row"] = table["chrom"].map(grid.set_index("chrom")["row"]).astype(int)
        table["col"] = table["chrom"].map(grid.set_index("chrom")["col"]).astype(int)

    # 3. rows and figure height; grow the figure until the blocks fit
    gmax = float(grid["size"].max()) / 1e6
    row_max = (grid.groupby("row")["size"].max() / 1e6).to_dict()
    pad_top, pad_bottom = PAD_TOP * gmax, PAD_BOTTOM * gmax
    ratios = [row_max[r] + pad_top + pad_bottom for r in sorted(row_max)]
    ylims = {r: (-row_max[r] - pad_bottom, pad_top) for r in row_max}
    aspect = ASPECT_PER_ROW * sum(ratios) / gmax
    fixed_height = st["figure.height"] is not None or st["figure.aspect"] is not None
    block_gap = float(st["phenogram.block_gap"])
    with style_context(st):
        for _ in range(3):
            fig, axes = make_figure(st, height_ratios=ratios, aspect=aspect, hspace=0.0)
            fig.subplots_adjust(left=MARGIN, right=1 - MARGIN, top=1, bottom=0)
            uy = _mb_per_pt(axes[0], ylims[0])
            heights = blocks["height"].to_numpy(float) * uy
            over = stack_overflow(blocks, heights, block_gap * uy, ylims)
            if over <= 1 or fixed_height:
                break
            aspect *= over * 1.05
        sec_ideo, sec_marks = st.section("ideogram"), st.section("phenogram")
        if len(blocks):
            blocks["yb"] = stack_blocks(blocks, heights, block_gap * uy, ylims)
            x_left = hits["chrom"].map(grid.set_index("chrom")["x"]).to_numpy(float)
            hits["x0"], hits["x1"] = x_left, x_left + chrom_w
            hits["xb"] = hits["x1"] + leader
            info = blocks.set_index("block")
            hits["yb"] = hits["block"].map(info["yb"])
            hits["label"] = hits["block"].map(info["label"])
            hits["groups"] = hits["block"].map(info["groups"])
        for row, ax in enumerate(axes):
            ax.set_xlim(0, available)
            ax.set_ylim(*ylims[row])
            ax.set_axis_off()
            for c in grid.loc[grid["row"] == row].itertuples():
                ideogram(ax, chromosome_bands(cytobands, c.chrom), sec_ideo, x=c.x, size=c.size,
                         centromere=(c.cen_start, c.cen_end), name=c.chrom)
            if len(blocks):
                phenogram_marks(ax, hits.loc[hits["row"] == row], sec_marks)
        if encoded and len(hits):
            _marker_legend(fig, hits, st, shape_col, color_col)
    return fig


def _encoded_columns(group_col: Optional[str], shape_col: Optional[str],
                     color_col: Optional[str]) -> Tuple[Optional[str], Optional[str]]:
    """``(shape_col, color_col)``; ``group_col`` sets both."""
    if group_col is None:
        return shape_col, color_col
    if shape_col is not None or color_col is not None:
        from gwaslab.common.errors import UsageError

        raise UsageError("give group_col, or shape_col and/or color_col, not both")
    return group_col, group_col


def st_width_pt(st: Style) -> float:
    """Figure width in points."""
    from gwaslab.viz.layout.figure import figure_size

    return figure_size(st)[0] * 72


def _mb_per_pt(ax, ylim) -> float:
    """y data units (Mb) per point of an axes spanning ``ylim``."""
    h_pt = ax.get_position().height * ax.figure.get_size_inches()[1] * 72
    return (ylim[1] - ylim[0]) / h_pt


def _marker_legend(fig, hits: pd.DataFrame, st: Style, shape_col: Optional[str],
                   color_col: Optional[str]) -> None:
    """Legend above the grid: one row of markers when shape and colour encode the same
    column; otherwise a ``Shape`` row and a ``Color`` row (only for the columns given)."""
    from matplotlib.lines import Line2D

    colors, shapes = st["phenogram.colors"], st["phenogram.markers"]
    size = st["phenogram.marker_size"]
    edge = {"markeredgecolor": st["phenogram.marker_edgecolor"], "markeredgewidth": st["phenogram.marker_edgewidth"]}

    def entries(key: str) -> pd.DataFrame:
        return hits.drop_duplicates(f"{key}_index").sort_values(f"{key}_index")

    if shape_col == color_col:
        rows = [(None, [Line2D([], [], linestyle="none", marker=shapes[int(g.shape_index) % len(shapes)],
                               markersize=size, markerfacecolor=colors[int(g.color_index) % len(colors)],
                               label=g.shape or "-", **edge) for g in entries("shape").itertuples()])]
    else:
        rows = []
        if color_col is not None:  # the Color row is drawn first, at the bottom
            rows.append((LABELS_COLOR, [Line2D([], [], linestyle="none", marker=shapes[0], markersize=size,
                                               markerfacecolor=colors[int(g.color_index) % len(colors)],
                                               label=g.color or "-", **edge)
                                        for g in entries("color").itertuples()]))
        if shape_col is not None:
            face = st["phenogram.legend_color"] if color_col is not None else colors[0]
            rows.append((LABELS_SHAPE, [Line2D([], [], linestyle="none",
                                               marker=shapes[int(g.shape_index) % len(shapes)], markersize=size,
                                               markerfacecolor=face, label=g.shape or "-", **edge)
                                        for g in entries("shape").itertuples()]))
    renderer = fig._get_renderer()  # also before the figure has a canvas backend
    y = 1.0
    for title, handles in rows:
        if title is not None:  # the row name as a first entry without a marker
            handles = [Line2D([], [], linestyle="none", label=title)] + handles
        leg = fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, y),
                         frameon=False, handlelength=1.0, handletextpad=0.4, columnspacing=1.2,
                         borderaxespad=0.0)
        y += leg.get_window_extent(renderer).height / fig.bbox.height


#: Names of the legend rows when shape and colour encode different columns.
LABELS_SHAPE, LABELS_COLOR = "Shape", "Color"


__all__ = ["plot_phenogram"]

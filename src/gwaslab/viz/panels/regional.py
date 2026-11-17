"""Regional panels: LD-coloured association panel, gene track, PIP panel.

Builders of :class:`~gwaslab.viz.layout.panel.Panel` on a
:class:`~gwaslab.viz.coords.RegionCoord`, shared by ``plot_region``, the regional form of
``plot_stacked`` and the ``regional`` panel kind of ``gl.plot_panels`` layouts. Data come
from ``prepare.region`` (``region_panel``: window, lead, r², highlights) and
``prepare.credible_sets``.

Style sections read: scatter, highlight, ld, labels, thresholds, genes, recombination.
"""

from __future__ import annotations

from typing import Iterable, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab.common.log import Log
from gwaslab.viz.layers.genes import genes as genes_layer
from gwaslab.viz.layers.ld import ld as ld_layer
from gwaslab.viz.layers.ld import ld_legend, lead_labels
from gwaslab.viz.layers.recombination import recombination as recombination_layer
from gwaslab.viz.layers.thresholds import thresholds as thresholds_layer
from gwaslab.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.prepare.labels import check_anno, select_labels
from gwaslab.viz.prepare.region import genes_at, stack_genes
from gwaslab.viz.themes import Style

#: Height ratio of a regional association panel (gene track and PIP panels are relative to it).
STUDY_RATIO = 3.0
PIP_RATIO = 1.5
#: y-axis top as a multiple of the highest point, without and with labels.
HEADROOM = 1.1
HEADROOM_LABELS = 1.2
#: y-axis top with the r² colour bar inside the panel (``ld.legend: colorbar``).
HEADROOM_COLORBAR = 1.35
#: Free space after a gene before the next gene in the same row, as a fraction of the window.
GENE_GAP = 0.03
#: Glyph width of gene names (sans-serif, mostly capitals), in em.
CHAR_EM = 0.8


def region_style_section(style: Style) -> dict:
    """``ld`` section with the ``scatter`` and ``highlight`` sections nested (layers ``ld``, ``ld_legend``)."""
    return {**style.section("ld"), "scatter": style.section("scatter"), "highlight": style.section("highlight")}


def gene_track(genes: pd.DataFrame, window: Tuple[int, int], lead_positions, style: Style) -> pd.DataFrame:
    """Gene rows of the window (``prepare.region.stack_genes``), genes at a lead highlighted."""
    start, end = window
    track = stack_genes(genes, window=(start, end), min_gap=GENE_GAP * (end - start),
                        bp_per_char=_bp_per_char(style, end - start))
    track["HIGHLIGHT"] = genes_at(track, lead_positions)
    return track


def gene_track_ratio(track: pd.DataFrame) -> float:
    """Height of the gene track relative to a regional panel of height 3."""
    n_rows = int(track["row"].max()) + 1 if len(track) else 1
    return max(1.0, 0.5 * n_rows)


def region_labels(window: pd.DataFrame, *, anno: Optional[str], max_rows: int,
                  anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                  log: Optional[Log] = None, op_name: str = "viz.plot_region") -> Optional[pd.DataFrame]:
    """Variants to label in a regional panel (the lead and highlights by default), or None without ``anno``.

    See :func:`gwaslab.viz.prepare.labels.select_labels`.
    """
    check_anno(anno, window.columns, op_name=op_name, anno_set=anno_set, anno_alias=anno_alias)
    if anno is None:
        return None
    return select_labels(window, anno=anno, default=window["LABEL"], rank="MLOG10P", max_rows=max_rows,
                         anno_set=anno_set, anno_alias=anno_alias, log=log, what="Lead and highlighted variants",
                         op_name=op_name)


def draw_region_panel(ax, window: pd.DataFrame, style: Style, *, sig_level: float,
                      labels: Optional[pd.DataFrame] = None,
                      legend: bool = True, ylabel: str = MLOG10P_LABEL, lead_label: str = "Lead") -> None:
    """Draw one regional panel: LD-coloured variants, threshold, r² legend, labels, y range.

    Parameters
    ----------
    window : pandas.DataFrame
        ``prepare.region.region_panel`` output.
    legend : bool
        Draw the r² legend above the panel.
    lead_label : str
        Legend text of the lead marker (the variant ID in a single regional plot).
    """
    section = region_style_section(style)
    ld_layer(ax, window, section)
    thr = -np.log10(sig_level)
    thresholds_layer(ax, [thr], style.section("thresholds"))
    if legend:
        # the "no r²" key only when some variant has none
        missing = bool(np.isnan(window.loc[~window["LEAD"], "R2"].to_numpy(dtype=float)).any())
        ld_legend(ax, None, section, lead_label=lead_label, show_missing=missing)
    lead_lines(ax, window.loc[window["LEAD"], "POS"], style)
    headroom = HEADROOM_LABELS if labels is not None and len(labels) else HEADROOM
    if legend and style["ld.legend"] == "colorbar":
        headroom = max(headroom, HEADROOM_COLORBAR)
    ymax = max(float(window["MLOG10P"].max()), thr)
    ax.set_ylim(0, ymax * headroom)
    ax.set_ylabel(ylabel)
    if labels is not None and len(labels):  # placed in points, so after the y range is fixed
        lead_labels(ax, labels, style.section("labels"))


def lead_lines(ax, positions, style: Style) -> None:
    """Vertical lines at the lead positions when ``ld.lead_line`` is set."""
    if not style["ld.lead_line"]:
        return
    for pos in pd.unique(pd.Series(positions, dtype="float64")):
        ax.axvline(pos, color=style["ld.lead_line_color"], linestyle=style["ld.lead_line_style"],
                   linewidth=style["ld.lead_line_width"], zorder=1)


def lead_positions(window: pd.DataFrame) -> pd.Series:
    """Positions of the lead variant(s) of a :func:`gwaslab.viz.prepare.region.region_panel` window."""
    return window.loc[window["LEAD"], "POS"]


def has_ld(window: pd.DataFrame) -> bool:
    """True when a variant other than the lead has an r²."""
    return bool(np.isfinite(window.loc[~window["LEAD"], "R2"]).any())


def regional_panel(window: pd.DataFrame, *, sig_level: float, labels: Optional[pd.DataFrame] = None,
                   legend: bool = True,
                   ylabel: str = MLOG10P_LABEL, recombination: Optional[pd.DataFrame] = None,
                   recombination_ylabel: bool = True, height_ratio: float = STUDY_RATIO,
                   lead_label: str = "Lead") -> Panel:
    """LD-coloured association panel of one study (marks its own lead; ``marks=False``).

    ``recombination`` (``POS``/``RATE``) adds the rate on a twin y axis behind the points;
    ``recombination_ylabel`` titles that axis (once per stacked figure); ``lead_label``
    is the legend text of the lead marker.
    """
    def draw(ax, style):
        if recombination is not None:
            rax = ax.twinx()
            rax.spines["right"].set_visible(True)
            recombination_layer(rax, recombination, style.section("recombination"), ylabel=recombination_ylabel)
            ax.set_zorder(rax.get_zorder() + 1)
            ax.patch.set_visible(False)
        draw_region_panel(ax, window, style, sig_level=sig_level, labels=labels, legend=legend, ylabel=ylabel,
                          lead_label=lead_label)

    return Panel(draw=draw, height_ratio=height_ratio, marks=False)


def genes_panel(track: pd.DataFrame, window: Tuple[int, int]) -> Panel:
    """Gene track (:func:`gene_track` rows) under the association panels."""
    def draw(ax, style):
        genes_layer(ax, track, style.section("genes"), window=window)

    return Panel(draw=draw, height_ratio=gene_track_ratio(track))


def pip_panel(pts: pd.DataFrame, height_ratio: float = PIP_RATIO) -> Panel:
    """Fine-mapping PIPs coloured by credible set (``prepare.credible_sets.pip_points``)."""
    from gwaslab.viz.plots.credible_sets import draw_pipcs

    return Panel(draw=lambda ax, style: draw_pipcs(ax, pts, style), height_ratio=height_ratio)


def lead_marks(positions: Iterable[float], style: Style):
    """``Stack.marks``: the lead line (``ld.lead_line``) at every lead position."""
    positions = list(positions)
    return lambda ax: lead_lines(ax, positions, style)


def _bp_per_char(style: Style, span: float) -> float:
    """Approximate width of one gene-name character, in bp (``CHAR_EM`` em per glyph)."""
    from gwaslab.viz.layout.figure import figure_size

    width_pt = figure_size(style)[0] * 72.0
    return CHAR_EM * float(style["genes.fontsize"]) / width_pt * span


__all__ = ["HEADROOM", "HEADROOM_COLORBAR", "HEADROOM_LABELS", "PIP_RATIO", "STUDY_RATIO", "draw_region_panel",
           "gene_track", "gene_track_ratio", "genes_panel", "has_ld", "lead_lines", "lead_marks", "lead_positions",
           "pip_panel", "region_labels", "region_style_section", "regional_panel"]

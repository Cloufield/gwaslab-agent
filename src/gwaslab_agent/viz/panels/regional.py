"""Regional panels: LD-coloured association panel, gene track, PIP panel.

Builders of :class:`~gwaslab_agent.viz.layout.panel.Panel` on a
:class:`~gwaslab_agent.viz.coords.RegionCoord`, shared by ``plot_region``, the regional form of
``plot_stacked`` and the ``regional`` panel kind of ``gl.plot_panels`` layouts. Data come
from ``prepare.region`` (``region_panel``: window, lead, r², highlights) and
``prepare.credible_sets``.

Style sections read: scatter, highlight, ld, labels, thresholds, genes, recombination.
"""

from __future__ import annotations

from typing import Callable, Iterable, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layers.arcs import ld_links as ld_links_layer
from gwaslab_agent.viz.layers.genes import genes as genes_layer
from gwaslab_agent.viz.layers.genes import row_height_pt
from gwaslab_agent.viz.layers.ld import ld as ld_layer
from gwaslab_agent.viz.layers.ld import ld_legend, lead_labels
from gwaslab_agent.viz.layers.recombination import recombination as recombination_layer
from gwaslab_agent.viz.layers.thresholds import thresholds as thresholds_layer
from gwaslab_agent.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.labels import check_anno, select_labels
from gwaslab_agent.viz.layout.figure import figure_size
from gwaslab_agent.viz.prepare.region import (
    GENE_GAP,
    gene_leads,
    genes_at,
    ld_link_pairs,
    name_bp_per_char,
    stack_genes,
)
from gwaslab_agent.viz.themes import Style

#: Height ratio of a regional association panel (gene track and PIP panels are relative to it).
STUDY_RATIO = 3.0
PIP_RATIO = 1.5
#: y-axis top as a multiple of the highest point, without and with labels.
HEADROOM = 1.1
HEADROOM_LABELS = 1.2
#: Height / width of one regional study panel in a stacked figure (gene track sized against it).
STUDY_ASPECT = 0.22

def region_style_section(style: Style) -> dict:
    """``ld`` section with the ``scatter`` and ``highlight`` sections nested (layers ``ld``, ``ld_legend``)."""
    return {**style.section("ld"), "scatter": style.section("scatter"), "highlight": style.section("highlight"),
            "colorbar": style.section("colorbar")}


def gene_track(genes: pd.DataFrame, window: Tuple[int, int], lead_positions, style: Style,
               lead_colors: Optional[Sequence[Optional[str]]] = None,
               lead_scores: Optional[Sequence[float]] = None) -> pd.DataFrame:
    """Gene rows of the window (``prepare.region.stack_genes``), genes at a lead highlighted.

    With ``lead_colors`` (one per lead; None = ``genes.highlight_color``), ``HIGHLIGHT_COLOR``
    holds the colour of the lead in each gene, the most significant (``lead_scores``) when a
    gene holds several."""
    start, end = window
    width_pt = figure_size(style)[0] * 72.0
    track = stack_genes(genes, window=(start, end), min_gap=GENE_GAP * (end - start),
                        bp_per_char=name_bp_per_char(width_pt, style["genes.fontsize"], end - start))
    track["HIGHLIGHT"] = genes_at(track, lead_positions)
    if lead_colors is not None and any(c is not None for c in lead_colors):
        positions = list(lead_positions)
        scores = list(lead_scores) if lead_scores is not None else [0.0] * len(positions)
        which = gene_leads(track, positions, scores)
        track["HIGHLIGHT_COLOR"] = [lead_colors[i] if i >= 0 else None for i in which]
    return track


def gene_track_ratio(track: pd.DataFrame, style: Style, study_height_pt: Optional[float] = None) -> float:
    """Height of the gene track relative to a regional panel of ratio ``STUDY_RATIO``.

    Each gene row gets :func:`gwaslab_agent.viz.layers.genes.row_height_pt` of
    ``genes.fontsize``; ``study_height_pt`` is the height of a regional panel
    (``STUDY_ASPECT`` x the figure width by default).
    """
    n_rows = int(track["row"].max()) + 1 if len(track) else 1
    if study_height_pt is None:
        study_height_pt = STUDY_ASPECT * figure_size(style)[0] * 72.0
    return STUDY_RATIO * n_rows * row_height_pt(style["genes.fontsize"]) / max(study_height_pt, 1.0)


def check_leads(lead: Optional[Sequence[str]], style: Style, *, op_name: str) -> None:
    """``lead`` is a list of variant IDs, at most one per ``ld.multi_colors`` colour."""
    if lead is None:
        return
    if isinstance(lead, str):
        raise UsageError(f"{op_name}: lead takes a list of variant IDs: lead=[{lead!r}]")
    n = len(style["ld.multi_colors"])
    if len(lead) > n:
        raise UsageError(f"{op_name}: {len(lead)} leads, but ld.multi_colors has {n} colours "
                         f"(one per lead); add colours with style_overrides")


def region_labels(window: pd.DataFrame, *, anno: Optional[str], max_rows: int,
                  anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                  log: Optional[Log] = None, op_name: str = "viz.plot_region") -> Optional[pd.DataFrame]:
    """Variants to label in a regional panel (the lead and highlights by default), or None without ``anno``.

    See :func:`gwaslab_agent.viz.prepare.labels.select_labels`.
    """
    check_anno(anno, window.columns, op_name=op_name, anno_set=anno_set, anno_alias=anno_alias)
    if anno is None:
        return None
    return select_labels(window, anno=anno, default=window["LABEL"], rank="MLOG10P", max_rows=max_rows,
                         anno_set=anno_set, anno_alias=anno_alias, log=log, what="Lead and highlighted variants",
                         op_name=op_name)


def draw_region_panel(ax, window: pd.DataFrame, style: Style, *, sig_level: float,
                      labels: Optional[pd.DataFrame] = None,
                      legend: bool = True, ylabel: str = MLOG10P_LABEL, lead_label: Optional[str] = None) -> None:
    """Draw one regional panel: LD-coloured variants, threshold, r² legend, labels, y range.

    Parameters
    ----------
    window : pandas.DataFrame
        ``prepare.region.region_panel`` output.
    legend : bool
        Unused: the r² key is drawn by the panel core (:func:`r2_key`).
    lead_label : str, optional
        Legend text of the lead marker (one lead); its variant ID by default.
    """
    section = region_style_section(style)
    if style["ld.links"]:  # lines from each variant to its lead (v4 ld_link), behind the points
        ld_links_layer(ax, ld_link_pairs(window, float(style["ld.link_threshold"])), style.section("ld"))
    ld_layer(ax, window, section)
    thr = -np.log10(sig_level)
    thresholds_layer(ax, [thr], style.section("thresholds"))
    lead_lines(ax, lead_positions(window), style, colors=lead_colors(window, style))
    headroom = HEADROOM_LABELS if labels is not None and len(labels) else HEADROOM
    ymax = max(float(window["MLOG10P"].max()), thr)
    ax.set_ylim(0, ymax * headroom)
    ax.set_ylabel(ylabel)
    if labels is not None and len(labels):  # placed in points, so after the y range is fixed
        lead_labels(ax, labels, style.section("labels"))


def has_missing_ld(window: pd.DataFrame) -> bool:
    """Some variant other than the leads has no r² (the key then shows "NA")."""
    return bool(np.isnan(window.loc[~window["LEAD"], "R2"].to_numpy(dtype=float)).any())


def r2_key(window: pd.DataFrame, lead_label: Optional[str] = None, *, show_missing: bool | None = None):
    """The r² key of a regional panel, drawn by the panel core (``layout.keys``).

    A colour bar (``ld.legend: colorbar``, one lead), framed bars (one per lead) or a key of
    markers above the panel; when another panel sits above, the bar or bars go into a band
    inside the top of the panel instead (the right edge holds the recombination axis)."""
    from gwaslab_agent.viz.layout.keys import Key

    leads = lead_names(window)
    if show_missing is None:
        show_missing = has_missing_ld(window)

    def draw(fig, ax, style, slot):
        ld_legend(ax, None, region_style_section(style), lead_label=lead_label or leads[0],
                  show_missing=show_missing, leads=leads if len(leads) > 1 else None,
                  inside=slot == "top")

    return Key(draw, slot="above", fallback="top")


def lead_lines(ax, positions, style: Style, colors: Optional[Sequence[Optional[str]]] = None) -> None:
    """Vertical lines at the lead positions when ``ld.lead_line`` is set.

    ``colors`` gives one colour per position (several leads: ``ld.multi_colors``; None
    entries and no ``colors``: ``ld.lead_line_color``).
    """
    if not style["ld.lead_line"]:
        return
    positions = list(pd.Series(positions, dtype="float64"))
    default = style["ld.lead_line_color"]
    colors = [c or default for c in colors] if colors is not None else [default] * len(positions)
    for pos, color in dict(zip(positions, colors)).items():
        ax.axvline(pos, color=color, linestyle=style["ld.lead_line_style"],
                   linewidth=style["ld.lead_line_width"], zorder=1)


def ordered_leads(window: pd.DataFrame) -> pd.DataFrame:
    """The lead variants of a :func:`gwaslab_agent.viz.prepare.region.region_panel` window, in lead order."""
    return window.loc[window["LEAD"]].sort_values("LEAD_GROUP", kind="stable")


def lead_names(window: pd.DataFrame) -> list:
    """Variant ID (``SNPID``, ``rsID`` or ``CHR:POS``) of every lead, in lead order."""
    return [variant_name(row) for _, row in ordered_leads(window).iterrows()]


def lead_signature(window: pd.DataFrame) -> tuple | None:
    """Ordered lead identities by position and allele pair, when the alleles are known."""
    columns = ["CHR", "POS", "EA", "NEA"]
    if not set(columns).issubset(window.columns):
        return None
    leads = ordered_leads(window)[columns]
    if leads.isna().to_numpy().any():
        return None
    return tuple((chrom, pos, frozenset((ea, nea))) for chrom, pos, ea, nea in leads.itertuples(index=False, name=None))


def lead_colors(window: pd.DataFrame, style: Style) -> Optional[list]:
    """``ld.multi_colors`` of the leads (in lead order) when there are several; None for one lead."""
    rows = ordered_leads(window)
    if len(rows) < 2:
        return None
    colors = style["ld.multi_colors"]
    return [colors[int(g) % len(colors)] for g in rows["LEAD_GROUP"]]


def lead_scores(window: pd.DataFrame) -> list:
    """``MLOG10P`` of the leads, in lead order."""
    return [float(v) for v in ordered_leads(window)["MLOG10P"]]


def lead_markers(window: pd.DataFrame, style: Style) -> Optional[list]:
    """``ld.multi_markers`` of the leads (in lead order) when there are several; None for one lead."""
    rows = ordered_leads(window)
    if len(rows) < 2:
        return None
    markers = style["ld.multi_markers"]
    return [markers[int(g) % len(markers)] for g in rows["LEAD_GROUP"]]


def variant_name(row: pd.Series) -> str:
    """``SNPID``, else ``rsID``, else ``CHR:POS`` of one variant."""
    for col in ("SNPID", "rsID"):
        if col in row.index and pd.notna(row[col]):
            return str(row[col])
    return f"{row['CHR']}:{row['POS']}"


def lead_positions(window: pd.DataFrame) -> pd.Series:
    """Positions of the lead variant(s) of a :func:`gwaslab_agent.viz.prepare.region.region_panel` window, in lead order."""
    return ordered_leads(window)["POS"]


def has_ld(window: pd.DataFrame) -> bool:
    """True when a variant other than the lead has an r²."""
    return bool(np.isfinite(window.loc[~window["LEAD"], "R2"]).any())


def regional_panel(window: pd.DataFrame, *, sig_level: float, labels: Optional[pd.DataFrame] = None,
                   legend: bool = True,
                   ylabel: str = MLOG10P_LABEL, recombination: Optional[pd.DataFrame] = None,
                   recombination_ylabel: bool = True, height_ratio: float = STUDY_RATIO,
                   lead_label: Optional[str] = None, legend_show_missing: bool | None = None) -> Panel:
    """LD-coloured association panel of one study (marks its own lead; ``marks=False``).

    ``recombination`` (``POS``/``RATE``) adds the rate on a twin y axis behind the points;
    ``recombination_ylabel`` titles that axis (once per stacked figure); ``lead_label``
    is the legend text of the lead marker (one lead; its variant ID by default).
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

    return Panel(draw=draw, height_ratio=height_ratio, marks=False,
                 keys=[r2_key(window, lead_label, show_missing=legend_show_missing)] if legend else [])


def genes_panel(track: pd.DataFrame, window: Tuple[int, int], height_ratio: float) -> Panel:
    """Gene track (:func:`gene_track` rows) under the association panels."""
    def draw(ax, style):
        genes_layer(ax, track, style.section("genes"), window=window)

    return Panel(draw=draw, height_ratio=height_ratio)


def pip_panel(pts: pd.DataFrame, height_ratio: float = PIP_RATIO,
              leads: Optional[Callable[[], Sequence[Tuple[float, Optional[str], Optional[str]]]]] = None,
              *, title: str | None = None) -> Panel:
    """Fine-mapping PIPs coloured by credible set (``prepare.credible_sets.pip_points``).

    ``leads`` returns ``(position, colour, marker)`` of the figure's leads when the panel is
    drawn (after every regional panel added its own); a credible set paired with a coloured
    lead (several leads: ``ld.multi_colors``) takes that lead's colour and marker, so the
    two panels match. The credible-set legend is a key: a row above the panel when it is the
    top one, else beside its right edge (``layout.keys``)."""
    from gwaslab_agent.viz.layout.keys import Key
    from gwaslab_agent.viz.plots.credible_sets import draw_pipcs, pip_legend
    from gwaslab_agent.viz.prepare.credible_sets import pair_sets_with_leads

    def draw(ax, style):
        coloured = [(p, c, m) for p, c, m in (leads() if leads else []) if c is not None]
        pairs = pair_sets_with_leads(pts, [p for p, _, _ in coloured])
        draw_pipcs(ax, pts, style, set_styles={cs: coloured[i][1:] for cs, i in pairs.items()})

    return Panel(draw=draw, height_ratio=height_ratio, ylabel=title,
                 keys=[Key(lambda fig, ax, style, slot: pip_legend(ax, pts, style, slot), slot="above")])


def lead_marks(positions: Iterable[float], style: Style, colors: Optional[Sequence[Optional[str]]] = None):
    """``Stack.marks``: the lead line (``ld.lead_line``) at every lead position (``colors``: one per lead)."""
    positions = list(positions)
    return lambda ax: lead_lines(ax, positions, style, colors=colors)


__all__ = ["HEADROOM", "HEADROOM_LABELS", "PIP_RATIO", "STUDY_ASPECT", "STUDY_RATIO", "draw_region_panel",
           "check_leads", "gene_track", "gene_track_ratio", "genes_panel", "has_ld", "has_missing_ld",
           "lead_colors", "lead_lines", "lead_marks", "lead_markers", "lead_scores", "r2_key",
           "lead_names", "lead_positions", "lead_signature", "ordered_leads", "pip_panel", "region_labels", "region_style_section",
           "regional_panel", "variant_name"]

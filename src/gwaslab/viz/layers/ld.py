"""Regional association points coloured by LD with the lead variant, its legend and labels.

Layers (contract in :mod:`gwaslab.viz.layers`):

- ``ld`` — variants at (``POS``, ``MLOG10P``) coloured by the 5 r² bins of ``ld.*``
  (``ld.missing_color`` without r²), the lead drawn with ``highlight.lead_*`` and
  highlighted variants drawn in ``highlight.colors[0]`` at ``highlight.size``. With
  several leads (``LEAD_GROUP``), each variant takes the colour and marker of its lead
  (``ld.multi_colors``, ``ld.multi_markers``), lighter for lower r².
- ``ld_legend`` — the r² key. ``ld.legend: bars`` (default): above the panel, one framed
  bar per lead, the lead's marker in a cell at its left end and its r² shades after it,
  the variant ID to the left; ticks and r² values at the bin edges under the bottom bar, a
  separate "NA" cell when some variant has no r². ``markers``: one legend entry per r² bin
  plus the lead marker above the panel; ``colorbar``: a colour bar inside the panel. With
  several leads it is always ``bars``.

Markers are outlined in ``ld.edgecolor`` when ``ld.edgewidth`` > 0.
- ``lead_labels`` — text labels beside the chosen variants (lead and highlights by default).

``ld`` and ``ld_legend`` read the ``ld`` section with the ``scatter`` and ``highlight``
sections nested under it (the plot passes
``{**style.section("ld"), "scatter": style.section("scatter"), "highlight": style.section("highlight")}``).
"""

from __future__ import annotations

from typing import Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer
from gwaslab.viz.layers.labels import side_labels
from gwaslab.viz.prepare.region import ld_bin


def _area(diameter_pt: float) -> float:
    """matplotlib scatter size (pt²) from a marker diameter in pt."""
    return float(diameter_pt) ** 2


@register_layer("ld")
def ld(ax, data: pd.DataFrame, style_section: Mapping, *, x: str = "POS", y: str = "MLOG10P",
       r2: str = "R2", lead: str = "LEAD", highlight: Optional[str] = "HIGHLIGHT",
       group: str = "LEAD_GROUP") -> None:
    """Scatter the regional variants coloured by r² bin.

    Parameters
    ----------
    data : pandas.DataFrame
        Prepared window (``prepare.region.join_ld``): ``x``, ``y``, ``r2`` and bool ``lead``
        columns, optional bool ``highlight`` column and int ``group`` column (the lead each
        variant is in highest LD with; used when there are several leads).
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    """
    sc = style_section["scatter"]
    hl = style_section["highlight"]
    bins = ld_bin(data[r2].to_numpy(dtype="float64"), style_section["bins"])
    is_lead = data[lead].to_numpy(dtype=bool) if lead in data.columns else np.zeros(len(data), bool)
    edge = _edge(style_section)
    common = dict(alpha=sc["alpha"], rasterized=sc["rasterized"], **edge)
    xs, ys = data[x].to_numpy(), data[y].to_numpy()
    multi = int(is_lead.sum()) > 1 and group in data.columns
    groups = data[group].to_numpy(dtype="int64") if multi else np.zeros(len(data), dtype="int64")
    if multi:
        shades = [multi_shades(c, len(style_section["bins"])) for c in style_section["multi_colors"]]
        point_colors = np.array([style_section["missing_color"] if b < 0 else shades[g % len(shades)][b]
                                 for g, b in zip(groups, bins)], dtype=object)
        markers = list(style_section["multi_markers"])
    else:
        colors = np.array(list(style_section["colors"]) + [style_section["missing_color"]], dtype=object)
        point_colors = colors[np.where(bins < 0, len(colors) - 1, bins)]
    # missing r2 first, then bins in increasing r2 so high-LD points are on top
    order = np.argsort(bins, kind="stable")
    order = order[~is_lead[order]]
    if multi:  # one scatter per marker (missing r2 in the scatter marker), each in r2 order
        kind = np.where(bins[order] < 0, -1, groups[order] % len(markers))
        for k in np.unique(kind):
            o = order[kind == k]
            ax.scatter(xs[o], ys[o], s=_area(sc["size"]), c=list(point_colors[o]), zorder=2,
                       marker=sc["marker"] if k < 0 else markers[k], **common)
    else:
        ax.scatter(xs[order], ys[order], s=_area(sc["size"]), c=list(point_colors[order]), zorder=2,
                   marker=sc["marker"], **common)
    if highlight is not None and highlight in data.columns:
        hmask = data[highlight].to_numpy(dtype=bool) & ~is_lead
        if hmask.any():
            ax.scatter(xs[hmask], ys[hmask], s=_area(hl["size"]), c=hl["colors"][0], zorder=3,
                       marker=sc["marker"], **common)
    if multi:
        for i in np.flatnonzero(is_lead):
            g = groups[i]
            ax.scatter(xs[i], ys[i], s=_area(hl["lead_size"]), c=style_section["multi_colors"][g % len(shades)],
                       marker=markers[g % len(markers)], zorder=4, rasterized=False, **edge)
    elif is_lead.any():
        ax.scatter(xs[is_lead], ys[is_lead], s=_area(hl["lead_size"]),
                   c=hl["lead_color"], marker=hl["lead_marker"], zorder=4, rasterized=False, **edge)


#: Lightest shade of a lead colour (lowest r² bin), as the share of the colour mixed with white.
MULTI_LIGHTEST = 0.2


def multi_shades(color, n_bins: int) -> list:
    """``n_bins`` shades of ``color`` from light (low r²) to the full colour (r² bin of 1)."""
    from matplotlib.colors import to_hex, to_rgb

    rgb = np.array(to_rgb(color))
    shares = np.linspace(MULTI_LIGHTEST, 1.0, n_bins)
    return [to_hex(1.0 - s * (1.0 - rgb)) for s in shares]


def _edge(style_section: Mapping) -> dict:
    """scatter outline kwargs from ``ld.edgecolor`` / ``ld.edgewidth``."""
    width = float(style_section["edgewidth"])
    return {"edgecolors": style_section["edgecolor"] if width > 0 else "none", "linewidths": width}


def bin_labels(bins) -> list:
    """Legend text of the 5 r² bins: ``0–0.2``, ``0.2–0.4``, ..."""
    edges = [0.0] + [float(b) for b in bins]
    return [f"{edges[i]:g}–{edges[i + 1]:g}" for i in range(len(bins))]


@register_layer("ld_legend")
def ld_legend(ax, data, style_section: Mapping, *, lead_label: str = "Lead",
              show_missing: bool = True, leads: Optional[Sequence[str]] = None, inside: bool = False) -> None:
    """Key of the r² bins (and the lead marker) on ``ax``.

    ``ld.legend: bars`` puts a framed bar above the axes (:func:`_lead_bars`);
    ``markers`` puts a two-row legend above the axes; ``colorbar`` puts a
    colour bar with the bin edges inside the axes, top right, the lead marker to its left
    (the plot leaves headroom for it).

    Parameters
    ----------
    data : ignored
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    leads : list of str, optional
        Names of the leads when there are several: one bar per lead above the panel
        (whatever ``ld.legend``).
    inside : bool
        Bars in a band inside the top of the axes (``bars`` and ``markers``), for a panel
        with another panel above it.
    """
    from matplotlib.lines import Line2D
    from matplotlib.transforms import ScaledTranslation

    if leads is not None and len(leads) > 1:
        _lead_bars(ax, style_section, leads, show_missing=show_missing, inside=inside)
        return
    if style_section["legend"] == "bars" or (inside and style_section["legend"] == "markers"):
        _lead_bars(ax, style_section, [lead_label], show_missing=show_missing, inside=inside)
        return
    if style_section["legend"] == "colorbar":
        _ld_colorbar(ax, style_section, lead_label=lead_label)
        return
    sc = style_section["scatter"]
    hl = style_section["highlight"]
    edge_width = float(style_section["edgewidth"])

    def handle(color, marker, size):
        return Line2D([], [], linestyle="none", marker=marker, markersize=size,
                      markerfacecolor=color, markeredgewidth=edge_width,
                      markeredgecolor=style_section["edgecolor"] if edge_width > 0 else color)

    # two rows above the axes (so the legend never covers points): the r² bins, highest
    # first ("r²" prefixes the top bin), and below them NA and the lead marker. Two legends,
    # so a long lead variant ID does not widen a bin column.
    labels = bin_labels(style_section["bins"])[::-1]
    handles = [handle(c, sc["marker"], hl["size"]) for c in style_section["colors"]][::-1]
    labels[0] = f"$r^2$ {labels[0]}"
    extra = [(handle(hl["lead_color"], hl["lead_marker"], hl["size"]), lead_label)]
    if show_missing:
        extra.insert(0, (handle(style_section["missing_color"], sc["marker"], hl["size"]), "NA"))
    opts = dict(loc="lower left", handletextpad=0.1, columnspacing=0.8, borderaxespad=0.2, borderpad=0.0)
    lower = ax.legend([h for h, _ in extra], [t for _, t in extra], ncol=len(extra),
                      bbox_to_anchor=(0.0, 1.0), **opts)
    fig = ax.figure
    height = lower.get_window_extent().height * 72.0 / fig.dpi
    shift = ScaledTranslation(0.0, height / 72.0, fig.dpi_scale_trans)
    ax.add_artist(lower)
    ax.legend(handles, labels, ncol=len(handles), bbox_to_anchor=(0.0, 1.0),
              bbox_transform=ax.transAxes + shift, **opts)


#: Colour bar box in axes fraction: left, bottom, width, height.
COLORBAR_BOX = (0.62, 0.86, 0.36, 0.05)


def _ld_colorbar(ax, style_section: Mapping, *, lead_label: str) -> None:
    """Discrete r² colour bar inside ``ax`` (top right), the lead marker to its left."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    hl = style_section["highlight"]
    edges = [0.0] + [float(b) for b in style_section["bins"]]
    cax = ax.inset_axes(COLORBAR_BOX)
    for lo, hi, color in zip(edges[:-1], edges[1:], style_section["colors"]):
        cax.add_patch(Rectangle((lo, 0), hi - lo, 1, facecolor=color, edgecolor="none"))
    cax.set_xlim(edges[0], edges[-1])
    cax.set_ylim(0, 1)
    cax.set_yticks([])
    cax.set_xticks(edges)
    cax.set_xticklabels([f"{e:g}" for e in edges])
    cax.tick_params(axis="x", length=0, pad=1)
    for spine in cax.spines.values():
        spine.set_visible(True)
    cax.set_title("$r^2$", pad=2)
    edge_width = float(style_section["edgewidth"])
    left, bottom, _, height = COLORBAR_BOX
    marker = Line2D([left - 0.03], [bottom + height / 2], transform=ax.transAxes, linestyle="none",
                    marker=hl["lead_marker"], markersize=hl["size"] * 1.5, markerfacecolor=hl["lead_color"],
                    markeredgewidth=edge_width,
                    markeredgecolor=style_section["edgecolor"] if edge_width > 0 else hl["lead_color"],
                    clip_on=False)
    ax.add_line(marker)
    ax.text(left - 0.06, bottom + height / 2, lead_label, transform=ax.transAxes, ha="right", va="center")


#: Lead bars (``ld.legend: bars``): height of one bar and gap above the axes (font sizes);
#: marker cell width (font sizes); gap between bars (share of a bar); tick length (pt).
BAR_EM = 1.5
BAR_GAP_EM = 2.2
MARKER_CELL_EM = 1.9
BAR_SPACING = 0.22
BAR_TICK = 2.5
#: Smallest width of one r² cell, in font sizes (room for its edge value).
R2_CELL_EM = 2.6
#: Gap between the bars and the NA cell, as a share of the marker cell.
NA_GAP = 0.4
#: Bars inside the axes: room above the bars (r² title) and the band besides the bars
#: (title, tick values, gap above the data), in font sizes; largest band, axes fraction.
INSIDE_TITLE_EM = 1.4
INSIDE_EM = 4.4
INSIDE_MAX_BAND = 0.6


def _lead_bars(ax, style_section: Mapping, leads: Sequence[str], *, show_missing: bool = False,
               inside: bool = False) -> None:
    """One framed bar per lead above ``ax`` (right-aligned with :data:`COLORBAR_BOX`): the
    lead's marker in a cell at the left end, its r² shades after it, its name to the left.
    ``inside``: in a band inside the top of ``ax`` instead, made by raising the y limit (when
    another panel sits above).

    One lead: ``highlight.lead_marker`` / ``lead_color`` and the ``ld.colors`` bins; several:
    ``ld.multi_markers`` / ``multi_colors`` and the shades of :func:`multi_shades`, first lead
    on top. Ticks and values at the bin edges under the bottom bar; with ``show_missing``, a
    framed ``ld.missing_color`` cell right of the bottom bar, "NA" under it.
    """
    import matplotlib as mpl
    from matplotlib.patches import Rectangle

    hl = style_section["highlight"]
    n = len(leads)
    fig = ax.figure
    w_in, h_in = fig.get_size_inches()
    pos = ax.get_position()
    height_pt, width_pt = max(pos.height * h_in * 72.0, 1.0), max(pos.width * w_in * 72.0, 1.0)
    font = float(mpl.rcParams["font.size"])
    bar_h = BAR_EM * font / height_pt
    cell = MARKER_CELL_EM * font / width_pt  # marker cell, axes fraction
    edges = [0.0] + [float(b) for b in style_section["bins"]]
    na = cell * (1 + NA_GAP) if show_missing else 0.0
    # the r² cells: at least R2_CELL_EM each so the edge values do not touch; a narrow
    # panel widens the bars to the left, keeping the right edge of COLORBAR_BOX
    width = max(COLORBAR_BOX[2] - na, (len(edges) - 1) * R2_CELL_EM * font / width_pt)
    total = width + na
    left = COLORBAR_BOX[0] + COLORBAR_BOX[2] - total
    span = n + BAR_SPACING * (n - 1)
    if inside:  # band: title, bars, ticks and values, a gap above the data
        band = min((INSIDE_EM + BAR_EM * span) * font / height_pt, INSIDE_MAX_BAND)
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0, y0 + (y1 - y0) / (1.0 - band))
        bottom = 1.0 - (INSIDE_TITLE_EM * font / height_pt) - bar_h * span
    else:
        bottom = 1.0 + BAR_GAP_EM * font / height_pt
    box = (left - cell, bottom, cell + total, bar_h * span)
    cax = ax.inset_axes(box)
    m = cell / width  # marker cell in r² units
    x_na = 1.0 + NA_GAP * m
    cax.set_xlim(-m, 1.0 + na / width)
    cax.set_ylim(0, span)
    for spine in cax.spines.values():
        spine.set_visible(False)
    cax.patch.set_visible(False)
    edge_width = float(style_section["edgewidth"])
    ink, lw = mpl.rcParams["axes.edgecolor"], float(mpl.rcParams["axes.linewidth"])  # frames as the axes
    frame = dict(facecolor="none", edgecolor=ink, linewidth=lw, clip_on=False, zorder=3)
    if n == 1:
        rows = [(list(style_section["colors"]), hl["lead_color"], hl["lead_marker"])]
    else:
        colors, markers = style_section["multi_colors"], style_section["multi_markers"]
        rows = [(multi_shades(colors[r % len(colors)], len(edges) - 1), colors[r % len(colors)],
                 markers[r % len(markers)]) for r in range(n)]
    for row, (name, (shades, color, marker)) in enumerate(zip(leads, rows)):
        y0 = (n - 1 - row) * (1 + BAR_SPACING)  # first lead on top
        for lo, hi, c in zip(edges[:-1], edges[1:], shades):
            cax.add_patch(Rectangle((lo, y0), hi - lo, 1, facecolor=c, edgecolor="none"))
        cax.plot([-m / 2], [y0 + 0.5], linestyle="none", marker=marker, markersize=hl["size"] * 1.5,
                 markerfacecolor=color, markeredgewidth=edge_width,
                 markeredgecolor=style_section["edgecolor"] if edge_width > 0 else color, clip_on=False, zorder=4)
        cax.plot([0, 0], [y0, y0 + 1], color=ink, linewidth=lw * 0.6, clip_on=False, zorder=3)
        cax.add_patch(Rectangle((-m, y0), 1 + m, 1, **frame))
        cax.text(-m, y0 + 0.5, f"{name} ", ha="right", va="center", clip_on=False)
    if show_missing:
        cax.add_patch(Rectangle((x_na, 0), m, 1, facecolor=style_section["missing_color"], edgecolor="none"))
        cax.add_patch(Rectangle((x_na, 0), m, 1, **frame))
    cax.set_yticks([])
    cax.set_xticks(edges)
    cax.set_xticklabels([f"{e:g}" for e in edges])
    cax.tick_params(axis="x", length=BAR_TICK, width=lw * 0.75, direction="out", pad=1)
    if show_missing:
        size = cax.xaxis.get_ticklabels()[0].get_fontsize()
        pad_pt = cax.xaxis.get_major_ticks()[0].get_pad()
        cax.annotate("NA", (x_na + m / 2, 0), xytext=(0, -(BAR_TICK + pad_pt)), textcoords="offset points",
                     ha="center", va="top", fontsize=size, annotation_clip=False)
    cax.text(0.5, span, "$r^2$", ha="center", va="bottom")


@register_layer("lead_labels")
def lead_labels(ax, data: pd.DataFrame, style_section: Mapping, *, text: str = "label", x: str = "POS",
                y: str = "MLOG10P") -> None:
    """Label every row of ``data`` beside its point, in row order (most important first).

    Parameters
    ----------
    data : pandas.DataFrame
        Rows to label (``gwaslab.viz.panels.regional.region_labels``).
    style_section : mapping
        ``labels`` section (see :func:`gwaslab.viz.layers.labels.side_labels`).
    text : str
        Column holding the label text.
    """
    side_labels(ax, data, style_section, x=x, y=y, text=text)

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
  separate "NA" cell when some variant has no r². ``markers``: one key (``r2``) with an
  entry per r² bin, NA and the lead marker, placed like every legend (``legend.*``);
  ``colorbar``: a horizontal colour bar (``colorbar.*``) above the panel, right-aligned, or
  inside its top right (``colorbar.position: inside``, or a panel under other panels),
  the r² title and the lead marker to its left and an NA cell to its right. With several
  leads it is always ``bars``.

Markers are outlined in ``ld.edgecolor`` when ``ld.edgewidth`` > 0.
- ``lead_labels`` — text labels beside the chosen variants (lead and highlights by default).

``ld`` and ``ld_legend`` read the ``ld`` section with the ``scatter``, ``highlight`` and
``colorbar`` sections nested under it (the plot passes
``{**style.section("ld"), "scatter": style.section("scatter"), "highlight": ..., "colorbar": ...}``).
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
    ``markers`` draws the ``r2`` key (:func:`gwaslab.viz.layers.legend.draw_key`); ``colorbar``
    puts a colour bar with the bin edges above the axes, right-aligned (``inside``: inside
    the top right; the plot leaves headroom for it), the lead marker to its left.

    Parameters
    ----------
    data : ignored
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    leads : list of str, optional
        Names of the leads when there are several: one bar per lead above the panel
        (whatever ``ld.legend``).
    inside : bool
        Bars in a band inside the top of the axes (``bars`` and ``markers``), or the colour
        bar inside the top right, for a panel with another panel above it.
    """
    from matplotlib.lines import Line2D

    if leads is not None and len(leads) > 1:
        _lead_bars(ax, style_section, leads, show_missing=show_missing, inside=inside)
        return
    if style_section["legend"] == "bars" or (inside and style_section["legend"] == "markers"):
        _lead_bars(ax, style_section, [lead_label], show_missing=show_missing, inside=inside)
        return
    if style_section["legend"] == "colorbar":
        bar = style_section.get("colorbar") or {"position": "inside", "length": 25, "thickness": 2}
        if bar["position"] != "none":
            _ld_colorbar(ax, style_section, bar, lead_label=lead_label, show_missing=show_missing,
                         inside=inside or bar["position"] == "inside")
        return
    sc = style_section["scatter"]
    hl = style_section["highlight"]
    edge_width = float(style_section["edgewidth"])

    def handle(color, marker, size):
        return Line2D([], [], linestyle="none", marker=marker, markersize=size,
                      markerfacecolor=color, markeredgewidth=edge_width,
                      markeredgecolor=style_section["edgecolor"] if edge_width > 0 else color)

    # one key, entries highest r² first, then NA and the lead marker
    labels = bin_labels(style_section["bins"])[::-1]
    handles = [handle(c, sc["marker"], hl["size"]) for c in style_section["colors"]][::-1]
    if show_missing:
        handles.append(handle(style_section["missing_color"], sc["marker"], hl["size"]))
        labels.append("NA")
    handles.append(handle(hl["lead_color"], hl["lead_marker"], hl["size"]))
    labels.append(lead_label)
    from gwaslab.viz.layers.legend import draw_key

    draw_key(ax, handles, labels, name="r2", title="$r^2$", slot="right" if inside else None)


#: Colour bar box in axes fraction: left, bottom, width, height (also the right edge of the bars).
COLORBAR_BOX = (0.62, 0.86, 0.36, 0.05)
#: Colour bar: inset from the axes top inside (pt); NA cell width and gap (r² units).
COLORBAR_INSET_PT = 6.0
NA_CELL, NA_CELL_GAP = 0.1, 0.16


def _ld_colorbar(ax, style_section: Mapping, bar: Mapping, *, lead_label: str, show_missing: bool = False,
                 inside: bool = False) -> None:
    """Discrete r² colour bar, ``colorbar.length`` x ``colorbar.thickness`` mm, right-aligned
    with ``ax``: above it, or inside its top right (``inside``). Bin edges under the bar, an
    NA cell right of it (``show_missing``); the r² title, and left of that the lead marker and
    its name, beside it. The bar is an inset axes with ``gid="gl-key:r2"``."""
    import matplotlib as mpl
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    fig = ax.figure
    hl = style_section["highlight"]
    font = float(mpl.rcParams["font.size"])
    w_in, h_in = fig.get_size_inches()
    pos = ax.get_position()
    width_pt, height_pt = max(pos.width * w_in * 72.0, 1.0), max(pos.height * h_in * 72.0, 1.0)
    edges = [0.0] + [float(b) for b in style_section["bins"]]
    extra = NA_CELL + NA_CELL_GAP if show_missing else 0.0
    length_pt = float(bar["length"]) / 25.4 * 72.0 * (1.0 + extra)
    w = min(length_pt / width_pt, 0.6)
    h = float(bar["thickness"]) / 25.4 * 72.0 / height_pt
    if inside:
        bottom = 1.0 - (COLORBAR_INSET_PT + 2.0 * font) / height_pt - h  # the r² values under the bar
        y0, y1 = ax.get_ylim()
        band = 1.0 - bottom + (COLORBAR_INSET_PT / height_pt)
        ax.set_ylim(y0, y0 + (y1 - y0) / max(1.0 - band, 0.3))
    else:
        bottom = 1.0 + (1.8 * font + 2.0) / height_pt  # tick values between the bar and the axes
    left = 1.0 - w
    cax = ax.inset_axes((left, bottom, w, h))
    cax.set_gid("gl-key:r2")
    for lo, hi, color in zip(edges[:-1], edges[1:], style_section["colors"]):
        cax.add_patch(Rectangle((lo, 0), hi - lo, 1, facecolor=color, edgecolor="none"))
    ticks, texts = list(edges), [f"{e:g}" for e in edges]
    if show_missing:
        x_na = edges[-1] + NA_CELL_GAP
        cax.add_patch(Rectangle((x_na, 0), NA_CELL, 1, facecolor=style_section["missing_color"],
                                edgecolor=mpl.rcParams["axes.edgecolor"], linewidth=mpl.rcParams["axes.linewidth"],
                                clip_on=False))
        ticks.append(x_na + NA_CELL / 2)
        texts.append("NA")
    cax.set_xlim(edges[0], edges[-1] + extra)
    cax.set_ylim(0, 1)
    cax.set_yticks([])
    cax.set_xticks(ticks)
    cax.set_xticklabels(texts)
    cax.tick_params(axis="x", length=0, pad=1)
    cax.patch.set_visible(False)
    for spine in cax.spines.values():
        spine.set_visible(False)
    cax.add_patch(Rectangle((edges[0], 0), edges[-1] - edges[0], 1, facecolor="none",
                            edgecolor=mpl.rcParams["axes.edgecolor"], linewidth=mpl.rcParams["axes.linewidth"],
                            clip_on=False))
    # left of the bar: "r²", then the lead marker and its name (offsets in points)
    from matplotlib.transforms import offset_copy

    mid = bottom + h / 2
    title = ax.text(left, mid, "$r^2$", transform=offset_copy(ax.transAxes, fig, x=-0.4 * font, units="points"),
                    ha="right", va="center", gid="gl-key:r2")
    title_pt = title.get_window_extent(fig._get_renderer()).width * 72.0 / fig.dpi
    edge_width = float(style_section["edgewidth"])
    x_marker = -(0.4 * font + title_pt + 1.4 * font)
    ax.add_line(Line2D([left], [mid], transform=offset_copy(ax.transAxes, fig, x=x_marker, units="points"),
                       linestyle="none", marker=hl["lead_marker"], markersize=hl["size"] * 1.3,
                       markerfacecolor=hl["lead_color"], markeredgewidth=edge_width,
                       markeredgecolor=style_section["edgecolor"] if edge_width > 0 else hl["lead_color"],
                       clip_on=False, gid="gl-key:r2"))
    ax.text(left, mid, lead_label, transform=offset_copy(ax.transAxes, fig, x=x_marker - 0.9 * font, units="points"),
            ha="right", va="center", gid="gl-key:r2")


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

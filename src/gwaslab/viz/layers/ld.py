"""Regional association points coloured by LD with the lead variant, its legend and labels.

Layers (contract in :mod:`gwaslab.viz.layers`):

- ``ld`` — variants at (``POS``, ``MLOG10P``) coloured by the 5 r² bins of ``ld.*``
  (``ld.missing_color`` without r²), the lead drawn with ``highlight.lead_*`` and
  highlighted variants drawn in ``highlight.colors[0]`` at ``highlight.size``.
- ``ld_legend`` — the r² key: one legend entry per r² bin plus the lead marker above the
  panel (``ld.legend: markers``), or a colour bar inside the panel (``colorbar``).

Markers are outlined in ``ld.edgecolor`` when ``ld.edgewidth`` > 0.
- ``lead_labels`` — text labels for the lead and highlighted variants.

``ld`` and ``ld_legend`` read the ``ld`` section with the ``scatter`` and ``highlight``
sections nested under it (the plot passes
``{**style.section("ld"), "scatter": style.section("scatter"), "highlight": style.section("highlight")}``).
"""

from __future__ import annotations

from typing import Mapping, Optional

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer
from gwaslab.viz.prepare.region import ld_bin


def _area(diameter_pt: float) -> float:
    """matplotlib scatter size (pt²) from a marker diameter in pt."""
    return float(diameter_pt) ** 2


@register_layer("ld")
def ld(ax, data: pd.DataFrame, style_section: Mapping, *, x: str = "POS", y: str = "MLOG10P",
       r2: str = "R2", lead: str = "LEAD", highlight: Optional[str] = "HIGHLIGHT") -> None:
    """Scatter the regional variants coloured by r² bin.

    Parameters
    ----------
    data : pandas.DataFrame
        Prepared window (``prepare.region.join_ld``): ``x``, ``y``, ``r2`` and bool ``lead``
        columns, optional bool ``highlight`` column.
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    """
    sc = style_section["scatter"]
    hl = style_section["highlight"]
    bins = ld_bin(data[r2].to_numpy(dtype="float64"), style_section["bins"])
    is_lead = data[lead].to_numpy(dtype=bool) if lead in data.columns else np.zeros(len(data), bool)
    colors = np.array(list(style_section["colors"]) + [style_section["missing_color"]], dtype=object)
    point_colors = colors[np.where(bins < 0, len(colors) - 1, bins)]
    edge = _edge(style_section)
    common = dict(marker=sc["marker"], alpha=sc["alpha"], rasterized=sc["rasterized"], **edge)
    # missing r2 first, then bins in increasing r2 so high-LD points are on top
    order = np.argsort(bins, kind="stable")
    order = order[~is_lead[order]]
    ax.scatter(data[x].to_numpy()[order], data[y].to_numpy()[order], s=_area(sc["size"]),
               c=list(point_colors[order]), zorder=2, **common)
    if highlight is not None and highlight in data.columns:
        hmask = data[highlight].to_numpy(dtype=bool) & ~is_lead
        if hmask.any():
            ax.scatter(data[x].to_numpy()[hmask], data[y].to_numpy()[hmask], s=_area(hl["size"]),
                       c=hl["colors"][0], zorder=3, **common)
    if is_lead.any():
        ax.scatter(data[x].to_numpy()[is_lead], data[y].to_numpy()[is_lead], s=_area(hl["lead_size"]),
                   c=hl["lead_color"], marker=hl["lead_marker"], zorder=4, rasterized=False, **edge)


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
              show_missing: bool = True) -> None:
    """Key of the r² bins (and the lead marker) on ``ax``.

    ``ld.legend: markers`` puts a two-row legend above the axes; ``colorbar`` puts a
    colour bar with the bin edges inside the axes, top right, the lead marker to its left
    (the plot leaves headroom for it).

    Parameters
    ----------
    data : ignored
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    """
    from matplotlib.lines import Line2D
    from matplotlib.transforms import ScaledTranslation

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


@register_layer("lead_labels")
def lead_labels(ax, data: pd.DataFrame, style_section: Mapping, *, text: str, x: str = "POS",
                y: str = "MLOG10P", which: Optional[str] = "LABEL") -> None:
    """Label rows with ``data[which]`` true using the text in column ``text``.

    Parameters
    ----------
    data : pandas.DataFrame
    style_section : mapping
        ``labels`` section (fontsize, fontstyle, color, arrow_linewidth, arrow_color, max).
    text : str
        Column holding the label text.
    which : str, optional
        Bool column selecting the rows to label; every row when ``None``.
    """
    rows = data if which is None else data.loc[data[which].to_numpy(dtype=bool)]
    rows = rows.sort_values(y, ascending=False).head(int(style_section["max"]))
    offset = 1.5 * float(style_section["fontsize"])
    for _, row in rows.iterrows():
        ax.annotate(str(row[text]), xy=(row[x], row[y]), xytext=(offset, offset / 2), textcoords="offset points",
                    ha="left", va="bottom", fontsize=style_section["fontsize"],
                    fontstyle=style_section["fontstyle"], color=style_section["color"],
                    arrowprops=dict(arrowstyle="-", linewidth=style_section["arrow_linewidth"],
                                    color=style_section["arrow_color"], shrinkA=0, shrinkB=2),
                    zorder=5)

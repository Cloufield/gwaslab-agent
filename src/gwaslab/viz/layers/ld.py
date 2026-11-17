"""Regional association points coloured by LD with the lead variant, its legend and labels.

Layers (contract in :mod:`gwaslab.viz.layers`):

- ``ld`` — variants at (``POS``, ``MLOG10P``) coloured by the 5 r² bins of ``ld.*``
  (``ld.missing_color`` without r²), the lead drawn with ``highlight.lead_*`` and
  highlighted variants drawn in ``highlight.colors[0]`` at ``highlight.size``.
- ``ld_legend`` — one legend entry per r² bin plus the lead marker.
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
    common = dict(marker=sc["marker"], alpha=sc["alpha"], linewidths=sc["edgewidth"],
                  rasterized=sc["rasterized"])
    # missing r2 first, then bins in increasing r2 so high-LD points are on top
    order = np.argsort(bins, kind="stable")
    order = order[~is_lead[order]]
    ax.scatter(data[x].to_numpy()[order], data[y].to_numpy()[order], s=_area(sc["size"]),
               c=list(point_colors[order]), edgecolors="none", zorder=2, **common)
    if highlight is not None and highlight in data.columns:
        hmask = data[highlight].to_numpy(dtype=bool) & ~is_lead
        if hmask.any():
            ax.scatter(data[x].to_numpy()[hmask], data[y].to_numpy()[hmask], s=_area(hl["size"]),
                       c=hl["colors"][0], edgecolors="none", zorder=3, **common)
    if is_lead.any():
        ax.scatter(data[x].to_numpy()[is_lead], data[y].to_numpy()[is_lead], s=_area(hl["lead_size"]),
                   c=hl["lead_color"], marker=hl["lead_marker"], edgecolors="none", zorder=4,
                   rasterized=False)


def bin_labels(bins) -> list:
    """Legend text of the 5 r² bins: ``0–0.2``, ``0.2–0.4``, ..."""
    edges = [0.0] + [float(b) for b in bins]
    return [f"{edges[i]:g}–{edges[i + 1]:g}" for i in range(len(bins))]


@register_layer("ld_legend")
def ld_legend(ax, data, style_section: Mapping, *, lead_label: str = "Lead",
              show_missing: bool = True) -> None:
    """Legend of the r² bins (and the lead marker) on ``ax``.

    Parameters
    ----------
    data : ignored
    style_section : mapping
        ``ld`` section with nested ``scatter`` and ``highlight`` sections.
    """
    from matplotlib.lines import Line2D

    sc = style_section["scatter"]
    hl = style_section["highlight"]

    def handle(color, marker, size):
        return Line2D([], [], linestyle="none", marker=marker, markersize=size,
                      markerfacecolor=color, markeredgewidth=0)

    labels = bin_labels(style_section["bins"])
    handles = [handle(c, sc["marker"], hl["size"]) for c in style_section["colors"]]
    if show_missing:
        handles.append(handle(style_section["missing_color"], sc["marker"], hl["size"]))
        labels.append("NA")
    handles.append(handle(hl["lead_color"], hl["lead_marker"], hl["size"]))
    labels.append(lead_label)
    # highest r2 first
    n = len(style_section["colors"])
    order = list(range(n - 1, -1, -1)) + list(range(n, len(handles)))
    # two rows above the axes (so the legend never covers points), filled row by row;
    # "r²" prefixes the top bin
    handles = [handles[i] for i in order]
    labels = [labels[i] for i in order]
    labels[0] = f"$r^2$ {labels[0]}"
    ncol = (len(handles) + 1) // 2
    col_major = [i for c in range(ncol) for i in (c, c + ncol) if i < len(handles)]
    ax.legend([handles[i] for i in col_major], [labels[i] for i in col_major], loc="lower left",
              bbox_to_anchor=(0.0, 1.0), ncol=ncol, handletextpad=0.1, columnspacing=0.8,
              borderaxespad=0.2, borderpad=0.0)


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

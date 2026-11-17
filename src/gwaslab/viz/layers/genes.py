"""Gene track: gene bodies, exons and italic gene names, one row per ``row`` value.

Layer ``genes`` (contract in :mod:`gwaslab.viz.layers`); style section ``genes``
(fontsize, fontstyle, color, highlight_color, linewidth, exon_height).
"""

from __future__ import annotations

from typing import Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer

#: Vertical space of one gene row, in data units (gene line at -row, name below it).
ROW_HEIGHT = 1.0


@register_layer("genes")
def genes(ax, data: pd.DataFrame, style_section: Mapping, *,
          window: Optional[Tuple[float, float]] = None, highlight: Optional[str] = "HIGHLIGHT") -> None:
    """Draw genes (``feature == "gene"``) as lines and exons as boxes, names below.

    Parameters
    ----------
    data : pandas.DataFrame
        ``prepare.region.stack_genes`` output: ``name``, ``feature``, ``start``, ``end``,
        ``strand``, ``row``; optional bool ``highlight`` column (genes at the lead variant,
        drawn in ``genes.highlight_color``).
    window : tuple of float, optional
        ``(start, end)`` of the region; gene names are kept inside it.
    highlight : str, optional
        Bool column selecting highlighted genes.
    """
    from matplotlib.collections import LineCollection, PatchCollection
    from matplotlib.patches import Rectangle

    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    n_rows = int(data["row"].max()) + 1 if len(data) else 1
    ax.set_ylim(-(n_rows - 0.5) * ROW_HEIGHT - 0.5 * ROW_HEIGHT, 0.5 * ROW_HEIGHT)
    if len(data) == 0:
        return
    hl = (data[highlight].to_numpy(dtype=bool) if highlight is not None and highlight in data.columns
          else np.zeros(len(data), dtype=bool))
    color = np.where(hl, style_section["highlight_color"], style_section["color"])
    y = -data["row"].to_numpy(dtype="float64") * ROW_HEIGHT
    is_gene = (data["feature"] == "gene").to_numpy()
    starts = data["start"].to_numpy(dtype="float64")
    ends = data["end"].to_numpy(dtype="float64")

    segs = [((s, yy), (e, yy)) for s, e, yy in zip(starts[is_gene], ends[is_gene], y[is_gene])]
    ax.add_collection(LineCollection(segs, colors=list(color[is_gene]), linewidths=style_section["linewidth"],
                                     capstyle="butt", zorder=2))
    h = float(style_section["exon_height"]) * ROW_HEIGHT
    exon = ~is_gene
    boxes = [Rectangle((s, yy - h / 2), e - s, h) for s, e, yy in zip(starts[exon], ends[exon], y[exon])]
    if boxes:
        ax.add_collection(PatchCollection(boxes, facecolors=list(color[exon]), edgecolors="none", zorder=3))

    lo, hi = window if window is not None else (starts.min(), ends.max())
    for name, strand, s, e, yy, c in zip(data["name"].to_numpy()[is_gene], data["strand"].to_numpy()[is_gene],
                                         starts[is_gene], ends[is_gene], y[is_gene], color[is_gene]):
        label = f"{name} →" if strand == "+" else (f"← {name}" if strand == "-" else str(name))
        # centre on the visible part; a gene cut by the window edge is labelled from that edge
        if s < lo:
            xt, ha = lo, "left"
        elif e > hi:
            xt, ha = hi, "right"
        else:
            xt, ha = (s + e) / 2, "center"
        ax.text(xt, yy - h / 2, label, ha=ha, va="top", fontsize=style_section["fontsize"],
                fontstyle=style_section["fontstyle"], color=c, clip_on=True, zorder=4)

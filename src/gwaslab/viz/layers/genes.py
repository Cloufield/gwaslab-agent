"""Gene track: gene bodies, exons and italic gene names, one row per ``row`` value.

Layer ``genes`` (contract in :mod:`gwaslab.viz.layers`); style section ``genes``
(fontsize, fontstyle, color, highlight_color, linewidth, exon_height, label_position,
label_color).
"""

from __future__ import annotations

from typing import Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab.viz.layers import register_layer

#: Vertical space of one gene row, in data units (gene line at -row, name below or above it).
ROW_HEIGHT = 1.0


@register_layer("genes")
def genes(ax, data: pd.DataFrame, style_section: Mapping, *,
          window: Optional[Tuple[float, float]] = None, highlight: Optional[str] = "HIGHLIGHT") -> None:
    """Draw genes (``feature == "gene"``) as lines and exons as boxes, names below or above
    (``genes.label_position``).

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
    above = style_section.get("label_position", "below") == "above"
    if above:
        ax.set_ylim(-(n_rows - 1) * ROW_HEIGHT - 0.5 * ROW_HEIGHT, ROW_HEIGHT)
    else:
        ax.set_ylim(-n_rows * ROW_HEIGHT, 0.5 * ROW_HEIGHT)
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
    if "label_x" in data.columns:
        label_x = data["label_x"].to_numpy(dtype="float64")
    else:
        label_x = (np.maximum(starts, lo) + np.minimum(ends, hi)) / 2
    for name, strand, xt, yy, c in zip(data["name"].to_numpy()[is_gene], data["strand"].to_numpy()[is_gene],
                                       label_x[is_gene], y[is_gene], color[is_gene]):
        label = f"{name} →" if strand == "+" else (f"← {name}" if strand == "-" else str(name))
        ax.text(xt, yy + h / 2 if above else yy - h / 2, label, ha="center", va="bottom" if above else "top",
                fontsize=style_section["fontsize"], fontstyle=style_section["fontstyle"],
                color=style_section.get("label_color") or c, clip_on=True, zorder=4)

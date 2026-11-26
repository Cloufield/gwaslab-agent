"""Chromatin-state layer: one row of coloured segments per sample (section ``chromatin``).

Data comes from :func:`gwaslab_agent.viz.prepare.tracks.chromatin_rows` (``row, start, end,
state``; states 1..15 of the Roadmap Epigenomics core 15-state model).
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence

import pandas as pd

from gwaslab_agent.viz.layers import register_layer


@register_layer("chromatin")
def chromatin(ax, data: pd.DataFrame, style_section: Dict[str, Any], *,
              labels: Optional[Sequence[str]] = None) -> None:
    """Draw chromatin states; row 0 at the top, ``labels`` as y tick labels.

    Colour of state ``k`` is ``chromatin.colors[k - 1]``.
    """
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle

    n_rows = len(labels) if labels else (int(data["row"].max()) + 1 if len(data) else 1)
    h = float(style_section["row_height"])
    ax.set_ylim(-(n_rows - 1) - 0.5, 0.5)
    ax.set_yticks([-i for i in range(n_rows)], list(labels) if labels else [""] * n_rows)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    if data is None or len(data) == 0:
        return
    colors = style_section["colors"]
    boxes = [Rectangle((r.start, -r.row - h / 2), r.end - r.start, h) for r in data.itertuples()]
    face = [colors[(int(r.state) - 1) % len(colors)] for r in data.itertuples()]
    ax.add_collection(PatchCollection(boxes, facecolors=face, edgecolors="none", linewidths=0, rasterized=True))
    ax.autoscale_view(scaley=False)


# Style section each layer reads (plot_panels passes it when a layout names the layer).
chromatin.default_section = "chromatin"  # type: ignore[attr-defined]

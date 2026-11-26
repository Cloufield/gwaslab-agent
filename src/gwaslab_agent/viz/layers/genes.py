"""Gene and feature tracks: one drawing core for the regional gene track and ``feature_track``.

Layer ``genes`` (contract in :mod:`gwaslab_agent.viz.layers`; style section ``genes``) draws
the gene track under regional plots; layer ``feature_track``
(:mod:`gwaslab_agent.viz.layers.signal_track`, section ``tracks``) draws GTF/BED/bigBed tracks
in ``plot_track`` and ``plot_panels``. Both go through :func:`draw_features`:

- rows come from :func:`gwaslab_agent.viz.prepare.region.stack_genes` (a feature occupies its
  body and its name; names are centred on the visible part and kept inside the window);
- a feature is a line with its parts (exons) as boxes; a feature without parts is a line
  (genes) or a box (``feature_track``: BED intervals);
- names carry the strand arrow and take the feature's colour unless ``label_color`` is
  set; highlighted features (at a lead variant) use ``highlight_color``;
- the y range is fitted in points, so the names of the top and bottom rows stay inside
  the panel (:func:`row_height_pt` is the height a row needs, for panel sizes).
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer

#: Vertical space of one row, in data units (feature line at -row).
ROW_HEIGHT = 1.0
#: Height of a name line, in font sizes.
NAME_EM = 1.3
#: Height a row needs (name, box and a gap), in font sizes.
ROW_EM = 2.8
#: Free space between the outer rows and the panel edge, in row units.
EDGE = 0.2
#: Strand arrows written beside names.
STRAND_MARK = {"+": "→", "-": "←"}


def row_height_pt(fontsize: float) -> float:
    """Height in points one feature row needs (its name, box and a gap) at ``fontsize``."""
    return ROW_EM * float(fontsize)


def feature_label(name: Any, strand: Any) -> str:
    """Name with the strand arrow: ``NAME →`` or ``← NAME``."""
    mark = STRAND_MARK.get(str(strand)[:1], "")
    if mark == STRAND_MARK["+"]:
        return f"{name} {mark}"
    return f"{mark} {name}" if mark else str(name)


def draw_features(ax, rows: pd.DataFrame, *, color: str, highlight_color: str, linewidth: float,
                  box_height: float, fontsize: float, fontstyle: str, label_color: Optional[str],
                  label_position: str = "below", labels: bool = True, min_rows: int = 1,
                  bare_as_box: bool = False) -> None:
    """Draw stacked features on ``ax`` (x range set beforehand).

    Parameters
    ----------
    rows : pandas.DataFrame
        ``name, start, end, strand, kind`` (``feature`` or ``part``), int ``row``, float
        ``label_x`` (name centre; NaN for parts) and bool ``highlight``; optional
        ``highlight_color`` (colour of a highlighted row, None = ``highlight_color``).
    box_height : float
        Box (exon, interval) height in row units.
    label_color : str, optional
        Name colour; None = the feature's colour.
    label_position : {"below", "above"}
    min_rows : int
        The y range shows at least this many rows.
    bare_as_box : bool
        Draw a feature without parts as a box (BED intervals) instead of a line (genes).
    """
    from matplotlib.collections import LineCollection, PatchCollection
    from matplotlib.patches import Rectangle

    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    n_rows = max(int(min_rows), int(rows["row"].max()) + 1 if len(rows) else 1)
    above = label_position == "above"
    h = float(box_height) * ROW_HEIGHT
    _fit_rows(ax, n_rows, h, fontsize if labels else 0.0, above)
    if len(rows) == 0:
        return
    hl = rows["highlight"].to_numpy(dtype=bool) if "highlight" in rows.columns else np.zeros(len(rows), bool)
    colors = np.where(hl, highlight_color, color).astype(object)
    if "highlight_color" in rows.columns:  # per-row colour of highlighted features
        own = rows["highlight_color"].to_numpy(dtype=object)
        pick = hl & pd.notna(own)
        colors[pick] = own[pick]
    y = -rows["row"].to_numpy(dtype="float64") * ROW_HEIGHT
    starts = rows["start"].to_numpy(dtype="float64")
    ends = rows["end"].to_numpy(dtype="float64")
    is_feat = (rows["kind"] == "feature").to_numpy()
    bare = is_feat & ~rows["name"].isin(set(rows.loc[~is_feat, "name"])).to_numpy() if bare_as_box \
        else np.zeros(len(rows), dtype=bool)
    line = is_feat & ~bare
    box = ~is_feat | bare
    if line.any():
        segs = [((s, yy), (e, yy)) for s, e, yy in zip(starts[line], ends[line], y[line])]
        ax.add_collection(LineCollection(segs, colors=list(colors[line]), linewidths=linewidth,
                                         capstyle="butt", zorder=2))
    if box.any():
        boxes = [Rectangle((s, yy - h / 2), e - s, h) for s, e, yy in zip(starts[box], ends[box], y[box])]
        ax.add_collection(PatchCollection(boxes, facecolors=list(colors[box]), edgecolors="none", linewidths=0,
                                          zorder=3))
    if not labels:
        return
    label_x = (rows["label_x"].to_numpy(dtype="float64") if "label_x" in rows.columns
               else (starts + ends) / 2)
    for i in np.flatnonzero(is_feat):
        xt = label_x[i] if np.isfinite(label_x[i]) else (starts[i] + ends[i]) / 2
        ax.text(xt, y[i] + h / 2 if above else y[i] - h / 2, feature_label(rows["name"].iat[i], rows["strand"].iat[i]),
                ha="center", va="bottom" if above else "top", fontsize=fontsize, fontstyle=fontstyle,
                color=label_color or colors[i], clip_on=False, zorder=4)


def _fit_rows(ax, n_rows: int, box: float, fontsize: float, above: bool) -> None:
    """y range holding ``n_rows`` rows and, in points, the name line beside the outer row."""
    height_pt = max(ax.get_position().height * ax.figure.get_size_inches()[1] * 72.0, 1.0)
    name_pt = NAME_EM * float(fontsize)
    pad = 0.5 * box + EDGE
    # data units per point, with the rows (n - 1 + box) and one name line filling the axes
    unit_pt = max((height_pt - name_pt) / max(n_rows - 1 + 2 * pad, 1e-9), 1e-9)
    name = name_pt / unit_pt
    top = pad + (name if above else 0.0)
    bottom = -(n_rows - 1) * ROW_HEIGHT - pad - (0.0 if above else name)
    ax.set_ylim(bottom, top)


def stack_features(ax, rows: pd.DataFrame, fontsize: float, window: Optional[Tuple[float, float]] = None
                   ) -> pd.DataFrame:
    """``rows`` restacked so names fit beside their features on ``ax`` (``label_x`` set).

    ``window`` defaults to the x range of ``ax``.
    """
    from gwaslab_agent.viz.prepare.region import GENE_GAP, name_bp_per_char, stack_genes

    lo, hi = window if window is not None else ax.get_xlim()
    width_pt = ax.get_position().width * ax.figure.get_figwidth() * 72.0
    table = rows.reset_index(drop=True).assign(
        feature=np.where(rows["kind"].to_numpy() == "feature", "gene", "part"))
    stacked = stack_genes(table, window=(lo, hi), min_gap=GENE_GAP * (hi - lo),
                          bp_per_char=name_bp_per_char(width_pt, fontsize, hi - lo))
    return stacked.drop(columns="feature")


@register_layer("genes")
def genes(ax, data: pd.DataFrame, style_section: Mapping, *,
          window: Optional[Tuple[float, float]] = None, highlight: Optional[str] = "HIGHLIGHT") -> None:
    """Draw genes (``feature == "gene"``) as lines and exons as boxes, names below or above
    (``genes.label_position``).

    Parameters
    ----------
    data : pandas.DataFrame
        ``prepare.region.stack_genes`` output: ``name``, ``feature``, ``start``, ``end``,
        ``strand``, ``row``, ``label_x``; optional bool ``highlight`` column (genes at a
        lead variant, drawn in ``genes.highlight_color``) and ``<highlight>_COLOR`` (the
        colour of each highlighted gene's lead, None = ``genes.highlight_color``).
    window : tuple of float, optional
        ``(start, end)`` of the region (names were kept inside it by ``stack_genes``).
    highlight : str, optional
        Bool column selecting highlighted genes.
    """
    rows = data.assign(kind=np.where(data["feature"].to_numpy() == "gene", "feature", "part"),
                       highlight=(data[highlight].to_numpy(dtype=bool) if highlight is not None
                                  and highlight in data.columns else False))
    if highlight is not None and f"{highlight}_COLOR" in data.columns:
        rows["highlight_color"] = data[f"{highlight}_COLOR"].to_numpy(dtype=object)
    draw_features(ax, rows, color=style_section["color"], highlight_color=style_section["highlight_color"],
                  linewidth=style_section["linewidth"], box_height=style_section["exon_height"],
                  fontsize=style_section["fontsize"], fontstyle=style_section["fontstyle"],
                  label_color=style_section.get("label_color"),
                  label_position=style_section.get("label_position", "below"))


__all__ = ["NAME_EM", "ROW_EM", "ROW_HEIGHT", "STRAND_MARK", "draw_features", "feature_label", "genes",
           "row_height_pt", "stack_features"]

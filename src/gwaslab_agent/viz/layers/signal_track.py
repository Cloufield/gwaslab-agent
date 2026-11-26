"""Track layers: continuous signal (bigWig, predicted tracks), stacked intervals (BED, bigBed,
GTF genes) and vertical variant lines. Style section ``tracks``.

Data comes from :mod:`gwaslab_agent.viz.prepare.tracks` (x in 1-based bp).
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layers import register_layer

def _series_colors(names, style_section: Dict[str, Any]):
    if len(names) == 1 and names[0] in ("", None):
        return {names[0]: style_section["color"]}
    colors = style_section["series_colors"]
    return {name: colors[i % len(colors)] for i, name in enumerate(names)}


@register_layer("signal_track")
def signal_track(ax, data: pd.DataFrame, style_section: Dict[str, Any], *,
                 ylabel: Optional[str] = None) -> None:
    """Draw signal values (``x, value[, series]``) as a line with a filled area below.

    Several ``series`` (e.g. REF and ALT) are drawn in ``tracks.series_colors`` order and
    named in a legend; a single unnamed series uses ``tracks.color``.

    Parameters
    ----------
    ylabel : str, optional
        Y-axis label (track name).
    """
    if data is None or len(data) == 0:
        ax.set_yticks([])
    else:
        series = data["series"] if "series" in data.columns else pd.Series("", index=data.index)
        names = list(dict.fromkeys(series.fillna("").tolist()))
        colors = _series_colors(names, style_section)
        for name in names:
            sub = data.loc[series.fillna("") == name].sort_values("x")
            x, y = sub["x"].to_numpy(float), sub["value"].to_numpy(float)
            if style_section["fill_alpha"] > 0:
                ax.fill_between(x, 0, y, color=colors[name], alpha=style_section["fill_alpha"], linewidth=0)
            ax.plot(x, y, color=colors[name], linewidth=style_section["linewidth"], label=name or None)
        ymax = float(np.nanmax(data["value"])) if len(data) else 1.0
        ymin = min(0.0, float(np.nanmin(data["value"])))
        ax.set_ylim(ymin, ymax if ymax > ymin else ymin + 1.0)
        ax.yaxis.set_major_locator(_two_ticks())
        if len(names) > 1:
            from gwaslab_agent.viz.layers.legend import draw_key

            handles, texts = ax.get_legend_handles_labels()
            draw_key(ax, handles, texts, name="series")
    if ylabel:
        ax.set_ylabel(ylabel)


def _two_ticks():
    from matplotlib.ticker import MaxNLocator

    return MaxNLocator(nbins=2)


@register_layer("feature_track")
def feature_track(ax, data: pd.DataFrame, style_section: Dict[str, Any], *,
                  labels: bool = True, ylabel: Optional[str] = None) -> None:
    """Draw stacked intervals (``name, start, end, strand, kind, row, highlight``).

    The drawing core of the regional gene track
    (:func:`gwaslab_agent.viz.layers.genes.draw_features`): a ``feature`` is a line along its
    extent with its ``part`` rows (exons) as boxes of ``tracks.feature_height``, or a box
    when it has no parts (BED intervals). Names, with a strand arrow, are written above
    each feature and rows are restacked so names stay inside the x range and do not
    overlap. The panel shows at least ``tracks.min_rows`` rows.

    Parameters
    ----------
    labels : bool
        Write feature names.
    ylabel : str, optional
        Y-axis label (track name).
    """
    from gwaslab_agent.viz.layers.genes import draw_features, stack_features

    if ylabel:
        ax.set_ylabel(ylabel)
    rows = data if data is not None else pd.DataFrame(columns=["name", "start", "end", "strand", "kind", "row"])
    if labels and len(rows):
        rows = stack_features(ax, rows, style_section["fontsize"])
    draw_features(ax, rows, color=style_section["color"], highlight_color=style_section["highlight_color"],
                  linewidth=style_section["feature_linewidth"], box_height=style_section["feature_height"],
                  fontsize=style_section["fontsize"], fontstyle=style_section["fontstyle"],
                  label_color=style_section["label_color"], label_position="above", labels=labels,
                  min_rows=int(style_section["min_rows"]), bare_as_box=True)
    ax.autoscale_view(scaley=False)


@register_layer("variant_lines")
def variant_lines(ax, data: Iterable[float], style_section: Dict[str, Any]) -> None:
    """Vertical lines at variant positions (bp), e.g. a lead variant across stacked panels."""
    for x in data or ():
        ax.axvline(float(x), color=style_section["variant_color"], linestyle=style_section["variant_linestyle"],
                   linewidth=style_section["variant_linewidth"], zorder=0)


# Style section each layer reads (plot_panels passes it when a layout names the layer).
signal_track.default_section = "tracks"  # type: ignore[attr-defined]
feature_track.default_section = "tracks"  # type: ignore[attr-defined]
variant_lines.default_section = "tracks"  # type: ignore[attr-defined]

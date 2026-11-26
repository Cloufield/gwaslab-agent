"""Single-axis layers for precomputed counts, bars and Tukey summaries."""

import numpy as np

from gwaslab_agent.viz.layers import register_layer
from gwaslab_agent.viz.themes import active_style


def series_style(style, index=0):
    """Resolve a series colour and distribution artist properties from the theme."""
    palette = style["palette"]
    return {
        "color": palette[index % len(palette)],
        "linewidth": style["axes.linewidth"],
        "label_color": style["axes.label_color"],
        "facecolor": style["figure.facecolor"],
        "marker": style["scatter.marker"],
        "size": style["scatter.size"],
        **style.section("distribution"),
    }


@register_layer("histogram")
def histogram(ax, data, style_section, *, filled=False, overlap=False, label=None):
    """Draw prepared left/right edges and counts as filled bins or a step outline."""
    if data.empty:
        return
    style_section = {**series_style(active_style()), **style_section}
    left, right = data["left"].to_numpy(), data["right"].to_numpy()
    if filled:
        ax.bar(left, data["count"], width=right - left, align="edge", label=label,
               color=style_section["color"], edgecolor=style_section["facecolor"], linewidth=style_section["linewidth"],
               alpha=style_section["overlap_alpha"] if overlap else None)
    else:
        ax.stairs(data["count"], np.r_[left, right[-1]], label=label,
                  color=style_section["color"], linewidth=style_section["linewidth"])


@register_layer("bar")
def bar(ax, data, style_section, *, position, value, width=None, horizontal=False, label=None):
    """Draw supplied values at their categorical positions, vertically or horizontally."""
    style_section = {**series_style(active_style()), **style_section}
    artist = ax.barh if horizontal else ax.bar
    thickness = style_section["group_width"] if width is None else width
    artist(data[position], data[value], thickness, color=style_section["color"], label=label,
           linewidth=style_section["linewidth"], edgecolor=style_section["color"])


@register_layer("boxplot")
def boxplot(ax, data, style_section, *, positions, width=None, label=None):
    """Draw prepared quartiles, whiskers and fliers at the group's positions.

    ``width`` (data units) defaults to ``distribution.box_fraction`` of the group slot
    (``distribution.group_width`` of one category)."""
    style_section = {**series_style(active_style()), **style_section}
    if width is None:
        width = style_section["group_width"] * style_section["box_fraction"]
    line = {"color": style_section["label_color"], "linewidth": style_section["linewidth"]}
    box = {"facecolor": style_section["color"], "edgecolor": line["color"], "linewidth": line["linewidth"]}
    artists = ax.bxp(data.to_dict("records"), positions=positions, widths=width,
                     manage_ticks=False, patch_artist=True,
                     boxprops=box,
                     medianprops=line, whiskerprops=line, capprops=line,
                     flierprops={"marker": style_section["marker"], "markersize": style_section["size"],
                                 "markerfacecolor": "none", "markeredgecolor": style_section["label_color"],
                                 "markeredgewidth": style_section["linewidth"]})
    if label is not None and artists["boxes"]:
        artists["boxes"][0].set_label(label)


histogram.default_section = "distribution"
bar.default_section = "distribution"
boxplot.default_section = "distribution"

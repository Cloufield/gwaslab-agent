"""Fine-mapping PIPs coloured by credible set (L3): ``plot_pipcs`` and the PIP panel of
``plot_stacked``.

prepare (``prepare/credible_sets.pip_points``) -> draw (:func:`draw_pipcs`). Colours are
``credible_sets.colors`` (credible sets in order) and ``credible_sets.other_color`` (no set); shapes are
``credible_sets.markers`` (one per set) and ``credible_sets.other_marker``.
"""

from __future__ import annotations

from dataclasses import replace

from typing import Mapping, Optional, Tuple

import pandas as pd

from gwaslab_agent.viz.themes import Style

#: Default height / width of the figure.
ASPECT = 0.4
#: y range of the PIP axis (room below 0 and above 1 for the markers).
PIP_YLIM = (-0.02, 1.05)
#: First entry of the legend row.
LEGEND_TITLE = "Credible set"


def draw_pipcs(ax, pts: pd.DataFrame, style: Style,
               set_styles: Optional[Mapping[int, Tuple[str, str]]] = None) -> None:
    """Draw PIPs at bp positions, one colour per credible set.

    Parameters
    ----------
    pts : pandas.DataFrame
        ``prepare.credible_sets.pip_points`` output (``POS``, ``PIP``, ``CS``; optional
        ``CS_CATEGORY``).
    set_styles : mapping, optional
        Credible set -> ``(colour, marker)`` replacing its theme colour and shape (the
        set's lead in a figure with several leads).

    The legend is :func:`pip_legend`, a key the panel core places (``pip_panel``).
    """
    sc, cs_style = style.section("scatter"), style.section("credible_sets")
    palette, shapes = cs_style["colors"], cs_style["markers"]
    for cs, g in pts.groupby("CS"):
        label = None
        if cs > 0:
            label = f"#{cs}"
            if "CS_CATEGORY" in g.columns and g["CS_CATEGORY"].notna().any():
                label += f" - {g['CS_CATEGORY'].dropna().iloc[0]}"
        in_set = cs > 0
        color, marker = (set_styles or {}).get(cs, (palette[(cs - 1) % len(palette)], shapes[(cs - 1) % len(shapes)]))
        ax.scatter(g["POS"], g["PIP"], s=(style["highlight.size"] if in_set else sc["size"]) ** 2,
                   c=color if in_set else cs_style["other_color"],
                   marker=marker if in_set else cs_style["other_marker"],
                   edgecolors=cs_style["edgecolor"] if in_set else "face",
                   linewidths=cs_style["edgewidth"] if in_set else sc["edgewidth"], rasterized=sc["rasterized"],
                   label=label, zorder=3 if in_set else 2)
    ax.set_ylim(*PIP_YLIM)
    ax.set_ylabel("PIP")


def pip_legend(ax, pts: pd.DataFrame, style: Style, slot: Optional[str] = None) -> None:
    """The ``Credible set`` key (``credible_set``) of a PIP panel drawn by :func:`draw_pipcs`,
    when the region has a set; ``slot`` is the panel core's place (above, or right for a
    panel under other panels), ``legend.position`` otherwise."""
    if not (pts["CS"] > 0).any():
        return
    from gwaslab_agent.viz.layers.legend import draw_key

    handles, labels = ax.get_legend_handles_labels()
    draw_key(ax, handles, labels, name="credible_set", title=LEGEND_TITLE, style=style, slot=slot)


def plot_pipcs(pipcs: pd.DataFrame, *, region=None, locus=None, style="gwaslab", style_overrides=None):
    """Regional plot of fine-mapping PIPs, coloured by credible set.

    Parameters
    ----------
    pipcs : DataFrame
        ``CHR``, ``POS``, ``PIP``, ``CREDIBLE_SET_INDEX`` (``LOCUS``, ``CS_CATEGORY``
        optional).
    region : (chr, start, end), optional
        Window to draw.
    locus : str, optional
        ``LOCUS`` value to draw (its span when ``region`` is omitted).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    from gwaslab_agent.viz.coords import RegionCoord
    from gwaslab_agent.viz.layout.compose import Stack, compose
    from gwaslab_agent.viz.panels.regional import pip_panel
    from gwaslab_agent.viz.prepare.credible_sets import pip_points
    from gwaslab_agent.viz.themes import resolve_style, style_context

    st = resolve_style(style, style_overrides)
    pts, region = pip_points(pipcs, region=region, locus=locus)
    with style_context(st):
        fig, _ = compose(Stack([replace(pip_panel(pts), aspect=ASPECT)], RegionCoord.of(region)), st)
    return fig


__all__ = ["draw_pipcs", "pip_legend", "plot_pipcs"]

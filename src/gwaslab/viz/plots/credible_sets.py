"""Fine-mapping PIPs coloured by credible set (L3): ``plot_pipcs`` and the PIP panel of
``plot_stacked``.

prepare (``prepare/credible_sets.pip_points``) -> draw (:func:`draw_pipcs`). Colours are
the theme palette (credible sets in order) and ``ld.missing_color`` (no set); shapes are
``credible_sets.markers`` (one per set) and ``credible_sets.other_marker``.
"""

from __future__ import annotations

from typing import Optional

import pandas as pd

from gwaslab.viz.themes import Style

#: Default height / width of the figure.
ASPECT = 0.4
#: y range of the PIP axis (room below 0 and above 1 for the markers).
PIP_YLIM = (-0.02, 1.05)
#: First entry of the legend row.
LEGEND_TITLE = "Credible set"


def draw_pipcs(ax, pts: pd.DataFrame, style: Style, *, legend: Optional[str] = "above") -> None:
    """Draw PIPs at bp positions, one colour per credible set.

    Parameters
    ----------
    pts : pandas.DataFrame
        ``prepare.credible_sets.pip_points`` output (``POS``, ``PIP``, ``CS``; optional
        ``CS_CATEGORY``).
    legend : {"above", "right"}, optional
        Where the ``Credible set`` legend goes when the region has a set: a row above the
        axes (standalone plot), or beside the right edge (a panel under other panels,
        where the row would run into the panel above); None for none.
    """
    sc, cs_style = style.section("scatter"), style.section("credible_sets")
    palette, shapes = style["palette"], cs_style["markers"]
    for cs, g in pts.groupby("CS"):
        label = None
        if cs > 0:
            label = f"#{cs}"
            if "CS_CATEGORY" in g.columns and g["CS_CATEGORY"].notna().any():
                label += f" - {g['CS_CATEGORY'].dropna().iloc[0]}"
        in_set = cs > 0
        ax.scatter(g["POS"], g["PIP"], s=(style["highlight.size"] if in_set else sc["size"]) ** 2,
                   c=palette[(cs - 1) % len(palette)] if in_set else style["ld.missing_color"],
                   marker=shapes[(cs - 1) % len(shapes)] if in_set else cs_style["other_marker"],
                   edgecolors=cs_style["edgecolor"] if in_set else "face",
                   linewidths=cs_style["edgewidth"] if in_set else sc["edgewidth"], rasterized=sc["rasterized"],
                   label=label, zorder=3 if in_set else 2)
    ax.set_ylim(*PIP_YLIM)
    ax.set_ylabel("PIP")
    if legend == "right" and (pts["CS"] > 0).any():
        ax.legend(title=LEGEND_TITLE, loc="upper left", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)
    elif legend and (pts["CS"] > 0).any():  # one row above the axes (as the LD legend), clear of the points
        from matplotlib.lines import Line2D

        handles, labels = ax.get_legend_handles_labels()
        ax.legend([Line2D([], [], linestyle="none")] + handles, [LEGEND_TITLE] + labels, ncol=len(handles) + 1,
                  loc="lower left", bbox_to_anchor=(0.0, 1.0), handletextpad=0.1, columnspacing=0.8,
                  borderaxespad=0.2, borderpad=0.0)


def plot_pipcs(pipcs: pd.DataFrame, *, region=None, locus=None, style="academic", style_overrides=None):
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
    from gwaslab.viz.coords import RegionCoord
    from gwaslab.viz.layout.compose import Stack, compose
    from gwaslab.viz.panels.regional import pip_panel
    from gwaslab.viz.prepare.credible_sets import pip_points
    from gwaslab.viz.themes import resolve_style, style_context

    st = resolve_style(style, style_overrides)
    pts, region = pip_points(pipcs, region=region, locus=locus)
    with style_context(st):
        fig, _ = compose(Stack([pip_panel(pts, legend="above")], RegionCoord.of(region), aspect=ASPECT), st)
    return fig


__all__ = ["draw_pipcs", "plot_pipcs"]

"""Fine-mapping PIPs coloured by credible set (L3): ``plot_pipcs`` and the PIP panel of
``plot_stacked``.

prepare (``prepare/credible_sets.pip_points``) -> draw (:func:`draw_pipcs`). Colours are
the theme palette (credible sets in order) and ``chromosome.colors[1]`` (no set).
"""

from __future__ import annotations

import pandas as pd

from gwaslab.viz.themes import Style

#: Default height / width of the figure.
ASPECT = 0.4
#: y range of the PIP axis (room below 0 and above 1 for the markers).
PIP_YLIM = (-0.02, 1.05)


def draw_pipcs(ax, pts: pd.DataFrame, style: Style, *, legend: bool = True) -> None:
    """Draw PIPs at bp positions, one colour per credible set.

    Parameters
    ----------
    pts : pandas.DataFrame
        ``prepare.credible_sets.pip_points`` output (``POS``, ``PIP``, ``CS``; optional
        ``CS_CATEGORY``).
    legend : bool
        Add the ``Credible set`` legend when the region has a set.
    """
    sc = style.section("scatter")
    palette = style["palette"]
    for cs, g in pts.groupby("CS"):
        label = None
        if cs > 0:
            label = f"#{cs}"
            if "CS_CATEGORY" in g.columns and g["CS_CATEGORY"].notna().any():
                label += f" - {g['CS_CATEGORY'].dropna().iloc[0]}"
        ax.scatter(g["POS"], g["PIP"], s=(style["highlight.size"] if cs > 0 else sc["size"]) ** 2,
                   c=palette[(cs - 1) % len(palette)] if cs > 0 else style["chromosome.colors"][1],
                   marker=sc["marker"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"],
                   label=label, zorder=3 if cs > 0 else 2)
    ax.set_ylim(*PIP_YLIM)
    ax.set_ylabel("PIP")
    if legend and (pts["CS"] > 0).any():
        ax.legend(title="Credible set", loc="upper right")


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
        fig, _ = compose(Stack([pip_panel(pts)], RegionCoord.of(region), aspect=ASPECT), st)
    return fig


__all__ = ["draw_pipcs", "plot_pipcs"]

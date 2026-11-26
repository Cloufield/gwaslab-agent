"""Effect sizes of selected variants with 95% CIs (``plot_effect``, ``plot_effect_multi``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.effect.effect_rows`) -> layers ``errorbar``,
``reference_lines`` -> panel core (one grid row sharing the variant rows,
:class:`~gwaslab_agent.viz.coords.category.CategoryCoord`). Optional side panels: EAF and SNPR2 bars.
Columns can be mapped to marker colour (``hue``, the palette), shape (``shape``,
``errorbar.markers``) and size (``size``, ``scatter.size`` to ``scatter.size_max`` by area),
each with its own key.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.viz.coords.category import CategoryCoord
from gwaslab_agent.viz.layers.distribution import bar, series_style
from gwaslab_agent.viz.layers.errorbar import errorbar
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layers.scatter import area_sizes, size_handles
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.effect import effect_rows
from gwaslab_agent.viz.prepare.forest import Z975
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

SIDE_PANELS = {"EAF": "Effect allele frequency", "SNPR2": "Variance explained"}
#: Fixed x range of side panels whose scale is known, so bar lengths compare across figures.
SIDE_LIMITS = {"EAF": (0.0, 1.0)}


def plot_effect(data: pd.DataFrame, *, label: str = "SNPID", hue: Optional[str] = None, side_panels: bool = True,
                order: str = "position", ids: Optional[Sequence[str]] = None, group: Optional[str] = None,
                size: Optional[str] = None, shape: Optional[str] = None,
                style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw BETA ± 1.96 SE per variant (one row per ``hue`` value within each variant).

    Parameters
    ----------
    data : DataFrame
        BETA, SE and ``label`` (``hue``; EAF/SNPR2 for the side panels).
    label : str
        Column with the variant name (tick labels).
    hue : str, optional
        Column whose values get one palette colour each (e.g. ``STUDY``).
    side_panels : bool
        Add EAF and SNPR2 bar panels when those columns are present.
    order, ids, group
        Variant order, the IDs of ``order="given"`` and the grouping column
        (:func:`gwaslab_agent.viz.prepare.effect.effect_rows`); group names are bold headings.
    size : str, optional
        Numeric column mapped to marker area (e.g. ``N`` or ``MLOG10P``).
    shape : str, optional
        Column whose values get one marker shape each (``errorbar.markers``).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    for col in (size, shape):
        if col is not None and col not in data.columns:
            from gwaslab_agent.common.errors import InputError

            raise InputError(f"effect plot needs column {col}")
    rows = effect_rows(data, label=label, hue=hue, order=order, ids=ids, group=group)
    headings = rows.attrs.get("headings", [])
    rows["CI"] = Z975 * rows["SE"]
    sides = [c for c in SIDE_PANELS if side_panels and c in rows.columns and rows[c].notna().any()]
    palette, markers = st["palette"], st["errorbar.markers"]
    groups = list(rows.groupby(hue, sort=False)) if hue else [(None, rows)]
    base = {**st.section("errorbar"), **st.section("scatter")}
    diam = (pd.Series(area_sizes(rows[size], base["size"], base["size_max"]), index=rows.index)
            if size is not None else None)
    shapes = list(pd.unique(rows[shape].astype("string").fillna("NA"))) if shape is not None else [None]
    shape_of = rows[shape].astype("string").fillna("NA") if shape is not None else None
    n_rows = len(rows) + rows[label].nunique() + len(headings)
    ticks = rows.drop_duplicates(label)
    positions = list(ticks["BLOCK_Y"].to_numpy()) + [y for _, y in headings]
    names = ticks[label].astype("string").tolist() + [name for name, _ in headings]
    weights = ["normal"] * len(ticks) + ["bold"] * len(headings)
    top = max([rows["Y"].max()] + [y for _, y in headings])
    coord = CategoryCoord.of(positions, names, (rows["Y"].min() - 0.8, top + 0.8),
                             weights=weights if headings else ())

    def draw_effects(ax, st):
        from matplotlib.lines import Line2D

        hue_keys = []
        for i, (name, g) in enumerate(groups):
            color = palette[i % len(palette)]
            for j, sh in enumerate(shapes):
                part = g if sh is None else g.loc[shape_of[g.index] == sh]
                errorbar(ax, part, {**base, "color": color, "marker": markers[j % len(markers)]}, x="BETA", y="Y",
                         xerr="CI", sizes=None if diam is None else diam[part.index].to_numpy())
            hue_keys.append(Line2D([], [], linestyle="none", marker=base["marker"], markersize=base["size"],
                                   color=color))
        reference_lines(ax, None, st.section("thresholds"), x=[0.0])
        ax.set_xlabel("Effect size (95% CI)")
        neutral = st["chromosome.colors"][0]
        if hue:
            draw_key(ax, hue_keys, [str(n) for n, _ in groups], name="hue",
                     title=hue.title() if hue.isupper() else hue, style=st)
        if shape is not None:
            keys = [Line2D([], [], linestyle="none", marker=markers[j % len(markers)], markersize=base["size"],
                           color=neutral) for j in range(len(shapes))]
            draw_key(ax, keys, [str(x) for x in shapes], name="shape", title=shape, style=st)
        if size is not None and rows[size].notna().any():
            keys, texts = size_handles(rows[size], base["size"], base["size_max"], color=neutral,
                                       marker=base["marker"])
            draw_key(ax, keys, texts, name="size", title=size, style=st)

    def side_panel(col):
        def draw_side(ax, st):
            for i, (_, g) in enumerate(groups):
                bar(ax, g, series_style(st, i), position="Y", value=col, horizontal=True)
            ax.set_xlabel(SIDE_PANELS[col])
            if col in SIDE_LIMITS:
                ax.set_xlim(*SIDE_LIMITS[col])
        return Panel(draw=draw_side, marks=False)

    grid = Grid(rows=[[Panel(draw=draw_effects, marks=False)] + [side_panel(c) for c in sides]],
                columns=[Column(width_ratio=3.0)] + [Column(width_ratio=1.0) for _ in sides],
                row_coords=[coord], wspace=0.23 if len(sides) == 2 else 0.08,
                aspect=min(2.0, 0.035 * n_rows + 0.15))
    with style_context(st):
        fig, _ = compose_grid(grid, st)
    return fig

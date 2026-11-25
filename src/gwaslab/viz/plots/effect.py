"""Effect sizes of selected variants with 95% CIs (``plot_effect``, ``plot_effect_multi``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.effect.effect_rows`) -> layers ``errorbar``,
``reference_lines`` -> panel core (one grid row sharing the variant rows,
:class:`~gwaslab.viz.coords.category.CategoryCoord`). Optional side panels: EAF and SNPR2 bars.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd

from gwaslab.viz.coords.category import CategoryCoord
from gwaslab.viz.layers.distribution import bar, series_style
from gwaslab.viz.layers.errorbar import errorbar
from gwaslab.viz.layers.regression import reference_lines
from gwaslab.viz.layout.compose import Column, Grid, compose_grid
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.prepare.effect import effect_rows
from gwaslab.viz.prepare.forest import Z975
from gwaslab.viz.themes import Style, resolve_style, style_context

SIDE_PANELS = {"EAF": "Effect allele frequency", "SNPR2": "Variance explained"}
#: Fixed x range of side panels whose scale is known, so bar lengths compare across figures.
SIDE_LIMITS = {"EAF": (0.0, 1.0)}


def plot_effect(data: pd.DataFrame, *, label: str = "SNPID", hue: Optional[str] = None, side_panels: bool = True,
                order: str = "position", ids: Optional[Sequence[str]] = None, group: Optional[str] = None,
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
        (:func:`gwaslab.viz.prepare.effect.effect_rows`); group names are bold headings.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    rows = effect_rows(data, label=label, hue=hue, order=order, ids=ids, group=group)
    headings = rows.attrs.get("headings", [])
    rows["CI"] = Z975 * rows["SE"]
    sides = [c for c in SIDE_PANELS if side_panels and c in rows.columns and rows[c].notna().any()]
    palette = st["palette"]
    groups = list(rows.groupby(hue, sort=False)) if hue else [(None, rows)]
    base = {**st.section("errorbar"), **st.section("scatter")}
    n_rows = len(rows) + rows[label].nunique() + len(headings)
    ticks = rows.drop_duplicates(label)
    positions = list(ticks["BLOCK_Y"].to_numpy()) + [y for _, y in headings]
    names = ticks[label].astype("string").tolist() + [name for name, _ in headings]
    weights = ["normal"] * len(ticks) + ["bold"] * len(headings)
    top = max([rows["Y"].max()] + [y for _, y in headings])
    coord = CategoryCoord.of(positions, names, (rows["Y"].min() - 0.8, top + 0.8),
                             weights=weights if headings else ())

    def draw_effects(ax, st):
        for i, (name, g) in enumerate(groups):
            errorbar(ax, g, {**base, "color": palette[i % len(palette)]}, x="BETA", y="Y", xerr="CI",
                     label=str(name) if name is not None else None)
        reference_lines(ax, None, st.section("thresholds"), x=[0.0])
        ax.set_xlabel("Effect size (95% CI)")
        if hue:
            from gwaslab.viz.layers.legend import draw_key

            handles, texts = ax.get_legend_handles_labels()
            draw_key(ax, handles, texts, name="hue", title=hue.title() if hue.isupper() else hue, style=st)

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

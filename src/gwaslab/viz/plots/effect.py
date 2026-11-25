"""Effect sizes of selected variants with 95% CIs (``plot_effect``, ``plot_effect_multi``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.effect.effect_rows`) -> layers ``errorbar``,
``reference_lines`` -> layout. Optional side panels: EAF and SNPR2 bars.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab.viz.layers.distribution import bar, series_style
from gwaslab.viz.layers.errorbar import errorbar
from gwaslab.viz.layers.regression import reference_lines
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.effect import effect_rows
from gwaslab.viz.prepare.forest import Z975
from gwaslab.viz.themes import Style, resolve_style, style_context

SIDE_PANELS = {"EAF": "Effect allele frequency", "SNPR2": "Variance explained"}
#: Fixed x range of side panels whose scale is known, so bar lengths compare across figures.
SIDE_LIMITS = {"EAF": (0.0, 1.0)}


def plot_effect(data: pd.DataFrame, *, label: str = "SNPID", hue: Optional[str] = None, side_panels: bool = True,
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
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    rows = effect_rows(data, label=label, hue=hue)
    rows["CI"] = Z975 * rows["SE"]
    sides = [c for c in SIDE_PANELS if side_panels and c in rows.columns and rows[c].notna().any()]
    palette = st["palette"]
    groups = list(rows.groupby(hue, sort=False)) if hue else [(None, rows)]
    base = {**st.section("errorbar"), **st.section("scatter")}
    n_rows = len(rows) + rows[label].nunique()
    with style_context(st):
        fig, axes = make_figure(st, ncols=1 + len(sides), width_ratios=[3] + [1] * len(sides),
                                wspace=0.23 if len(sides) == 2 else 0.08, aspect=min(2.0, 0.035 * n_rows + 0.15))
        ax = axes[0]
        for i, (name, g) in enumerate(groups):
            color = palette[i % len(palette)]
            errorbar(ax, g, {**base, "color": color}, x="BETA", y="Y", xerr="CI",
                     label=str(name) if name is not None else None)
            for j, col in enumerate(sides, start=1):
                bar(axes[j], g, series_style(st, i), position="Y", value=col, horizontal=True)
        reference_lines(ax, None, st.section("thresholds"), x=[0.0])
        ticks = rows.drop_duplicates(label)
        ax.set_yticks(ticks["BLOCK_Y"].to_numpy(), ticks[label].astype("string").tolist())
        ylim = (rows["Y"].min() - 0.8, rows["Y"].max() + 0.8)
        ax.set_ylim(ylim)
        ax.set_xlabel("Effect size (95% CI)")
        for j, col in enumerate(sides, start=1):
            axes[j].set_ylim(ylim)
            axes[j].set_yticks([])
            axes[j].spines["left"].set_visible(False)
            axes[j].set_xlabel(SIDE_PANELS[col])
            if col in SIDE_LIMITS:
                axes[j].set_xlim(*SIDE_LIMITS[col])
        if hue:
            from gwaslab.viz.layers.legend import draw_key

            handles, texts = ax.get_legend_handles_labels()
            draw_key(ax, handles, texts, name="hue", title=hue.title() if hue.isupper() else hue, style=st)
    return fig

"""Scatter of two numeric columns of a table (``gl.plot_scatter``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.scatter.scatter_points`,
:func:`gwaslab_agent.viz.prepare.compare.fit_line`) -> layers ``scatter`` or ``errorbar``,
``regression``, ``reference_lines`` -> layout (one Axes).
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab_agent.viz.layers.errorbar import errorbar
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layers.regression import regression as regression_layer
from gwaslab_agent.viz.layers.scatter import scatter
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.prepare.compare import fit_line
from gwaslab_agent.viz.prepare.scatter import fit_text, scatter_points
from gwaslab_agent.viz.themes import Style, resolve_style, style_context


def plot_scatter(data: pd.DataFrame, *, x: str, y: str, x_se: Optional[str] = None, y_se: Optional[str] = None,
                 hue: Optional[str] = None, regression: bool = True, diagonal: bool = False,
                 style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Scatter ``data[y]`` against ``data[x]``, with optional SE bars, fitted line and y = x line.

    Parameters
    ----------
    data : DataFrame
        Any table.
    x, y : str
        Numeric columns on the x and y axes (also the axis titles).
    x_se, y_se : str, optional
        Standard-error columns drawn as ± 1 SE bars.
    hue : str, optional
        Column whose values get one palette colour each (with a key).
    regression : bool
        Least-squares line of y on x over all points, with ``y = a + bx``, r and P.
    diagonal : bool
        Draw the y = x line.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    pts, groups = scatter_points(data, x=x, y=y, x_se=x_se, y_se=y_se, hue=hue)
    palette = st["palette"]
    bars = x_se is not None or y_se is not None
    base = {**st.section("errorbar"), **st.section("scatter")}
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=1.0)
        for code in range(max(len(groups), 1)):
            part = pts.loc[pts["GROUP"] == code]
            color = palette[code % len(palette)]
            label = groups[code] if groups else None
            if bars:
                errorbar(ax, part, {**base, "color": color}, x="X", y="Y",
                         xerr="X_SE" if x_se is not None else None, yerr="Y_SE" if y_se is not None else None,
                         label=label)
            else:
                scatter(ax, part, st.section("scatter"), colors=[color], x="X", y="Y", label=label)
        if diagonal:
            reference_lines(ax, None, st.section("thresholds"), diagonal=1.0)
        if regression:
            fit = fit_line(pts["X"], pts["Y"])
            regression_layer(ax, fit, {**st.section("regression"), "fontsize": st["font.size"]}, text=fit_text(fit))
        ax.set_xlabel(x)
        ax.set_ylabel(y)
        if groups:
            handles, texts = ax.get_legend_handles_labels()
            draw_key(ax, handles, texts, name="hue", title=hue, style=st)
    return fig

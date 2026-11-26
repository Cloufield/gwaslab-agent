"""Theoretical power curves (``plot_power``, ``plot_power_x``) and the shared curve drawing.

L3 plots: prepare (:mod:`gwaslab_agent.viz.prepare.power`) -> draw -> layout. Ops:
:func:`gwaslab_agent.api.viz.plot_power`, :func:`gwaslab_agent.api.viz.plot_power_x`. The trumpet
plot (:mod:`gwaslab_agent.viz.plots.trumpet`) draws its power curves with
:func:`draw_power_contours`.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd

from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.prepare.power import LABELS, power_curves, power_x_curves
from gwaslab_agent.viz.themes import Style, ordered_colors, resolve_style, style_context

MAF_TICKS = [0.001, 0.01, 0.05, 0.1, 0.2, 0.5]


def _fmt(v: float) -> str:
    return f"{v:g}"


def draw_power_contours(ax: Any, curves: pd.DataFrame, style: Style, *, mirror: bool = True) -> None:
    """Draw each effect branch, mirroring the positive branch for quantitative traits.

    Colours run light to dark in curve order (``sequential.colors``: the swept quantity is
    ordered); the legend is titled with the swept quantity.
    """
    groups = list(curves.groupby("CURVE", sort=False))
    colors = ordered_colors(style, len(groups))
    for i, (value, c) in enumerate(groups):
        kw = dict(color=colors[i], linewidth=style["regression.linewidth"])
        for j, (_, branch) in enumerate(c.groupby("SIGN", sort=False)):
            ax.plot(branch["MAF"], branch["BETA"], label=_fmt(value) if j == 0 else None, **kw)
            if mirror:
                ax.plot(branch["MAF"], -branch["BETA"], **kw)


def plot_power(*, binary: bool = False, values: Mapping[str, Sequence[float]],
               maf_range: Tuple[float, float] = (1e-3, 0.5), beta_range: Tuple[float, float] = (1e-4, 3.0),
               style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Effect size reaching the target power against MAF, one curve per swept value.

    Parameters
    ----------
    binary : bool
        Case-control trait.
    values : mapping
        Lists for ``power``, ``sig_level`` and ``n`` (quantitative) or ``n_case``,
        ``n_control``, ``prevalence`` (binary); one may hold several values.
    maf_range, beta_range : (float, float)
        Grid limits.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    curves = power_curves(binary=binary, values=values, maf_range=maf_range, beta_range=beta_range)
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=0.8)
        draw_power_contours(ax, curves, st, mirror=not binary)
        reference_lines(ax, None, st.section("thresholds"), y=[0.0])
        ax.set_xscale("log")
        ax.set_xticks(MAF_TICKS, [_fmt(t) for t in MAF_TICKS])
        ax.set_xlim(maf_range[0] / 2, 0.52)
        ax.set_xlabel("Minor allele frequency")
        ax.set_ylabel("Effect size" if not binary else "Effect size (log OR)")
        handles, texts = ax.get_legend_handles_labels()
        draw_key(ax, handles, texts, name="power", title=LABELS[curves.attrs["swept"]], style=st)
    return fig


def plot_power_x(*, binary: bool = False, x: str, values: Mapping[str, Sequence[float]],
                 power_lines: Sequence[float] = (0.8,), x_range: Optional[Tuple[float, float]] = None,
                 style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Power against one variable (``x``), one curve per swept value.

    Parameters
    ----------
    binary : bool
        Case-control trait.
    x : str
        x-axis variable (see :func:`gwaslab_agent.viz.prepare.power.power_x_curves`).
    values : mapping
        The other quantities as lists; one may hold several values.
    power_lines : sequence of float
        Horizontal guides at these power levels.
    x_range : (float, float), optional
        Range of ``x``.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    curves = power_x_curves(binary=binary, x=x, values=values, x_range=x_range)
    name = curves.attrs["swept"]
    groups = list(curves.groupby("CURVE", sort=False)) if name else [(None, curves)]
    colors = ordered_colors(st, len(groups))
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=0.8)
        for i, (value, c) in enumerate(groups):
            ax.plot(c["X"], c["POWER"], color=colors[i], linewidth=st["regression.linewidth"],
                    label=_fmt(value) if name else None)
        reference_lines(ax, None, st.section("thresholds"), y=list(power_lines))
        ax.set_ylim(0, 1)
        ax.set_xlabel(LABELS[x] if x not in ("n",) else "Number of samples")
        ax.set_ylabel("Power")
        if name:
            handles, texts = ax.get_legend_handles_labels()
            draw_key(ax, handles, texts, name="curve", title=LABELS[name], style=st)
    return fig

"""Allele-frequency comparison (``Sumstats.plot_daf``, ``SumstatsMulti.plot_compare_af``).

L3 plot: prepare (:func:`gwaslab.viz.prepare.compare.af_points`, ``fit_line``) -> layers
``regression``, ``reference_lines`` -> layout. Left: frequency scatter with outliers
(|difference| > threshold); right: the two frequency distributions.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

from gwaslab.viz.layers.regression import reference_lines, regression
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layers.legend import draw_key
from gwaslab.viz.prepare.compare import af_points, fit_line
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Width of the allele-frequency histogram bins.
BIN = 0.025


def plot_af_comparison(data: pd.DataFrame, *, x: str, y: str, xlabel: str, ylabel: str, threshold: float = 0.16,
                       style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Scatter ``y`` against ``x`` (frequencies) and their histograms.

    Parameters
    ----------
    data : DataFrame
        Table with the two frequency columns.
    x, y : str
        Frequency columns (x: reference / study 1, y: study / study 2).
    xlabel, ylabel : str
        Axis labels (also the histogram legend).
    threshold : float
        |y - x| above which a variant is an outlier.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    pts = af_points(data, x=x, y=y, threshold=threshold)
    fit = fit_line(pts["X"], pts["Y"])
    sc = st.section("scatter")
    palette = st["palette"]
    with style_context(st):
        fig, (ax, ax_h) = make_figure(st, ncols=2, aspect=0.5, wspace=0.45)
        inl, out = pts.loc[~pts["OUTLIER"]], pts.loc[pts["OUTLIER"]]
        ax.scatter(inl["X"], inl["Y"], s=sc["size"] ** 2, c=st["chromosome.colors"][0], marker=sc["marker"],
                   alpha=sc["alpha"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"],
                   label=f"|difference| ≤ {threshold:g}")
        if len(out):
            ax.scatter(out["X"], out["Y"], s=st["highlight.size"] ** 2, c=st["highlight.colors"][0],
                       marker=sc["marker"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"],
                       label=f"|difference| > {threshold:g}")
        th = st.section("thresholds")
        reference_lines(ax, None, {**th, "linestyle": th["suggestive_linestyle"]}, diagonal=1.0, origin=(0, threshold))
        reference_lines(ax, None, {**th, "linestyle": th["suggestive_linestyle"]}, diagonal=1.0, origin=(threshold, 0))
        reference_lines(ax, None, th, diagonal=1.0)
        text = f"$R^2$ = {fit['r'] ** 2:.3f}" if np.isfinite(fit["r"]) else None
        regression(ax, fit, {**st.section("regression"), "fontsize": st["font.size"]}, text=text)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        handles, texts = ax.get_legend_handles_labels()
        draw_key(ax, handles, texts, name="difference", style=st)
        # bins of 0.025 over [0, 1] and beyond: frequencies outside it are what the check looks for
        both = pd.concat([pts["X"], pts["Y"]]).to_numpy(dtype=float)
        both = both[np.isfinite(both)]
        lo = min(0.0, np.floor(both.min() / BIN) * BIN) if len(both) else 0.0
        hi = max(1.0, np.ceil(both.max() / BIN) * BIN) if len(both) else 1.0
        bins = np.arange(lo, hi + BIN / 2, BIN)
        for i, (col, lab) in enumerate((("X", xlabel), ("Y", ylabel))):
            ax_h.hist(pts[col], bins=bins, color=palette[i], alpha=0.5, label=lab, linewidth=sc["edgewidth"])
        ax_h.set_xlabel("Allele frequency")
        ax_h.set_ylabel("Variants")
        ax_h.yaxis.set_major_formatter(FuncFormatter(_count_label))
        handles, texts = ax_h.get_legend_handles_labels()
        draw_key(ax_h, handles, texts, name="series", style=st)
    return fig


def _count_label(value: float, _pos) -> str:
    """Tick label of a count axis without an offset text: 40k, 1.2M."""
    if abs(value) >= 1e6:
        return f"{value / 1e6:g}M"
    if abs(value) >= 1e3:
        return f"{value / 1e3:g}k"
    return f"{value:g}"


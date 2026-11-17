"""Manhattan + QQ (L3): fixed two-column layout, Manhattan left, QQ right, one y range.

Replaces v4 ``_mqqplot(mode="mqq"/"qqm")``. Both panels share the theme and the
-log10(P) range (``axes.ylim`` or the data); panel labels follow ``font.panel_labels``.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence, Union

import pandas as pd

from gwaslab.common.log import Log
from gwaslab.viz.layout.figure import add_panel_labels, make_figure
from gwaslab.viz.plots.manhattan import draw_manhattan, prepare_manhattan, y_limits
from gwaslab.viz.plots.qqplot import draw_qq, prepare_qq
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Default height / width of the whole figure and the Manhattan : QQ width ratio.
ASPECT = 0.3
WIDTH_RATIOS = (3.0, 1.0)
WSPACE = 0.15


def plot_mqq(
    sumstats: pd.DataFrame,
    *,
    sig_level: float = 5e-8,
    suggestive_level: Optional[float] = None,
    anno: Optional[str] = None,
    window_kb: float = 500,
    highlight: Optional[Sequence[str]] = None,
    highlight_window_kb: float = 500,
    stratified: bool = False,
    build: str = "19",
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
    verbose: bool = True,
):
    """Manhattan and QQ plot of one study side by side.

    Parameters are those of :func:`gwaslab.viz.plots.manhattan.plot_manhattan` plus
    ``stratified`` of :func:`gwaslab.viz.plots.qqplot.plot_qq`.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write("Start to create Manhattan-QQ plot...", verbose=verbose)
    with style_context(resolve_style(style, style_overrides)) as st:
        man = prepare_manhattan(sumstats, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                highlight=highlight, highlight_window_kb=highlight_window_kb, build=build,
                                log=log, verbose=verbose, op_name="viz.plot_mqq")
        qq = prepare_qq(sumstats, st, stratified=stratified, op_name="viz.plot_mqq")
        log.write(f" -Lambda GC: {qq.lambda_gc:.4f}", verbose=verbose)
        ylim = y_limits(st, max(man.ymax, qq.max_observed), sig_level)
        fig, (ax_m, ax_q) = make_figure(st, ncols=2, width_ratios=WIDTH_RATIOS, aspect=ASPECT, wspace=WSPACE)
        draw_manhattan(ax_m, man, st, sig_level=sig_level, suggestive_level=suggestive_level, ylim=ylim)
        draw_qq(ax_q, qq, st, ylim=ylim, show_ylabel=False)  # shares the Manhattan y range
        add_panel_labels([ax_m, ax_q], st)
    log.write("Finished creating Manhattan-QQ plot.", verbose=verbose)
    return fig

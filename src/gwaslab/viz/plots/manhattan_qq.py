"""Manhattan + QQ (L3): one grid row of the panel core, Manhattan left (genome x), QQ right
(its own x), one y range.

Replaces v4 ``_mqqplot(mode="mqq"/"qqm")``. Both panels share the theme and the
-log10(P) range (``axes.ylim`` or the data); panel labels follow ``font.panel_labels``.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Union

import pandas as pd

from gwaslab.common.log import Log
from gwaslab.viz.layout.compose import Column, Grid, compose_grid
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.panels.association import manhattan_panel
from gwaslab.viz.plots.manhattan import prepare_manhattan, y_limits
from gwaslab.viz.plots.qqplot import prepare_qq, qq_panel
from gwaslab.viz.themes import Style, genome_wide, resolve_style, style_context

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
    anno_set: Optional[Sequence[str]] = None,
    anno_alias: Optional[Mapping[str, str]] = None,
    window_kb: float = 500,
    highlight: Optional[Sequence[str]] = None,
    highlight_window_kb: float = 500,
    stratified: bool = False,
    build: Optional[str] = None,
    species: Optional[str] = None,
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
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
    log.write(" -Creating Manhattan-QQ plot...")
    with style_context(genome_wide(resolve_style(style, style_overrides))) as st:
        man = prepare_manhattan(sumstats, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                anno_set=anno_set, anno_alias=anno_alias,
                                highlight=highlight, highlight_window_kb=highlight_window_kb, build=build,
                                species=species, log=log, op_name="viz.plot_mqq")
        qq = prepare_qq(sumstats, st, stratified=stratified, species=species, op_name="viz.plot_mqq")
        log.write(f" -Lambda GC: {qq.lambda_gc:.4f}")
        ylim = y_limits(st, max(man.ymax, qq.max_observed), sig_level)
        row = [manhattan_panel(man, sig_level=sig_level, suggestive_level=suggestive_level, ylim=ylim),
               qq_panel(qq, ylim=ylim)]  # the QQ shares the Manhattan y range
        fig, _ = compose_grid(Grid(rows=[row], columns=[Column(man.coord, WIDTH_RATIOS[0]),
                                                        Column(None, WIDTH_RATIOS[1])],
                                   aspect=ASPECT, wspace=WSPACE, panel_letters=True), st)
    return fig

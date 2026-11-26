"""QQ plot (L3): observed against expected -log10(P), the y = x line and lambda GC.

One :func:`gwaslab_agent.viz.panels.qq.qq_panel` drawn by the panel core; ``prepare_qq``,
``draw_qq`` and ``qq_panel`` are re-exported here for the MQQ layout.
"""

from __future__ import annotations

from dataclasses import replace

from typing import Any, Dict, Optional, Union

import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.panels.qq import QQData, draw_qq, prepare_qq, qq_panel
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

#: Default height / width of a QQ plot.
ASPECT = 1.0

def plot_qq(
    sumstats: pd.DataFrame,
    *,
    stratified: bool = False,
    species: Optional[str] = None,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
):
    """QQ plot of one study.

    Parameters
    ----------
    sumstats : DataFrame
        ``MLOG10P`` (or ``P``); ``CHR`` to leave X/Y/MT out of lambda GC; ``EAF`` when
        ``stratified``.
    stratified : bool
        One curve per minor-allele-frequency bin.
    species : str, optional
        Chromosome map for text ``CHR``; human by default.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write(" -Creating QQ plot...")
    with style_context(resolve_style(style, style_overrides)) as st:
        data = prepare_qq(sumstats, st, stratified=stratified, species=species, log=log)
        log.write(f" -Lambda GC: {data.lambda_gc:.4f}")
        fig, _ = compose_grid(Grid(rows=[[replace(qq_panel(data), aspect=ASPECT)]], columns=[Column(None)]), st)
    return fig


__all__ = ["ASPECT", "QQData", "draw_qq", "plot_qq", "prepare_qq", "qq_panel"]

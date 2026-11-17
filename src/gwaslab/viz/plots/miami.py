"""Miami plot (L3): two mirrored Manhattan panels on one chromosome axis.

Fixed two-panel layout (ARCHITECTURE.md §3 L3 viz, rule 8): study 1 on top, study 2
below with an inverted y axis. Both panels resolve one theme, share x (offsets from
``prepare.genome.chromosome_offsets`` over both studies) and the -log10(P) range.
Replaces v4 ``plot_miami2`` (merged table + suffixes, ``*1``/``*2`` keyword pairs).
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Sequence, Union

import pandas as pd

from gwaslab.common.errors import UsageError
from gwaslab.common.log import Log
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab.viz.plots.manhattan import draw_manhattan, prepare_manhattan, y_limits
from gwaslab.viz.prepare.genome import chromosome_offsets
from gwaslab.viz.prepare.manhattan import numeric_chrom_pos
from gwaslab.viz.themes import Style, resolve_style, style_context

#: Default height / width of the figure.
ASPECT = 0.6
#: Space between the two panels (fraction of the mean axes height).
HSPACE = 0.25


def plot_miami(
    studies: Sequence[pd.DataFrame],
    *,
    names: Optional[Sequence[str]] = None,
    sig_level: float = 5e-8,
    suggestive_level: Optional[float] = None,
    anno: Optional[str] = None,
    window_kb: float = 500,
    highlight_by_study: Optional[Mapping[str, Sequence[str]]] = None,
    highlight_window_kb: float = 500,
    build: str = "19",
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
    verbose: bool = True,
):
    """Miami plot of two studies.

    Parameters
    ----------
    studies : sequence of two DataFrame
        Each with ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``).
    names : sequence of str, optional
        Study names (y-axis titles and keys of ``highlight_by_study``).
    sig_level, suggestive_level, anno, window_kb, highlight_window_kb, build
        As in :func:`gwaslab.viz.plots.manhattan.plot_manhattan`, for both panels.
    highlight_by_study : mapping, optional
        Study name -> variant IDs highlighted in that study's panel.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    if len(studies) != 2:
        raise UsageError(f"plot_miami needs exactly 2 studies, got {len(studies)}")
    names = list(names) if names is not None else ["Study 1", "Study 2"]
    highlight_by_study = dict(highlight_by_study or {})
    unknown = sorted(set(highlight_by_study) - set(names))
    if unknown:
        raise UsageError(f"highlight_by_study has unknown studies {unknown}; studies: {', '.join(names)}")
    log.write("Start to create Miami plot...", verbose=verbose)
    coords = [numeric_chrom_pos(df).dropna() for df in studies]
    offsets = chromosome_offsets([c.astype("int64") for c in coords])
    with style_context(resolve_style(style, style_overrides)) as st:
        panels: List = []
        for df, name in zip(studies, names):
            log.write(f" -Study {name}:", verbose=verbose)
            panels.append(prepare_manhattan(df, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                            highlight=highlight_by_study.get(name), offsets=offsets,
                                            highlight_window_kb=highlight_window_kb, build=build, log=log,
                                            verbose=verbose, op_name="viz.plot_miami"))
        ylim = y_limits(st, max(p.ymax for p in panels), sig_level)
        fig, (ax_top, ax_bottom) = make_figure(st, nrows=2, aspect=ASPECT, sharex=True, hspace=HSPACE)
        # bottom first: the top panel's chromosome tick labels (shared x) are set last
        draw_manhattan(ax_bottom, panels[1], st, sig_level=sig_level, suggestive_level=suggestive_level,
                       ylim=ylim, show_xlabels=False, ylabel=f"{names[1]}\n{MLOG10P_LABEL}", invert=True)
        draw_manhattan(ax_top, panels[0], st, sig_level=sig_level, suggestive_level=suggestive_level, ylim=ylim,
                       ylabel=f"{names[0]}\n{MLOG10P_LABEL}")
        # chromosome names sit between the panels; study 2 hangs down from its top spine
        ax_top.set_xlabel("")
        ax_bottom.tick_params(axis="x", bottom=False, top=False, labeltop=False, labelbottom=False)
        ax_bottom.spines["bottom"].set_visible(False)
        ax_bottom.spines["top"].set_visible(True)
    log.write("Finished creating Miami plot.", verbose=verbose)
    return fig

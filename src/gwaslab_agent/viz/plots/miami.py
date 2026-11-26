"""Miami plot (L3): two mirrored Manhattan panels on one chromosome axis.

Fixed two-panel layout (ARCHITECTURE.md §3 L3 viz, rule 8): study 1 on top, study 2
below with an inverted y axis. Both panels resolve one theme, share one
:class:`~gwaslab_agent.viz.coords.GenomeCoord` built from both studies (x range, ticks and
tones cover the union) and the -log10(P) range; drawn by ``layout.compose``.
Replaces v4 ``plot_miami2`` (merged table + suffixes, ``*1``/``*2`` keyword pairs).
"""

from __future__ import annotations

from dataclasses import replace

from typing import Any, Dict, List, Mapping, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import GenomeCoord
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab_agent.viz.panels.association import manhattan_panel, prepare_manhattan, study_rows, y_limits
from gwaslab_agent.viz.panels.kinds import PER_STUDY_GENOME, per_study_values
from gwaslab_agent.viz.themes import Style, genome_wide, resolve_style, style_context

#: Height / width of each half (the figure is twice that).
HALF_ASPECT = 0.3
#: Space between the two panels (fraction of the mean axes height).
HSPACE = 0.25


def plot_miami(
    studies: Sequence[pd.DataFrame],
    *,
    names: Optional[Sequence[str]] = None,
    sig_level: float = 5e-8,
    suggestive_level: Optional[float] = None,
    anno: Optional[str] = None,
    anno_set: Optional[Sequence[str]] = None,
    anno_alias: Optional[Mapping[str, str]] = None,
    window_kb: float = 500,
    highlight: Optional[Sequence[str]] = None,
    per_study: Optional[Mapping[str, Mapping[str, Any]]] = None,
    highlight_window_kb: float = 500,
    build: Optional[str] = None,
    species: Optional[str] = None,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
):
    """Miami plot of two studies.

    Parameters
    ----------
    studies : sequence of two DataFrame
        Each with ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``).
    names : sequence of str, optional
        Study names (y-axis titles and keys of ``per_study``).
    sig_level, suggestive_level, anno, anno_set, anno_alias, window_kb, highlight, highlight_window_kb, build
        As in :func:`gwaslab_agent.viz.plots.manhattan.plot_manhattan`, for both panels.
    per_study : mapping, optional
        Study name -> values for that study's panel only (keys
        :data:`~gwaslab_agent.viz.panels.kinds.PER_STUDY_GENOME`), e.g.
        ``{"BMI": {"highlight": ["rs1"], "anno_set": ["rs2"]}}``.
    species : str, optional
        Chromosome map for text ``CHR`` and tick names; human by default.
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
    shared = dict(anno=anno, anno_set=anno_set, anno_alias=anno_alias, highlight=highlight, sig_level=sig_level,
                  suggestive_level=suggestive_level, window_kb=window_kb)
    values = per_study_values(names, shared, per_study, PER_STUDY_GENOME, "viz.plot_miami")
    log.write(" -Creating Miami plot...")
    rows = []
    for df, name in zip(studies, names):
        log.write(f" -Study {name}:")
        rows.append(study_rows(df, species=species, log=log, op_name="viz.plot_miami"))
    coord = GenomeCoord.from_frames(*(r.frame for r in rows), species=species)
    with style_context(genome_wide(resolve_style(style, style_overrides))) as st:
        panels: List = []
        for df, r, v in zip(studies, rows, values):
            panels.append(prepare_manhattan(df, st, sig_level=v["sig_level"], anno=v["anno"], anno_set=v["anno_set"],
                                            anno_alias=v["anno_alias"], window_kb=v["window_kb"],
                                            highlight=v["highlight"], coord=coord, rows=r,
                                            highlight_window_kb=highlight_window_kb, build=build, log=log,
                                            op_name="viz.plot_miami"))
        if st["miami.shared_ylim"]:
            common = y_limits(st, max(p.ymax for p in panels), min(v["sig_level"] for v in values))
            ylims = [common, common]
        else:  # each half fits its own study
            ylims = [y_limits(st, p.ymax, v["sig_level"]) for p, v in zip(panels, values)]
        top, bottom = (manhattan_panel(p, sig_level=v["sig_level"], suggestive_level=v["suggestive_level"],
                                       ylim=ylims[i], ylabel=f"{name}\n{MLOG10P_LABEL}", invert=i == 1)
                       for i, (p, v, name) in enumerate(zip(panels, values, names)))
        fig, (upper, lower) = compose(
            Stack([replace(top, aspect=HALF_ASPECT), replace(bottom, aspect=HALF_ASPECT)], coord, hspace=HSPACE,
                  xaxis_panel=0, xlabel=False), st)
        _center_chromosome_labels(upper, lower)
    return fig


def _center_chromosome_labels(upper, lower):
    """Mirror the chromosome ticks and center one row of labels between them."""
    upper.tick_params(axis="x", which="both", bottom=True, top=False, labelbottom=True, labeltop=False)
    lower.tick_params(axis="x", which="both", bottom=False, top=True, labelbottom=False, labeltop=False)
    lower.spines["bottom"].set_visible(False)
    lower.spines["top"].set_visible(True)

    # Both panels have equal heights, so the gap is HSPACE in upper axes units.
    for label in upper.get_xticklabels():
        label.set_transform(upper.get_xaxis_transform())
        label.set_y(-HSPACE / 2)
        label.set_horizontalalignment("center")
        label.set_verticalalignment("center")

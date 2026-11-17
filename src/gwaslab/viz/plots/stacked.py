"""Stacked plot (L3): one panel per study (N >= 2) on one shared x axis and one theme.

Fixed Panel layout (ARCHITECTURE.md §3 L3 viz, rule 8), two forms:

- genome-wide (``region=None``): one Manhattan panel per study (``plots.manhattan``:
  layers ``scatter``, ``thresholds``, ``highlight``, ``labels``, ``layout.genome_axis``).
  Chromosome offsets come from ``prepare.genome.chromosome_offsets`` over all studies and
  the chromosome ticks from ``prepare.genome.merge_spans``, so a variant has the same x in
  every panel.
- regional (``region=(chr, start, end)``): one LD-coloured panel per study
  (``prepare.region.region_panel`` + ``plots.region.draw_region_panel``), an optional PIP
  panel (``plots.credible_sets.draw_pipcs``) and one shared gene track (layer ``genes``).

Each study panel's y-axis title is ``<study name>`` over ``-log10(P)``, as in the Miami
plot. Replaces v4 ``plot_stacked_mqq`` (``mode``, per-panel keyword suffixes, its own
chromosome-offset copy).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError
from gwaslab.common.log import Log
from gwaslab.viz.layers.genes import genes as genes_layer
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layers.labels import LINE_HEIGHT
from gwaslab.viz.layout.genome_axis import GLYPH_WIDTH, MLOG10P_LABEL
from gwaslab.viz.plots.credible_sets import draw_pipcs
from gwaslab.viz.plots.manhattan import draw_manhattan, prepare_manhattan
from gwaslab.viz.plots.region import draw_region_panel, gene_track, gene_track_ratio, region_xaxis
from gwaslab.viz.prepare.genome import chromosome_offsets, merge_spans
from gwaslab.viz.prepare.manhattan import numeric_chrom_pos
from gwaslab.viz.prepare.region import region_panel
from gwaslab.viz.themes import Style, resolve_style, style_context

RegionTuple = Tuple[int, int, int]
#: Height / width of one study panel.
PANEL_ASPECT = 0.22
#: Height ratios: study panel, PIP panel (the gene track grows with its rows).
STUDY_RATIO = 3.0
PIP_RATIO = 1.5


def panel_ratios(n_studies: int, *, pip: bool = False, gene_ratio: Optional[float] = None) -> List[float]:
    """Grid height ratios of the stacked layout: studies, then PIP, then genes."""
    ratios = [STUDY_RATIO] * n_studies
    if pip:
        ratios.append(PIP_RATIO)
    if gene_ratio is not None:
        ratios.append(gene_ratio)
    return ratios


def label_hspace(style: Style, labels: Sequence[str], aspect: float, n_panels: int) -> Optional[float]:
    """Grid ``hspace`` leaving room above each panel for its lead labels.

    Labels sit on a row at the top of their panel (layer ``labels``), rotated by
    ``labels.rotation``; the space is the height of the longest one (``GLYPH_WIDTH`` em per
    character), as a fraction of a panel's height. ``None`` (the theme's
    ``figure.panel_hspace``) without labels.
    """
    from gwaslab.viz.layout.figure import figure_size

    if not labels:
        return None
    fs = float(style["labels.fontsize"])
    angle = np.deg2rad(float(style["labels.rotation"]))
    text = max(len(t) for t in labels) * GLYPH_WIDTH * fs
    height_pt = text * abs(np.sin(angle)) + LINE_HEIGHT * fs * (1 + abs(np.cos(angle)))
    panel_pt = figure_size(style, aspect=aspect)[1] * 72.0 / n_panels
    return max(float(style["figure.panel_hspace"]), height_pt / panel_pt)


def _check_inputs(studies: Sequence[pd.DataFrame], names: Sequence[str],
                  highlight_by_study: Mapping[str, Sequence[str]]) -> None:
    if len(studies) < 2:
        raise UsageError(f"plot_stacked needs at least 2 studies, got {len(studies)}")
    if len(names) != len(studies):
        raise UsageError(f"plot_stacked: {len(names)} names for {len(studies)} studies")
    unknown = sorted(set(highlight_by_study) - set(names))
    if unknown:
        raise UsageError(f"highlight_by_study has unknown studies {unknown}; studies: {', '.join(names)}")


def plot_stacked(
    studies: Sequence[pd.DataFrame],
    *,
    names: Optional[Sequence[str]] = None,
    region: Optional[RegionTuple] = None,
    sig_level: float = 5e-8,
    anno: Optional[str] = None,
    highlight_by_study: Optional[Mapping[str, Sequence[str]]] = None,
    lead: Optional[str] = None,
    genotypes: Optional[Sequence[Any]] = None,
    genes: Optional[pd.DataFrame] = None,
    pipcs: Optional[pd.DataFrame] = None,
    window_kb: float = 500,
    build: str = "19",
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
    verbose: bool = True,
):
    """Stack one panel per study on a shared x axis.

    Parameters
    ----------
    studies : sequence of DataFrame
        Two or more studies, each with ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``).
    names : sequence of str, optional
        Study names (y-axis titles, keys of ``highlight_by_study``).
    region : (chr, start, end), optional
        Regional panels of this window; genome-wide Manhattan panels when omitted.
    sig_level : float
        Significance threshold (P scale): threshold lines and, genome-wide, the leads to
        label.
    anno : str, optional
        Column with label text: lead variants of each locus (genome-wide; ``GENENAME``
        for the nearest gene) or the lead and highlighted variants (regional).
    highlight_by_study : mapping, optional
        Study name -> variant IDs highlighted in that study's panel.
    lead : str, optional
        Regional: lead variant ID in every panel (r² reference); each study's most
        significant variant by default.
    genotypes : sequence, optional
        Regional: reference genotypes per study (``read_vcf_region`` output or None).
    genes : DataFrame, optional
        Regional: ``gene_table`` output; draws one gene track under the panels.
    pipcs : DataFrame, optional
        Regional: PIP / credible-set table; draws a PIP panel under the studies.
    window_kb : float
        Genome-wide: distance separating two loci when finding leads.
    build : str
        Genome build for ``anno="GENENAME"``.
    style, style_overrides
        Theme and dotted style keys; one theme for every panel.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    names = list(names) if names is not None else [f"Study {i + 1}" for i in range(len(studies))]
    highlight_by_study = dict(highlight_by_study or {})
    _check_inputs(studies, names, highlight_by_study)
    st = resolve_style(style, style_overrides)
    if region is None:
        if lead is not None or genotypes is not None or genes is not None or pipcs is not None:
            raise UsageError("plot_stacked: lead, LD genotypes, genes and pipcs need region=")
        return _genome_wide(studies, names, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                            highlight_by_study=highlight_by_study, build=build, log=log, verbose=verbose)
    return _regional(studies, names, st, region=region, sig_level=sig_level, anno=anno,
                     highlight_by_study=highlight_by_study, lead=lead, genotypes=genotypes, genes=genes,
                     pipcs=pipcs, log=log, verbose=verbose)


def _genome_wide(studies, names, st: Style, *, sig_level, anno, window_kb, highlight_by_study, build, log,
                 verbose):
    log.write(f"Start to create stacked Manhattan plot of {len(studies)} studies...", verbose=verbose)
    coords = [numeric_chrom_pos(df).dropna() for df in studies]
    offsets = chromosome_offsets([c.astype("int64") for c in coords])
    with style_context(st):
        panels = []
        for df, name in zip(studies, names):
            log.write(f" -Study {name}:", verbose=verbose)
            panels.append(prepare_manhattan(df, st, sig_level=sig_level, anno=anno, window_kb=window_kb,
                                            highlight=highlight_by_study.get(name), offsets=offsets,
                                            build=build, log=log, verbose=verbose,
                                            op_name="viz.plot_stacked"))
        spans = merge_spans([p.spans for p in panels])
        tone = dict(zip(spans["CHR"], spans["tone"]))
        panels = [replace(p, spans=spans, points=p.points.assign(tone=p.points["CHR"].map(tone).astype("int64")))
                  for p in panels]
        ratios = panel_ratios(len(panels))
        aspect = PANEL_ASPECT * len(panels)
        labels = [str(t) for p in panels for t in p.labels.get("label", [])]
        fig, axes = make_figure(st, height_ratios=ratios, aspect=aspect, sharex=True,
                                hspace=label_hspace(st, labels, aspect, len(panels)))
        last = len(panels) - 1
        for i, (ax, data, name) in enumerate(zip(axes, panels, names)):
            draw_manhattan(ax, data, st, sig_level=sig_level, show_xlabels=i == last,
                           ylabel=f"{name}\n{MLOG10P_LABEL}")
    log.write("Finished creating stacked Manhattan plot.", verbose=verbose)
    return fig


def _regional(studies, names, st: Style, *, region, sig_level, anno, highlight_by_study, lead, genotypes,
              genes, pipcs, log, verbose):
    log.write(f"Start to create stacked regional plot of {len(studies)} studies...", verbose=verbose)
    genotypes = list(genotypes) if genotypes is not None else [None] * len(studies)
    if len(genotypes) != len(studies):
        raise UsageError(f"plot_stacked: {len(genotypes)} genotype sets for {len(studies)} studies")
    windows = []
    for df, name, geno in zip(studies, names, genotypes):
        try:
            w = region_panel(df, region, lead=lead, genotypes=geno, highlight=highlight_by_study.get(name))
        except InputError as err:
            raise InputError(f"study {name}: {err.message}", hint_op=err.hint_op,
                             hint_command=err.hint_command) from err
        n_r2 = int(np.isfinite(w["R2"]).sum()) - 1
        log.write(f" -Study {name}: {len(w)} variants in the region; with r2: {n_r2}", verbose=verbose)
        windows.append(w)
    has_ld = [bool(np.isfinite(w.loc[~w["LEAD"], "R2"]).any()) for w in windows]
    pts = None
    if pipcs is not None:
        from gwaslab.viz.prepare.credible_sets import pip_points

        pts, _ = pip_points(pipcs, region=region)
    track = None
    if genes is not None:
        leads = pd.concat([w.loc[w["LEAD"], "POS"] for w in windows])
        track = gene_track(genes, (region[1], region[2]), leads, st)
    ratios = panel_ratios(len(windows), pip=pts is not None,
                          gene_ratio=gene_track_ratio(track) if track is not None else None)
    with style_context(st):
        fig, axes = make_figure(st, height_ratios=ratios, aspect=PANEL_ASPECT * sum(ratios) / STUDY_RATIO,
                                sharex=True)
        for i, (ax, w, name) in enumerate(zip(axes, windows, names)):
            # one r² legend, above the top panel (same bins and colours in every panel)
            draw_region_panel(ax, w, st, sig_level=sig_level, anno=anno, legend=i == 0 and any(has_ld),
                              ylabel=f"{name}\n{MLOG10P_LABEL}")
        k = len(windows)
        if pts is not None:
            draw_pipcs(axes[k], pts, st)
            k += 1
        if track is not None:
            genes_layer(axes[k], track, st.section("genes"), window=(region[1], region[2]))
        for ax in axes[:-1]:
            ax.tick_params(axis="x", labelbottom=False)
        region_xaxis(axes[-1], region)
    log.write("Finished creating stacked regional plot.", verbose=verbose)
    return fig


__all__ = ["panel_ratios", "plot_stacked"]

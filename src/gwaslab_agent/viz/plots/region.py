"""Regional association plot (L3): variants of one window coloured by LD with the lead
(or, with several leads, with the lead each is in highest LD with), recombination rate on
a twin axis, gene track below.

A ``panels.regional.regional_panel`` (+ ``genes_panel``) on a ``coords.RegionCoord``,
drawn by ``layout.compose``. Takes loaded data only; the op
``Sumstats.plot_region`` (L4) reads the VCF, GTF and recombination map
(``gwaslab_agent.io.formats.regional``) and saves the figure.

Style sections read: figure, font, axes, scatter, highlight, ld, labels, thresholds,
genes, recombination.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import RegionCoord
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.panels.regional import (check_leads, draw_region_panel, gene_track, gene_track_ratio, genes_panel,
                                         has_ld, lead_colors, lead_lines, lead_marks, lead_names, lead_positions,
                                         lead_scores, region_labels, region_style_section, regional_panel)
from gwaslab_agent.viz.prepare.region import region_panel
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

RegionTuple = Tuple[int, int, int]
#: Height / width of the regional panel; a gene track adds its own height (rows x
#: ``layers.genes.row_height_pt``).
ASPECT = 0.5


def plot_region(
    data: pd.DataFrame,
    *,
    region: RegionTuple,
    lead: Optional[Sequence[str]] = None,
    genotypes: Any = None,
    genes: Optional[pd.DataFrame] = None,
    recombination: Optional[pd.DataFrame] = None,
    sig_level: float = 5e-8,
    anno: Optional[str] = None,
    anno_set: Optional[Sequence[str]] = None,
    anno_alias: Optional[Mapping[str, str]] = None,
    highlight: Optional[Sequence[str]] = None,
    species: Optional[str] = None,
    style: Union[str, Path, Style] = "gwaslab",
    style_overrides: Optional[Mapping[str, Any]] = None,
    log: Optional[Log] = None,
):
    """Draw a regional association plot.

    Parameters
    ----------
    data : pandas.DataFrame
        Sumstats with ``CHR``, ``POS``, ``MLOG10P`` (``EA``/``NEA`` to match genotypes,
        ``SNPID``/``rsID`` for ``lead``/``highlight``, the ``anno`` column for labels).
    region : tuple of int
        ``(chromosome number, start, end)``.
    lead : list of str, optional
        Lead variant IDs (``["rs1"]``); the most significant variant of the window by
        default. With several leads, each variant takes the colour and marker of the lead
        it is in highest LD with (``ld.multi_colors``, ``ld.multi_markers``) and the r² key
        has one row per lead.
    genotypes : RegionGenotypes, optional
        Reference genotypes of the region (``gwaslab_agent.io.formats.regional.read_vcf_region``);
        variants are coloured by r² with the lead when given.
    genes : pandas.DataFrame, optional
        ``gwaslab_agent.io.formats.regional.gene_table`` output; draws the gene track.
    recombination : pandas.DataFrame, optional
        ``POS``/``RATE`` table (``recombination_table``); draws the rate on a twin axis.
    sig_level : float
        Significance threshold (P scale), drawn as a line.
    anno : str, optional
        Column with label text (``CHR:POS``: position); labels the lead and highlighted
        variants.
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    highlight : list of str, optional
        Variant IDs drawn in ``highlight.colors[0]``.
    species : str, optional
        Chromosome map for text ``CHR`` and tick names; human by default.
    style, style_overrides
        Theme and dotted-key overrides (``gwaslab_agent.viz.themes.resolve_style``).

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    style = resolve_style(style, style_overrides)
    check_leads(lead, style, op_name="viz.plot_region")
    coord = RegionCoord.of(region, species)
    window = region_panel(data, region, lead=lead, genotypes=genotypes, highlight=highlight,
                          species=species, log=log)
    names = lead_names(window)
    n_r2 = int(np.isfinite(window.loc[~window["LEAD"], "R2"]).sum())
    log.write(f" -Variants in the region: {len(window)}; lead{'s' if len(names) > 1 else ''}: "
              f"{', '.join(names)}; with r2: {n_r2}")

    labels = region_labels(window, anno=anno, anno_set=anno_set, anno_alias=anno_alias,
                           max_rows=int(style["labels.max"]), log=log)
    panels = [regional_panel(window, sig_level=sig_level, labels=labels, legend=has_ld(window),
                             recombination=recombination)]
    aspect = ASPECT
    if genes is not None:
        from gwaslab_agent.viz.layout.figure import figure_size
        from gwaslab_agent.viz.panels.regional import STUDY_RATIO

        track = gene_track(genes, (coord.start, coord.end), lead_positions(window), style,
                           lead_colors=lead_colors(window, style), lead_scores=lead_scores(window))
        ratio = gene_track_ratio(track, style, study_height_pt=ASPECT * figure_size(style)[0] * 72.0)
        panels.append(genes_panel(track, (coord.start, coord.end), ratio))
        aspect = ASPECT * (STUDY_RATIO + ratio) / STUDY_RATIO
    with style_context(style):
        fig, _ = compose(Stack(panels, coord, aspect=aspect,
                               marks=lead_marks(lead_positions(window), style, lead_colors(window, style))), style)
    return fig


__all__ = ["draw_region_panel", "gene_track", "gene_track_ratio", "lead_lines", "plot_region",
           "region_style_section"]

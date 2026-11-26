"""Stacked plot (L3): one panel per study (N >= 2) on one shared x axis and one theme.

Fixed Panel layout (ARCHITECTURE.md §3 L3 viz, rule 8), two forms:

- genome-wide (``region=None``): one ``association`` panel per study on one
  ``coords.GenomeCoord`` built from all studies, so a variant has the same x and tone in
  every panel and the axis covers every study; ``qq`` (for all, or per study) puts the
  study's QQ plot beside its panel, on the same y range.
- regional (``region=(chr, start, end)``): one ``regional`` panel per study, an optional
  ``pip`` panel and one shared ``genes`` track on a ``coords.RegionCoord``.

The figure is a generated layout: a list of panel-kind entries
(``gwaslab_agent.viz.panels.kinds``) built by ``build_stack`` and drawn by ``layout.compose`` —
the same path as a ``gl.plot_panels`` YAML layout with these kinds.

Each study panel's y-axis title is ``<study name>`` over ``-log10(P)``, as in the Miami
plot. Replaces v4 ``plot_stacked_mqq`` (``mode``, per-panel keyword suffixes, its own
chromosome-offset copy).
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layout.compose import compose
from gwaslab_agent.viz.panels.kinds import (PER_STUDY_REGIONAL, PER_STUDY_STACKED, StackContext, build_stack,
                                      per_study_values)
from gwaslab_agent.viz.panels.regional import STUDY_ASPECT, STUDY_RATIO
from gwaslab_agent.viz.themes import Style, genome_wide, resolve_style, style_context

RegionTuple = Tuple[int, int, int]
#: Height / width of one study panel.
PANEL_ASPECT = STUDY_ASPECT


def _check_inputs(studies: Sequence[pd.DataFrame], names: Sequence[str]) -> None:
    if len(studies) < 2:
        raise UsageError(f"plot_stacked needs at least 2 studies, got {len(studies)}")
    if len(names) != len(studies):
        raise UsageError(f"plot_stacked: {len(names)} names for {len(studies)} studies")


def _genome_items(studies, names, shared: Mapping[str, Any], per_study) -> list:
    """``association`` entries, one per study, with its ``per_study`` values."""
    values = per_study_values(names, shared, per_study, PER_STUDY_STACKED, "viz.plot_stacked")
    return [{"kind": "association", "data": df, "name": name, **v} for df, name, v in zip(studies, names, values)]


def _regional_items(studies, names, shared: Mapping[str, Any], per_study, *, genotypes, recombination) -> list:
    """Regional panel entries with one source of genotypes per study."""
    genotypes = list(genotypes) if genotypes is not None else [None] * len(studies)
    if len(genotypes) != len(studies):
        raise UsageError(f"plot_stacked: {len(genotypes)} genotype sets for {len(studies)} studies")
    values = per_study_values(names, shared, per_study, PER_STUDY_REGIONAL, "viz.plot_stacked")
    return [{"kind": "regional", "data": df, "name": name, "genotypes": geno, "recombination": recombination, **v}
            for df, name, geno, v in zip(studies, names, genotypes, values, strict=True)]


def plot_stacked(
    studies: Sequence[pd.DataFrame],
    *,
    names: Optional[Sequence[str]] = None,
    region: Optional[RegionTuple] = None,
    sig_level: float = 5e-8,
    anno: Optional[str] = None,
    anno_set: Optional[Sequence[str]] = None,
    anno_alias: Optional[Mapping[str, str]] = None,
    highlight: Optional[Sequence[str]] = None,
    per_study: Optional[Mapping[str, Mapping[str, Any]]] = None,
    lead: Optional[Sequence[str]] = None,
    genotypes: Optional[Sequence[Any]] = None,
    genes: Optional[pd.DataFrame] = None,
    recombination: Optional[pd.DataFrame] = None,
    pipcs: Optional[pd.DataFrame] = None,
    pip_title: str | None = None,
    qq: bool = False,
    window_kb: float = 500,
    build: Optional[str] = None,
    species: Optional[str] = None,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
):
    """Stack one panel per study on a shared x axis.

    Parameters
    ----------
    studies : sequence of DataFrame
        Two or more studies, each with ``CHR``, ``POS`` and ``MLOG10P`` (or ``P``).
    names : sequence of str, optional
        Study names (y-axis titles, keys of ``per_study``).
    region : (chr, start, end), optional
        Regional panels of this window; genome-wide Manhattan panels when omitted.
    sig_level : float
        Significance threshold (P scale): threshold lines and, genome-wide, the leads to
        label.
    anno : str, optional
        Column with label text: lead variants of each locus (genome-wide; ``GENENAME``
        for the nearest gene) or the lead and highlighted variants (regional); ``CHR:POS``:
        position.
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead, in every panel.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    highlight : sequence of str, optional
        Variant IDs highlighted in every panel.
    per_study : mapping, optional
        Study name -> values for that study's panel only, e.g.
        ``{"BMI": {"highlight": ["rs1"], "anno_set": ["rs2"]}}``; keys
        :data:`~gwaslab_agent.viz.panels.kinds.PER_STUDY_STACKED` genome-wide (``{"T2D": {"qq": True}}``),
        :data:`~gwaslab_agent.viz.panels.kinds.PER_STUDY_REGIONAL` with a region.
    lead : list of str, optional
        Regional: lead variant IDs in every panel (r² references, ``["rs1"]``); each
        study's most significant variant by default. With several, each variant takes the
        colour of the lead it is in highest LD with.
    genotypes : sequence, optional
        Regional: reference genotypes per study (``read_vcf_region`` output or None).
    genes : DataFrame, optional
        Regional: ``gene_table`` output; draws one gene track under the panels.
    recombination : DataFrame, optional
        Regional: ``POS``/``RATE`` table (``recombination_table``); the rate on a twin axis
        of every study panel.
    pipcs : DataFrame, optional
        Regional: PIP / credible-set table; draws a PIP panel under the studies.
    pip_title : str, optional
        Y-axis label of the PIP panel, for example the study and fine-mapping method.
    qq : bool
        Genome-wide: each study's QQ plot beside its panel, same y range (``per_study`` for some).
    window_kb : float
        Genome-wide: distance separating two loci when finding leads.
    build : str
        Genome build for ``anno="GENENAME"``.
    species : str, optional
        Chromosome map for text ``CHR`` and tick names; human by default.
    style, style_overrides
        Theme and dotted style keys; one theme for every panel.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    names = list(names) if names is not None else [f"Study {i + 1}" for i in range(len(studies))]
    _check_inputs(studies, names)
    shared = dict(anno=anno, anno_set=anno_set, anno_alias=anno_alias, highlight=highlight, sig_level=sig_level)
    st = resolve_style(style, style_overrides)
    if region is None:
        st = genome_wide(st)
    ctx = StackContext(style=st, region=region, species=species, build=build, log=log)
    if region is None:
        if lead is not None or genotypes is not None or genes is not None or pipcs is not None \
                or recombination is not None:
            raise UsageError("plot_stacked: lead, LD genotypes, genes, recombination and pipcs need region=")
        log.write(f" -Creating stacked Manhattan plot of {len(studies)} studies...")
        items = _genome_items(studies, names, {**shared, "window_kb": window_kb, "qq": qq}, per_study)
        aspect = PANEL_ASPECT * len(items)
    else:
        if qq:
            raise UsageError("plot_stacked: qq is genome-wide only (drop region= or qq=)")
        log.write(f" -Creating stacked regional plot of {len(studies)} studies...")
        items = _regional_items(studies, names, {**shared, "lead": lead}, per_study,
                                genotypes=genotypes, recombination=recombination)
        if pipcs is not None:
            items.append({"kind": "pip", "pipcs": pipcs, "title": pip_title})
        if genes is not None:
            items.append({"kind": "genes", "genes": genes})
        aspect = None
    with style_context(st):
        stack = build_stack(items, ctx)
        if aspect is None:
            aspect = PANEL_ASPECT * sum(p.height_ratio for p in stack.panels) / STUDY_RATIO
        stack.aspect = aspect
        fig, _ = compose(stack, st)
    return fig


__all__ = ["plot_stacked"]

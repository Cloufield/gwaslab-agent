"""Regional association plot (L3): variants of one window coloured by LD with the lead,
recombination rate on a twin axis, gene track below.

Composes ``prepare.region`` + layers ``ld``, ``ld_legend``, ``lead_labels``,
``recombination``, ``genes`` + ``layout.figure``. Takes loaded data only; the op
``Sumstats.plot_region`` (L4) reads the VCF, GTF and recombination map
(``gwaslab.io.formats.regional``) and saves the figure.

Style sections read: figure, font, axes, scatter, highlight, ld, labels, thresholds,
genes, recombination.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.log import Log
from gwaslab.viz.layers.genes import genes as genes_layer
from gwaslab.viz.layers.ld import ld as ld_layer
from gwaslab.viz.layers.ld import ld_legend, lead_labels
from gwaslab.viz.layers.recombination import recombination as recombination_layer
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.region import (
    find_lead,
    genes_at,
    join_ld,
    mark_ids,
    region_window,
    stack_genes,
)
from gwaslab.viz.themes import Style, resolve_style, style_context

RegionTuple = Tuple[int, int, int]
MLOG10P_LABEL = r"$-\log_{10}(P)$"
#: Height / width of the figure without and with a gene track.
ASPECT = 0.5
ASPECT_WITH_GENES = 0.75
#: Free space after a gene before the next gene in the same row, as a fraction of the window.
GENE_GAP = 0.03
#: y-axis top as a multiple of the highest point, without and with labels.
HEADROOM = 1.1
HEADROOM_LABELS = 1.2
#: Glyph width of gene names (sans-serif, mostly capitals), in em.
CHAR_EM = 0.8
_CHR_NAMES = {23: "X", 24: "Y", 25: "MT"}


def region_style_section(style: Style) -> dict:
    """``ld`` section with the ``scatter`` and ``highlight`` sections nested (layers ``ld``, ``ld_legend``)."""
    return {**style.section("ld"), "scatter": style.section("scatter"), "highlight": style.section("highlight")}


def plot_region(
    data: pd.DataFrame,
    *,
    region: RegionTuple,
    lead: Optional[str] = None,
    genotypes: Any = None,
    genes: Optional[pd.DataFrame] = None,
    recombination: Optional[pd.DataFrame] = None,
    sig_level: float = 5e-8,
    anno: Optional[str] = None,
    highlight: Optional[Sequence[str]] = None,
    style: Union[str, Path, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
    log: Log = Log(),
    verbose: bool = True,
):
    """Draw a regional association plot.

    Parameters
    ----------
    data : pandas.DataFrame
        Sumstats with ``CHR``, ``POS``, ``MLOG10P`` (``EA``/``NEA`` to match genotypes,
        ``SNPID``/``rsID`` for ``lead``/``highlight``, the ``anno`` column for labels).
    region : tuple of int
        ``(chromosome number, start, end)``.
    lead : str, optional
        Lead variant ID; the most significant variant of the window by default.
    genotypes : RegionGenotypes, optional
        Reference genotypes of the region (``gwaslab.io.formats.regional.read_vcf_region``);
        variants are coloured by r² with the lead when given.
    genes : pandas.DataFrame, optional
        ``gwaslab.io.formats.regional.gene_table`` output; draws the gene track.
    recombination : pandas.DataFrame, optional
        ``POS``/``RATE`` table (``recombination_table``); draws the rate on a twin axis.
    sig_level : float
        Significance threshold (P scale), drawn as a line.
    anno : str, optional
        Column with label text; labels the lead and highlighted variants.
    highlight : list of str, optional
        Variant IDs drawn in ``highlight.colors[0]``.
    style, style_overrides
        Theme and dotted-key overrides (``gwaslab.viz.themes.resolve_style``).

    Returns
    -------
    matplotlib.figure.Figure
    """
    style = resolve_style(style, style_overrides)
    chrom, start, end = region
    window = region_window(data, region)
    lead_label = find_lead(window, lead)
    geno = {}
    if genotypes is not None:
        geno = dict(pos=genotypes.pos, ref=genotypes.ref, alt=genotypes.alt, dosage=genotypes.dosage)
    window = join_ld(window, lead_label, **geno)
    window["HIGHLIGHT"] = mark_ids(window, highlight)
    window["LABEL"] = window["LEAD"] | window["HIGHLIGHT"]
    has_ld = bool(np.isfinite(window.loc[~window["LEAD"], "R2"]).any())
    log.write(f" -Variants in the region: {len(window)}; lead: "
              f"{_variant_name(window.loc[lead_label])}; with r2: {int(np.isfinite(window['R2']).sum()) - 1}",
              verbose=verbose)

    track = None
    if genes is not None:
        track = stack_genes(genes, window=(start, end), min_gap=GENE_GAP * (end - start),
                            bp_per_char=_bp_per_char(style, end - start))
        track["HIGHLIGHT"] = genes_at(track, window.loc[window["LEAD"], "POS"])

    with style_context(style):
        if track is not None:
            n_rows = int(track["row"].max()) + 1 if len(track) else 1
            fig, axes = make_figure(style, height_ratios=[3, max(1.0, 0.5 * n_rows)], sharex=True,
                                    aspect=ASPECT_WITH_GENES)
        else:
            fig, axes = make_figure(style, aspect=ASPECT)
        ax = axes[0]
        if recombination is not None:
            rax = ax.twinx()
            rax.spines["right"].set_visible(True)
            recombination_layer(rax, recombination, style.section("recombination"))
            ax.set_zorder(rax.get_zorder() + 1)
            ax.patch.set_visible(False)

        section = region_style_section(style)
        ld_layer(ax, window, section)
        thr = -np.log10(sig_level)
        th = style.section("thresholds")
        ax.axhline(thr, color=th["color"], linestyle=th["linestyle"], linewidth=th["linewidth"], zorder=1)
        if has_ld:
            ld_legend(ax, None, section)
        if anno is not None:
            lead_labels(ax, window, style.section("labels"), text=anno)

        ymax = max(float(window["MLOG10P"].max()), thr)
        ax.set_ylim(0, ymax * (HEADROOM_LABELS if anno is not None else HEADROOM))
        ax.set_ylabel(MLOG10P_LABEL)
        ax.set_xlim(start, end)
        bottom = axes[-1]
        if track is not None:
            ax.tick_params(labelbottom=False)
            genes_layer(bottom, track, style.section("genes"), window=(start, end))
        bottom.set_xlim(start, end)
        bottom.set_xlabel(f"Chromosome {_CHR_NAMES.get(chrom, chrom)} (Mb)")
        from matplotlib.ticker import FuncFormatter

        bottom.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1e6:g}"))
    return fig


def _bp_per_char(style: Style, span: float) -> float:
    """Approximate width of one gene-name character, in bp (``CHAR_EM`` em per glyph)."""
    from gwaslab.viz.layout.figure import figure_size

    width_pt = figure_size(style)[0] * 72.0
    return CHAR_EM * float(style["genes.fontsize"]) / width_pt * span


def _variant_name(row: pd.Series) -> str:
    for col in ("SNPID", "rsID"):
        if col in row.index and pd.notna(row[col]):
            return str(row[col])
    return f"{row['CHR']}:{row['POS']}"


__all__ = ["plot_region", "region_style_section"]

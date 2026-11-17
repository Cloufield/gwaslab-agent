"""Genome-wide x axis: chromosome ticks and the shared axis labels.

Chromosome tones (``chromosome.colors``) are the ``tone`` column of
``prepare.manhattan.genome_points``; this module sets ticks at chromosome centres
(``prepare.genome.chromosome_spans``), the ``Chromosome`` label and the x limits. Axis
label text is defined once here so every plot writes -log10(P) the same way.
"""

from __future__ import annotations

from typing import Mapping, Optional

import pandas as pd

#: y-axis label of every significance axis (``\mathregular``: rendered in the theme font
#: whatever ``mathtext.default`` is when the figure is drawn).
MLOG10P_LABEL = r"$\mathregular{-log_{10}(P)}$"
EXPECTED_LABEL = "Expected " + MLOG10P_LABEL
OBSERVED_LABEL = "Observed " + MLOG10P_LABEL
CHROMOSOME_LABEL = "Chromosome"
#: Empty space left and right of the first and last chromosome (fraction of the x span).
X_PAD_FRACTION = 0.01
#: Approximate glyph width of tick labels, as a fraction of the font size.
GLYPH_WIDTH = 0.6


def chromosome_names(chromosomes) -> Mapping[int, str]:
    """Tick label of each chromosome number (23 -> X, 24 -> Y, 25 -> MT)."""
    from gwaslab.schema.chromosomes import get_number_to_chr

    names = get_number_to_chr()
    return {int(c): str(names.get(int(c), c)) for c in chromosomes}


def _visible_labels(ax, centres, labels, fontsize: float) -> list:
    """Tick labels with those that would overlap their left neighbour blanked."""
    dpi = ax.figure.dpi
    inv = ax.transData.inverted()
    (x0, _), (x1, _) = inv.transform([(0, 0), (dpi / 72.0, 0)])
    per_point = abs(x1 - x0)
    out, right_edge = [], -float("inf")
    for c, text in zip(centres, labels):
        half = (len(text) * GLYPH_WIDTH + GLYPH_WIDTH) * fontsize * per_point / 2
        if c - half >= right_edge:
            out.append(text)
            right_edge = c + half
        else:
            out.append("")
    return out


def genome_axis(ax, spans: pd.DataFrame, *, fontsize: float, show_labels: bool = True,
                names: Optional[Mapping[int, str]] = None) -> None:
    """Chromosome ticks, x label and x limits of a genome-wide panel.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    spans : DataFrame
        ``prepare.genome.chromosome_spans`` (``CHR``, ``start``, ``end``, ``centre``).
    show_labels : bool
        Tick labels and the ``Chromosome`` label (off for the upper panel of a stack).
    fontsize : float
        Tick label size (``font.size``); labels that would overlap are left blank.
    names : mapping, optional
        Chromosome number -> tick label; :func:`chromosome_names` by default.
    """
    if len(spans) == 0:
        return
    lo, hi = float(spans["start"].min()), float(spans["end"].max())
    pad = (hi - lo) * X_PAD_FRACTION if hi > lo else 1.0
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_xticks(spans["centre"].to_numpy(dtype="float64"))
    if show_labels:
        names = names or chromosome_names(spans["CHR"])
        text = [names[int(c)] for c in spans["CHR"]]
        ax.set_xticklabels(_visible_labels(ax, spans["centre"].to_numpy(dtype="float64"), text, fontsize))
        ax.set_xlabel(CHROMOSOME_LABEL)
    else:
        ax.tick_params(axis="x", labelbottom=False)

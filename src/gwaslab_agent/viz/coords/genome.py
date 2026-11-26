"""Genome-wide x axis shared by every panel of a figure.

:meth:`GenomeCoord.from_frames` takes the plottable rows of *all* studies of a figure
(``prepare.variants.plottable``): chromosome offsets (``prepare.genome.chromosome_offsets``,
the longest chromosome of any study wins), chromosome spans over the union, alternating
tones and tick names (species chromosome map). A variant therefore has the same x, tone
and tick in every panel, and no study's points fall outside the axis.

With a single chromosome x is ``POS`` (bp), as in v4.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Optional, Tuple

import pandas as pd

from gwaslab_agent.viz.prepare.genome import (
    chromosome_offsets,
    chromosome_spans,
    genome_x,
)
from gwaslab_agent.viz.prepare.variants import chromosome_names

#: Empty space left and right of the first and last chromosome (fraction of the x span).
X_PAD_FRACTION = 0.01
#: Approximate glyph width of tick labels, as a fraction of the font size.
GLYPH_WIDTH = 0.6
CHROMOSOME_LABEL = "Chromosome"
DEFAULT_CHRPAD = 0.02


def _empty_spans() -> pd.DataFrame:
    return pd.DataFrame({"CHR": pd.Series(dtype="int64"), "start": pd.Series(dtype="float64"),
                         "end": pd.Series(dtype="float64"), "centre": pd.Series(dtype="float64"),
                         "tone": pd.Series(dtype="int64")})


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


@dataclass(frozen=True)
class GenomeCoord:
    """Chromosomes side by side.

    Attributes
    ----------
    offsets : mapping
        Chromosome number -> start on the x axis.
    spans : DataFrame
        ``CHR``, ``start``, ``end``, ``centre``, ``tone`` over all studies of the figure.
    species : str, optional
        Chromosome names of the ticks (human by default).
    """

    offsets: Mapping[int, float]
    spans: pd.DataFrame
    species: Optional[str] = None

    @classmethod
    def from_frames(cls, *frames: pd.DataFrame, species: Optional[str] = None,
                    chrpad: float = DEFAULT_CHRPAD) -> "GenomeCoord":
        """Axis covering every frame (numeric ``CHR``/``POS``: ``plottable(...).frame``)."""
        coords = [f[["CHR", "POS"]] for f in frames if len(f)]
        if not coords:
            return cls({}, _empty_spans(), species)
        chroms = pd.unique(pd.concat([c["CHR"] for c in coords], ignore_index=True))
        if len(chroms) == 1:
            offsets = {int(chroms[0]): 0.0}
        else:
            offsets = chromosome_offsets(coords, chrpad=chrpad)
        both = pd.concat(coords, ignore_index=True)
        spans = chromosome_spans(both["CHR"], genome_x(both, offsets=offsets))
        return cls(offsets, spans, species)

    def x(self, frame: pd.DataFrame) -> pd.Series:
        """Genome x of every row (aligned with ``frame``)."""
        if len(frame) == 0:
            return pd.Series(dtype="float64", index=frame.index)
        return genome_x(frame, offsets=self.offsets)

    def tone(self, chrom: pd.Series) -> pd.Series:
        """0/1 alternating per chromosome (``chromosome.colors``), from the union of studies."""
        tones = pd.Series(self.spans["tone"].to_numpy(), index=self.spans["CHR"].to_numpy())
        return chrom.map(tones).fillna(0).astype("int64")

    def place(self, frame: pd.DataFrame) -> pd.DataFrame:
        """``frame`` with ``x`` and ``tone`` columns."""
        return frame.assign(x=self.x(frame), tone=self.tone(frame["CHR"]))

    def xlim(self) -> Tuple[float, float]:
        if len(self.spans) == 0:
            return 0.0, 1.0
        lo, hi = float(self.spans["start"].min()), float(self.spans["end"].max())
        pad = (hi - lo) * X_PAD_FRACTION if hi > lo else 1.0
        return lo - pad, hi + pad

    def names(self) -> Mapping[int, str]:
        return chromosome_names(self.spans["CHR"], self.species)

    def decorate(self, ax, *, fontsize: float, show_labels: bool = True, xlabel: bool = True) -> None:
        """Chromosome ticks at the span centres, names that fit, ``Chromosome`` and x limits."""
        if len(self.spans) == 0:
            return
        ax.set_xlim(*self.xlim())
        centres = self.spans["centre"].to_numpy(dtype="float64")
        ax.set_xticks(centres)
        if show_labels:
            names = self.names()
            text = [names[int(c)] for c in self.spans["CHR"]]
            ax.set_xticklabels(_visible_labels(ax, centres, text, fontsize))
            if xlabel:
                ax.set_xlabel(CHROMOSOME_LABEL)
        else:
            ax.tick_params(axis="x", labelbottom=False)


__all__ = ["CHROMOSOME_LABEL", "GLYPH_WIDTH", "GenomeCoord", "X_PAD_FRACTION"]

"""x coordinates of genomic figures (ARCHITECTURE.md §3 L3 viz).

A coordinate maps ``(CHR, POS)`` to the x of a panel and draws the x axis; panels never
compute x themselves, so every panel of a figure agrees:

- :class:`GenomeCoord` — the genome-wide axis of Manhattan, Miami, MQQ, SNP density and
  stacked panels: chromosomes side by side, built from *all* studies of the figure
  (:meth:`GenomeCoord.from_frames`), chromosome ticks and alternating tones.
- :class:`RegionCoord` — one window in bp: Mb ticks and ``Chromosome N (Mb)``.

:class:`YAxis` is the -log10(P) y axis of genome-wide panels (``axes.cut``, ``axes.skip``).

``GenomeCoord`` and ``RegionCoord`` follow :class:`Coordinate`.
"""

from __future__ import annotations

from typing import Protocol, Tuple, runtime_checkable

import pandas as pd

from gwaslab_agent.viz.coords.genome import GenomeCoord
from gwaslab_agent.viz.coords.region import RegionCoord
from gwaslab_agent.viz.coords.yaxis import YAxis


@runtime_checkable
class Coordinate(Protocol):
    """What a figure needs from its x axis."""

    def x(self, frame: pd.DataFrame) -> pd.Series:
        """x of every row of ``frame`` (numeric ``CHR`` and ``POS``)."""

    def xlim(self) -> Tuple[float, float]:
        """x limits of the figure."""

    def decorate(self, ax, *, fontsize: float, show_labels: bool = True) -> None:
        """Ticks, tick labels, x label and limits of ``ax`` (labels only on the bottom panel)."""


__all__ = ["Coordinate", "GenomeCoord", "RegionCoord", "YAxis"]

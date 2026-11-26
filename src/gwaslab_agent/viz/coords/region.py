"""Regional x axis: one window in bp, Mb tick labels, ``Chromosome N (Mb)``."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple

import pandas as pd

from gwaslab_agent.viz.prepare.variants import chromosome_names


@dataclass(frozen=True)
class RegionCoord:
    """``(chromosome number, start, end)`` in bp; chromosome 0 is an unnamed sequence."""

    chrom: int
    start: int
    end: int
    species: Optional[str] = None

    @classmethod
    def of(cls, region, species: Optional[str] = None) -> "RegionCoord":
        chrom, start, end = region
        return cls(int(chrom), int(start), int(end), species)

    @property
    def region(self) -> Tuple[int, int, int]:
        return self.chrom, self.start, self.end

    def x(self, frame: pd.DataFrame) -> pd.Series:
        return pd.to_numeric(frame["POS"], errors="coerce").astype("float64")

    def xlim(self) -> Tuple[float, float]:
        return float(self.start), float(self.end)

    def label(self) -> str:
        if self.chrom == 0:
            return "Position (Mb)"
        return f"Chromosome {chromosome_names([self.chrom], self.species)[self.chrom]} (Mb)"

    def decorate(self, ax, *, fontsize: Optional[float] = None, show_labels: bool = True,
                 xlabel: bool = True) -> None:
        """x limits, Mb tick labels and the chromosome label (bottom panel only)."""
        from matplotlib.ticker import FuncFormatter

        ax.set_xlim(*self.xlim())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1e6:g}"))
        if show_labels:
            if xlabel:
                ax.set_xlabel(self.label())
        else:
            ax.tick_params(axis="x", labelbottom=False)


__all__ = ["RegionCoord"]

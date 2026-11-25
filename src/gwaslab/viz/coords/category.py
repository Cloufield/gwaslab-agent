"""Row coordinate: named categories on y (variants, studies), shared along a grid row.

The y counterpart of ``GenomeCoord`` / ``RegionCoord`` (ARCHITECTURE.md §3 L3 viz, rule 8):
panels in one grid row that show the same rows (an effect plot and its EAF bars; a forest
plot and its text column) share one :class:`CategoryCoord`. The panel core gives the row's
axes one y scale; the first panel carries the category names, the others none.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple


@dataclass(frozen=True)
class CategoryCoord:
    """Category rows on y.

    Attributes
    ----------
    positions : tuple of float
        y of each tick.
    labels : tuple of str
        Tick text, one per position.
    lim : tuple of float
        ``(ymin, ymax)``.
    weights : tuple of str, optional
        Font weight per label (``"bold"`` for summary rows); empty: all normal.
    tick_length : float, optional
        y tick length in points; ``None`` keeps the theme's.
    """

    positions: Tuple[float, ...]
    labels: Tuple[str, ...]
    lim: Tuple[float, float]
    weights: Tuple[str, ...] = ()
    tick_length: Optional[float] = None

    @classmethod
    def of(cls, positions: Sequence[float], labels: Sequence[str], lim: Sequence[float], *,
           weights: Sequence[str] = (), tick_length: Optional[float] = None) -> "CategoryCoord":
        if len(positions) != len(labels):
            raise ValueError(f"{len(positions)} positions for {len(labels)} labels")
        if weights and len(weights) != len(labels):
            raise ValueError(f"{len(weights)} weights for {len(labels)} labels")
        return cls(tuple(float(p) for p in positions), tuple(str(t) for t in labels),
                   (float(lim[0]), float(lim[1])), tuple(weights), tick_length)

    def decorate_y(self, ax, *, show_labels: bool = True) -> None:
        """y limits; tick names on the first panel of the row, no y axis on the others."""
        ax.set_ylim(*self.lim)
        if show_labels:
            ax.set_yticks(list(self.positions), list(self.labels))
            for tick, weight in zip(ax.get_yticklabels(), self.weights):
                tick.set_fontweight(weight)
            if self.tick_length is not None:
                ax.tick_params(axis="y", length=self.tick_length)
        else:
            ax.tick_params(axis="y", left=False, labelleft=False)
            ax.spines["left"].set_visible(False)


__all__ = ["CategoryCoord"]

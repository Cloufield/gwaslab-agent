"""Legends and colour bars of panels, placed by the panel core (ARCHITECTURE.md §3 L3 viz, rule 8).

A panel lists its keys (:class:`Key`): what to draw and the slot it prefers. The core
(:func:`gwaslab_agent.viz.layout.compose.compose_grid`) draws them once every panel, tick and
panel letter is in place, so a key sees the final axes. The slots:

- ``above`` — a row above the axes (the standalone credible-set legend);
- ``right`` — beside the right edge, outside the axes;
- ``top`` — a band inside the top of the axes, made by raising the y limit (arc scores);
- ``corner`` — inside the lower-right corner (r² beside an LD triangle).

The core avoids collisions in two ways. A key that prefers ``above`` on a panel with another
panel above it in its column goes to its ``fallback`` slot instead (``right`` by default), so
it does not run into that panel.
Keys with the same ``group`` are drawn once per figure, on the first panel that has one
(rows top to bottom).

Legends themselves are drawn by :func:`gwaslab_agent.viz.layers.legend.draw_key` (re-exported
here with :func:`find_keys`), which a key's ``draw`` calls.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Optional, Sequence

from gwaslab_agent.viz.themes import Style

#: Slots a key can take.
SLOTS = ("above", "right", "top", "corner")


@dataclass
class Key:
    """A legend or colour bar of a panel.

    Attributes
    ----------
    draw : callable
        ``draw(fig, ax, style, slot)``; ``slot`` is where the core placed it.
    slot : str
        Preferred slot, one of :data:`SLOTS`.
    group : str, optional
        Draw only the first key of this group in the figure.
    fallback : str
        Slot of an ``above`` key when another panel sits above (``right``; ``top`` for a key
        that would crowd the right edge, such as the r² bars beside a recombination axis).
    """

    draw: Callable[[Any, Any, Style, str], None]
    slot: str = "right"
    group: Optional[str] = None
    fallback: str = "right"

    def __post_init__(self):
        for slot in (self.slot, self.fallback):
            if slot not in SLOTS:
                raise ValueError(f"key slot must be one of {SLOTS}; got {slot!r}")


def place_keys(fig, rows: Sequence[Sequence[Any]], axes: Sequence[Sequence[Any]], style: Style) -> None:
    """Draw the keys of every panel in ``rows`` (a grid of panels, ``None`` for empty cells)."""
    drawn: set = set()
    for r, row in enumerate(rows):
        for c, panel in enumerate(row):
            if panel is None or not panel.keys:
                continue
            covered = any(rows[i][c] is not None for i in range(r))  # a panel above in the column
            for key in panel.keys:
                if key.group is not None:
                    if key.group in drawn:
                        continue
                    drawn.add(key.group)
                slot = key.fallback if key.slot == "above" and covered else key.slot
                key.draw(fig, axes[r][c], style, slot)


from gwaslab_agent.viz.layers.legend import POSITIONS, arrange_all, covered, draw_key, find_keys  # noqa: E402

__all__ = ["Key", "POSITIONS", "SLOTS", "arrange_all", "covered", "draw_key", "find_keys", "place_keys"]

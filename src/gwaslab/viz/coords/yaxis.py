"""-log10(P) y axis of genome-wide panels: linear, or compressed above a cut, starting at a skip.

Replaces v4 ``cut``, ``cutfactor``, ``skip`` and ``jagged`` of ``plot_mqq``. Points,
thresholds, highlights and labels keep their -log10(P) values: the compression is a
matplotlib function scale on the axis, so every layer agrees without converting y.

- ``axes.cut``: above this -log10(P) the axis is compressed linearly, so the part above
  takes ``axes.cut_share`` of the height whatever the highest point (v4 ``cutfactor``
  follows from the data). A dashed line (``axes.cut_line_color``) marks the cut and a
  zigzag (``axes.break_size``) breaks the y spine there; tick labels show the
  uncompressed values.
- ``axes.skip``: the axis starts here and points below are not drawn; a zigzag at the
  bottom of the spine shows the axis does not start at 0.
- ``axes.ylim`` fixes the range (``skip`` then does not apply; ``cut`` still does).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

#: Free space above the highest point (or threshold) for the label row, fraction of the axis.
HEADROOM = 0.08
#: Tick count below and above the cut.
TICKS_BELOW = 5
TICKS_ABOVE = 3
#: Ticks above the cut keep this fraction of the compressed part clear of the cut tick.
ABOVE_GAP = 0.35


@dataclass(frozen=True)
class YAxis:
    """y range of a -log10(P) panel, optionally compressed above ``cut`` by ``factor``.

    ``low``/``high`` are -log10(P) values (uncompressed); ``broken_low`` marks an axis
    that does not start at 0 (``axes.skip``).
    """

    low: float
    high: float
    cut: Optional[float] = None
    factor: float = 1.0
    broken_low: bool = False

    @staticmethod
    def start(style) -> float:
        """Where the axis starts: ``axes.ylim[0]``, else ``axes.skip`` (0 = whole range)."""
        fixed = style["axes.ylim"]
        return float(fixed[0]) if fixed is not None else float(style["axes.skip"] or 0.0)

    @classmethod
    def from_style(cls, style, ymax: float, sig_level: Optional[float] = None,
                   headroom: float = HEADROOM) -> "YAxis":
        """Axis of a panel whose highest point is ``ymax`` (and threshold ``sig_level``)."""
        top = max(float(ymax), -np.log10(sig_level) if sig_level else 0.0, 1.0)
        fixed = style["axes.ylim"]
        low = cls.start(style)
        top = max(top, low + 1.0)
        cut = style["axes.cut"]
        if cut is not None and low < float(cut) < top:
            cut = float(cut)
            share = float(style["axes.cut_share"])
            above = share / (1.0 - share) * (cut - low)  # height above the cut, in axis units
            axis = cls(low, top, cut, max((top - cut) / above, 1.0), low > 0)
        else:
            axis = cls(low, top, None, 1.0, low > 0)
        if fixed is not None:
            return cls(low, float(fixed[1]), axis.cut, axis.factor, low > 0)
        span = axis.forward(top) - low
        return cls(low, float(axis.inverse(low + span * (1.0 + headroom))), axis.cut, axis.factor, low > 0)

    @property
    def compressed(self) -> bool:
        return self.cut is not None and self.factor > 1.0

    def forward(self, y):
        """-log10(P) to axis units."""
        y = np.asarray(y, dtype=float)
        if not self.compressed:
            return y
        return np.where(y > self.cut, self.cut + (y - self.cut) / self.factor, y)

    def inverse(self, t):
        """Axis units to -log10(P)."""
        t = np.asarray(t, dtype=float)
        if not self.compressed:
            return t
        return np.where(t > self.cut, self.cut + (t - self.cut) * self.factor, t)

    def visible(self, y) -> np.ndarray:
        """True for values drawn on this axis (at or above ``low``)."""
        return np.asarray(y, dtype=float) >= self.low

    def ticks(self) -> np.ndarray:
        """Integer -log10(P) ticks: evenly below the cut, a few above it."""
        from matplotlib.ticker import MaxNLocator

        def between(lo, hi, n):
            t = MaxNLocator(nbins=n, integer=True, min_n_ticks=2).tick_values(lo, hi)
            return t[(t >= lo - 1e-9) & (t <= hi + 1e-9)]

        if not self.compressed:
            return between(self.low, self.high, TICKS_BELOW)
        below = between(self.low, self.cut, TICKS_BELOW)
        step = below[1] - below[0] if len(below) > 1 else 1.0
        below = below[below < self.cut - 0.5 * step]
        above = between(self.cut, self.high, TICKS_ABOVE)
        height = float(self.forward(self.high)) - self.cut
        above = above[self.forward(above) >= self.cut + max(ABOVE_GAP * height, 0.5 * step)]
        return np.concatenate([below, [self.cut], above])

    def apply(self, ax, style, *, invert: bool = False) -> None:
        """Scale, limits, ticks, cut line and break marks of ``ax``."""
        from matplotlib.ticker import FixedLocator, FuncFormatter

        if self.compressed:
            ax.set_yscale("function", functions=(self.forward, self.inverse))
        ax.set_ylim(self.low, self.high)
        if invert:
            ax.invert_yaxis()
        if self.compressed or self.broken_low:
            ax.yaxis.set_major_locator(FixedLocator(self.ticks()))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            ax.yaxis.set_minor_locator(FixedLocator([]))
        if self.compressed:
            ax.axhline(self.cut, color=style["axes.cut_line_color"], linestyle="--",
                       linewidth=style["axes.linewidth"], zorder=0.5)
            break_mark(ax, self.cut, style)
        if self.broken_low:
            # just above the bottom of the spine (below the first tick when it sits at low)
            span = self.forward(self.high) - self.low
            break_mark(ax, float(self.inverse(self.low + 0.03 * span)), style)


def break_mark(ax, y: float, style) -> None:
    """Zigzag across the left spine at ``y`` (data units), ``axes.break_size`` pt high."""
    import matplotlib.transforms as mtransforms
    from matplotlib.lines import Line2D

    size = float(style["axes.break_size"])
    if size <= 0 or "left" not in style["axes.spines"]:
        return
    fig = ax.figure
    at = mtransforms.ScaledTranslation(0.0, y, ax.get_yaxis_transform())
    pt = mtransforms.Affine2D().scale(1.0 / 72.0) + fig.dpi_scale_trans + at
    h, w = size / 2.0, size / 2.0
    lw = float(style["axes.linewidth"])
    # a gap in the spine, then the zigzag across it
    ax.add_line(Line2D([0, 0], [-h, h], transform=pt, color=style["figure.facecolor"], linewidth=lw * 3,
                       solid_capstyle="butt", clip_on=False, zorder=10))
    ax.add_line(Line2D([0, -w, w, 0], [-h, -h / 2, h / 2, h], transform=pt, color=style["axes.label_color"],
                       linewidth=lw, solid_capstyle="round", clip_on=False, zorder=11))


__all__ = ["HEADROOM", "YAxis", "break_mark"]

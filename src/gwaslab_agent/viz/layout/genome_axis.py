"""Axis titles shared by every plot, so -log10(P) is written the same way everywhere.

The genome-wide x axis itself (chromosome ticks, names, limits) is
``gwaslab_agent.viz.coords.GenomeCoord``.
"""

from __future__ import annotations

#: y-axis label of every significance axis (``\\mathregular``: rendered in the theme font
#: whatever ``mathtext.default`` is when the figure is drawn).
MLOG10P_LABEL = r"$\mathregular{-log_{10}(P)}$"
EXPECTED_LABEL = "Expected " + MLOG10P_LABEL
OBSERVED_LABEL = "Observed " + MLOG10P_LABEL

__all__ = ["EXPECTED_LABEL", "MLOG10P_LABEL", "OBSERVED_LABEL"]

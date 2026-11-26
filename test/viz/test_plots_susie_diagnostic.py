"""plot_susie_diagnostic: observed against expected z, flagged variants in the lead colour."""
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex


def _table():
    z = np.array([-3.0, -1.0, 0.5, 2.5, 6.0, -5.0])
    return pd.DataFrame({"z": z, "condmean": z * 0.95, "logLR": [0, 0, 0, 0, 0, 3.0]})


def test_plot_susie_diagnostic_points_and_flags():
    from gwaslab_agent.viz.plots.susie_diagnostic import plot_susie_diagnostic
    from gwaslab_agent.viz.themes import resolve_style

    fig = plot_susie_diagnostic(_table(), lam=0.01)
    ax = fig.axes[0]
    offsets = [c.get_offsets() for c in ax.collections]
    assert sorted(len(o) for o in offsets) == [1, 5]
    flagged = next(c for c in ax.collections if len(c.get_offsets()) == 1)
    assert to_hex(flagged.get_facecolor()[0]) == to_hex(resolve_style()["highlight.lead_color"])
    assert ax.get_xlabel() == "Expected z" and ax.get_ylabel() == "Observed z"
    lo, hi = ax.get_xlim()
    assert lo < -5 and hi > 6
    assert any("0.01" in t.get_text() for t in ax.texts)


def test_plot_susie_diagnostic_needs_columns():
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.viz.plots.susie_diagnostic import plot_susie_diagnostic

    with pytest.raises(InputError, match="condmean"):
        plot_susie_diagnostic(pd.DataFrame({"z": [1.0], "logLR": [0.0]}))

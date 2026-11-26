"""Row coordinate ``CategoryCoord`` (named rows on y, shared along a grid row)."""

import matplotlib

matplotlib.use("Agg")

import pytest
from matplotlib.figure import Figure

from gwaslab_agent.viz.coords.category import CategoryCoord


def test_of_validates_lengths():
    with pytest.raises(ValueError, match="labels"):
        CategoryCoord.of([0, 1], ["a"], (0, 1))
    with pytest.raises(ValueError, match="weights"):
        CategoryCoord.of([0], ["a"], (0, 1), weights=["bold", "bold"])


def test_decorate_y_labels_first_panel_only():
    coord = CategoryCoord.of([0, -1], ["rs1", "rs2"], (-1.5, 0.5), weights=["bold", "normal"], tick_length=0)
    fig = Figure()
    first, other = fig.add_subplot(121), fig.add_subplot(122)
    coord.decorate_y(first)
    coord.decorate_y(other, show_labels=False)
    assert first.get_ylim() == other.get_ylim() == (-1.5, 0.5)
    assert [t.get_text() for t in first.get_yticklabels()] == ["rs1", "rs2"]
    assert [t.get_fontweight() for t in first.get_yticklabels()] == ["bold", "normal"]
    assert first.yaxis.get_major_ticks()[0].tick1line.get_markersize() == 0
    assert not other.spines["left"].get_visible()

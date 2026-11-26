"""The ``upset_matrix`` layer: member and non-member dots and member lines (artist properties)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
from matplotlib.colors import same_color
from matplotlib.figure import Figure

from gwaslab_agent.viz.layers.upset import upset_matrix
from gwaslab_agent.viz.themes import resolve_style

STYLE = resolve_style().section("upset")


def test_upset_matrix_dots_and_lines():
    ax = Figure().add_subplot()
    member = np.array([[True, True, False], [False, False, True]])  # 2 intersections x 3 sets
    upset_matrix(ax, member, STYLE)
    inactive, active = ax.collections[:2]
    assert len(inactive.get_offsets()) == 3 and len(active.get_offsets()) == 3
    assert same_color(active.get_facecolors()[0], STYLE["color"])
    assert same_color(inactive.get_facecolors()[0], STYLE["inactive_color"])
    # first set on top: set 0 at y = 2, set 1 at y = 1; one line joins the two members of column 0
    lines = ax.collections[2:]
    assert len(lines) == 1
    (seg,) = lines[0].get_segments()
    assert sorted(seg[:, 1]) == [1.0, 2.0] and set(seg[:, 0]) == {0.0}


def test_upset_matrix_empty_draws_nothing():
    ax = Figure().add_subplot()
    upset_matrix(ax, np.zeros((0, 2), dtype=bool), STYLE)
    assert not ax.collections

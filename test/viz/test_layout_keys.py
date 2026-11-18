"""Panel core keys: legends and colour bars placed in slots, drawn after every panel."""

import matplotlib

matplotlib.use("Agg")

import pytest

from gwaslab.viz.coords.region import RegionCoord
from gwaslab.viz.layout.compose import Stack, compose
from gwaslab.viz.layout.keys import Key
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.themes import resolve_style, style_context

COORD = RegionCoord(7, 1_000_000, 2_000_000)


def _compose(panels):
    st = resolve_style()
    with style_context(st):
        return compose(Stack(panels, COORD), st)


def test_above_moves_right_under_another_panel():
    seen = []
    record = Key(lambda fig, ax, st, slot: seen.append((ax, slot)), slot="above")
    top, below = Panel(keys=[record]), Panel(keys=[record])
    fig, axes = _compose([top, below])
    assert seen == [(axes[0], "above"), (axes[1], "right")]


def test_group_drawn_once_and_after_all_panels():
    seen = []

    def draw(fig, ax, st, slot):
        seen.append((ax, ax.get_xlim()))

    def own_x(ax, st):
        ax.plot([0, 1], [0, 1])

    keys = [Key(draw, slot="corner", group="r2")]
    fig, axes = _compose([Panel(draw=own_x, keys=list(keys)), Panel(draw=own_x, keys=list(keys))])
    assert [ax for ax, _ in seen] == [axes[0]]  # the first panel of the group only
    assert seen[0][1] == (1_000_000, 2_000_000)  # axes are final when keys are drawn


def test_bad_slot():
    with pytest.raises(ValueError):
        Key(lambda *a: None, slot="left")


def test_pip_legend_slot_follows_position():
    import pandas as pd

    from gwaslab.viz.panels.regional import pip_panel
    from gwaslab.viz.plots.credible_sets import LEGEND_TITLE

    pts = pd.DataFrame({"POS": [1_200_000, 1_500_000, 1_800_000], "PIP": [0.9, 0.05, 0.6], "CS": [1, 0, 2]})
    fig, axes = _compose([pip_panel(pts), pip_panel(pts)])
    fig.canvas.draw()
    top, low = (ax.get_legend() for ax in axes)
    assert top.get_title().get_text() == "" and top.get_texts()[0].get_text() == LEGEND_TITLE  # a row above
    assert low.get_title().get_text() == LEGEND_TITLE  # beside, under another panel
    assert low.get_window_extent().x0 >= axes[1].get_window_extent().x1 - 1

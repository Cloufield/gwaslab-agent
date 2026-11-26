"""Panel core keys: legends and colour bars placed in slots, drawn after every panel."""

import matplotlib

matplotlib.use("Agg")

import pytest

from gwaslab_agent.viz.coords.region import RegionCoord
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.layout.keys import Key
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.themes import resolve_style, style_context

COORD = RegionCoord(7, 1_000_000, 2_000_000)


def _compose(panels, overrides=None):
    st = resolve_style(overrides=overrides)
    with style_context(st):
        return compose(Stack(panels, COORD), st)


def test_above_moves_right_under_another_panel():
    seen = []
    record = Key(lambda fig, ax, st, slot: seen.append((ax, slot)), slot="above")
    top, below = Panel(keys=[record]), Panel(keys=[record])
    fig, axes = _compose([top, below])
    assert seen == [(axes[0], "above"), (axes[1], "right")]


def test_above_key_takes_its_fallback_under_another_panel():
    seen = []
    record = Key(lambda fig, ax, st, slot: seen.append(slot), slot="above", fallback="top")
    _compose([Panel(keys=[record]), Panel(keys=[record])])
    assert seen == ["above", "top"]
    with pytest.raises(ValueError):
        Key(lambda *a: None, slot="above", fallback="beside")


def test_regional_r2_bars_go_inside_under_another_panel():
    import numpy as np
    import pandas as pd

    from gwaslab_agent.viz.panels.regional import regional_panel

    pos = np.arange(1, 21) * 40_000 + 1_000_000
    window = pd.DataFrame({"SNPID": [f"7:{p}_A_G" for p in pos], "CHR": 7, "POS": pos,
                           "MLOG10P": np.linspace(1, 9, 20), "R2": np.linspace(0, 1, 20),
                           "LEAD": [False] * 19 + [True], "LEAD_GROUP": 0, "HIGHLIGHT": False, "LABEL": False})
    window.loc[0, "R2"] = np.nan
    panel = regional_panel(window, sig_level=5e-8)
    (key,) = panel.keys
    assert (key.slot, key.fallback) == ("above", "top")
    fig, (top, below) = _compose([Panel(), panel], {"ld.legend": "bars"})
    (bars,) = below.child_axes
    box, pos_bars = below.get_position(), bars.get_position()
    assert box.y0 < pos_bars.y0 and pos_bars.y1 <= box.y1  # inside the panel, not above it
    assert below.get_ylim()[1] > 9.0 * 1.1  # band made by raising the y limit
    assert "NA" in [t.get_text() for t in bars.texts]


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

    from gwaslab_agent.viz.panels.regional import pip_panel
    from gwaslab_agent.viz.plots.credible_sets import LEGEND_TITLE

    pts = pd.DataFrame({"POS": [1_200_000, 1_500_000, 1_800_000], "PIP": [0.9, 0.05, 0.6], "CS": [1, 0, 2]})
    fig, axes = _compose([pip_panel(pts), pip_panel(pts)])
    fig.canvas.draw()
    from gwaslab_agent.viz.layers.legend import find_keys

    top, low = (next(a for a in ax.artists if a.get_gid() == "gl-key:credible_set") for ax in axes)
    assert set(find_keys(fig)) == {"credible_set"}
    assert top.get_title().get_text() == LEGEND_TITLE and [t.get_text() for t in top.get_texts()] == ["#1", "#2"]
    assert top.get_window_extent().y0 >= axes[0].get_window_extent().y1 - 1  # a row above
    assert low.get_title().get_text() == LEGEND_TITLE  # beside, under another panel
    assert low.get_window_extent().x0 >= axes[1].get_window_extent().x1 - 1

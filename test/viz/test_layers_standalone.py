"""Layers of the standalone plots (errorbar, regression, reference_lines, heatmap): artist properties."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_rgba

from gwaslab.viz.layers import get_layer
from gwaslab.viz.layers.errorbar import errorbar
from gwaslab.viz.layers.heatmap import diverging_cmap, heatmap
from gwaslab.viz.layers.regression import reference_lines, regression
from gwaslab.viz.themes import resolve_style


@pytest.fixture
def ax():
    fig, ax = plt.subplots()
    yield ax
    plt.close(fig)


@pytest.fixture
def st():
    return resolve_style()


def test_layers_registered():
    for name in ("errorbar", "regression", "reference_lines", "heatmap"):
        assert callable(get_layer(name))


def test_errorbar_styles(ax, st):
    sec = {**st.section("errorbar"), **st.section("scatter"), "color": st["palette"][1], "edgecolor": "k"}
    d = pd.DataFrame({"x": [1.0, 2.0], "y": [0.0, 1.0], "lo": [0.1, 0.2], "hi": [0.3, 0.4]})
    errorbar(ax, d, sec, x="x", y="y", xerr=("lo", "hi"), label="s1", sizes=[2, 4])
    lc = ax.collections[0]
    assert lc.get_linewidth()[0] == pytest.approx(st["errorbar.linewidth"])
    assert tuple(lc.get_color()[0]) == pytest.approx(to_rgba(st["palette"][1]))
    seg = lc.get_segments()[0]
    assert seg[0][0] == pytest.approx(0.9) and seg[1][0] == pytest.approx(1.3)
    pts = ax.collections[1]
    assert list(pts.get_sizes()) == [4, 16]
    assert tuple(pts.get_facecolor()[0]) == pytest.approx(to_rgba(st["palette"][1]))
    assert pts.get_label() == "s1"


def test_errorbar_empty(ax, st):
    errorbar(ax, pd.DataFrame({"x": [], "y": []}), {}, x="x", y="y")
    assert not ax.collections


def test_regression_line_and_text(ax, st):
    sec = {**st.section("regression"), "fontsize": st["font.size"]}
    regression(ax, {"slope": 2.0, "intercept": 1.0}, sec, text="fit")
    line = ax.lines[0]
    assert line.get_color() == st["regression.color"]
    assert line.get_linewidth() == pytest.approx(st["regression.linewidth"])
    assert ax.texts[0].get_text() == "fit" and ax.texts[0].get_fontsize() == st["font.size"]


def test_regression_skips_nan(ax, st):
    regression(ax, {"slope": float("nan"), "intercept": 0.0}, st.section("regression"))
    assert not ax.lines


def test_reference_lines(ax, st):
    reference_lines(ax, None, st.section("thresholds"), x=[0.0], y=[1.0, 2.0], diagonal=1)
    assert len(ax.lines) == 4
    assert all(l.get_color() == st["thresholds.color"] for l in ax.lines)
    assert all(l.get_linewidth() == pytest.approx(st["thresholds.linewidth"]) for l in ax.lines)


def test_diverging_cmap_ends(st):
    cmap = diverging_cmap(st["diverging.colors"])
    assert cmap(0.0) == pytest.approx(to_rgba(st["diverging.colors"][0]))
    assert cmap(1.0) == pytest.approx(to_rgba(st["diverging.colors"][2]))


def test_heatmap_cells_sizes_and_missing(ax, st):
    sec = {**st.section("diverging"), "missing_color": st["thresholds.color"], "linewidth": st["axes.linewidth"],
           "fontsize": st["font.size"], "text_color": st["labels.color"]}
    cells = pd.DataFrame({"x": [0, 1, 2], "y": [0, 0, 0], "v": [1.0, -1.0, np.nan], "s": [1.0, 0.5, 1.0],
                          "t": ["*", "", ""]})
    heatmap(ax, cells, sec, value="v", size="s", text="t")
    pc = ax.collections[0]
    assert tuple(pc.get_facecolor()[0]) == pytest.approx(to_rgba(st["diverging.colors"][2]))
    assert tuple(pc.get_facecolor()[1]) == pytest.approx(to_rgba(st["diverging.colors"][0]))
    xs = pc.get_paths()[1].vertices[:, 0]
    assert xs.max() - xs.min() == pytest.approx(0.5)  # size column scales the square
    assert len(ax.lines) == 2  # one cross for the missing cell
    assert ax.lines[0].get_color() == st["thresholds.color"]
    assert [t.get_text() for t in ax.texts] == ["*"]
    assert ax.texts[0].get_fontsize() == st["font.size"]

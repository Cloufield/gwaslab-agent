"""Distribution layers preserve prepared statistics and follow the resolved theme."""

import matplotlib as mpl
from matplotlib.colors import same_color
import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.viz.layers import get_layer
from gwaslab_agent.viz.layers.distribution import series_style
from gwaslab_agent.viz.layers.legend import draw_key, find_keys
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.prepare.distribution import box_summaries, histogram_counts
from gwaslab_agent.viz.themes import style_context


@pytest.mark.parametrize("overrides", [{}, {
    "palette": ["#216869", "#ee6c4d"], "font.label_size": 12,
    "axes.linewidth": 1.8, "axes.spines": ["bottom"], "legend.position": "none",
}])
def test_distribution_artists_and_style_isolation(overrides):
    before = {k: mpl.rcParams[k] for k in ("axes.prop_cycle", "axes.labelsize", "axes.linewidth")}
    with style_context("gwaslab", overrides) as st:
        fig, (hist, boxes, bars) = make_figure(st, ncols=3)
        style = series_style(st, 1)
        bins = histogram_counts([0, 0, 1, 3], [0, 1, 3])
        get_layer("histogram")(hist, bins, style, filled=True, label="Group")
        hist.set_xlabel("Measurement")
        np.testing.assert_equal([p.get_height() for p in hist.patches], [2, 2])
        np.testing.assert_equal([p.get_width() for p in hist.patches], [1, 2])
        assert same_color(hist.patches[0].get_facecolor(), st["palette"][1])
        assert hist.xaxis.label.get_size() == st["font.label_size"]
        assert hist.spines["bottom"].get_linewidth() == st["axes.linewidth"]
        assert hist.spines["left"].get_visible() == ("left" in st["axes.spines"])
        handles, labels = hist.get_legend_handles_labels()
        draw_key(hist, handles, labels, name="group", style=st)
        assert ("group" in find_keys(fig)) == (st["legend.position"] != "none")

        values = pd.DataFrame({"observed": [0, 1, 2, 3, 20, None], "empty": [None] * 6})
        stats = box_summaries(values, ["observed", "empty"])
        get_layer("boxplot")(boxes, stats, style, positions=[0, 1], width=0.4)
        assert same_color(boxes.patches[0].get_facecolor(), st["palette"][1])
        assert any(np.array_equal(line.get_ydata(), [2, 2]) for line in boxes.lines)

        get_layer("bar")(bars, bins, style, position="left", value="count", horizontal=True, width=0.4)
        np.testing.assert_equal([p.get_width() for p in bars.patches], [2, 2])
        np.testing.assert_allclose([p.get_y() + p.get_height()/2 for p in bars.patches], [0, 1])
    assert all(mpl.rcParams[k] == v for k, v in before.items())


def test_boxplot_default_width_is_box_fraction_of_the_group_slot():
    """Without ``width`` a box is distribution.box_fraction x distribution.group_width wide."""
    values = pd.DataFrame({"a": [0.0, 1.0, 2.0, 3.0, 4.0]})
    for overrides in ({}, {"distribution.box_fraction": 0.5, "distribution.group_width": 0.6}):
        with style_context("gwaslab", overrides) as st:
            fig, (ax,) = make_figure(st)
            get_layer("boxplot")(ax, box_summaries(values, ["a"]), series_style(st), positions=[0])
            x = ax.patches[0].get_path().vertices[:, 0]
            expected = st["distribution.group_width"] * st["distribution.box_fraction"]
            assert x.max() - x.min() == pytest.approx(expected)
            get_layer("boxplot")(ax, box_summaries(values, ["a"]), series_style(st), positions=[2], width=0.3)
            x = ax.patches[1].get_path().vertices[:, 0]
            assert x.max() - x.min() == pytest.approx(0.3)  # an explicit width wins
    assert expected == pytest.approx(0.3)

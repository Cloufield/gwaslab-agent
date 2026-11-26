"""Smoke tests for plot_forest (v5 column params)."""

import pandas as pd
import pytest
from matplotlib.figure import Figure

import gwaslab_agent as gl


@pytest.fixture
def forest_path(tmp_path):
    path = tmp_path / "forest.txt"
    pd.DataFrame({
        "study": ["A", "B"],
        "beta_x": [0.1, 0.2],
        "se_x": [0.05, 0.06],
        "group": ["G1", "G1"],
    }).to_csv(path, sep=" ", index=False)
    return path


def test_plot_forest_accepts_column_mapping(forest_path, tmp_path):
    out = tmp_path / "forest.png"
    fig = gl.plot_forest(
        forest_path,
        study_col="study",
        group_col="group",
        out=out,
        beta_col="beta_x",
        se_col="se_x",
        verbose=False,
    )
    assert isinstance(fig, Figure)
    assert out.exists()


def test_plot_forest_style_keys(forest_path):
    from matplotlib.colors import same_color
    from matplotlib.patches import Polygon

    fig = gl.plot_forest(forest_path, study_col="study", group_col="group", beta_col="beta_x", se_col="se_x",
                         style_overrides={"forest.study_color": "#123456", "forest.summary_color": "#654321",
                                          "forest.decimals": 3, "forest.table_width": 0.5}, verbose=False)
    ax, ax_txt = fig.axes[:2]
    diamonds = [p for p in ax.patches if isinstance(p, Polygon)]
    assert diamonds and same_color(diamonds[0].get_facecolor(), "#654321")
    assert any(same_color(c, "#123456") for coll in ax.collections for c in coll.get_facecolors())
    assert "1.105 [" in " ".join(t.get_text() for t in ax_txt.texts)  # exp(0.1), 3 decimals
    assert ax_txt.get_position().width / ax.get_position().width == pytest.approx(0.5, rel=0.05)

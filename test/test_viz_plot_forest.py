"""Smoke tests for plot_forest registry filtering."""

import pandas as pd
import pytest
from matplotlib.figure import Figure

import gwaslab as gl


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
        style_overrides={"beta_col": "beta_x", "se_col": "se_x"},
        verbose=False,
    )
    assert isinstance(fig, Figure)
    assert out.exists()

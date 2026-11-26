"""``gl.plot_scatter``: generic scatter op with error bars, fit line and y = x line."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import same_color
from matplotlib.figure import Figure

import gwaslab_agent as gl
from gwaslab_agent.viz.themes import resolve_style

DEFAULT = resolve_style()


@pytest.fixture
def table():
    rng = np.random.default_rng(1)
    a = rng.normal(size=30)
    return pd.DataFrame({"a": a, "b": 0.5 + 2 * a + rng.normal(scale=0.3, size=30), "se_a": 0.1, "se_b": 0.2,
                         "g": ["x", "y", "z"] * 10})


@pytest.mark.parametrize("width", ["single", "double"])
def test_render_with_bars_fit_and_groups(table, tmp_path, width):
    before = matplotlib.rcParams.copy()
    path = tmp_path / "t.txt"
    table.to_csv(path, sep=" ", index=False)
    out = tmp_path / "scatter.pdf"
    fig = gl.plot_scatter(path, x="a", y="b", x_se="se_a", y_se="se_b", hue="g", diagonal=True, out=out,
                          style_overrides={"figure.width": width}, verbose=False)
    assert isinstance(fig, Figure) and out.stat().st_size > 0
    assert dict(matplotlib.rcParams) == dict(before)
    (ax,) = fig.axes
    assert ax.get_xlabel() == "a" and ax.get_ylabel() == "b"
    texts = [t.get_text() for t in ax.texts]
    assert len(texts) == 1 and texts[0].startswith("y = ") and ", r = " in texts[0]
    face = [c.get_facecolors()[0] for c in ax.collections if len(c.get_offsets()) == 10 and len(c.get_facecolors())]
    for i, c in enumerate(face[:3]):
        assert same_color(c, DEFAULT["palette"][i])
    # fitted line and y = x line
    assert len(ax.lines) == 2
    assert any(lg.get_gid() == "gl-key:hue" for lg in fig.findobj(matplotlib.legend.Legend))


def test_plain_scatter_without_fit(table):
    fig = gl.plot_scatter(table, x="a", y="b", regression=False, xlabel="A", verbose=False,
                          style_overrides={"scatter.size": 5})
    ax = fig.axes[0]
    assert not ax.texts and not ax.lines and ax.get_xlabel() == "A"
    (coll,) = ax.collections
    assert coll.get_sizes()[0] == pytest.approx(25)

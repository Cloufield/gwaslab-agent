"""plot_power / plot_power_x: curves, ordered colours, legend (v5 semantic params)."""

import matplotlib
matplotlib.use("Agg")

import numpy as np
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

import gwaslab_agent as gl
from gwaslab_agent.viz.layers.legend import find_keys
from gwaslab_agent.viz.themes import ordered_colors, resolve_style


def _curves(fig):
    """Power curves of a power plot (not the threshold reference line)."""
    th = to_hex(resolve_style()["thresholds.color"])
    return [line for line in fig.axes[0].lines if to_hex(line.get_color()) != th]


def test_plot_power_quantitative_curves_mirrored_in_ordered_colours():
    fig = gl.plot_power(n_samples=[500, 5000], verbose=False)
    light, dark = (to_hex(c) for c in resolve_style()["sequential.colors"])
    curves = _curves(fig)
    # one positive branch and its mirror per sample size, light (small N) to dark
    assert [to_hex(c.get_color()) for c in curves] == [light, light, dark, dark]
    for pos, neg in (curves[0:2], curves[2:4]):
        np.testing.assert_array_equal(pos.get_xdata(), neg.get_xdata())
        np.testing.assert_allclose(neg.get_ydata(), -np.asarray(pos.get_ydata()))
    key = find_keys(fig)["power"]
    assert [t.get_text() for t in key.get_texts()] == ["500", "5000"] and key.get_title().get_text() == "N"
    # a larger sample detects smaller effects at every MAF
    small, large = np.asarray(curves[0].get_ydata()), np.asarray(curves[2].get_ydata())
    both = np.isfinite(small) & np.isfinite(large)
    assert both.sum() > 100 and np.all(large[both] < small[both])
    three = _curves(gl.plot_power(n_samples=[500, 2000, 5000], verbose=False))
    assert [to_hex(c.get_color()) for c in three[::2]] == ordered_colors(resolve_style(), 3)


def test_plot_power_binary_risk_and_protective_branches():
    fig = gl.plot_power(trait="binary", n_case=[1000, 5000], n_control=[10000], verbose=False)
    light, dark = (to_hex(c) for c in resolve_style()["sequential.colors"])
    curves = _curves(fig)
    assert [to_hex(c.get_color()) for c in curves] == [light, light, dark, dark]
    # each curve has a risk (log OR > 0) and a protective (< 0) branch, computed separately
    signs = [np.sign(np.nanmedian(np.asarray(c.get_ydata(), float))) for c in curves]
    assert signs == [1, -1, 1, -1]
    for c in curves:
        y = np.asarray(c.get_ydata(), float)
        assert np.all(np.sign(y[np.isfinite(y)]) == np.sign(np.nanmedian(y)))
    assert [t.get_text() for t in find_keys(fig)["power"].get_texts()] == ["1000", "5000"]


def test_plot_power_x_curves():
    fig = gl.plot_power_x(maf=[0.05, 0.3], verbose=False)
    light, dark = (to_hex(c) for c in resolve_style()["sequential.colors"])
    curves = _curves(fig)
    assert [c.get_label() for c in curves] == ["0.05", "0.3"]
    assert [to_hex(c.get_color()) for c in curves] == [light, dark]
    for c in curves:
        y = np.asarray(c.get_ydata())
        assert np.all((y >= 0) & (y <= 1)) and np.all(np.diff(y) >= -1e-12)  # power rises with N
    assert fig.axes[0].get_ylim() == (0, 1)


def test_plot_power_x_effect_axis():
    fig = gl.plot_power_x(x="effect", n_samples=[1000, 10000], verbose=False)
    assert isinstance(fig, Figure)
    assert "Effect" in fig.axes[0].get_xlabel()


def test_plot_power_doc_has_parameters():
    doc = gl.plot_power.__doc__ or ""
    assert "Parameters" in doc
    assert "trait" in doc


def test_plot_power_binary_calculates_signed_branches():
    import numpy as np

    fig = gl.plot_power(trait="binary", power=[0.8], prevalence=[0.3], verbose=False)
    positive, negative = fig.axes[0].lines[:2]
    np.testing.assert_allclose(positive.get_xdata(), negative.get_xdata())
    pos, neg = positive.get_ydata(), negative.get_ydata()
    shared = np.isfinite(pos) & np.isfinite(neg)
    assert shared.any()
    assert np.all(pos[shared] > 0) and np.all(neg[shared] < 0)
    assert not np.allclose(pos[shared], -neg[shared])


def test_plot_power_x_single_curve_draws_one_unlabelled_curve():
    """With no quantity swept (defaults, or one value of each) there is one curve and no legend."""
    for kwargs in ({}, {"x": "maf", "maf": [0.1]}):
        fig = gl.plot_power_x(verbose=False, **kwargs)
        ax = fig.axes[0]
        curves = [line for line in ax.lines if line.get_label() and not line.get_label().startswith("_")]
        assert curves == []
        assert sum(len(line.get_xdata()) > 2 for line in ax.lines) == 1
        assert ax.get_legend() is None

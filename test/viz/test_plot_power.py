"""Smoke tests for plot_power / plot_power_x (v5 semantic params)."""

import matplotlib
matplotlib.use("Agg")

from matplotlib.figure import Figure

import gwaslab as gl


def test_plot_power_quantitative_smoke():
    fig = gl.plot_power(n_samples=[500, 5000], verbose=False)
    assert isinstance(fig, Figure)


def test_plot_power_binary_smoke():
    fig = gl.plot_power(trait="binary", n_case=[1000, 5000], n_control=[10000], verbose=False)
    assert isinstance(fig, Figure)


def test_plot_power_x_smoke():
    fig = gl.plot_power_x(maf=[0.05, 0.3], verbose=False)
    assert isinstance(fig, Figure)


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

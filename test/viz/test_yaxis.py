"""-log10(P) y axis: axes.cut compression, axes.skip start, break marks (coords.yaxis)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.lines import Line2D

import gwaslab_agent as gl
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.coords import YAxis
from gwaslab_agent.viz.panels.association import HEADROOM
from gwaslab_agent.viz.themes import resolve_style


def _style(**over):
    return resolve_style("gwaslab", {f"axes.{k}": v for k, v in over.items()})


def test_linear_axis_matches_data_and_headroom():
    ax = YAxis.from_style(_style(), ymax=30, sig_level=5e-8)
    assert ax.low == 0 and not ax.compressed and not ax.broken_low
    assert ax.high == pytest.approx(30 * (1 + HEADROOM))
    # a cut above the data leaves the axis linear
    assert not YAxis.from_style(_style(cut=50), ymax=30).compressed


def test_cut_gives_the_top_part_its_share():
    ax = YAxis.from_style(_style(cut=20, cut_share=0.25), ymax=150, headroom=0.0)
    assert ax.compressed
    top = float(ax.forward(150))
    assert (top - 20) / top == pytest.approx(0.25)
    y = np.array([0, 10, 20, 60, 150])
    assert np.allclose(ax.inverse(ax.forward(y)), y)
    assert np.allclose(ax.forward([0, 10, 20]), [0, 10, 20])  # untouched below the cut


def test_ticks_show_uncompressed_values_and_the_cut():
    ax = YAxis.from_style(_style(cut=20), ymax=150)
    ticks = ax.ticks()
    assert 20 in ticks and ticks.max() > 100 and ticks.min() == 0
    assert np.all(np.diff(ax.forward(ticks)) > 0)


def test_skip_starts_the_axis_and_fixed_ylim_wins():
    ax = YAxis.from_style(_style(skip=2), ymax=10)
    assert ax.low == 2 and ax.broken_low
    assert list(ax.visible([1, 2, 3])) == [False, True, True]
    fixed = YAxis.from_style(_style(skip=2, ylim=[0, 40], cut=20), ymax=100)
    assert (fixed.low, fixed.high) == (0, 40) and fixed.compressed and not fixed.broken_low


def test_bad_values_are_style_errors():
    with pytest.raises(UsageError):
        _style(cut_share=0.95)
    with pytest.raises(UsageError):
        _style(skip=-1)


def _sumstats():
    rng = np.random.default_rng(0)
    n = 3000
    df = pd.DataFrame({"CHR": rng.integers(1, 4, n), "POS": rng.integers(1, 5e7, n), "P": rng.uniform(size=n)})
    df.loc[0, "P"] = 1e-150
    df.loc[1, "P"] = 1e-12
    df["SNPID"] = df["CHR"].astype(str) + ":" + df["POS"].astype(str)
    return gl.Sumstats(df, snpid="SNPID", chrom="CHR", pos="POS", p="P", verbose=False)


def test_manhattan_and_qq_share_the_cut_axis():
    fig = _sumstats().plot_mqq(style_overrides={"axes.cut": 20, "axes.skip": 1}, verbose=False)
    ax_m, ax_q = fig.axes[:2]
    for ax in (ax_m, ax_q):
        assert ax.get_yscale() == "function"
        assert ax.get_ylim()[0] == 1
        assert 20 in ax.get_yticks()
        # the cut line and two zigzags (cut, skip) on the spine
        assert any(isinstance(a, Line2D) and a.get_linestyle() == "--" and a.get_ydata()[0] == 20
                   for a in ax.get_lines())
        assert sum(len(a.get_xdata()) == 4 and not a.get_clip_on() for a in ax.get_lines()) == 2
    # points below skip are not drawn
    ys = np.concatenate([c.get_offsets()[:, 1] for c in ax_m.collections if len(c.get_offsets())])
    assert ys.min() >= 1
    assert ys.max() == pytest.approx(150)


def test_miami_panels_use_the_cut():
    s = _sumstats()
    multi = gl.SumstatsMulti([s, s], names=["a", "b"], verbose=False)
    fig = multi.plot_miami(style_overrides={"axes.cut": 20}, verbose=False)
    top, bottom = fig.axes[:2]
    assert top.get_yscale() == bottom.get_yscale() == "function"
    assert bottom.yaxis_inverted() and top.get_ylim() == bottom.get_ylim()[::-1]

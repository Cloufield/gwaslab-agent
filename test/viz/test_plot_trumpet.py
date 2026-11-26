"""Trumpet plot: label rows, one label per locus, hue/size encodings, axis limits."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.plots.trumpet import plot_trumpet


def _data():
    # two loci on chr1 (variants 10 kb apart) and one on chr2; rare and common variants
    rows = []
    for chr_, pos0, sign in ((1, 1_000_000, 1), (1, 5_000_000, -1), (2, 2_000_000, 1)):
        for k in range(5):
            rows.append({"SNPID": f"{chr_}:{pos0 + k * 10_000}", "CHR": chr_, "POS": pos0 + k * 10_000,
                         "EAF": 0.005 + 0.1 * k, "BETA": sign * (0.5 - 0.08 * k), "MLOG10P": 10.0 + k,
                         "N": 50_000, "CLASS": "a" if k % 2 else "b"})
    return pd.DataFrame(rows)


def _labels(fig):
    ax = fig.axes[0]
    return [t for t in ax.texts if t.get_text()]


def test_one_label_per_locus_rows_above_and_below():
    fig = plot_trumpet(_data(), anno="SNPID")
    texts = _labels(fig)
    assert len(texts) == 3  # one per locus
    ax = fig.axes[0]
    y0, y1 = ax.get_ylim()
    ys = sorted(t.get_position()[1] for t in texts)
    assert ys[0] < 0 < ys[-1]  # negative effects below, positive above
    # labels sit in bands beyond the data range, so the y ticks stay inside it
    assert max(ax.get_yticks()) < ys[-1] and min(ax.get_yticks()) > ys[0]
    plt.close(fig)


def test_anno_filters_rare_large_effects():
    fig = plot_trumpet(_data(), anno="SNPID", anno_max_maf=0.05, anno_min_effect=0.45)
    texts = [t.get_text() for t in _labels(fig)]
    assert sorted(texts) == ["1:1000000", "1:5000000", "2:2000000"]
    fig2 = plot_trumpet(_data(), anno="SNPID", anno_max_maf=0.001)
    assert _labels(fig2) == []
    plt.close("all")


def test_hue_and_size_legends():
    fig = plot_trumpet(_data(), hue="CLASS", size="MLOG10P")
    titles = {leg.get_title().get_text() for leg in fig.axes[0].findobj(matplotlib.legend.Legend)}
    assert {"CLASS", "MLOG10P"} <= titles
    plt.close(fig)


def test_missing_hue_column():
    from gwaslab_agent.common.errors import InputError

    with pytest.raises(InputError):
        plot_trumpet(_data(), hue="NOPE")


@pytest.mark.parametrize("lim", [[0.5, 0.1], [1.0]])
def test_bad_limits(lim):
    from gwaslab_agent.common.errors import UsageError

    with pytest.raises(UsageError):
        plot_trumpet(_data(), xlim=lim)


def test_limits_applied():
    fig = plot_trumpet(_data(), xlim=[0.001, 0.5], ylim=[-1, 1])
    ax = fig.axes[0]
    assert np.allclose(ax.get_xlim(), (0.001, 0.5))
    assert np.allclose(ax.get_ylim(), (-1, 1))
    plt.close(fig)


def test_p_without_mlog10p():
    # a lead table has P, not MLOG10P; significance comes from -log10(P)
    df = _data()
    df["P"] = 10 ** -df.pop("MLOG10P")
    fig = plot_trumpet(df, anno="SNPID")
    assert len(_labels(fig)) == 3
    plt.close(fig)


def test_binary_trumpet_requires_population_prevalence():
    with pytest.raises(InputError, match="population prevalence"):
        plot_trumpet(_data(), binary=True, n_case=1000, n_control=2000)
    fig = plot_trumpet(_data(), binary=True, n_case=1000, n_control=2000, prevalence=0.1)
    assert len(fig.axes) == 1

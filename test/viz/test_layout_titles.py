"""User figure title and axis titles (X5): every plot op takes title / xlabel / ylabel."""

import matplotlib

matplotlib.use("Agg")

import inspect

import numpy as np
import pandas as pd

from gwaslab_agent.viz.layout.titles import label_figure, main_axes
from gwaslab_agent.viz.themes import resolve_style


def _sumstats(n=2000, seed=0):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({"SNPID": [f"s{i}" for i in range(n)], "CHR": rng.integers(1, 4, n),
                       "POS": rng.integers(1, 10_000_000, n), "MLOG10P": rng.exponential(1, n)})
    df.loc[0, "MLOG10P"] = 12
    return df


def test_mqq_labels_main_panel_only():
    from gwaslab_agent.viz.plots.manhattan_qq import plot_mqq

    fig = plot_mqq(_sumstats())
    man, qq = fig.axes
    qq_y = qq.yaxis.label.get_text()
    label_figure(fig, resolve_style(), title="My GWAS", xlabel="Chr", ylabel="score")
    assert main_axes(fig) == [man]
    assert man.yaxis.label.get_text() == "score" and man.xaxis.label.get_text() == "Chr"
    assert qq.yaxis.label.get_text() == qq_y  # the QQ column keeps its own titles
    fig.canvas.draw()
    renderer = fig._get_renderer()
    title = [t for t in fig.texts if t.get_text() == "My GWAS"]
    assert len(title) == 1
    top = max(ax.get_tightbbox(renderer).y1 for ax in fig.axes)
    assert title[0].get_window_extent(renderer).y0 > top  # above everything drawn


def test_ylabel_keeps_study_name_line():
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1)
    axes[0].set_ylabel("Study A\n$-\\log_{10}(P)$")
    axes[1].set_ylabel("Study B\n$-\\log_{10}(P)$")
    fig._gwaslab_primary = list(axes)
    label_figure(fig, resolve_style(), ylabel="score")
    assert [a.yaxis.label.get_text() for a in axes] == ["Study A\nscore", "Study B\nscore"]


def test_untitled_panels_are_not_labelled():
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1)
    axes[0].set_ylabel("$-\\log_{10}(P)$")
    axes[1].set_xlabel("Position")  # e.g. a gene track: no y title
    fig._gwaslab_primary = list(axes)
    label_figure(fig, resolve_style(), xlabel="Mb", ylabel="score")
    assert axes[1].yaxis.label.get_text() == "" and axes[0].yaxis.label.get_text() == "score"
    assert axes[1].xaxis.label.get_text() == "Mb" and axes[0].xaxis.label.get_text() == ""


def test_every_figure_op_takes_titles():
    from gwaslab_agent.common.registry import OP_ATTR, iter_ops
    from gwaslab_agent_cli.dev import _owners

    missing = []
    for name, fn in iter_ops(_owners()):
        if getattr(getattr(fn, OP_ATTR), "output", None) != "figure":
            continue
        params = inspect.signature(fn).parameters
        if not {"title", "xlabel", "ylabel"} <= set(params):
            missing.append(name)
    assert not missing, missing

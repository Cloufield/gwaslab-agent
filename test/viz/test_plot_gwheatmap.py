"""gwheatmap: MLOG10P size legend, tick thinning; shared size helpers of the scatter layer."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.viz.layers.scatter import _even_round, area_sizes, size_handles
from gwaslab_agent.viz.plots.phe_heatmap import _thin, plot_gwheatmap
from gwaslab_agent.viz.themes import resolve_style


def _data(n=300, seed=2):
    rng = np.random.default_rng(seed)
    chr_ = rng.integers(1, 23, n)
    cis = rng.random(n) < 0.6
    return pd.DataFrame({"CHR": chr_, "POS": rng.integers(1_000_000, 100_000_000, n),
                         "REF_CHR": np.where(cis, chr_, rng.integers(1, 23, n)),
                         "REF_START": rng.integers(1_000_000, 100_000_000, n),
                         "CIS/TRANS": np.where(cis, "Cis", "Trans"),
                         "MLOG10P": np.linspace(7.3, 90, n)})


@pytest.mark.parametrize("lo,hi,want", [(7.3, 90, [10, 50, 90]), (7.3, 12, [8, 10, 12]),
                                        (0.1, 0.5, [0.1, 0.3, 0.5]), (5, 5, [5]), (1, 1000, [100, 500, 1000])])
def test_even_round(lo, hi, want):
    assert _even_round(lo, hi, 3) == pytest.approx(want)


def test_area_sizes_scale_area():
    d = area_sizes([0, 50, 100], 3, 6)
    assert d[0] == pytest.approx(3) and d[-1] == pytest.approx(6)
    assert d[1] ** 2 == pytest.approx((3 ** 2 + 6 ** 2) / 2)  # area halfway
    assert list(area_sizes([5, 5], 3, 6)) == [3, 3]


def test_size_handles_match_points():
    handles, texts = size_handles([7.3, 90], 3, 6, color="k", marker="o")
    assert texts == ["10", "50", "90"]
    sizes = [h.get_markersize() for h in handles]
    assert sizes == pytest.approx(list(area_sizes([10, 50, 90], 3, 6, lo=7.3, hi=90)))


def test_gwheatmap_size_key_beside_groups():
    fig = plot_gwheatmap(_data())
    ax = fig.axes[0]
    legends = [a for a in ax.get_children() if isinstance(a, matplotlib.legend.Legend)]
    groups = next(l for l in legends if [t.get_text() for t in l.get_texts()] == ["Cis", "Trans"])
    sizes = next(l for l in legends if l is not groups)
    assert [t.get_text() for t in sizes.get_texts()] == ["10", "50", "90"]
    fig.canvas.draw()
    g, z = groups.get_window_extent(), sizes.get_window_extent()
    assert z.x0 >= g.x1 and g.y0 >= ax.get_window_extent().y1 - 1  # side by side, above the axes
    st = resolve_style()
    pts = [c for c in ax.collections if len(c.get_sizes()) > 1]
    biggest = max(float(np.sqrt(c.get_sizes().max())) for c in pts)
    assert biggest == pytest.approx(st["scatter.size_max"])
    plt.close(fig)


def test_thin_blanks_touching_labels():
    labels = [str(i) for i in range(1, 23)]
    centres = np.arange(22) + 0.5
    kept = _thin(labels, centres, 22.0, 100.0, lambda s: len(s) * 4.0)  # ~4.5 pt per chromosome
    assert kept[0] == "1" and "" in kept
    assert _thin(labels, centres, 22.0, 2000.0, lambda s: len(s) * 4.0) == labels


def test_gwheatmap_manhattan_panel_shares_x():
    from gwaslab_agent.viz.layers.legend import find_keys

    st = resolve_style(overrides={"gwheatmap.top_ratio": 0.25})
    fig = plot_gwheatmap(_data(), manhattan=True, style=st)
    top, heat = fig.axes[:2]
    assert top.get_shared_x_axes().joined(top, heat)
    assert "log" in top.get_ylabel() and heat.get_ylabel() == "Target gene position"
    ratios = top.get_subplotspec().get_gridspec().get_height_ratios()
    assert list(ratios) == pytest.approx([0.25, 1.0])  # top_ratio of the square heatmap
    assert max(c.get_offsets()[:, 1].max() for c in top.collections) == pytest.approx(90)  # MLOG10P on y
    assert {"group", "size"} <= set(find_keys(fig))
    assert fig._gwaslab_primary == [heat]  # ylabel= renames the heatmap's title only
    plt.close(fig)

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid

import gwaslab_agent as gl

pytestmark = pytest.mark.extra("statsmodels", "matplotlib")


def test_prs_figures_use_results(tmp_path):
    i = np.arange(1, 61)
    df = pd.DataFrame({"IID": i, "x": i, "s": np.sin(i), "a": (i*11 % 29 > 16).astype(int),
                       "b": (i*7 % 19 > 11).astype(int)})
    r = gl.evaluate_prs(df, scores=["x", "s"], traits={"a": "binary", "b": "binary"}, groups=3)
    assert len(gl.plot_prs_distribution(df, score="x", group="a", bins=4).axes[0].patches) == 2
    for mode in ("effect", "case_share", "case_fraction", "case_ratio"):
        assert gl.plot_prs_quantiles(r.quantiles, metric=mode, ratio_traits=["a", "b"]).axes[0].lines
    for kind in ("effect", "bar", "heatmap"):
        fig = gl.plot_prs_comparison(r.metrics, kind=kind, best_by="DELTA_R2", out=tmp_path/f"{kind}.svg")
        assert fig.axes and (tmp_path/f"{kind}.svg").stat().st_size > 100
    ax = gl.plot_prs_roc(r.roc, traits=["a"], scores=["x"]).axes[0]
    assert len(ax.lines) == 2
    assert trapezoid(ax.lines[1].get_ydata(), ax.lines[1].get_xdata()) == pytest.approx(r.metrics.AUC_FULL.iloc[0])



def test_distribution_observed_score_count():
    data = pd.DataFrame({"SCORE1_SUM": [0, 0, 1], "DENOM": [0, 2, 2], "other": [0, 0, 1]})
    for column, n in [("SCORE1_SUM", 2), ("other", 3)]:
        fig = gl.plot_prs_distribution(data, score=column, bins=1)
        assert fig.axes[0].patches[0].get_data().values.max() == n


def test_quantile_artists_use_bounds_effects_gaps_and_percentages():
    from matplotlib.colors import to_rgba
    from matplotlib.ticker import PercentFormatter
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.viz.layers.legend import find_keys

    df = pd.DataFrame(dict(TRAIT="Disease A", TYPE="binary", SCORE="Score", GROUP=[1, 2, 3], REF=2,
                           LOWER=[-2., -1., 1.], UPPER=[-1., 1., 2.], Q_LOW=[0., .1, .9],
                           Q_HIGH=[.1, .9, 1.], N_CASE=[2, 4, 1], EFFECT=[.5, 1., 2.],
                           CI_L=[.2, np.nan, 1.2], CI_U=[.9, np.nan, 8.],
                           CASE_FRACTION=[.25, .5, .1], CASE_SHARE=[2/7, 4/7, 1/7]))
    second = df.assign(TRAIT="Disease B", N_CASE=[0, 2, 1])
    q = pd.concat([df, second], ignore_index=True)
    fig = gl.plot_prs_quantiles(q)
    ax = fig.axes[0]
    assert ax.get_yscale() == "log"
    assert ax.get_ylim()[0] <= .2 and ax.get_ylim()[1] >= 8
    assert [t.get_text() for t in ax.get_xticklabels()] == ["0–10%", "10–90%\n(ref.)", "90–100%"]
    for value, label in zip(ax.get_yticks(), ax.get_yticklabels()):
        assert float(label.get_text()) == pytest.approx(value)
    for line, bars in zip(ax.lines[:2], [c for c in ax.collections if hasattr(c, "get_segments")]):
        np.testing.assert_array_equal(line.get_ydata(), df.EFFECT)
        segments = [s for s in bars.get_segments() if len(s)]
        np.testing.assert_allclose([seg[:, 1] for seg in segments], [[.2, .9], [1.2, 8.]])
        np.testing.assert_allclose(bars.get_colors()[0], to_rgba(line.get_color()))
    assert (ax.lines[0].get_xdata() < ax.lines[1].get_xdata()).all()
    legend = find_keys(fig)["series"].get_window_extent(fig._get_renderer())
    assert legend.y0 > ax.get_window_extent().y1
    for metric in ("case_fraction", "case_share"):
        ax = gl.plot_prs_quantiles(df, metric=metric).axes[0]
        np.testing.assert_allclose(ax.lines[0].get_ydata(), df[metric.upper()])
        assert isinstance(ax.yaxis.get_major_formatter(), PercentFormatter)
    ax = gl.plot_prs_quantiles(q, metric="case_ratio", ratio_traits=["Disease A", "Disease B"]).axes[0]
    np.testing.assert_allclose(ax.lines[0].get_ydata(), [np.nan, 2, 1])
    with pytest.raises(InputError, match="matching score boundaries"):
        gl.plot_prs_quantiles(pd.concat([df, second.assign(UPPER=[-1., 1., 3.])]), metric="case_ratio",
                              ratio_traits=["Disease A", "Disease B"])
    ax = gl.plot_prs_quantiles(df.drop(columns=["Q_LOW", "Q_HIGH"]).assign(TYPE="quantitative")).axes[0]
    assert ax.get_yscale() == "linear"
    np.testing.assert_array_equal(ax.lines[-1].get_ydata(), [0, 0])
    assert [t.get_text() for t in ax.get_xticklabels()] == ["1", "2\n(ref.)", "3"]


def test_grouped_histograms_and_distinct_roc_baselines():
    import matplotlib.colors as colors

    frame = pd.DataFrame(dict(IID=range(5), SCORE1_SUM=[0, 0, 0, 2, 2], DENOM=[0, 2, 2, 2, 2],
                              group=["A", "A", "B", "B", "B"]))
    ax = gl.plot_prs_distribution(frame, score="SCORE1_SUM", group="group", bins=2).axes[0]
    for patch, values in zip(ax.patches, ([1, 0], [1, 2])):
        np.testing.assert_array_equal(patch.get_data().values, values)
        np.testing.assert_array_equal(patch.get_data().edges, [0, 1, 2])
    one = pd.DataFrame(dict(TRAIT="Trait", SCORE="s1", MODEL="baseline", FPR=[0., .5, 1.],
                            TPR=[0., .5, 1.], AUC=.5))
    two = one.assign(SCORE="s2", TPR=[0., 1., 1.], AUC=.75)
    roc = pd.concat([one, two, one.assign(MODEL="full"), two.assign(MODEL="full")])
    ax = gl.plot_prs_roc(roc).axes[0]
    assert len(ax.lines) == 4
    for line, score in zip(ax.lines[:2], ["s1", "s2"]):
        assert score in line.get_label() and line.get_linestyle() == "--"
    assert colors.same_color(ax.lines[0].get_color(), ax.lines[1].get_color())
    np.testing.assert_allclose([trapezoid(l.get_ydata(), l.get_xdata()) for l in ax.lines], [.5, .75, .5, .75])
    from gwaslab_agent.common.errors import InputError
    with pytest.raises(InputError, match="matching AUC"):
        gl.plot_prs_roc(one.assign(AUC=1))



def test_comparison_ranking_heatmap_and_confidence_intervals():
    m = pd.DataFrame(dict(TRAIT=["X", "X", "Y"], TYPE="binary", SCORE=["a", "b", "b"],
                          EFFECT=[1.2, 1.3, .9], CI_L=[.4, 1.2, .7], CI_U=[2.4, 1.6, 1.1],
                          P=[.2, .1, .3], DELTA_R2=[0., .1, .2]))
    ax = gl.plot_prs_comparison(m).axes[0]
    bars = [c for c in ax.collections if hasattr(c, "get_segments")]
    np.testing.assert_allclose(bars[0].get_segments()[0][:, 0], [.4, 2.4])
    assert ax.get_xlim()[0] <= .4 and ax.get_xlim()[1] >= 2.4
    ax = gl.plot_prs_comparison(m, kind="bar", metric="DELTA_R2", best_by="P", ascending=True).axes[0]
    np.testing.assert_allclose([r.get_height() for r in ax.patches], [.1, .2])
    ax = gl.plot_prs_comparison(m, kind="heatmap", metric="DELTA_R2").axes[0]
    im = ax.images[0]
    assert im.get_array()[0, 0] == 0 and im.get_array().mask[1, 0]
    assert not np.array_equal(im.cmap(im.norm(0)), im.cmap.get_bad())
    assert ax.child_axes[0].get_gid() == "gl-key:colorbar"
    ax = gl.plot_prs_comparison(m, kind="heatmap", metric="DELTA_R2", best_by="P", ascending=False,
                                style_overrides={"colorbar.position": "none"}).axes[0]
    assert [t.get_text() for t in ax.get_yticklabels()] == ["Y", "X"]
    assert not ax.child_axes


def test_long_percentile_labels_and_external_legend_at_single_width():
    from gwaslab_agent.viz.layers.legend import find_keys

    n = 10
    q = pd.DataFrame(dict(GROUP=np.arange(1, n + 1), REF=4, Q_LOW=np.arange(n)/n,
                          Q_HIGH=np.arange(1, n+1)/n, SCORE="PRS adjusted for ancestry",
                          TRAIT="Coronary artery disease", TYPE="binary", CASE_FRACTION=np.arange(n)/n))
    fig = gl.plot_prs_quantiles(q, metric="case_fraction")
    ax, renderer = fig.axes[0], fig._get_renderer()
    ticks = [label.get_window_extent(renderer) for label in ax.get_xticklabels()]
    assert all(a.x1 < b.x0 for a, b in zip(ticks, ticks[1:]))
    assert find_keys(fig)["series"].get_window_extent(renderer).y0 > ax.get_window_extent().y1


def test_cli_renders_all_prs_figures(tmp_path):
    from gwaslab_agent_cli.v5 import main

    i = np.arange(1, 61)
    df = pd.DataFrame(dict(IID=i, x=i, case=(i*11 % 29 > 16).astype(int)))
    cohort = tmp_path / "sample.tsv"
    df.to_csv(cohort, sep="\t", index=False)
    out = tmp_path / "results"
    assert main(["analysis", "evaluate-prs", "--data", str(cohort), "--traits", '{"case":"binary"}',
                 "--scores", "x", "--groups", "3", "--out", str(out), "--quiet"]) == 0
    for kind, table, extra in [("distribution", cohort, ["--score", "x", "--group", "case"]),
                               ("roc", out/"roc.tsv", []), ("quantiles", out/"quantiles.tsv", []),
                               ("comparison", out/"metrics.tsv", ["--kind", "heatmap"])]:
        image = tmp_path / f"{kind}.png"
        assert main(["viz", "plot-prs-" + kind, "--data", str(table), *extra,
                     "--out", str(image), "--quiet"]) == 0
        assert image.read_bytes().startswith(b"\x89PNG")

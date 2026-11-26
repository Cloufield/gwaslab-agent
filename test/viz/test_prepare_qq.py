"""prepare.qq: expected positions, lambda GC and the QQ label (independent expectations)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.text import Text
from scipy import stats

from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.gc import get_gc
from gwaslab_agent.viz.panels.qq import prepare_qq
from gwaslab_agent.viz.plots.qqplot import plot_qq
from gwaslab_agent.viz.prepare.qq import MAF_BINS, lambda_gc, qq_points
from gwaslab_agent.viz.themes import resolve_style


def _scipy_lambda(p):
    return np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)


def test_lambda_matches_scipy_chi2_median():
    p = np.random.default_rng(3).uniform(1e-12, 1, size=1001)
    assert lambda_gc(-np.log10(p)) == pytest.approx(_scipy_lambda(p), rel=1e-10)


def test_expected_per_group_is_hazen_position():
    rng = np.random.default_rng(4)
    y = -np.log10(rng.uniform(size=503))
    maf = rng.uniform(0, 0.5, size=503)
    pts = qq_points(y, maf=maf)
    for lo, hi in MAF_BINS:
        n = int(((maf <= hi) & ((maf > lo) | (lo == 0))).sum())
        got = pts.loc[pts["group"] == f"({lo}, {hi}]", "expected"].to_numpy()
        np.testing.assert_allclose(got, -np.log10((np.arange(1, n + 1) - 0.5) / n), rtol=1e-12)
    # small n uses (i - 0.5)/n too (R ppoints would use (i - 3/8)/(n + 1/4))
    np.testing.assert_allclose(qq_points([1.0, 2.0])["expected"], [-np.log10(0.25), -np.log10(0.75)])


def test_drawn_label_for_z_1_3():
    p = 2 * stats.norm.sf([1.0, 3.0])
    df = pd.DataFrame({"CHR": [1, 1], "POS": [1, 2], "EA": "A", "NEA": "G", "P": p})
    fig = plot_qq(df, style=resolve_style("gwaslab", None))
    texts = [t.get_text() for t in fig.findobj(Text)]
    assert any(t.endswith("= 10.991") for t in texts), texts
    assert np.mean([1.0, 9.0]) / stats.chi2.ppf(0.5, 1) == pytest.approx(10.99055, abs=1e-5)


def test_label_dedup_and_autosomes_only():
    rng = np.random.default_rng(5)
    p = rng.uniform(size=200)
    auto = pd.DataFrame({"CHR": 1, "POS": np.arange(200) + 1, "EA": "A", "NEA": "G", "P": p})
    dups = auto.nsmallest(60, "P")                       # 60 extra copies of the smallest P
    chrx = pd.DataFrame({"CHR": "X", "POS": np.arange(50) + 1, "EA": "A", "NEA": "G", "P": 1e-6})
    df = pd.concat([auto, dups, chrx], ignore_index=True)
    lam = prepare_qq(df, resolve_style("gwaslab", None)).lambda_gc
    assert lam == pytest.approx(_scipy_lambda(p), rel=1e-10)
    dedup_auto = auto.assign(MLOG10P=-np.log10(auto["P"])).drop(columns="P")
    assert lam == pytest.approx(get_gc(dedup_auto, mode="MLOG10P", include_xymt=False,
                                       log=Log(verbose=False)), rel=1e-10)
    # get_gc on every row with its defaults counts duplicates and chrX: a different value
    assert abs(get_gc(df, log=Log(verbose=False)) - lam) > 0.1

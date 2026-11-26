"""gwaslab_agent.viz.prepare.significance: deterministic pixel-bin thinning (rule 9, §8 step 8b.1)."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.viz.prepare.significance import thin, thin_mask
from gwaslab_agent.viz.themes import resolve_style


def _points(n=200_000, seed=0):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({"ID": np.arange(n), "i": rng.uniform(0, 3e9, n), "MLOG10P": rng.exponential(0.5, n)})
    df.loc[rng.choice(n, 50, replace=False), "MLOG10P"] = rng.uniform(8, 30, 50)
    return df


def test_keeps_all_significant_and_bounds_the_rest():
    df = _points()
    out = thin(df, floor=2.0, x_bins=200, y_bins=10)
    sig = df[df["MLOG10P"] >= 2.0]
    assert set(sig["ID"]) <= set(out["ID"])
    assert (out["MLOG10P"] < 2.0).sum() <= 200 * 10
    assert len(out) < len(df)
    assert out.index.is_monotonic_increasing  # original order
    assert len(df) == 200_000 and "ID" in df  # input untouched


def test_deterministic_and_order_independent():
    df = _points(50_000, seed=3)
    a = thin(df, floor=1.5, x_bins=100, y_bins=20)
    b = thin(df, floor=1.5, x_bins=100, y_bins=20)
    shuffled = df.sample(frac=1.0, random_state=11)
    c = thin(shuffled, floor=1.5, x_bins=100, y_bins=20)
    assert a["ID"].tolist() == b["ID"].tolist()
    assert sorted(a["ID"]) == sorted(c["ID"])


def test_one_point_per_cell_is_the_highest():
    x = np.array([0.0, 0.1, 0.2, 10.0])
    y = np.array([0.5, 0.9, 0.7, 0.1])
    m = thin_mask(x, y, floor=1.0, x_bins=2, y_bins=1)
    assert m.tolist() == [False, True, False, True]


def test_keep_mask_and_nan():
    x = np.array([0.0, 0.1, np.nan, 0.2])
    y = np.array([0.5, 0.9, 5.0, np.nan])
    keep = np.array([True, False, True, True])
    m = thin_mask(x, y, floor=1.0, x_bins=1, y_bins=1, keep=keep)
    assert m.tolist() == [True, True, False, False]


def test_style_section_defaults():
    style = resolve_style()
    df = _points(20_000)
    out = thin(df, style_section=style.section("thinning"))
    sec = style.section("thinning")
    assert (out["MLOG10P"] < sec["floor"]).sum() <= sec["x_bins"] * sec["y_bins"]
    with pytest.raises(ValueError):
        thin(df)

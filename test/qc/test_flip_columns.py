"""``qc/flip`` flips every allele-dependent reserved column, and reads bounds before writing them."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab.common.log import Log
from gwaslab.qc.flip import flip_by_inverse, flip_by_sign, flip_by_subtract, flip_by_swap


def _frame():
    return pd.DataFrame({
        "EA": ["A", "C"], "NEA": ["G", "T"],
        "BETA": [0.2, 0.3], "BETA_95L": [0.1, 0.2], "BETA_95U": [0.3, 0.4],
        "Z": [2.0, 3.0], "T": [2.0, 3.0], "BETA_RANDOM": [0.5, 0.6], "Z_RANDOM": [1.0, 1.5],
        "SE_RANDOM": [0.1, 0.1], "DIRECTION": ["+-", "++"],
        "EAF": [0.1, 0.2], "EAF_CASE": [0.15, 0.25], "EAF_CONTROL": [0.05, 0.3],
        "NEAF": [0.9, 0.8], "NEAF_CASE": [0.85, 0.75], "NEAF_CONTROL": [0.95, 0.7],
        "EAC": [10, 20], "NEAC": [90, 80],
        "OR": [2.0, 4.0], "OR_95L": [1.0, 2.0], "OR_95U": [4.0, 8.0],
    })


def _flip_all(df, matched):
    log = Log()
    for f in (flip_by_swap, flip_by_sign, flip_by_subtract, flip_by_inverse):
        df = f(df, matched, log)
    return df


def test_flip_covers_allele_dependent_columns():
    before = _frame()
    matched = pd.Series([True, False])
    after = _flip_all(before.copy(), matched)
    row, kept = after.iloc[0], after.iloc[1]
    assert (row["EA"], row["NEA"]) == ("G", "A")
    for col in ("BETA", "Z", "T", "BETA_RANDOM", "Z_RANDOM"):
        assert row[col] == -before.loc[0, col], col
    for col in ("EAF", "EAF_CASE", "EAF_CONTROL", "NEAF", "NEAF_CASE", "NEAF_CONTROL"):
        assert np.isclose(row[col], 1 - before.loc[0, col]), col
    assert (row["EAC"], row["NEAC"]) == (90, 10)
    assert row["SE_RANDOM"] == before.loc[0, "SE_RANDOM"]
    assert row["DIRECTION"] == "-+"
    assert np.isclose(row["OR"], 0.5)
    pd.testing.assert_series_equal(kept, before.iloc[1], check_names=False)


def test_bounds_swap_from_original_values():
    before = _frame()
    after = _flip_all(before.copy(), pd.Series([True, True]))
    np.testing.assert_allclose(after["BETA_95L"], -before["BETA_95U"])
    np.testing.assert_allclose(after["BETA_95U"], -before["BETA_95L"])
    np.testing.assert_allclose(after["OR_95L"], 1 / before["OR_95U"])
    np.testing.assert_allclose(after["OR_95U"], 1 / before["OR_95L"])
    assert (after["BETA_95L"] <= after["BETA"]).all() and (after["BETA"] <= after["BETA_95U"]).all()

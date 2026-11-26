"""``qc/flip.flip_stats`` flips every allele-dependent column of ``schema/headers``, reading bounds before writing."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.flip import FLIP_OPS, flip_allele_stats, flip_stats
from gwaslab_agent.schema import headers as H
from gwaslab_agent.schema.status import new_status, set_status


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
        "BETA_G": [0.2, 0.3], "HR_95L": [0.5, 0.6],
    })


def _flip_all(df, matched, **kwargs):
    return flip_stats(df, matched, Log(), **kwargs)


@pytest.mark.docs_case("gwaslab_agent.qc.flip")
def test_flip_covers_allele_dependent_columns(docs_case):
    """Swap the selected alleles and adjust their effect statistics. Leave the other row unchanged."""
    before = _frame()
    matched = pd.Series([True, False])
    expected = {"EA": "G", "NEA": "A", "BETA": -0.2, "Z": -2.0, "EAF": 0.9,
                "EAC": 90, "NEAC": 10, "OR": 0.5, "DIRECTION": "-+"}
    docs_case.describe(
        {"Variants": before[list(expected)].assign(Flip=matched).to_dict("records")},
        expected,
    )
    after = _flip_all(before.copy(), matched)
    row, kept = after.iloc[0], after.iloc[1]
    docs_case.verify(
        row[list(expected)].to_dict(),
        tolerances={key: {"rel": 1e-5, "abs": 1e-8} for key in ("EAF", "OR")},
    )
    for col in ("T", "BETA_RANDOM", "Z_RANDOM"):
        assert row[col] == -before.loc[0, col], col
    for col in ("EAF_CASE", "EAF_CONTROL", "NEAF", "NEAF_CASE", "NEAF_CONTROL"):
        assert np.isclose(row[col], 1 - before.loc[0, col]), col
    assert row["SE_RANDOM"] == before.loc[0, "SE_RANDOM"]
    assert row["BETA_G"] == -0.2
    assert np.isnan(row["HR_95L"])  # lone bound: its flipped value is unknown
    pd.testing.assert_series_equal(kept, before.iloc[1], check_names=False)


def test_bounds_swap_from_original_values():
    before = _frame()
    after = _flip_all(before.copy(), pd.Series([True, True]))
    np.testing.assert_allclose(after["BETA_95L"], -before["BETA_95U"])
    np.testing.assert_allclose(after["BETA_95U"], -before["BETA_95L"])
    np.testing.assert_allclose(after["OR_95L"], 1 / before["OR_95U"])
    np.testing.assert_allclose(after["OR_95U"], 1 / before["OR_95L"])
    assert (after["BETA_95L"] <= after["BETA"]).all() and (after["BETA"] <= after["BETA_95U"]).all()


def test_swap_accepts_different_allele_categories():
    before = _frame().astype({"EA": "category", "NEA": "category"})
    after = _flip_all(before, pd.Series([True, False]))

    assert after["EA"].tolist() == ["G", "C"]
    assert after["NEA"].tolist() == ["A", "T"]
    assert after["EA"].cat.categories.tolist() == ["A", "C", "G"]
    assert after["NEA"].cat.categories.tolist() == ["G", "T", "A"]
    assert after["BETA"].tolist() == [-0.2, 0.3]


def test_palindromic_flip_keeps_allele_labels():
    before = _frame()
    after = _flip_all(before.copy(), pd.Series([True, False]), swap_alleles=False)
    assert (after.loc[0, "EA"], after.loc[0, "NEA"]) == ("A", "G")
    assert (after.loc[0, "EAC"], after.loc[0, "NEAC"]) == (90, 10)
    assert after.loc[0, "BETA"] == -0.2


def test_daf_uses_current_effect_allele_after_single_study_correction():
    frame = pd.DataFrame({
        "EA": ["G", "A", "A", "A"], "NEA": ["A", "T", "T", "T"],
        "EAF": [0.2, 0.2, np.nan, 0.2], "DAF": [0.1, 0.1, 0.1, np.nan], "RAF": [0.1] * 4,
    })
    pending = set_status(new_status(4), align="match", source="fasta", strand="reverse")
    frame["STATUS"] = set_status(pending, [True, False, False, False], align="flip")
    after = flip_allele_stats(frame, log=Log(verbose=False))
    assert after[["EA", "NEA"]].astype(str).values.tolist() == [["A", "G"], ["A", "T"], ["A", "T"], ["A", "T"]]
    np.testing.assert_allclose(after["EAF"], [0.8, 0.8, np.nan, 0.8])
    np.testing.assert_allclose(after["DAF"], [-0.1, 0.7, np.nan, np.nan])
    np.testing.assert_allclose(after["RAF"], [0.1] * 4)
    pd.testing.assert_frame_equal(flip_allele_stats(after, log=Log(verbose=False)), after)


def test_every_flip_op_is_implemented():
    ops = {k.flip for k in H.REGISTRY.kinds.values()} | {"unknown"}
    assert ops - {"none"} <= set(FLIP_OPS)

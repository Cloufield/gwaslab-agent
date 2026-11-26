"""Batch-wise phenotype centering across measurements with different missingness."""

import json

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError


@pytest.fixture
def cohort():
    return gl.Phenotype(
        pd.DataFrame({
            "IID": ["007", "001", "005", "002", "008", "003", "004", "006"],
            "batch": ["B", "A", "B", "A", None, "A", "C", "D"],
            "left": [10, 1, 15, 8, 100, 3, None, 70],
            "right": [None, 500, None, 550, 1200, None, 800, 900],
            "case": [1, 0] * 4,
            "age": np.arange(40, 48),
            "right_used": 0,
        }),
        traits={"left": "quantitative", "right": "quantitative", "case": "binary"},
        covariates={"batch": "categorical", "age": "quantitative"},
    )


def test_median_center(cohort):
    centered = cohort.median_center(["left", "right"], group="batch")
    expected = {
        "left_centered": [-2.5, -2, 2.5, 5, np.nan, 0, np.nan, 0],
        "right_centered": [np.nan, -25, np.nan, 25, np.nan, np.nan, 0, 0],
    }
    for name, values in expected.items():
        np.testing.assert_allclose(centered.data[name], values)
        medians = centered.data.groupby("batch")[name].median().dropna()
        np.testing.assert_allclose(medians, 0)
    pd.testing.assert_frame_equal(centered.data[cohort.data.columns], cohort.data)
    assert list(centered.data.columns) == [*cohort.data, *expected]
    assert centered.traits == {**cohort.traits, **dict.fromkeys(expected, "quantitative")}
    assert set(expected).isdisjoint(cohort.traits) and len(cohort.history) == 1
    assert centered.covariates == cohort.covariates
    rec = centered.history[-1]
    assert json.loads(json.dumps(rec, allow_nan=False)) == rec
    assert rec["n_missing_group"] == 1 and rec["group"] == "batch"
    assert rec["outputs"] == {"left": "left_centered", "right": "right_centered"}
    assert rec["strata"][:2] == [
        {"level": "B", "n": {"left": 2, "right": 0}, "median": {"left": 12.5, "right": None}},
        {"level": "A", "n": {"left": 3, "right": 2}, "median": {"left": 3, "right": 525}},
    ]


def test_unknown_batches_are_retained():
    ph = gl.Phenotype(
        pd.DataFrame({"IID": ["1", "2"], "batch": [None, None], "roi": [10, 12]}),
        traits={"roi": "quantitative"}, covariates={"batch": "categorical"},
    )
    result = ph.median_center(["roi"], group="batch", suffix="_adj")
    assert result.data.roi_adj.isna().all() and len(result.data) == 2
    assert result.history[-1]["strata"] == [] and result.history[-1]["n_missing_group"] == 2


@pytest.mark.parametrize(("fields", "group", "suffix"), [
    (["left", "right"], "batch", "_used"), (["case"], "batch", "_adj"),
    (["age"], "batch", "_adj"), (["unknown"], "batch", "_adj"),
    (["left", "left"], "batch", "_adj"), ([], "batch", "_adj"), ("left", "batch", "_adj"),
    (["left"], "age", "_adj"), (["left"], None, "_adj"), (["left"], "batch", ""),
])
def test_median_center_validates_before_adding_columns(cohort, fields, group, suffix):
    before = cohort.data.copy()
    with pytest.raises(InputError):
        cohort.median_center(fields, group=group, suffix=suffix)
    pd.testing.assert_frame_equal(cohort.data, before)
    assert len(cohort.history) == 1

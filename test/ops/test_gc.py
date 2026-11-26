"""ops.get_gc: automatic column order, sex-chromosome exclusion and input errors."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.gc import get_gc

LOG = Log(verbose=False)


def _expected(chisq):
    # independent: sample median of the 1-df chi-square over the null median
    return float(np.median(chisq) / stats.chi2.ppf(0.5, 1))


@pytest.fixture
def table():
    return pd.DataFrame({"CHR": [1, 1, 23], "P": [0.5, 0.1, 0.01], "Z": [0.1, 2.0, 3.0],
                         "CHISQ": [9.0, 16.0, 25.0], "MLOG10P": [1.0, 2.0, 3.0]})


def test_auto_mode_order_p_z_chisq_mlog10p(table):
    from_p = _expected(stats.chi2.isf([0.5, 0.1, 0.01], 1))
    assert from_p == pytest.approx(5.94708, abs=5e-6)
    assert get_gc(table, log=LOG) == pytest.approx(from_p, rel=1e-12)
    assert get_gc(table.drop(columns="P"), log=LOG) == pytest.approx(_expected([0.01, 4.0, 9.0]), rel=1e-12)
    assert get_gc(table.drop(columns=["P", "Z"]), log=LOG) == pytest.approx(_expected([9.0, 16.0, 25.0]), rel=1e-12)
    only_mlog = table[["CHR", "MLOG10P"]]
    assert get_gc(only_mlog, log=LOG) == pytest.approx(_expected(stats.chi2.isf([0.1, 0.01, 0.001], 1)), rel=1e-9)
    assert np.isnan(get_gc(table[["CHR"]], log=LOG))


def test_include_xymt_false_drops_x(table):
    want = _expected(stats.chi2.isf([0.5, 0.1], 1))
    assert want == pytest.approx(3.47354, abs=5e-6)
    assert get_gc(table, include_xymt=False, log=LOG) == pytest.approx(want, rel=1e-12)
    text = table.assign(CHR=["1", "chr1", "X"])
    assert get_gc(text, include_xymt=False, log=LOG) == pytest.approx(want, rel=1e-12)
    assert np.isnan(get_gc(table.iloc[[2]], include_xymt=False, log=LOG))


def test_lowercase_mode_and_level(table):
    want = float(np.quantile(stats.chi2.isf([0.5, 0.1, 0.01], 1), 0.25) / stats.chi2.ppf(0.25, 1))
    assert get_gc(table, mode="p", level=0.25, log=LOG) == pytest.approx(want, rel=1e-12)


@pytest.mark.parametrize("kwargs, error", [
    ({"mode": "BETA"}, UsageError),
    ({"level": 0}, UsageError),
    ({"level": 1}, UsageError),
    ({"level": 1.5}, UsageError),
])
def test_invalid_parameters_raise_usage_error(table, kwargs, error):
    with pytest.raises(error):
        get_gc(table, log=LOG, **kwargs)


def test_missing_columns_raise_input_error(table):
    with pytest.raises(InputError, match="CHISQ"):
        get_gc(table.drop(columns="CHISQ"), mode="CHISQ", log=LOG)
    with pytest.raises(InputError, match="CHR"):
        get_gc(table.drop(columns="CHR"), include_xymt=False, log=LOG)

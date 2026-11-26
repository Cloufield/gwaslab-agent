"""ops.get_ess: METAL effective sample size, a constant value, and zero or missing counts."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.ess import get_ess

LOG = Log(verbose=False)


@pytest.mark.parametrize("dtype", ["float64", "Int64"])
def test_metal_formula_zero_and_missing_counts(dtype):
    counts = pd.DataFrame({"N_CASE": [1000, 4000, 0, None], "N_CONTROL": [3000, 6000, 0, 10]}).astype(dtype)
    out = get_ess(counts, log=LOG)
    # 4 * 1000 * 3000 / 4000 = 3000; 4 * 4000 * 6000 / 10000 = 9600; zero counts -> 0; missing -> NaN
    assert out["N_EFF"].tolist()[:3] == [3000.0, 9600.0, 0.0]
    assert np.isnan(out["N_EFF"].iloc[3])
    assert counts.columns.tolist() == ["N_CASE", "N_CONTROL"]


def test_constant_value():
    out = get_ess(pd.DataFrame({"P": [0.1, 0.2]}), value=500.5, log=LOG)
    assert out["N_EFF"].tolist() == [500.5, 500.5]


@pytest.mark.parametrize("value", [0, -1, np.nan, np.inf, "100", True])
def test_invalid_value_raises(value):
    with pytest.raises(UsageError):
        get_ess(pd.DataFrame({"P": [0.1]}), value=value, log=LOG)


def test_missing_counts_raise():
    with pytest.raises(InputError, match="N_CONTROL"):
        get_ess(pd.DataFrame({"N_CASE": [10]}), log=LOG)

"""``ops.h2.get_per_snp_r2``: quantitative modes, adjusted R² and F (docs_build/calculations/per-snp-r2.md).

Expected values are worked by hand. The binary-trait convention is not tested here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.h2 import get_per_snp_r2

LOG = Log(verbose=False)


def test_quantitative_modes_page_example():
    frame = pd.DataFrame({"BETA": [0.2], "EAF": [0.25], "SE": [0.05], "N": [100]})
    fixed = get_per_snp_r2(frame, var_y=1.0, log=LOG)
    assert fixed["SNPR2"].iloc[0] == pytest.approx(0.015, rel=1e-12)
    # F = (N - k - 1) / k * R² / (1 - R²) = 98 * 0.015 / 0.985
    assert fixed["F"].iloc[0] == pytest.approx(98 * 0.015 / 0.985, rel=1e-12)
    estimated = get_per_snp_r2(frame, estimate_var_y=True, log=LOG)
    assert estimated["SNPR2"].iloc[0] == pytest.approx(0.04 / 0.29, rel=1e-12)
    assert "ADJUSTED_SNPR2" not in estimated.columns


@pytest.mark.parametrize("adjusted,r2_col,f", [(False, "SNPR2", 3.0), (True, "ADJUSTED_SNPR2", 12 / 7)])
def test_adjusted_r2_and_f(adjusted, r2_col, f):
    # 2 * 0.2^2 * 0.25 * 0.75 / 0.045 = 1/3. With N = 8 and k = 1: adjusted R² = 1 - (2/3)(7/6) = 2/9;
    # F = 6 * (1/3) / (2/3) = 3, or 6 * (2/9) / (7/9) = 12/7 when the adjusted R² is substituted.
    frame = pd.DataFrame({"BETA": [0.2], "EAF": [0.25], "N": [8]})
    out = get_per_snp_r2(frame, var_y=0.045, k=1, adjusted=adjusted, log=LOG)
    assert out["SNPR2"].iloc[0] == pytest.approx(1 / 3, rel=1e-12)
    if adjusted:
        assert out["ADJUSTED_SNPR2"].iloc[0] == pytest.approx(2 / 9, rel=1e-12)
    assert out["F"].iloc[0] == pytest.approx(f, rel=1e-12)
    assert r2_col in out.columns


def test_k_none_uses_variant_count():
    # Two variants, k = 2: F = (N - 3) / 2 * R² / (1 - R²) with R² = 0.015.
    frame = pd.DataFrame({"BETA": [0.2, -0.2], "EAF": [0.25, 0.75], "N": [103, 103]})
    out = get_per_snp_r2(frame, k=None, log=LOG)
    np.testing.assert_allclose(out["F"], [50 * 0.015 / 0.985] * 2, rtol=1e-12)


def test_no_n_column_omits_f():
    out = get_per_snp_r2(pd.DataFrame({"BETA": [0.2], "EAF": [0.25]}), log=LOG)
    assert "F" not in out.columns


def test_monomorphic_se_estimate_is_nan():
    frame = pd.DataFrame({"BETA": [0.2], "EAF": [0.0], "SE": [0.05], "N": [100]})
    with np.errstate(invalid="ignore"):
        out = get_per_snp_r2(frame, estimate_var_y=True, log=LOG)
    assert np.isnan(out["SNPR2"].iloc[0]) and np.isnan(out["F"].iloc[0])


def test_input_errors():
    with pytest.raises(InputError, match="EAF"):
        get_per_snp_r2(pd.DataFrame({"BETA": [0.2]}), log=LOG)
    with pytest.raises(UsageError, match="mode"):
        get_per_snp_r2(pd.DataFrame({"BETA": [0.2], "EAF": [0.25]}), mode="x", log=LOG)


@pytest.mark.parametrize("kwargs, columns, missing", [
    ({"adjusted": True}, {"BETA": [0.2], "EAF": [0.25]}, "N"),
    ({"estimate_var_y": True}, {"BETA": [0.2], "EAF": [0.25], "N": [100]}, "SE"),
    ({"estimate_var_y": True}, {"BETA": [0.2], "EAF": [0.25], "SE": [0.05]}, "N"),
])
def test_missing_n_or_se_raises_input_error(kwargs, columns, missing):
    with pytest.raises(InputError, match=missing):
        get_per_snp_r2(pd.DataFrame(columns), log=LOG, **kwargs)


def test_f_is_na_where_snpr2_reaches_one():
    frame = pd.DataFrame({"BETA": [0.1, -6.7], "EAF": [0.3, 0.5], "N": [10000, 10000]})
    log = Log(verbose=False)
    out = get_per_snp_r2(frame, log=log)
    r2 = 2 * 0.1 ** 2 * 0.3 * 0.7
    np.testing.assert_allclose(out["SNPR2"], [r2, 2 * 6.7 ** 2 * 0.25], rtol=1e-12)
    np.testing.assert_allclose(out["F"].iloc[0], r2 * (10000 - 2) / (1 - r2), rtol=1e-12)
    assert np.isnan(out["F"].iloc[1])
    assert any("1 variants have SNPR2 >= 1" in r["message"] for r in log.records)

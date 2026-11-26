"""Reference values and sample contracts for GWAS phenotype adjustment."""

import numpy as np
import pandas as pd
import pytest
from scipy.special import ndtri

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError


def test_medication_adjustments_and_sensitivity():
    frame = pd.DataFrame(
        {
            "IID": ["001", "004", "003", "002", "005"],
            "ldl": [70, 80, 90, 100, None],
            "statin": ["Y", "N", "?", "Y", "Y"],
        }
    )
    ph = gl.Phenotype(
        frame, traits={"ldl": "quantitative"}, covariates={"statin": "categorical"}, missing={"statin": "?"}
    )
    args = {"field": "ldl", "medication": "statin", "out": "adjusted", "labels": ("N", "Y")}
    for method, value, expected in [
        ("add", 15, [85, 80, np.nan, 115, np.nan]),
        ("divide", 0.7, [100, 80, np.nan, 100 / 0.7, np.nan]),
        ("exclude", None, [np.nan, 80, np.nan, np.nan, np.nan]),
    ]:
        result = ph.adjust_medication(**args, method=method, value=value)
        np.testing.assert_allclose(result.data.adjusted, expected)
        assert result.data.IID.tolist() == frame.IID.tolist()
        assert result.data.ldl.equals(ph.data.ldl)
        rec = result.history[-1]
        assert [rec[k] for k in ("n_treated", "n_untreated", "n_unknown", "n_treated_observed")] == [
            3,
            1,
            1,
            2,
        ]
    assert "adjusted" not in ph.data
    for method, value in [("divide", 0), ("divide", -1), ("add", None), ("add", np.inf), ("exclude", 5)]:
        with pytest.raises(InputError):
            ph.adjust_medication(**args, method=method, value=value)
    with pytest.raises(InputError, match="labels"):
        ph.adjust_medication("ldl", medication="statin", method="add", value=0, out="x")


def test_residuals_int_and_export(tmp_path):
    # Balanced errors within site, orthogonal to the intercept and age within each group.
    age = np.tile([20, 30, 40, 50, 60, 70], 2)
    site = np.repeat(["B", "A"], 6)
    error = np.tile([1, -2, 1, -1, 2, -1], 2)
    exposure = np.arange(12) % 2
    baseline = 97 + 0.3 * age + 4 * (site == "B") + error
    frame = pd.DataFrame(
        {
            "IID": [f"{i:03d}" for i in range(12)],
            "sbp": baseline - 15 * exposure,
            "age": age,
            "site": site,
            "rx": exposure,
        }
    )
    frame.loc[12] = ["900", 120, None, "A", 0]
    frame.loc[13] = ["901", 130, 40, "A", None]
    ph = gl.Phenotype(
        frame,
        traits={"sbp": "quantitative"},
        covariates={"rx": "quantitative", "age": "quantitative", "site": "categorical"},
    )
    adjusted = ph.adjust_medication("sbp", medication="rx", method="add", value=15, out="adjusted")
    fit = adjusted.residualize("adjusted", covariates=["age", "site"], out="resid")
    np.testing.assert_allclose(fit.data.resid, [*error, np.nan, np.nan], atol=1e-11)
    rec = fit.history[-1]
    assert (rec["n"], rec["df_resid"], rec["reference_levels"]) == (12, 9, {"site": "A"})
    np.testing.assert_allclose([term["estimate"] for term in rec["coefficients"]], [97, 0.3, 4])
    selected = fit.select_samples(trait="resid", covariates=["age", "site"])
    result = selected.transform("resid", method="int", out="rint")
    paths = result.export_gwas(tmp_path, trait="rint", covariates=["age", "site"])
    exported = pd.read_csv(paths["phenotype"], sep="\t", dtype={"#IID": str})
    assert exported["#IID"].tolist() == frame.IID[:12].tolist()
    np.testing.assert_allclose(exported.rint, result.data.rint)
    assert fit.data.sbp.equals(ph.data.sbp)


def test_separate_models_and_ranks_are_aligned_by_sample():
    ph = gl.Phenotype(
        pd.DataFrame(
            {
                "IID": list("abcdefgh"),
                "s": ["F", "M"] * 3 + [None, "M"],
                "age": [1, 2, 2, 3, 3, 4, 5, None],
                "y": [3, 24, 2, 24, 7, 36, 9, 50],
            }
        ),
        traits={"y": "quantitative"},
        covariates={"s": "categorical", "age": "quantitative"},
    )
    fit = ph.residualize("y", covariates=["age"], group="s", out="r")
    np.testing.assert_allclose(fit.data.r, [1, 2, -2, -4, 1, 2, np.nan, np.nan], atol=1e-12)
    meta = fit.history[-1]
    assert meta["n_missing_group"] == 1
    assert [r["n"] for r in meta["strata"]] == [3, 3]
    # Use exact ties to verify the stratum-specific ranking and Blom denominator.
    q = ph.transform("y", method="int", group="s", out="q")
    expected_ranks = [2, 1.5, 1, 1.5, 3, 3, np.nan, 4]
    expected_n = [3, 4, 3, 4, 3, 4, 1, 4]
    np.testing.assert_allclose(
        q.data.q, ndtri((np.array(expected_ranks) - 0.375) / (np.array(expected_n) + 0.25))
    )


def test_fit_validation_and_single_level_reference():
    frame = pd.DataFrame(
        {
            "IID": list("abcd"),
            "y": [1, 3, 5, 7],
            "age": [1, 2, 3, 4],
            "other": [2, 4, 6, 8],
            "site": ["one"] * 4,
            "case": [1, 0, 1, 0],
        }
    )
    ph = gl.Phenotype(
        frame,
        traits={"y": "quantitative", "case": "binary"},
        covariates={"age": "quantitative", "other": "quantitative", "site": "categorical"},
    )
    with pytest.raises(InputError, match="rank deficient"):
        ph.residualize("y", covariates=["age", "other"], out="r")
    for args in [
        {"field": "case", "covariates": ["age"], "out": "r"},
        {"field": "y", "covariates": ["age"], "out": "IID"},
        {"field": "y", "covariates": ["site"], "group": "site", "out": "r"},
        {"field": "y", "covariates": ["age", "age"], "out": "r"},
    ]:
        with pytest.raises(InputError):
            ph.residualize(**args)
    with pytest.raises(InputError, match="more complete"):
        ph.residualize("y", covariates=["age"], group="case", out="r")
    fit = ph.residualize("y", covariates=["age", "site"], out="r")
    np.testing.assert_array_equal(fit.data.r, 0.0)
    centered = ph.residualize("y", covariates=[], out="centered")
    np.testing.assert_allclose(centered.data.centered, [-3, -1, 1, 3])

"""QTrait (GenomicSEM QTrait() port) against GenomicSEM 0.0.5."""
import numpy as np
import pytest
from _support import genomicsem_case as case

from scipy.stats import chi2

from gwaslab_agent.algorithm.sem.qtrait import qtrait

KEYS = ["RG", "RG_SE", "Q", "Q_DF", "LSRMR"]


@pytest.fixture(scope="module")
def rows():
    s, v = case.qtrait_case()
    out, lam, warn = qtrait(s, v, case.QTRAIT_NAMES, list("ABCDE"), ["X", "Y", "Z"], **case.R_QTRAIT_KW)
    assert warn == [] and set(lam) == set("ABCDE")
    return {r["TRAIT"]: r for r in out}


@pytest.mark.parametrize("trait", ["X", "Y", "Z"])
def test_qtrait_matches_genomicsem(rows, trait):
    # X: one freed path; Y: homogeneous (no follow-up); Z: two freed paths (C, then A)
    ref, het_cpm, het_fum, paths = case.R_QTRAIT[trait]
    row = rows[trait]
    got = [row[f"{k}_CPM"] for k in KEYS] + [row[f"{k}_FUM"] for k in KEYS]
    # estimates to the optimiser's tolerance; Q is a difference of two chi-squares
    for g, r, k in zip(got, ref, KEYS * 2):
        if k == "Q":
            assert g == pytest.approx(r, abs=5e-5, nan_ok=True)
        else:
            assert g == pytest.approx(r, rel=1e-5, nan_ok=True)
    assert row["HETEROGENEITY_CPM"] == (het_cpm == "Yes")
    assert row["HETEROGENEITY_FUM"] == (het_fum == "Yes")
    assert row["UNCONSTRAINED_PATHS"] == paths


def test_qtrait_statistics_follow_from_fits(rows):
    for row in rows.values():
        assert row["Q_P_CPM"] == pytest.approx(chi2.sf(row["Q_CPM"], row["Q_DF_CPM"]))
        assert row["HETEROGENEITY_CPM"] == (row["RG_SIG_CPM"] and row["Q_SIG_CPM"] and row["LSRMR_HIGH_CPM"])
    z = rows["Z"]
    assert z["LSRMR_REDUCTION"] == pytest.approx((z["LSRMR_CPM"] - z["LSRMR_FUM"]) / z["LSRMR_CPM"])
    assert np.isnan(rows["Y"]["LSRMR_REDUCTION"])


def test_qtrait_default_thresholds_keep_mild_outliers():
    # GenomicSEM defaults (lSRMR above 0.1 and 0.25 x the RMS correlation): X's lSRMR of 0.117
    # is below 0.25 x 0.49, so no follow-up model
    s, v = case.qtrait_case()
    out, _, _ = qtrait(s, v, case.QTRAIT_NAMES, list("ABCDE"), ["X"])
    assert out[0]["Q_SIG_CPM"] and not out[0]["LSRMR_HIGH_CPM"]
    assert out[0]["UNCONSTRAINED_PATHS"] == "None" and np.isnan(out[0]["RG_FUM"])

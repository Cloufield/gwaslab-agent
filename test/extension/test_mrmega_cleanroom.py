"""Adapter tests for the clean-room MR-MEGA rewrite (``extension/mrmega/mrmega.py``).

Expected behaviour comes from development/cleanroom/mrmega/SPEC.md and INTERFACE.md, and
from the black-box output of MR-MEGA v0.2 in ``test/golden/mrmega_v02.tsv``
(development/cleanroom/mrmega/CALIBRATION.md). SPEC.md §6 records the readings adopted from
that output and the two remaining differences, which the golden comparison isolates:

* automatic marker selection: the program did not use variant v1 (alone in the first 1 Mb
  bin), which no documented rule explains, so the full comparison passes the program's
  marker set through ``selected_marker_snpids``; with automatic markers only the
  axis-independent columns are compared;
* genomic-control median: for an odd number of statistics the program used the order
  statistic just below the median. GWASLab uses the median; the comparison injects the
  program's factor (input GC by rescaling SE, output GC by rescaling the statistic) and
  separately checks GWASLab's own factor where the two agree (an even count).
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2

from _support.mrmega_case import FLAGS, GOLDEN, aligned_data

from gwaslab_agent.algorithm.heterogeneity import mrmega as mm
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.extension.mrmega import mrmega as ad

STAT_COLS = ["chisq_association", "chisq_ancestry_het", "chisq_residual_het", "lnBF"]
# 6 significant digits in the golden file: rounding error <= 5e-6 relative; 2e-5 leaves room for
# rounding of the program's inputs. Small axis coefficients come from differences of larger
# terms, so they also get an absolute allowance of 1e-4 of their own standard error.
RTOL = 2e-5


def _run(data, **kw):
    kw.setdefault("log", Log(verbose=False))
    return ad.meta_regress_mrmega_python(data, **kw)


def _golden(size, gc, gco):
    g = pd.read_csv(GOLDEN, sep="\t")
    g = g[(g.variants == size) & (g.gc == gc) & (g.gco == gco)].reset_index(drop=True)
    g["Comments"] = g["Comments"].fillna("")
    return g


def _program_median(x):
    """Black-box GC centre of MR-MEGA v0.2: lower of the two middle values for odd counts."""
    x = np.sort(np.asarray(x, dtype=float)[np.isfinite(x)])
    n = x.size
    return (x[n // 2 - 1] + x[n // 2]) / 2 if n % 2 == 0 else x[n // 2 - 1]


def _shuffled(data, seed):
    return data.sample(frac=1, random_state=seed)


def _black_box_markers(size):
    return [f"v{i}" for i in range(3, size + 1)]


def _compare_numeric(ours, gold, cols):
    for c in cols:
        a = ours[c].to_numpy(dtype=float)
        b = gold[c].to_numpy(dtype=float)
        if c.startswith("beta_") and c != "beta_0":
            a, b = np.abs(a), np.abs(b)  # axis signs are arbitrary
        assert np.array_equal(np.isnan(a), np.isnan(b)), c
        m = ~np.isnan(b)
        atol = 1e-9
        if c.startswith("beta_"):
            atol = 1e-4 * ours["se_" + c.split("_")[1]].to_numpy(dtype=float)[m] + 1e-9
        err = np.abs(a[m] - b[m]) - RTOL * np.abs(b[m]) - atol
        assert np.all(err <= 0), (c, np.max(err))


def _compare_exact(ours, gold):
    assert list(ours["SNPID"]) == list(gold["SNPID"])
    assert list(ours["Comments"]) == list(gold["Comments"])
    assert list(ours["Effects"]) == list(gold["Effects"])
    np.testing.assert_array_equal(ours["Nsample"], gold["Nsample"])
    np.testing.assert_array_equal(ours["Ncohort"], gold["Ncohort"])
    for c in ("ndf_association", "ndf_ancestry_het", "ndf_residual_het"):
        np.testing.assert_array_equal(ours[c].to_numpy(), gold[c].to_numpy(dtype=float))
    np.testing.assert_allclose(ours["EAF"], gold["EAF"], rtol=RTOL)


def _compare_pvalues(ours, gold):
    """CALIBRATION.md: compare P above 1e-10; elsewhere P must be the upper tail of the statistic."""
    for test in ("association", "ancestry_het", "residual_het"):
        p = ours[f"P-value_{test}"].to_numpy()
        gp = gold[f"P-value_{test}"].to_numpy(dtype=float)
        gx = gold[f"chisq_{test}"].to_numpy(dtype=float)
        df = gold[f"ndf_{test}"].to_numpy(dtype=float)
        use = np.isfinite(gp) & (gp > 1e-10)
        np.testing.assert_allclose(p[use], gp[use], rtol=1e-4)
        # The program prints NA for many odd-df P values (and at a zero statistic); there P is
        # checked against the tail of the golden statistic: d ln P ~ dX/2, dX <= 5e-6 X.
        rest = ~use & np.isfinite(gx)
        expected = chi2.sf(gx[rest], df[rest])
        rel = np.abs(p[rest] - expected) / expected
        tol = 1e-5 * np.maximum(1, gx[rest]) + 1e-12
        assert np.all(rel <= tol), (test, np.max(rel - tol))


# --- golden comparison ---------------------------------------------------------------------

@pytest.mark.parametrize("size", [17, 18])
@pytest.mark.parametrize("gc,gco", FLAGS)
def test_golden_with_program_markers_and_program_gc_factor(size, gc, gco):
    data = aligned_data(size)
    if gc:
        for k in range(1, 7):
            z2 = (data[f"BETA_{k}"] / data[f"SE_{k}"]).to_numpy() ** 2
            lam = max(1.0, _program_median(z2) / mm.CHISQ1_MEDIAN)
            data[f"SE_{k}"] = data[f"SE_{k}"] * math.sqrt(lam)
    ours = _run(_shuffled(data, size), use_genomic_control=False, use_gco=False,
                selected_marker_snpids=_black_box_markers(size))
    if gco:
        fitted = ours["Comments"] == ""
        lam_out = _program_median(ours.loc[fitted, "chisq_association"]) / chi2.ppf(0.5, 3)
        ours["chisq_association"] = ours["chisq_association"] / max(1.0, lam_out)
        ours["P-value_association"] = chi2.sf(ours["chisq_association"], ours["ndf_association"])
    gold = _golden(size, gc, gco)
    _compare_exact(ours, gold)
    _compare_numeric(ours, gold, [f"{p}_{t}" for t in range(3) for p in ("beta", "se")] + STAT_COLS)
    _compare_pvalues(ours, gold)


@pytest.mark.parametrize("size", [17, 18])
@pytest.mark.parametrize("gc,gco", FLAGS)
def test_golden_public_flags(size, gc, gco):
    """GWASLab's own GC: identical to the program where every median is over an even count."""
    ours = _run(_shuffled(aligned_data(size), 1), use_genomic_control=gc, use_gco=gco,
                selected_marker_snpids=_black_box_markers(size))
    gold = _golden(size, gc, gco)
    _compare_exact(ours, gold)
    even = not gc and (not gco or size == 17)  # 16 fitted variants for size 17, 17 for size 18
    if even:
        _compare_numeric(ours, gold, [f"{p}_{t}" for t in range(3) for p in ("beta", "se")] + STAT_COLS)
        _compare_pvalues(ours, gold)
    else:
        # Known difference (SPEC.md §6): median of an odd count. Statistics stay close.
        q = ours["chisq_ancestry_het"] + ours["chisq_residual_het"]
        gq = gold["chisq_ancestry_het"] + gold["chisq_residual_het"]
        m = gold["Comments"] == ""
        if not gc:  # only the output factor differs; heterogeneity and lnBF are unaffected
            np.testing.assert_allclose(q[m], gq[m], rtol=RTOL)
            _compare_numeric(ours, gold, [f"{p}_{t}" for t in range(3) for p in ("beta", "se")]
                             + ["chisq_ancestry_het", "chisq_residual_het", "lnBF"])


@pytest.mark.parametrize("size", [17, 18])
@pytest.mark.parametrize("gc,gco", FLAGS)
def test_golden_automatic_markers_axis_independent_columns(size, gc, gco):
    ours = _run(_shuffled(aligned_data(size), 2), use_genomic_control=gc, use_gco=gco)
    gold = _golden(size, gc, gco)
    _compare_exact(ours, gold)
    if not gc:
        # Cochran's Q = ancestry + residual does not depend on the axes.
        m = (gold["Comments"] == "").to_numpy()
        q = (ours["chisq_ancestry_het"] + ours["chisq_residual_het"]).to_numpy()[m]
        gq = (gold["chisq_ancestry_het"] + gold["chisq_residual_het"]).to_numpy()[m]
        np.testing.assert_allclose(q, gq, rtol=RTOL, atol=1e-9)


def test_automatic_markers_on_golden_input():
    """GWASLab keeps v1 (alone in bin 0); the program did not (SPEC.md §6)."""
    data = aligned_data(18)
    eaf = data[[f"EAF_{k}" for k in range(1, 7)]].to_numpy(dtype=float)
    sel = mm.select_bin_markers(data["CHR"].to_numpy(), data["POS"].to_numpy(), eaf,
                                np.isfinite(eaf).all(axis=1), 0.01, snpid=data["SNPID"].to_numpy())
    chosen = set(data["SNPID"].to_numpy()[sel])
    assert chosen == {"v1"} | set(_black_box_markers(18)) - {"v6", "v11"}


# --- schema --------------------------------------------------------------------------------

def test_schema_dtypes_and_order():
    out = _run(aligned_data(18))
    expected = [f"{p}_{t}" for t in range(3) for p in ("beta", "se")] + [
        "chisq_association", "ndf_association", "P-value_association",
        "chisq_ancestry_het", "ndf_ancestry_het", "P-value_ancestry_het",
        "chisq_residual_het", "ndf_residual_het", "P-value_residual_het",
        "lnBF", "Comments", "Ncohort", "Nsample", "EAF", "Effects",
        "SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "Z", "Q_HET", "DOF", "P_HET", "I2_HET"]
    assert list(out.columns) == expected
    for c in expected:
        if c in ("Comments", "Effects", "SNPID", "EA", "NEA"):
            assert out[c].dtype == object, c
        elif c in ("Ncohort", "Nsample"):
            assert out[c].dtype == np.int64, c
        elif c in ("CHR", "POS"):
            assert out[c].dtype == aligned_data(18)[c].dtype
        else:
            assert out[c].dtype == np.float64, c
    np.testing.assert_array_equal(out["BETA"], out["beta_0"])
    np.testing.assert_array_equal(out["SE"], out["se_0"])
    np.testing.assert_array_equal(out["P"], out["P-value_association"])
    np.testing.assert_array_equal(out["Q_HET"], out["chisq_residual_het"])
    np.testing.assert_array_equal(out["DOF"], out["ndf_residual_het"])
    np.testing.assert_array_equal(out["P_HET"], out["P-value_residual_het"])
    fitted = out["Comments"] == ""
    z = out.loc[fitted, "beta_0"] / out.loc[fitted, "se_0"]
    np.testing.assert_allclose(out.loc[fitted, "Z"].dropna(), z.dropna())
    q, d = out["Q_HET"], out["DOF"]
    i2 = np.where(q > 0, np.maximum(0, (q - d) / q), 0.0)
    np.testing.assert_allclose(out.loc[fitted, "I2_HET"], i2[fitted])
    v17 = out[out["SNPID"] == "v17"].iloc[0]  # all-zero effects: SE 0, Z undefined, I2 0
    assert v17["se_0"] == 0 and math.isnan(v17["Z"]) and v17["I2_HET"] == 0 and v17["Comments"] == ""


def test_sort_order_and_row_order_invariance():
    data = aligned_data(18)
    data.loc[4, "CHR"] = 2
    data.loc[4, "POS"] = 5
    base = _run(data)
    assert list(zip(base["CHR"], base["POS"])) == sorted(zip(base["CHR"], base["POS"]))
    for seed in (0, 1, 2):
        other = _run(data.sample(frac=1, random_state=seed))
        pd.testing.assert_frame_equal(base, other, check_exact=False, rtol=1e-10, atol=1e-14)


def test_accepts_object_with_data_and_empty_input():
    class Holder:
        pass

    h = Holder()
    h.data = aligned_data(18)
    assert len(_run(h)) == 18
    empty = _run(aligned_data(18).iloc[:0])
    assert empty is None or len(empty) == 0


# --- Comments, Effects, Nsample, EAF -------------------------------------------------------

def _table(k=6, n=20, seed=0, n_cols=True):
    rng = np.random.default_rng(seed)
    data = pd.DataFrame({"SNPID": [f"s{i}" for i in range(n)], "CHR": 1, "POS": np.arange(n) * 2_000_000 + 10})
    for s in range(1, k + 1):
        data[f"BETA_{s}"] = rng.normal(0, 0.05, n)
        data[f"SE_{s}"] = rng.uniform(0.02, 0.04, n)
        data[f"EAF_{s}"] = rng.uniform(0.1, 0.9, n)
        if n_cols:
            data[f"N_{s}"] = 1000 * s
    return data


def test_tv11_comments_and_unfitted_rows():
    data = _table()
    for s in range(1, 7):  # row 0: no study; row 1: 4 studies (< T+3 = 5)
        data.loc[0, f"BETA_{s}"] = np.nan
    for s in (1, 2):
        data.loc[1, f"SE_{s}"] = np.nan
    out = _run(data, use_genomic_control=False, use_gco=False).set_index("SNPID")
    assert out.loc["s0", "Comments"] == "NoValidStudies"
    assert out.loc["s0", "Effects"] == "??????" and out.loc["s0", "Nsample"] == 0
    assert math.isnan(out.loc["s0", "EAF"])
    assert out.loc["s1", "Comments"] == "SmallCohortCount" and out.loc["s1", "Ncohort"] == 4
    for c in ("beta_0", "se_0", "chisq_association", "ndf_association", "P-value_association", "lnBF"):
        assert math.isnan(out.loc["s1", c])
    assert (out.drop(index=["s0", "s1"])["Comments"] == "").all()


def test_too_few_studies_for_num_pcs_warns():
    data = _table(k=4)
    data.loc[0, [f"BETA_{s}" for s in range(1, 5)]] = np.nan
    log = Log(verbose=False)
    out = _run(data, num_pcs=2, log=log).set_index("SNPID")
    assert out.loc["s0", "Comments"] == "NoValidStudies"
    assert (out.drop(index="s0")["Comments"] == "SmallCohortCount").all()
    assert any(r["level"] == "warning" for r in log.records)


def test_no_ancestry_markers():
    out = _run(_table(), min_maf=0.49)
    assert (out["Comments"] == "NoAncestryMarkers").all()
    # T = 0 needs no markers
    out0 = _run(_table(), num_pcs=0, min_maf=0.49, use_genomic_control=False, use_gco=False)
    assert (out0["Comments"] == "").all()
    assert (out0["chisq_ancestry_het"] == 0).all() and out0["P-value_ancestry_het"].isna().all()
    assert (out0["ndf_ancestry_het"] == 0).all() and (out0["ndf_residual_het"] == 5).all()
    assert list(out0.columns[:2]) == ["beta_0", "se_0"]


def test_t0_matches_fixed_effect_meta_analysis():
    data = _table()
    out = _run(data, num_pcs=0, use_genomic_control=False, use_gco=False)
    b = data[[f"BETA_{s}" for s in range(1, 7)]].to_numpy()
    w = 1 / data[[f"SE_{s}" for s in range(1, 7)]].to_numpy() ** 2
    est = (w * b).sum(1) / w.sum(1)
    q = (w * (b - est[:, None]) ** 2).sum(1)
    np.testing.assert_allclose(out["beta_0"], est, rtol=1e-10)
    np.testing.assert_allclose(out["chisq_residual_het"], q, rtol=1e-9)
    np.testing.assert_allclose(out["se_0"], np.sqrt(1 / w.sum(1) * q / 5), rtol=1e-9)
    np.testing.assert_allclose(out["chisq_association"], w.sum(1) * est**2, rtol=1e-9)


def test_collinear_design():
    data = _table(n=30)
    # Studies 1-4 share frequencies at every marker, so they share axis coordinates.
    for s in (2, 3, 4):
        data[f"EAF_{s}"] = data["EAF_1"]
    row = 5
    data.loc[row, ["BETA_5", "BETA_6"]] = np.nan
    out = _run(data, num_pcs=1, use_genomic_control=False, use_gco=False).set_index("SNPID")
    assert out.loc[f"s{row}", "Comments"] == "collinear"
    assert math.isnan(out.loc[f"s{row}", "beta_0"])
    assert (out.drop(index=f"s{row}")["Comments"] == "").all()


def test_numerical_failure(monkeypatch):
    real = mm.meta_regression_fit

    def broken(beta, se, axes, **kw):
        res = real(beta, se, axes, **kw)
        res["coef"][0, 0] = np.inf
        return res

    monkeypatch.setattr(ad._mm, "meta_regression_fit", broken)
    out = _run(_table(), use_genomic_control=False, use_gco=False)
    assert (out["Comments"] == "NumericalFailure").sum() == 1
    assert out.loc[out["Comments"] == "NumericalFailure", "beta_0"].isna().all()


def test_tv12_nsample_eaf_effects():
    data = _table(k=4, n=8)
    data.loc[0, ["BETA_1", "EAF_1", "N_1"]] = [0.1, 0.2, 1000]
    data.loc[0, ["BETA_2", "EAF_2", "N_2"]] = [0.0, 0.5, 500]
    data.loc[0, ["BETA_3", "EAF_3", "N_3"]] = [-0.2, 0.3, np.nan]
    data.loc[0, "EAF_4"] = np.nan
    out = _run(data, num_pcs=0).set_index("SNPID")
    assert out.loc["s0", "Ncohort"] == 3 and out.loc["s0", "Nsample"] == 1500
    assert out.loc["s0", "EAF"] == pytest.approx(0.3, rel=1e-12)
    assert out.loc["s0", "Effects"] == "+0-?"
    no_n = _run(data.drop(columns=[f"N_{s}" for s in range(1, 5)]), num_pcs=0).set_index("SNPID")
    assert no_n.loc["s0", "Nsample"] == 0
    assert no_n.loc["s0", "EAF"] == pytest.approx(1 / 3, rel=1e-12)


def test_nullable_dtypes_and_invalid_values_are_missing():
    data = _table()
    data["BETA_1"] = data["BETA_1"].astype("Float64")
    data.loc[0, "BETA_1"] = pd.NA
    data.loc[1, "SE_2"] = 0.0
    data.loc[2, "EAF_3"] = 1.5
    out = _run(data, use_genomic_control=False, use_gco=False).set_index("SNPID")
    assert out.loc["s0", "Effects"][0] == "?"
    assert out.loc["s1", "Effects"][1] == "?"
    assert out.loc["s2", "Effects"][2] == "?"
    assert (out.loc[["s0", "s1", "s2"], "Ncohort"] == 5).all()


def test_noncontiguous_study_numbers():
    data = _table()
    data = data.rename(columns={c: c.replace("_6", "_10") for c in data.columns})
    out = _run(data, use_genomic_control=False, use_gco=False)
    assert (out["Effects"].str.len() == 6).all()
    assert (out["Comments"] == "").all()


# --- markers --------------------------------------------------------------------------------

def test_explicit_markers_equal_automatic_when_same_set():
    data = _table()
    auto = _run(data)
    listed = _run(data, selected_marker_snpids=list(data["SNPID"]))  # one variant per bin already
    pd.testing.assert_frame_equal(auto, listed)


def test_explicit_markers_skip_maf_filter_and_need_all_studies():
    data = _table()
    data.loc[3, "EAF_1"] = 0.001
    data.loc[4, "BETA_2"] = np.nan
    log = Log(verbose=False)
    a = _run(data, min_maf=0.49, selected_marker_snpids=["s3", "s4", "s5", "s6", "nope"], log=log)
    assert (a["Comments"] == "").sum() > 0
    b = _run(data, selected_marker_snpids=["s3", "s5", "s6"])
    np.testing.assert_allclose(a["chisq_residual_het"], b["chisq_residual_het"], equal_nan=True)
    assert any("absent" in r["message"] for r in log.records)


# --- usage errors ---------------------------------------------------------------------------

@pytest.mark.parametrize("kw", [
    {"num_pcs": -1}, {"num_pcs": 1.5}, {"num_pcs": True}, {"min_maf": 0.5}, {"min_maf": -0.1},
    {"min_maf": float("nan")}, {"min_maf": "0.1"},
])
def test_bad_parameters(kw):
    with pytest.raises(UsageError):
        _run(_table(), **kw)


def test_bad_inputs():
    with pytest.raises(UsageError):
        _run([1, 2, 3])
    with pytest.raises(UsageError, match="POS"):
        _run(_table().drop(columns="POS"))
    with pytest.raises(UsageError, match="EAF_3"):
        _run(_table().drop(columns="EAF_3"))
    with pytest.raises(UsageError):
        _run(_table()[["SNPID", "CHR", "POS"]])
    with pytest.raises(UsageError, match="SNPID"):
        _run(_table().drop(columns="SNPID"), selected_marker_snpids=["s1"])


def test_alias_calls_python_implementation():
    data = _table()
    pd.testing.assert_frame_equal(
        ad.meta_regress_mrmega(data, log=Log(verbose=False)), _run(data))

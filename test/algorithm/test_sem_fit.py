"""SEM fitting (GenomicSEM usermodel() port) against GenomicSEM 0.0.5 and lavaan 0.6-19."""
import numpy as np
import pytest
from _support import genomicsem_case as case

from gwaslab_agent.algorithm.sem.fit import (
    Ram,
    commonfactor_model,
    fit_dwls,
    sandwich,
    std_all,
    usermodel,
)
from gwaslab_agent.algorithm.sem.model import build

S = case.R_LDSC_S
V = case.R_LDSC_V
OBS = case.TRAITS
# lavaan stops at a relative tolerance: GenomicSEM's own fits of the same model ("one", "reg")
# differ by 5e-8 in the estimates and 6e-7 in chisq
TOL = {"rtol": 2e-6, "atol": 1e-7}


def _columns(rows):
    arr = np.array([[np.nan if v is None else v for v in r[3:]] for r in rows], dtype=float)
    return [r[:3] for r in rows], arr.T


@pytest.mark.parametrize("name", ["one", "reg", "ghost"])
def test_usermodel_matches_genomicsem(name):
    res = usermodel(S, V, OBS, case.R_SEM_MODELS[name])
    keys, (est, se, sg, sgse, sa) = _columns(case.R_SEM[name]["rows"])
    assert list(zip(res.lhs, res.op, res.rhs)) == keys
    np.testing.assert_allclose(res.est, est, **TOL)
    np.testing.assert_allclose(res.se, se, **TOL)
    np.testing.assert_allclose(res.std_genotype, sg, **TOL)
    np.testing.assert_allclose(res.std_genotype_se, sgse, **TOL)
    np.testing.assert_allclose(res.std_all, sa, **TOL)
    chisq, df, p, aic, cfi, srmr = case.R_SEM[name]["fit"]
    f = res.modelfit
    assert f["df"] == df
    np.testing.assert_allclose([f["chisq"], f["p_chisq"], f["AIC"], f["CFI"], f["SRMR"]],
                               [chisq, p, aic, cfi, srmr], rtol=5e-6)
    assert res.ok and res.converged and not res.warnings


def test_equality_constraint_se_is_constrained():
    res = usermodel(S, V, OBS, case.R_SEM_MODELS["eq"])
    _, (est, se, *_) = _columns(case.R_SEM["eq"]["rows"])
    np.testing.assert_allclose(res.est, est, **TOL)
    assert res.se[1] == res.se[2] < se[2] < se[1]  # one parameter: one, narrower, SE
    # GenomicSEM's SEs are the sandwich of the unconstrained model at the constrained estimate
    table = build(case.R_SEM_MODELS["eq"].replace("a*", ""), OBS)
    free = res.free & (np.array(res.op) != ":=")
    unconstrained = sandwich(Ram(table).jacobian(res.est[free]), 1 / np.diag(V), V)
    np.testing.assert_allclose(np.sqrt(np.diag(unconstrained)), se[:8], **TOL)
    np.testing.assert_allclose(res.modelfit["chisq"], case.R_SEM["eq"]["fit"][0], rtol=5e-6)


def test_commonfactor_is_the_one_factor_model():
    assert commonfactor_model(OBS) == case.R_SEM_MODELS["one"]


@pytest.mark.parametrize("name", sorted(case.LAVAAN_FITS))
def test_dwls_estimates_and_std_all_match_lavaan(name):
    model, _, rows, std = case.LAVAAN_FITS[name]
    table = build(model, OBS)
    ram = Ram(table)
    fit = fit_dwls(ram, S, 1 / np.diag(V))
    assert fit.converged
    est = np.array([fit.theta[r.index] if r.free else r.value for r in table.rows])
    np.testing.assert_allclose(est, [r[4] for r in rows], rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(std_all(ram, fit.theta), std, rtol=1e-5, atol=1e-6)


def test_saturated_model_has_no_fit_statistics():
    res = usermodel(S, V, OBS, "T3 + T4 ~ T1 + T2")
    assert res.ok and res.modelfit["df"] == 0 and np.isnan(res.modelfit["chisq"])
    assert any("saturated" in w for w in res.warnings)


def test_latent_correlation_above_one_gives_unstandardised_only():
    # GenomicSEM stops with "correlations among your latent variables ... greater than 1"
    res = usermodel(S, V, OBS, "F1 =~ T1 + T2\nF2 =~ T3 + T4")
    assert not res.ok and np.isnan(res.modelfit["chisq"]) and np.all(np.isnan(res.std_genotype))
    assert np.all(np.isfinite(res.se)) and res.free.all()
    # a bounded latent correlation makes it admissible
    ok = usermodel(S, V, OBS, "F1 =~ NA*T1 + T2\nF2 =~ NA*T3 + T4\nF1 ~~ 1*F1\nF2 ~~ 1*F2\nF1 ~~ r*F2\nr < 0.99")
    assert ok.ok and ok.est[ok.lhs.index("F1") + 4] == pytest.approx(0.99)


def test_traits_not_in_model_are_dropped():
    full = usermodel(S, V, OBS, "F1 =~ NA*T1 + T2 + T3\nF1 ~~ 1*F1")
    idx = [0, 1, 2]
    vidx = [n for n, (i, j) in enumerate([(i, j) for j in range(4) for i in range(j, 4)]) if i < 3]
    sub = usermodel(S[np.ix_(idx, idx)], V[np.ix_(vidx, vidx)], OBS[:3], "F1 =~ NA*T1 + T2 + T3\nF1 ~~ 1*F1")
    assert full.names == OBS[:3]
    np.testing.assert_allclose(full.est, sub.est)
    np.testing.assert_allclose(full.se, sub.se)


def test_non_positive_definite_s_is_smoothed():
    s = S.copy()
    s[0, 1] = s[1, 0] = 1.2 * np.sqrt(s[0, 0] * s[1, 1])  # rg > 1
    res = usermodel(s, V, OBS, case.R_SEM_MODELS["one"])
    assert res.smooth_s > 0 and any("smoothed" in w for w in res.warnings)
    assert np.isfinite(res.est).all()


@pytest.mark.parametrize("n", range(len(case.R_QFACTOR_MODELS)))
def test_q_factor_matches_genomicsem(n):
    # usermodel(Q_Factor = TRUE): every pair of correlated factors, in R's order; a pair fixed
    # to correlation 0 (model 4, F1 ~~ 0*F3) is left out; F2 with one indicator (model 3)
    s, v = case.qfactor_case()
    res = usermodel(s, v, case.QFACTOR_NAMES, case.R_QFACTOR_MODELS[n])
    assert [r[:2] for r in res.q_factor] == [r[:2] for r in case.R_QFACTOR[n]]
    assert [r[3] for r in res.q_factor] == [r[3] for r in case.R_QFACTOR[n]]
    np.testing.assert_allclose([r[2] for r in res.q_factor], [r[2] for r in case.R_QFACTOR[n]], rtol=1e-5)


def test_q_factor_by_hand_and_when_not_given():
    s, v = case.qfactor_case()
    res = usermodel(s, v, case.QFACTOR_NAMES, case.R_QFACTOR_MODELS[0])
    # F3 (E, X, Y) and F1 (A, B): residual covariances of the 3 x 2 block and their V rows
    pos = {n: i for i, n in enumerate(case.QFACTOR_NAMES)}
    vech = {p: k for k, p in enumerate((i, j) for j in range(7) for i in range(j, 7))}
    cells = [(pos[a], pos[b]) for b in "AB" for a in "EXY"]
    eta = np.array([(s - res.implied)[a, b] for a, b in cells])
    idx = [vech[(max(a, b), min(a, b))] for a, b in cells]
    f3_f1 = next(r for r in res.q_factor if r[:2] == ("F3", "F1"))
    assert f3_f1[2] == pytest.approx(eta @ np.linalg.solve(v[np.ix_(idx, idx)], eta), rel=1e-10)
    assert f3_f1[3] == 5
    # one factor: no pairs; latent correlation above 1 (inadmissible): none, as GenomicSEM
    assert usermodel(s, v, case.QFACTOR_NAMES, "F1 =~ A + B + C").q_factor == []
    s1, v1 = case.qtrait_case()
    bad = usermodel(s1, v1, case.QTRAIT_NAMES, "F1 =~ A + B + C\nF2 =~ D + E + X")
    assert not bad.ok and bad.q_factor == []

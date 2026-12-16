"""Multivariate GWAS (GenomicSEM sumstats/commonfactorGWAS/userGWAS port) against GenomicSEM 0.0.5."""
import numpy as np
import pytest
from _support import genomicsem_case as case

from gwaslab_agent.algorithm.sem.fit import Ram, fit_dwls
from gwaslab_agent.algorithm.sem.gwas import (
    BatchRam,
    analytic_gwas,
    commonfactor_gwas,
    convert_effects,
    fit_batch,
    snp_s,
    snp_v,
    snp_v_block,
    user_gwas,
)
from gwaslab_agent.algorithm.sem.model import build

LDSC = (case.R_LDSC_S, case.R_LDSC_V, case.R_LDSC_I)
MODEL = "F1 =~ NA*T1 + T2 + T3 + T4\nF1 ~~ 1*F1\nF1 ~ SNP"
# lavaan stops at a relative tolerance: estimates near 0 agree to ~1e-8 absolute
TOL = {"rtol": 1e-5, "atol": 1e-7}


@pytest.fixture(scope="module")
def inputs():
    g = case.simulate_gwas()
    var = 2 * g["maf"] * (1 - g["maf"])
    conv = [convert_effects(g["beta"][:, t], g["se"][:, t], g["p"][:, t], g["n"][:, t], var, kind)
            for t, kind in enumerate(case.GWAS_TYPES)]
    beta = np.array([c[0] for c in conv]).T
    se = np.array([c[1] for c in conv]).T
    keep = (g["maf"] >= 0.01) & np.isfinite(beta).all(axis=1)
    pick = np.isin(g["snp"][keep], case.R_GWAS_SNPS)
    return beta[keep][pick], se[keep][pick], var[keep][pick], g["snp"][keep][pick]


def test_convert_effects_matches_sumstats(inputs):
    beta, se, _, snps = inputs
    assert list(snps) == case.R_GWAS_SNPS
    ref = case.R_GWAS_SUMSTATS
    np.testing.assert_allclose(beta, ref[:, 0::2], rtol=1e-12)
    np.testing.assert_allclose(se, ref[:, 1::2], rtol=1e-12)
    b, s = convert_effects(np.array([0.0, 0.1]), np.array([0.1, 0.1]), np.array([1.0, 0.5]),
                           np.array([1e4, 1e4]), np.array([0.3, 0.3]), "continuous")
    assert np.isnan(b[0]) and np.isnan(s[0]) and np.isfinite(b[1])  # zero effects are dropped
    with pytest.raises(ValueError, match="trait kind"):
        convert_effects(b, s, b, b, b, "logistic")


def test_commonfactor_gwas_matches_genomicsem(inputs):
    beta, se, var, _ = inputs
    res = commonfactor_gwas(*LDSC, case.TRAITS, beta, se, var)
    i = res.row("F1", "~", "SNP")
    np.testing.assert_allclose(res.est[:, i], case.R_CF_GWAS[:, 0], **TOL)
    np.testing.assert_allclose(res.se[:, i], case.R_CF_GWAS[:, 1], rtol=1e-6)
    np.testing.assert_allclose(res.chisq, case.R_CF_GWAS[:, 2], rtol=1e-5)
    assert res.df == 3 and res.converged.all()


def test_analytic_gwas_two_factors_and_invalid_se():
    loadings = np.array([[1, 0], [0.7, 0], [0, 1], [0, 0.6]])
    factor_cov = np.array([[1, 0.2], [0.2, 1]])
    s = loadings @ factor_cov @ loadings.T + np.diag([0.4, 0.5, 0.6, 0.7])
    v = np.eye(10) * 0.01
    intercept = np.diag([0.9, 1.1, 1.2, 0.95])
    intercept[0, 1] = intercept[1, 0] = 0.15
    beta = np.array([[0.05, 0.03, -0.1, -0.05], [0.03, 0.02, 0.11, 0.06]])
    se = np.array([[0.01, 0.02, 0.03, 0.04], [0.01, 0.02, 0, 0.04]])
    model = ("F1 =~ 1*T1 + 0.7*T2; F2 =~ 1*T3 + 0.6*T4\n"
             "F1 ~~ 1*F1; F2 ~~ 1*F2; F1 ~~ 0.2*F2\nF2 + F1 ~ SNP")
    res = analytic_gwas(s, v, intercept, case.TRAITS, beta, se, model, batch_size=1)
    assert res.lhs == ["F2", "F1"] and res.df == 2

    sampling = intercept.copy()
    np.fill_diagonal(sampling, np.maximum(np.diag(sampling), 1))
    sampling *= np.outer(se[0], se[0])
    weights = np.diag(1 / np.diag(sampling))
    influence = np.linalg.solve(loadings.T @ weights @ loadings, loadings.T @ weights)
    effect = influence @ beta[0]
    residual = beta[0] - loadings @ effect
    q = residual @ np.linalg.solve(intercept * np.outer(se[0], se[0]), residual)
    np.testing.assert_allclose(res.est[0], effect[::-1])
    np.testing.assert_allclose(res.se[0], np.sqrt(np.diag(influence @ sampling @ influence.T))[::-1])
    np.testing.assert_allclose(res.chisq[0], q)
    assert res.converged.tolist() == [True, False] and np.isnan(res.chisq[1])


@pytest.mark.parametrize("name, ref", [("regression", case.R_GWAS_REGRESSION), ("second", case.R_GWAS_SECOND)])
def test_analytic_gwas_latent_paths_match_genomicsem_iterative(inputs, name, ref):
    beta, se, var, _ = inputs
    res = analytic_gwas(*LDSC, case.TRAITS, beta, se, case.PATH_MODELS[name])
    # the closed form drops the SNP terms of the factor covariances, which the iterative fit keeps
    for j in range(len(res.lhs)):
        np.testing.assert_allclose(res.est[:, j], ref[:, 2 * j], rtol=1e-4)
        np.testing.assert_allclose(res.se[:, j], ref[:, 2 * j + 1], rtol=1e-3)


@pytest.mark.parametrize("paths, design", [
    # F2 ~ .5*F1: a SNP effect on F1 also reaches T3 and T4
    ("F2 ~ F1\nF1 ~ SNP\nF2 ~ SNP", [[1, 0], [0.7, 0], [0.5, 1], [0.3, 0.6]]),
    # second-order factor: trait effects are the first-order loadings times the second-order ones
    ("H =~ 1*F1 + 0.8*F2\nH ~ SNP", [[1], [0.7], [0.8], [0.48]]),
])
def test_analytic_gwas_latent_paths_by_hand(paths, design):
    design = np.array(design, float)
    loadings = np.array([[1, 0], [0.7, 0], [0, 1], [0, 0.6]])
    total = np.linalg.inv(np.array([[1, 0], [-0.5, 1]])) if "F2 ~ F1" in paths else np.array([[1.0], [0.8]])
    factor_cov = total @ total.T if "F2 ~ F1" in paths else total @ total.T + np.diag([0.5, 0.5])
    s = loadings @ factor_cov @ loadings.T + np.diag([0.4, 0.5, 0.6, 0.7])
    beta = np.array([[0.05, 0.03, -0.1, -0.05]])
    se = np.array([[0.01, 0.02, 0.03, 0.04]])
    measurement = "F1 =~ 1*T1 + T2\nF2 =~ 1*T3 + T4\n"
    res = analytic_gwas(s, np.eye(10) * 0.01, np.eye(4), case.TRAITS, beta, se, measurement + paths)

    weights = np.diag(1 / se[0] ** 2)
    influence = np.linalg.solve(design.T @ weights @ design, design.T @ weights)
    effect = influence @ beta[0]
    residual = (beta[0] - design @ effect) / se[0]
    np.testing.assert_allclose(res.est[0], effect, rtol=1e-6)
    np.testing.assert_allclose(res.se[0], np.sqrt(np.diag(influence @ np.diag(se[0] ** 2) @ influence.T)), rtol=1e-6)
    np.testing.assert_allclose(res.chisq[0], residual @ residual, rtol=1e-6)
    assert res.df == 4 - design.shape[1]


def test_analytic_gwas_rejects_regressions_among_traits():
    with pytest.raises(ValueError, match="between latent variables"):
        analytic_gwas(*LDSC, case.TRAITS, np.zeros((1, 4)), np.ones((1, 4)),
                      "F1 =~ T1 + T2 + T3\nT4 ~ F1\nF1 ~ SNP")


def test_user_gwas_matches_genomicsem(inputs):
    beta, se, var, _ = inputs
    res = user_gwas(*LDSC, case.TRAITS, beta, se, var, MODEL, q_snp=True)
    i = res.row("F1", "~", "SNP")
    got = np.c_[res.est[:, i], res.se[:, i], res.q_snp["F1"][0], res.chisq]
    np.testing.assert_allclose(got, case.R_USER_GWAS, **TOL)
    assert res.df == 9 and res.q_snp["F1"][1] == 3
    # loadings fixed at the fit without SNP (usermodel "one")
    np.testing.assert_allclose(res.est[0, :4], [r[3] for r in case.R_SEM["one"]["rows"][:4]], rtol=2e-6)
    assert not res.free[:5].any()

    res = user_gwas(*LDSC, case.TRAITS, beta, se, var, MODEL + "\nT4 ~ SNP", q_snp=True)
    i, j = res.row("F1", "~", "SNP"), res.row("T4", "~", "SNP")
    got = np.c_[res.est[:, i], res.se[:, i], res.q_snp["F1"][0], res.chisq, res.est[:, j], res.se[:, j]]
    np.testing.assert_allclose(got, case.R_USER_GWAS_DIRECT, **TOL)


def test_user_gwas_free_measurement_matches_genomicsem(inputs):
    beta, se, var, snps = inputs
    assert snps[0] == "rsg1"  # the first SNP of the reference (which holds the first 10 kept)
    res = user_gwas(*LDSC, case.TRAITS, beta[:1], se[:1], var[:1], MODEL, fix_measurement=False)
    assert res.df == 5
    np.testing.assert_allclose(res.est[0], case.R_USER_GWAS_FREE[0], **TOL)
    ref_se = case.R_USER_GWAS_FREE_SE[0]
    np.testing.assert_allclose(np.nan_to_num(res.se[0], nan=-1), ref_se, rtol=1e-6)
    np.testing.assert_allclose(res.chisq[0], case.R_USER_GWAS_FREE_CHISQ[0], rtol=1e-5)


def test_batched_fit_equals_scalar_fits(inputs):
    beta, se, var, _ = inputs
    table = build(MODEL, ["SNP"] + case.TRAITS)
    s = snp_s(case.R_LDSC_S, beta, var)
    v = snp_v(case.R_LDSC_V, snp_v_block(se, case.R_LDSC_I, var))
    w = 1 / np.einsum("nii->ni", v)
    ram = Ram(table)
    one = fit_dwls(ram, s[0], w[0])
    theta, ok = fit_batch(BatchRam(ram), s, w, np.repeat(one.theta[None], len(s), axis=0))
    assert ok.all()
    for i in (0, 7, 29):
        np.testing.assert_allclose(theta[i], fit_dwls(ram, s[i], w[i]).theta, rtol=1e-7, atol=1e-10)


@pytest.mark.parametrize("delta", [-0.5, -1e-10, 1e-3])  # intercept matrix positive definite / nearly singular / not
def test_blockwise_v_matches_full_matrix(delta):
    from gwaslab_agent.algorithm.sem import gwas

    k, n = 4, 50
    rng = np.random.default_rng(1)
    i_ld = np.full((k, k), -(1 + delta) / (k - 1))  # smallest eigenvalue -delta
    np.fill_diagonal(i_ld, 1)
    var = rng.uniform(0.02, 0.5, n)
    se = 1 / np.sqrt(rng.uniform(5e4, 4e5, (n, k)) * var[:, None])
    v = snp_v(case.R_LDSC_V, snp_v_block(se, i_ld, var))
    v[0, 1, 2] = v[0, 2, 1] = 2 * np.sqrt(v[0, 1, 1] * v[0, 2, 2])  # the first SNP alone is indefinite
    eta = rng.normal(size=v.shape[:2]) * np.sqrt(np.einsum("nii->ni", v))

    v_full, smoothed_full = gwas._smooth_stack(v)
    v_new, smoothed, full = gwas._smooth_v(v, case.R_LDSC_V, k)
    np.testing.assert_array_equal(smoothed, smoothed_full)
    np.testing.assert_array_equal(v_new, v_full)
    assert smoothed[0] and (smoothed.all() if delta > 0 else not smoothed[1:].any())
    # only a clearly positive definite V takes the block route
    assert full.tolist() == ([True] + [False] * (n - 1) if delta == -0.5 else [True] * n)
    np.testing.assert_allclose(gwas._quad_solve_v(v_new, case.R_LDSC_V, eta, k, full),
                               gwas._quad_solve(v_full, eta), rtol=1e-9)


def test_snp_v_block_genomic_control():
    se = np.array([[0.01, 0.02]])
    i_ld = np.array([[1.2, 0.1], [0.1, 0.9]])  # the diagonal below 1 counts as 1
    var = np.array([0.5])
    std = snp_v_block(se, i_ld, var, "standard")[0]
    assert std[0, 0] == pytest.approx((0.01 * np.sqrt(1.2) * 0.5) ** 2)
    assert std[1, 1] == pytest.approx((0.02 * 0.5) ** 2)
    assert std[0, 1] == pytest.approx(0.01 * 0.02 * 0.1 * np.sqrt(1.2) * 0.25)
    assert snp_v_block(se, i_ld, var, "conserv")[0, 0, 0] == pytest.approx((0.01 * 1.2 * 0.5) ** 2)
    assert snp_v_block(se, i_ld, var, "none")[0, 0, 0] == pytest.approx((0.01 * 0.5) ** 2)


def test_commonfactor_gwas_warns_on_a_heywood_case(monkeypatch):
    # BBJ T2D, BMI and height (EAS LD scores): rg -0.28, -0.02, -0.04. One factor of three traits that
    # barely correlate has a negative factor variance; GenomicSEM stops with a singular matrix.
    from gwaslab_agent.algorithm.sem import gwas

    caps = []
    real = gwas.fit_dwls

    def spy(*a, **k):
        caps.append(k.get("max_nfev"))
        return real(*a, **k)

    monkeypatch.setattr(gwas, "fit_dwls", spy)
    s_ld = np.array([[0.17297, -0.05027, -0.00446], [-0.05027, 0.18661, -0.01181], [-0.00446, -0.01181, 0.40336]])
    v_ld = np.diag([1.25e-4, 4.5e-5, 4.0e-5, 5.7e-5, 3.0e-5, 3.4e-4])
    i_ld = np.array([[1.087, -0.019, 0.013], [-0.019, 1.061, -0.065], [0.013, -0.065, 1.152]])
    rng = np.random.default_rng(3)
    n = 40
    maf = rng.uniform(0.02, 0.5, n)
    se = np.column_stack([0.012 / np.sqrt(maf)] * 3) * 0.3
    beta = rng.normal(0, 1, (n, 3)) * se
    res = commonfactor_gwas(s_ld, v_ld, i_ld, ["T2D", "BMI", "HEIGHT"], beta, se, 2 * maf * (1 - maf))
    # SNPs the batch misses are refitted alone with a capped number of evaluations (was 5,000 each)
    assert caps.count(gwas._REFIT_NFEV) >= 1 and set(caps) <= {None, gwas._REFIT_NFEV}
    assert any("negative variance" in w and "F1" in w and "not identified" in w for w in res.warnings)
    assert res.negative_variance()[res.converged].mean() > 0.5

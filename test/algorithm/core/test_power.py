"""Unit tests for gwaslab_agent.algorithm.core.power helpers."""

from __future__ import annotations

import time

import numpy as np
import pytest
from scipy import optimize, special, stats

from gwaslab_agent.algorithm.core import power as ap
from gwaslab_agent.algorithm.core.power import PowerInputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.power import get_beta, get_beta_binary, get_power


def _oracle_quantitative(beta, eaf, n, alpha, var_y=1.0):
    """Two-sided Wald test: Z ~ N(sqrt(lambda), 1), lambda = 2 N p (1 - p) beta² / V_Y."""
    shift = np.sqrt(2 * n * eaf * (1 - eaf) * beta ** 2 / var_y)
    z = stats.norm.isf(alpha / 2)
    return stats.norm.sf(z - shift) + stats.norm.cdf(-z - shift)


def _oracle_additive_risk(rr, p, n_case, n_control, prevalence, alpha):
    """Skol et al. (2006) allele test under additive risk (2r - 1, r, 1), written out independently."""
    freq = np.array([p * p, 2 * p * (1 - p), (1 - p) ** 2])
    dosage = np.array([2, 1, 0])
    risk = np.array([2 * rr - 1, rr, 1.0])
    penetrance = prevalence * risk / (freq @ risk)
    p_case = (freq * dosage) @ penetrance / (2 * prevalence)
    p_control = (freq * dosage) @ (1 - penetrance) / (2 * (1 - prevalence))
    mean = (p_case - p_control) / np.sqrt(
        (p_case * (1 - p_case) / n_case + p_control * (1 - p_control) / n_control) / 2)
    z = stats.norm.isf(alpha / 2)
    return stats.norm.sf(z - mean) + stats.norm.cdf(-z - mean)


def test_oracle_quantitative_is_noncentral_chi_square():
    # A squared N(shift, 1) is chi²_1 with noncentrality shift².
    lam = 2 * 10000 * 0.3 * 0.7 * 0.2 ** 2
    expected = stats.ncx2.sf(stats.chi2.isf(5e-8, 1), 1, lam)
    assert _oracle_quantitative(0.2, 0.3, 10000, 5e-8) == pytest.approx(expected, rel=1e-12)


def test_power_page_examples_against_oracles():
    # statistical-power.md: quantitative 0.292989, case-control RR = 1.2 gives 0.809320.
    assert ap.power_quantitative(0.2, 0.5, 100, 0.05) == pytest.approx(
        _oracle_quantitative(0.2, 0.5, 100, 0.05), rel=1e-10)
    assert round(_oracle_quantitative(0.2, 0.5, 100, 0.05), 6) == 0.292989
    expected = _oracle_additive_risk(1.2, 0.3, 1000, 1000, 0.1, 0.05)
    assert round(expected, 6) == 0.809320
    assert ap.power_binary(1.2, 0.3, 1000, 1000, 0.1, 0.05) == pytest.approx(expected, rel=1e-10)


@pytest.mark.parametrize("genotype_or,prevalence", [(1.5, 0.3), (0.7, 0.15), (2.0, 0.05)])
def test_zhang_yu_route_against_oracle(genotype_or, prevalence):
    rr = genotype_or / (1 - prevalence + prevalence * genotype_or)
    assert ap.or_to_rr(genotype_or, prevalence) == pytest.approx(rr, rel=1e-12)
    params = dict(daf=0.2, ncase=2000, ncontrol=15000, prevalence=prevalence, sig_level=5e-8)
    expected = _oracle_additive_risk(rr, 0.2, 2000, 15000, prevalence, 5e-8)
    assert ap.power_binary(genotype_or=genotype_or, use_or_to_rr=True, **params) == pytest.approx(expected, rel=1e-10)
    expected = _oracle_additive_risk(genotype_or, 0.2, 2000, 15000, prevalence, 5e-8)
    assert ap.power_binary(genotype_or=genotype_or, use_or_to_rr=False, **params) == pytest.approx(expected, rel=1e-10)


def test_resolve_genotype_rr_or_equals_rr_when_no_conversion():
    rr = ap.resolve_genotype_rr(genotype_or=1.5, prevalence=0.15, use_or_to_rr=False)
    assert rr == pytest.approx(1.5)


def test_resolve_genotype_rr_zhang_yu_conversion():
    or_val = 2.0
    prev = 0.15
    rr = ap.resolve_genotype_rr(genotype_or=or_val, prevalence=prev, use_or_to_rr=True)
    assert rr == pytest.approx(ap.or_to_rr(or_val, prev))
    assert rr != pytest.approx(or_val)


def test_resolve_genotype_rr_from_beta():
    beta = 0.2
    rr = ap.resolve_genotype_rr(beta=beta, prevalence=0.15, use_or_to_rr=False)
    assert rr == pytest.approx(np.exp(beta))


def test_power_quantitative_smoke_and_monotonicity():
    p_low = ap.power_quantitative(beta=0.1, eaf=0.3, n=5000)
    p_high = ap.power_quantitative(beta=0.3, eaf=0.3, n=5000)
    assert 0.0 <= p_low <= 1.0
    assert p_high > p_low

    p_small_n = ap.power_quantitative(beta=0.2, eaf=0.3, n=2000)
    p_large_n = ap.power_quantitative(beta=0.2, eaf=0.3, n=20000)
    assert p_large_n > p_small_n


def test_power_binary_smoke_and_monotonicity():
    kwargs = dict(daf=0.2, ncase=2000, ncontrol=15000, prevalence=0.15)
    p_low = ap.power_binary(genotype_rr=1.1, **kwargs)
    p_high = ap.power_binary(genotype_rr=1.5, **kwargs)
    assert 0.0 <= p_low <= 1.0
    assert p_high > p_low


def test_power_contour_at_target_quantitative():
    grid, eafs, betas = ap.power_grid_quantitative(
        eaf_range=(0.0001, 0.5),
        beta_range=(0.0001, 3.0),
        n=10000,
        n_matrix=50,
    )
    contour = ap.power_contour_at_target(grid, eafs, betas, target_power=0.8)
    assert len(contour) > 0
    assert all(len(pair) == 2 for pair in contour)


def test_infer_maf_and_beta_ranges():
    maf_range = ap.infer_maf_range(0.001)
    assert maf_range[0] <= 1e-3
    assert maf_range[1] == 0.5

    assert ap.infer_beta_range(2.0) == (0.0001, 3.0)
    assert ap.infer_beta_range(4.0) == (0.0001, 4.0)


def test_get_power_quantitative_against_oracle():
    val = get_power(mode="q", beta=0.2, eaf=0.3, n=10000, log=Log(verbose=False))
    assert val == pytest.approx(_oracle_quantitative(0.2, 0.3, 10000, 5e-8), rel=1e-12)


def test_get_power_binary_routes_against_oracle():
    kwargs = dict(
        mode="b",
        beta=0.2,
        daf=0.2,
        ncase=2000,
        ncontrol=15000,
        prevalence=0.15,
        log=Log(verbose=False),
    )
    rr_zhang_yu = 1 / (0.15 + 0.85 * np.exp(-0.2))
    assert get_power(or_to_rr=False, **kwargs) == pytest.approx(
        _oracle_additive_risk(np.exp(0.2), 0.2, 2000, 15000, 0.15, 5e-8), rel=1e-10)
    assert get_power(or_to_rr=True, **kwargs) == pytest.approx(
        _oracle_additive_risk(rr_zhang_yu, 0.2, 2000, 15000, 0.15, 5e-8), rel=1e-10)


def test_get_beta_reaches_target_quantitative():
    table = get_beta(mode="q", t=0.8, n=10000, n_matrix=50, log=Log(verbose=False))
    assert table[0].iloc[[0, -1]].tolist() == pytest.approx([0.5, 0.0001])
    for eaf, beta in table.itertuples(index=False, name=None):
        assert ap.power_quantitative(beta, eaf, 10000) >= 0.8
        previous_beta = beta - (10 - 0.0001) / 49
        assert ap.power_quantitative(previous_beta, eaf, 10000) < 0.8


@pytest.mark.parametrize("approximation", [None, False, True])
def test_get_beta_reaches_target_binary(approximation):
    kwargs = dict(ncase=2000, ncontrol=15000, prevalence=0.15)
    table = get_beta_binary(t=0.8, n_matrix=50, log=Log(verbose=False),
                            or_to_rr=approximation, **kwargs)
    assert not table.empty
    for daf, beta in table.itertuples(index=False, name=None):
        assert ap.power_binary(beta=beta, daf=daf, use_or_to_rr=approximation, **kwargs) >= 0.8


def test_contour_uses_endpoints_and_ignores_nonfinite_cells():
    eafs = np.array([0.5, 0.3, 0.1])
    betas = np.array([-2.0, -1.0, 0.0, 1.0])
    grid = np.array([[0.8, np.nan, 0.4, 0.7],
                     [0.9, 0.7, np.inf, 0.8],
                     [np.nan, 0.4, 0.3, 0.6]])
    assert ap.power_contour_at_target(grid, eafs, betas, 0.8) == [(0.5, -2.0), (0.3, 1.0)]
    effects = ap.power_contour_effects(grid, betas, 0.8, interpolate=True)
    np.testing.assert_allclose(effects, [-2.0, 1.0, np.nan])


def test_get_beta_empty_preserves_columns():
    table = get_beta(t=0.99, n=10, beta_range=(0.0, 0.01), n_matrix=3, log=Log(verbose=False))
    assert table.empty
    assert table.columns.tolist() == [0, 1]


@pytest.mark.parametrize("approximation", [None, False, True])
def test_power_grid_binary_matches_scalar_power_binary(approximation):
    params = dict(ncase=2000, ncontrol=15000, prevalence=0.15, use_or_to_rr=approximation)
    grid, eafs, betas = ap.power_grid_binary(
        eaf_range=(0.0001, 0.5), beta_range=(-2.0, 3.0), n_matrix=6, **params,
    )
    for i, daf in enumerate(eafs):
        for j, beta in enumerate(betas):
            if np.isnan(grid[i, j]):
                with pytest.raises(PowerInputError, match="outside"):
                    ap.power_binary(beta=beta, daf=daf, **params)
            else:
                assert grid[i, j] == pytest.approx(ap.power_binary(beta=beta, daf=daf, **params))


@pytest.mark.parametrize("beta,prevalence", [(np.log(1.5), 0.3), (-0.5, 0.3), (1.0, 0.8), (8.0, 0.01)])
def test_binary_log_odds_against_independent_root_and_power(beta, prevalence):
    p, n_case, n_control, alpha = 0.1, 1000, 2000, 5e-8
    dosages = np.arange(3)
    frequencies = stats.binom.pmf(dosages, 2, p)
    intercept = optimize.brentq(
        lambda a: frequencies @ special.expit(a + beta * dosages) - prevalence, -50, 50,
    )
    penetrances = special.expit(intercept + beta * dosages)
    affected, _ = ap._log_odds_probabilities(beta, prevalence, ap._genotype_frequencies(p))
    np.testing.assert_allclose(affected, penetrances[::-1], rtol=1e-10)
    assert frequencies @ np.array(affected[::-1]) == pytest.approx(prevalence)
    p_case = frequencies @ (dosages * penetrances) / (2 * prevalence)
    p_control = frequencies @ (dosages * (1 - penetrances)) / (2 * (1 - prevalence))
    mean = (p_case - p_control) / np.sqrt(
        p_case * (1 - p_case) / (2 * n_case) + p_control * (1 - p_control) / (2 * n_control)
    )
    z = stats.norm.isf(alpha / 2)
    expected = stats.norm.sf(z, loc=mean) + stats.norm.cdf(-z, loc=mean)
    kwargs = dict(daf=p, ncase=n_case, ncontrol=n_control, prevalence=prevalence, sig_level=alpha)
    assert ap.power_binary(beta=beta, **kwargs) == pytest.approx(expected, rel=1e-10)
    assert ap.power_binary(genotype_or=np.exp(beta), **kwargs) == pytest.approx(expected, rel=1e-10)


def test_quantitative_and_binary_tail_probabilities():
    assert ap.power_quantitative(0.2, 0.5, 100, 0.05) == pytest.approx(0.29298893644798724)
    alpha = 1e-20
    assert ap.power_quantitative(0, 0.5, 100, alpha) == alpha
    assert ap.power_quantitative(0.01, 0.5, 100, alpha) > alpha
    assert ap.power_quantitative(1e10, 0.5, 100, alpha) == 1
    params = dict(daf=0.1, ncase=1000, ncontrol=2000, prevalence=0.3, sig_level=alpha)
    assert ap.power_binary(beta=0, **params) == alpha
    assert ap.power_binary(beta=0.01, **params) > alpha


@pytest.mark.parametrize("beta", [-1e100, 1e100])
def test_binary_log_odds_large_effect_still_calibrates_prevalence(beta):
    frequencies = ap._genotype_frequencies(0.1)
    affected, unaffected = ap._log_odds_probabilities(beta, 0.3, frequencies)
    assert np.dot(frequencies, affected) == pytest.approx(0.3, abs=1e-14)
    assert np.dot(frequencies, unaffected) == pytest.approx(0.7, abs=1e-14)
    assert all(0 <= d <= 1 for d in affected)


@pytest.mark.parametrize("param,value", [
    ("daf", 0), ("daf", 1), ("prevalence", 1), ("ncase", 0), ("ncontrol", np.inf),
    ("sig_level", 1), ("beta", np.nan), ("genotype_or", 0), ("genotype_rr", 0.4),
])
def test_binary_rejects_invalid_parameters(param, value):
    params = dict(beta=0.2, daf=0.1, ncase=1000, ncontrol=2000, prevalence=0.3)
    params[param] = value
    with pytest.raises(PowerInputError, match=param if param != "genotype_rr" else "outside"):
        ap.power_binary(**params)


def test_binary_rr_takes_precedence():
    params = dict(daf=0.1, ncase=1000, ncontrol=2000, prevalence=0.3)
    assert ap.power_binary(genotype_rr=1.2, genotype_or=0, **params) == ap.power_binary(1.2, **params)
    with pytest.raises(PowerInputError, match="outside"):
        ap.power_binary(genotype_rr=2.0, **dict(params, prevalence=0.6))


@pytest.mark.parametrize("param,value", [
    ("n_matrix", 1), ("n_matrix", 2.5), ("eaf_range", (0.5, 0.1)), ("beta_range", (0,)),
    ("n", None), ("phenotypic_variance", 0),
])
def test_quantitative_grid_validation(param, value):
    params = dict(eaf_range=(0.01, 0.5), beta_range=(-1.0, 1.0), n=1000)
    params[param] = value
    with pytest.raises(PowerInputError, match=param):
        ap.power_grid_quantitative(**params)


@pytest.mark.parametrize("target", [0, 1, np.nan])
def test_target_power_validation(target):
    with pytest.raises(PowerInputError, match="target_power"):
        ap.power_contour_at_target(np.ones((2, 2)), np.array([0.5, 0.1]), np.array([0, 1]), target)


def test_power_grid_binary_performance():
    start = time.perf_counter()
    ap.power_grid_binary(
        eaf_range=(0.0001, 0.5),
        beta_range=(0.0001, 3.0),
        ncase=2000,
        ncontrol=15000,
        prevalence=0.15,
    )
    elapsed = time.perf_counter() - start
    assert elapsed < 4.0, f"power_grid_binary(n_matrix=500) took {elapsed:.2f}s"

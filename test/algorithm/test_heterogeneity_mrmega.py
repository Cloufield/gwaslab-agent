"""Check the numerical building blocks of native MR-MEGA."""

from math import erfc, exp, pi, sqrt

import numpy as np
import pytest
from scipy.stats import chi2

from gwaslab_agent.algorithm.heterogeneity.mrmega import ancestry_axes, chi_square_p, genomic_control_lambda, weighted_regression


def test_mds_coordinates_recover_pairwise_frequency_distances():
    eaf = np.array([[.2, .3, .7, .4], [.1, .8, .9, .4], [.3, .4, .2, .3]])
    axes = ancestry_axes(eaf, 3)
    original = ((eaf[:, :, None] - eaf[:, None, :]) ** 2).mean(axis=0)
    embedded = ((axes[:, None, :] - axes[None, :, :]) ** 2).sum(axis=-1)
    np.testing.assert_allclose(embedded, original, atol=1e-14)


def test_weighted_regression_matches_independent_fit():
    design = np.column_stack([np.ones(5), [-2, -1, 0, 1, 2]])
    beta = np.array([[.1, .2, .1, .7, .9], [.2, .3, .1, .2, .8]])
    se = np.array([[.05, .1, .12, .2, .11], [.1, .15, .12, .1, .3]])
    fit = weighted_regression(beta, se, design)
    np.testing.assert_array_equal(fit.rows, [0, 1])
    for i, (values, errors) in enumerate(zip(beta, se)):
        weights = errors ** -2
        information = design.T @ (weights[:, None] * design)
        coefficients = np.linalg.solve(information, design.T @ (weights * values))
        residual = np.sum(weights * (values - design @ coefficients) ** 2)
        intercept_only = np.sum(weights * (values - np.average(values, weights=weights)) ** 2)
        np.testing.assert_allclose(fit.beta[i], coefficients)
        np.testing.assert_allclose(fit.se[i], np.sqrt(residual / 3 * np.diag(np.linalg.inv(information))))
        assert fit.association[i] == pytest.approx(np.sum(weights * values ** 2) - residual)
        assert fit.ancestry[i] == pytest.approx(intercept_only - residual)
        assert fit.residual[i] == pytest.approx(residual)


@pytest.mark.parametrize("statistics,order_statistic", [([4., 1., 2.], 1.), ([2., 0., 4., 6.], 3.)])
def test_v02_gc_order_statistic(statistics, order_statistic):
    assert genomic_control_lambda(np.array(statistics), 2) == pytest.approx(order_statistic / chi2.ppf(.5, 2))


@pytest.mark.parametrize("statistics", [[], [1.], [0., 0.], [np.inf, np.inf]])
def test_undefined_gc_factor(statistics):
    assert np.isnan(genomic_control_lambda(np.array(statistics)))


def test_chi_square_upper_tail_keeps_strong_signals():
    half = np.array([20., 35., 50., 500., 700.])
    expected = [erfc(sqrt(x)) + 2 * sqrt(x / pi) * exp(-x) for x in half]
    np.testing.assert_allclose(chi_square_p(2 * half, 3), expected, rtol=5e-13, atol=0)
    np.testing.assert_allclose(chi_square_p(2 * half, 2), np.exp(-half), rtol=5e-13, atol=0)


def test_page_example_exact_line():
    # mr-mega.md: axis [-1, 0, 1], effects [0.1, 0.2, 0.3], equal SE 0.1 (weight 100).
    # The line 0.2 + 0.1 x fits exactly, so the residual and coefficient SEs are 0;
    # association = sum w b² = 100 * 0.14 and ancestry = sum w (b - 0.2)² = 100 * 0.02.
    design = np.column_stack([np.ones(3), [-1.0, 0.0, 1.0]])
    fit = weighted_regression(np.array([[0.1, 0.2, 0.3]]), np.full((1, 3), 0.1), design)
    np.testing.assert_allclose(fit.beta[0], [0.20, 0.10], rtol=1e-12)
    np.testing.assert_allclose(fit.se[0], [0.0, 0.0], atol=1e-12)
    assert fit.residual[0] == pytest.approx(0.0, abs=1e-24)
    assert fit.association[0] == pytest.approx(14.0, rel=1e-12)
    assert fit.ancestry[0] == pytest.approx(2.0, rel=1e-12)


def test_weighted_regression_matches_statsmodels_wls():
    sm = pytest.importorskip("statsmodels.api")
    design = np.column_stack([np.ones(6), [-1.5, -0.4, 0.0, 0.3, 1.1, 2.0], [0.2, -0.3, 0.5, -0.1, 0.4, -0.6]])
    beta = np.array([0.12, 0.18, 0.25, 0.22, 0.31, 0.40])
    se = np.array([0.05, 0.08, 0.06, 0.1, 0.07, 0.09])
    fit = weighted_regression(beta[None, :], se[None, :], design)
    ref = sm.WLS(beta, design, weights=se ** -2).fit()
    np.testing.assert_allclose(fit.beta[0], ref.params, rtol=1e-10)
    np.testing.assert_allclose(fit.se[0], ref.bse, rtol=1e-10)
    assert fit.residual[0] == pytest.approx(ref.ssr, rel=1e-10)

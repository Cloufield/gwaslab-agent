"""Numerical tests for the core MR estimators and Steiger calculations."""

import numpy as np
import pytest
from scipy.stats import norm

from _support.two_sample_mr_case import mr_reference  # noqa: F401 — pytest fixture

from gwaslab_agent.algorithm.core.two_sample_mr import (
    _bootstrap_ratio_se,
    _delta_ratio_se,
    mr_r2_from_bsen,
    mr_r2_from_pn,
    mr_steiger,
    mr_wald_ratios,
)


def test_bootstrap_se_matches_r_with_fixed_draws(mr_reference):
    values = mr_reference["input"]
    se = _delta_ratio_se(*(np.array([row[col] for row in values]) for col in
                          ("beta.exposure", "beta.outcome", "se.exposure", "se.outcome")))
    weights = se ** -2
    weights /= weights.sum()
    boot = mr_reference["bootstrap"]
    median_draws, mode_draws = map(np.asarray, (boot["median_draws"], boot["mode_draws"]))
    assert _bootstrap_ratio_se(median_draws, weights, mode=False) == pytest.approx(boot["median_se"], abs=1e-12)
    assert _bootstrap_ratio_se(mode_draws, weights, mode=True) == pytest.approx(boot["weighted_mode_se"], abs=1e-12)
    assert _bootstrap_ratio_se(mode_draws, np.ones(len(values)) / len(values), mode=True) == pytest.approx(
        boot["simple_mode_se"], abs=1e-12)


@pytest.mark.parametrize("role", ["exposure", "outcome"])
def test_quantitative_per_snp_r2_matches_r(mr_reference, role):
    beta, se, n = ([row[f"{col}.{role}"] for row in mr_reference["input"]]
                   for col in ("beta", "se", "samplesize"))
    np.testing.assert_allclose(mr_r2_from_bsen(beta, se, n), mr_reference["snp_r2"][role], rtol=1e-10, atol=0)


def test_quantitative_per_snp_r2_propagates_invalid_inputs():
    result = mr_r2_from_bsen([0.02] * 4, [0.01, np.nan, 0, 0.01], [5000, 5000, 5000, 2])
    np.testing.assert_allclose(result, [4 / 5002, np.nan, np.nan, np.nan])


def test_steiger_pn_fallback_matches_r(mr_reference):
    p, n, r2 = ([row[col] for row in mr_reference["pn"]] for col in ("p", "n", "r2"))
    np.testing.assert_allclose(mr_r2_from_pn(p, n), r2, rtol=1e-9, atol=1e-16)


@pytest.mark.parametrize("x,y,expected_direction,expected_p", [
    ([0.5, 0.5], [0.1, 0.2], True, 0),
    ([0.1, 0.2], [0.5, 0.5], False, 0),
    ([0.5, 0.5], [0.75, 0.25], False, np.nan),
    ([0.5, 0.75], [0.1, 0.2], None, np.nan),
])
def test_steiger_aggregate_r2_boundaries(x, y, expected_direction, expected_p):
    r2_x, r2_y, forward, p = mr_steiger(x, y, [20_000, 22_000], [19_000, 20_000])
    assert r2_x == sum(x) and r2_y == sum(y)
    assert forward is expected_direction
    assert (np.isnan(p) if np.isnan(expected_p) else p == expected_p)


def test_steiger_does_not_sum_partial_r2():
    x, y, forward, p = mr_steiger([0.25, np.nan], [0.1, 0.2], [80, 80], [80, 80])
    assert np.isnan(x) and y == pytest.approx(0.3)
    assert forward is None and np.isnan(p)


@pytest.mark.parametrize("sign", [1, -1])
def test_wald_ratio_page_example_and_allele_reversal(sign):
    # two-sample-mr.md: -0.20 / 0.50 = -0.40, SE 0.04 / 0.50 = 0.08, P = 2 Phi(-5).
    beta, se, p = mr_wald_ratios([sign * 0.5], [sign * -0.2], [0.04])
    assert beta[0] == pytest.approx(-0.40, rel=1e-12)
    assert se[0] == pytest.approx(0.08, rel=1e-12)
    assert p[0] == pytest.approx(2 * norm.sf(5), rel=1e-12)
    assert p[0] == pytest.approx(5.7330e-7, rel=1e-4)

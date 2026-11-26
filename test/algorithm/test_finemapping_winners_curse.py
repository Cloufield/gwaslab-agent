"""Winner's curse correction (docs_build/calculations/winners-curse.md).

The oracle is the conditional mean of a normal estimate given |Z| > c, written with
``scipy.stats.truncnorm`` and inverted by an independent ``brentq`` solve.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import optimize, stats

from gwaslab_agent.algorithm.finemapping.winners_curse import winners_curse_correct


def _conditional_mean(mu, se, alpha):
    c = np.sqrt(stats.chi2.isf(alpha, 1))
    z = mu / se
    p_low, p_high = stats.norm.cdf(-c - z), stats.norm.sf(c - z)
    low = stats.truncnorm(-np.inf, -c - z, loc=mu, scale=se).mean()
    high = stats.truncnorm(c - z, np.inf, loc=mu, scale=se).mean()
    return (p_low * low + p_high * high) / (p_low + p_high)


def _oracle(beta, se, alpha=5e-8):
    lo, hi = sorted((0.0, beta))
    return optimize.brentq(lambda mu: _conditional_mean(mu, se, alpha) - beta, lo, hi, xtol=1e-14)


def test_page_example():
    expected = _oracle(0.30, 0.05)
    assert round(expected, 6) == 0.228284
    assert winners_curse_correct(0.30, 0.05) == pytest.approx(expected, rel=1e-8)
    assert winners_curse_correct(-0.30, 0.05) == pytest.approx(-expected, rel=1e-8)


@pytest.mark.parametrize("beta,se", [(0.4, 0.05), (0.2, 0.03), (-0.5, 0.1)])
def test_against_truncated_normal_oracle(beta, se):
    assert winners_curse_correct(beta, se) == pytest.approx(_oracle(beta, se), rel=1e-8)


def test_scalar_and_array_arguments_broadcast():
    expected = [_oracle(0.3, 0.05), _oracle(0.4, 0.05)]
    np.testing.assert_allclose(winners_curse_correct(np.array([0.3, 0.4]), 0.05), expected, rtol=1e-8)
    np.testing.assert_allclose(winners_curse_correct(0.3, np.array([0.05, 0.05])), [expected[0]] * 2, rtol=1e-8)
    np.testing.assert_allclose(winners_curse_correct([0.3, 0.4], [0.05, 0.05]), expected, rtol=1e-8)
    assert isinstance(winners_curse_correct(0.3, 0.05), float)


def test_tiny_sig_level_raises():
    # 1 - 1e-20 rounds to 1 in float64, so the cutoff is infinite and the solver fails.
    with np.errstate(invalid="ignore"), pytest.raises(ValueError):
        winners_curse_correct(0.30, 0.05, sig_level=1e-20)

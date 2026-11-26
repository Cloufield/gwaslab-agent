"""Liability-scale factor of the case-control simulator against the liability threshold model."""

import numpy as np
import pytest

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.ops.simulate_ld import _binary_liability_mu_scale


@pytest.mark.parametrize("K, expected", [(0.5, 0.798), (0.1, 0.975), (0.01, 1.346)])
def test_liability_factor_is_phi_over_2k1mk(K, expected):
    """phi(t_K) / (2K(1-K)), hand values: phi(0)/0.5, phi(1.2816)/0.18, phi(2.3263)/0.0198."""
    assert _binary_liability_mu_scale(1, 1, prevalence=K) == pytest.approx(expected, abs=1e-3)


def test_liability_factor_defaults_to_case_fraction():
    assert _binary_liability_mu_scale(1000, 9000) == pytest.approx(_binary_liability_mu_scale(1, 1, 0.1))
    with pytest.raises(UsageError):
        _binary_liability_mu_scale(10, 10, prevalence=0.0)


def test_liability_factor_matches_individual_level_threshold_model():
    """Simulate liabilities, threshold at prevalence K and regress case status on genotype.

    The mean regression Z over replicates equals sqrt(N_eff) * b * phi(t_K) / (2K(1-K)) within
    4 standard errors (K = 0.1: expected 2.48; the previous sqrt(K(1-K)/phi) factor gave 1.82).
    """
    from scipy.stats import norm

    rng = np.random.default_rng(0)
    K, b, n, reps = 0.1, 0.03, 20_000, 150
    t = norm.isf(K)
    x = rng.standard_normal((reps, n))
    y = (b * x + np.sqrt(1 - b * b) * rng.standard_normal((reps, n)) > t).astype(float)
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    sxx = (xc * xc).sum(axis=1)
    bhat = (xc * yc).sum(axis=1) / sxx
    resid = yc - bhat[:, None] * xc
    z = bhat / np.sqrt((resid * resid).sum(axis=1) / (n - 2) / sxx)
    n_case = y.sum(axis=1).mean()
    n_eff = 4 / (1 / n_case + 1 / (n - n_case))
    expected = np.sqrt(n_eff) * b * _binary_liability_mu_scale(int(n_case), int(n - n_case), prevalence=K)
    assert abs(z.mean() - expected) < 4 * z.std(ddof=1) / np.sqrt(reps)

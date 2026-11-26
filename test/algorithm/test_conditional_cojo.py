"""Verify COJO cross-products against small direct linear algebra calculations."""

import numpy as np
from scipy.stats import norm

from gwaslab_agent.algorithm.conditional.cojo import (
    CojoStatistics,
    conditional_cojo,
    fit_cojo,
)


def test_conditional_and_joint_effects_from_weighted_covariance():
    stats = CojoStatistics(np.array([0.2, -0.1, 0.32]), np.ones(3), np.array([100., 120., 80.]),
                           np.array([0.4, 0.5, 0.42]), np.array([0.3, 0.6, 0.35]), 1.5)
    selected = np.array([0, 1])
    covariance = np.array([[0.3, 0.1], [0.1, 0.6]])
    model = fit_cojo(stats, selected, covariance, 0.9)
    off_diagonal = 0.1 * 100 * np.sqrt(0.4 * 0.5 / (0.3 * 0.6))
    study_covariance = np.array([[40, off_diagonal], [off_diagonal, 60]])
    rhs = np.array([8., -6.])
    expected_joint = np.linalg.solve(study_covariance, rhs)
    expected_se = np.sqrt(1.5 * np.diag(np.linalg.inv(study_covariance)))
    np.testing.assert_allclose(model.beta_joint, expected_joint)
    np.testing.assert_allclose(model.se_joint, expected_se)

    candidate = np.array([2])
    cross = np.array([[0.05, -0.10]])
    scaled = np.array([0.05 * 80 * np.sqrt(0.42 * 0.4 / (0.35 * 0.3)),
                       -0.10 * 80 * np.sqrt(0.42 * 0.5 / (0.35 * 0.6))])
    beta = 0.32 - scaled @ expected_joint / (0.42 * 80)
    se = np.sqrt(1.5 / (0.42 * 80))
    np.testing.assert_allclose(conditional_cojo(stats, model, candidate, cross, 0.9),
                               [[beta, se, 2 * norm.sf(abs(beta / se))]])

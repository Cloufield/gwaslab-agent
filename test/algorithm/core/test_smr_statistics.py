"""Analytical and allele-orientation tests of the SMR/HEIDI numerical core."""

import numpy as np
from scipy.stats import chi2

from gwaslab_agent.algorithm.core.smr_statistics import _weighted_chi2_sf, heidi_candidates, heidi_p, heidi_prune, smr_wald


def test_smr_wald_uses_both_standard_errors():
    effect, se, p = smr_wald(0.5, 0.08, -0.2, 0.04)
    expected_se = np.sqrt(0.04**2 / 0.5**2 + 0.2**2 * 0.08**2 / 0.5**4)
    np.testing.assert_allclose([effect, se, p], [-0.4, expected_se, chi2.sf((0.4 / expected_se)**2, 1)])


def test_heidi_pruning_and_candidate_cap():
    z = np.array([5, 12, -8, 4, 2, 9])
    np.testing.assert_array_equal(heidi_candidates(z, 0.0015654, 6), [0, 1, 2, 3, 5])
    np.testing.assert_array_equal(heidi_candidates(z, 0.0015654, 3), [1, 5, 2])
    ld = np.array([[1, .96, .98, .2], [.96, 1, .91, -.97], [.98, .91, 1, .2], [.2, -.97, .2, 1]])
    np.testing.assert_array_equal(heidi_prune(ld, 0.9), [2, 3])


def test_heidi_is_invariant_to_reversing_a_coded_allele():
    ld = np.array([[1, .4, -.6, .4], [.4, 1, -.24, .16], [-.6, -.24, 1, -.24], [.4, .16, -.24, 1]])
    bx, sx = np.array([.5, .3, -.28, .2]), np.full(4, .03)
    sy = np.full(4, .02)
    assert heidi_p(bx, sx, 0.5 * bx, sy, ld, anchor=0) == 1
    by = np.array([.25, .1, -.33, .4])
    direction = np.array([1, 1, -1, 1])
    p = heidi_p(bx, sx, by, sy, ld, anchor=0)
    assert 0 < p < 0.05
    np.testing.assert_allclose(p, heidi_p(bx * direction, sx, by * direction, sy,
                                         ld * direction[:, None] * direction, anchor=0), rtol=1e-12)


def test_weighted_chi_square_near_mean_uses_moment_match():
    assert np.isclose(_weighted_chi2_sf(3, np.ones(3)), chi2.sf(3, 3))
    assert np.isnan(_weighted_chi2_sf(float("inf"), np.ones(3)))

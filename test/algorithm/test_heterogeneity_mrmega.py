"""Correctness of ``algorithm/heterogeneity/mrmega`` (clean-room MR-MEGA numerics, L0).

Test vectors follow development/cleanroom/mrmega/SPEC.md §4, updated for the readings adopted
in §6 (distance used as a squared Euclidean distance in classical MDS; coefficient SEs scaled
by the residual mean square). Oracles are hand algebra, ``numpy.linalg.lstsq`` on the
weight-scaled system, and PCA of the centred frequency matrix (equivalent to classical MDS of
squared Euclidean distances).
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.stats import chi2

from gwaslab_agent.algorithm.heterogeneity import mrmega as mm

TV4_EAF = np.array([
    [.10, .20, .30, .40],
    [.12, .22, .28, .45],
    [.30, .10, .50, .20],
    [.35, .12, .55, .15],
    [.60, .40, .10, .30],
]).T  # (markers, studies)


def _wls_oracle(beta, se, axes):
    """Weighted fit with numpy.linalg.lstsq; returns coef, scaled se, and the three statistics."""
    k = len(beta)
    a = np.column_stack([np.ones(k), axes])
    sw = 1 / np.asarray(se)
    coef, *_ = np.linalg.lstsq(a * sw[:, None], beta * sw, rcond=None)
    rss = float(np.sum(((beta - a @ coef) * sw) ** 2))
    w = sw**2
    q = float(np.sum(w * (beta - np.sum(w * beta) / np.sum(w)) ** 2))
    null = float(np.sum(w * beta**2))
    cov = np.linalg.inv((a * w[:, None]).T @ a)
    dfr = k - a.shape[1]
    return coef, np.sqrt(np.diag(cov) * rss / dfr), null - rss, q - rss, rss


# --- distance and MDS ---------------------------------------------------------------------

def test_tv1_distance_by_hand():
    eaf = np.array([[0.1, 0.3, 0.1], [0.5, 0.5, 0.9]])
    d = mm.eaf_distance_matrix(eaf)
    assert d[0, 1] == pytest.approx(0.02, rel=1e-12)
    assert d[0, 2] == pytest.approx(0.08, rel=1e-12)
    assert d[1, 2] == pytest.approx(0.10, rel=1e-12)
    np.testing.assert_allclose(d, d.T)
    np.testing.assert_allclose(np.diag(d), 0)


def test_tv4_distance_values():
    d = mm.eaf_distance_matrix(TV4_EAF)
    expected = {(0, 1): .000925, (0, 2): .0325, (0, 3): .048475, (0, 4): .085, (1, 2): .039425,
                (1, 3): .05645, (1, 4): .079425, (2, 3): .001975, (2, 4): .0875, (3, 4): .091475}
    for (i, j), v in expected.items():
        assert d[i, j] == pytest.approx(v, rel=1e-10)


def test_tv3_two_studies_by_hand():
    """D=[[0,d],[d,0]] as squared distance: lambda1=d/2, x=(sqrt(d)/2, -sqrt(d)/2)."""
    d = 0.04
    axes, lam = mm.mds_axes(np.array([[0, d], [d, 0]]), 1)
    assert lam[0] == pytest.approx(d / 2, rel=1e-12)
    np.testing.assert_allclose(axes[:, 0], [0.1, -0.1], rtol=1e-12)


def test_tv4_mds_matches_pca_of_centred_frequencies():
    axes, lam = mm.mds_axes(mm.eaf_distance_matrix(TV4_EAF), 2)
    m = TV4_EAF.shape[0]
    centred = (TV4_EAF.T - TV4_EAF.T.mean(axis=0)) / math.sqrt(m)
    u, s, _ = np.linalg.svd(centred, full_matrices=False)
    scores = u[:, :2] * s[:2]
    np.testing.assert_allclose(lam[:2], s[:2] ** 2, rtol=1e-10)
    np.testing.assert_allclose(np.abs(axes), np.abs(scores), rtol=1e-9, atol=1e-14)
    np.testing.assert_allclose(axes.sum(axis=0), 0, atol=1e-14)
    for t in range(2):
        lead = np.argmax(np.abs(axes[:, t]))
        assert axes[lead, t] > 0


def test_mds_degenerate_axis_has_zero_eigenvalue():
    eaf = np.array([[0.1, 0.2, 0.3, 0.4]])  # one marker: points on a line
    axes, lam = mm.mds_axes(mm.eaf_distance_matrix(eaf), 2)
    assert lam[1] <= 1e-12 * lam[0]
    np.testing.assert_allclose(axes[:, 1], 0, atol=1e-8)


def test_mds_rejects_bad_input():
    with pytest.raises(ValueError):
        mm.mds_axes(np.zeros((2, 3)), 1)
    with pytest.raises(ValueError):
        mm.mds_axes(np.zeros((2, 2)), 3)


# --- weighted regression -------------------------------------------------------------------

def test_tv5_equal_weights_by_hand():
    fit = mm.meta_regression_fit(np.array([[0.1, 0.2, 0.3, 0.5]]), np.full((1, 4), 0.1),
                                 np.array([[-1.0], [-1.0], [1.0], [1.0]]))
    np.testing.assert_allclose(fit["coef"][0], [0.275, 0.125], rtol=1e-12)
    # unscaled 0.05, times sqrt(RSS/df) = sqrt(2.5/2)
    np.testing.assert_allclose(fit["se"][0], [0.05 * math.sqrt(1.25)] * 2, rtol=1e-12)
    assert fit["chisq_association"][0] == pytest.approx(36.5, rel=1e-12)
    assert fit["chisq_ancestry_het"][0] == pytest.approx(6.25, rel=1e-12)
    assert fit["chisq_residual_het"][0] == pytest.approx(2.5, rel=1e-12)
    assert not fit["collinear"][0]
    p = mm.chisq_pvalue(np.array([36.5, 6.25, 2.5]), np.array([2, 1, 2]))
    np.testing.assert_allclose(p, [math.exp(-18.25), 0.012419330651552, math.exp(-1.25)], rtol=1e-11)
    assert mm.mrmega_lnbf(np.array([36.5]), 1, np.array([4]))[0] == pytest.approx(16.863705638880, rel=1e-12)


def test_tv6_unequal_weights_against_lstsq_and_invariance():
    axes, _ = mm.mds_axes(mm.eaf_distance_matrix(TV4_EAF), 2)
    b = np.array([0.05, 0.08, 0.20, 0.25, -0.02])
    s = np.array([0.02, 0.03, 0.04, 0.05, 0.03])
    fit = mm.meta_regression_fit(b[None], s[None], axes)
    coef, se, assoc, anc, res = _wls_oracle(b, s, axes)
    np.testing.assert_allclose(fit["coef"][0], coef, rtol=1e-9)
    np.testing.assert_allclose(fit["se"][0], se, rtol=1e-9)
    assert fit["chisq_association"][0] == pytest.approx(assoc, rel=1e-9)
    assert fit["chisq_ancestry_het"][0] == pytest.approx(anc, rel=1e-9)
    assert fit["chisq_residual_het"][0] == pytest.approx(res, rel=1e-9)
    # Statistics, intercept and its SE are invariant to rescaling and flipping the axes.
    scaled = mm.meta_regression_fit(b[None], s[None], axes * np.array([-3.0, 0.5]))
    for key in ("chisq_association", "chisq_ancestry_het", "chisq_residual_het"):
        assert scaled[key][0] == pytest.approx(fit[key][0], rel=1e-9)
    assert scaled["coef"][0, 0] == pytest.approx(fit["coef"][0, 0], rel=1e-9)
    assert scaled["se"][0, 0] == pytest.approx(fit["se"][0, 0], rel=1e-9)
    np.testing.assert_allclose(scaled["coef"][0, 1:], fit["coef"][0, 1:] / np.array([-3.0, 0.5]), rtol=1e-9)
    # Ancestry + residual = Cochran's Q.
    w = 1 / s**2
    q = np.sum(w * (b - np.sum(w * b) / w.sum()) ** 2)
    assert fit["chisq_ancestry_het"][0] + fit["chisq_residual_het"][0] == pytest.approx(q, rel=1e-10)


def test_batched_fit_equals_one_at_a_time():
    rng = np.random.default_rng(7)
    axes = rng.normal(size=(6, 2))
    b = rng.normal(0, 0.1, (50, 6))
    s = rng.uniform(0.02, 0.05, (50, 6))
    fit = mm.meta_regression_fit(b, s, axes)
    for i in (0, 17, 49):
        coef, se, assoc, anc, res = _wls_oracle(b[i], s[i], axes)
        np.testing.assert_allclose(fit["coef"][i], coef, rtol=1e-9)
        np.testing.assert_allclose(fit["se"][i], se, rtol=1e-9)
        assert fit["chisq_residual_het"][i] == pytest.approx(res, rel=1e-9)
        assert fit["chisq_association"][i] == pytest.approx(assoc, rel=1e-9)
        assert fit["chisq_ancestry_het"][i] == pytest.approx(anc, rel=1e-8)


def test_zero_effects_give_zero_statistics_and_se():
    fit = mm.meta_regression_fit(np.zeros((1, 5)), np.full((1, 5), 0.03), np.arange(10.0).reshape(5, 2) ** [1, 2])
    np.testing.assert_allclose(fit["coef"][0], 0, atol=1e-15)
    np.testing.assert_allclose(fit["se"][0], 0, atol=1e-15)
    assert fit["chisq_association"][0] == 0


def test_tv10_rank_deficiency_flags_collinear():
    axes = np.full((4, 1), 0.2)
    fit = mm.meta_regression_fit(np.array([[0.1, 0.2, 0.0, -0.1], [1, 2, 3, 4.0]]),
                                 np.array([[0.1, 0.2, 0.3, 0.4], [1, 1, 1, 1.0]]), axes)
    assert fit["collinear"].all()
    assert np.isnan(fit["coef"]).all() and np.isnan(fit["chisq_association"]).all()


# --- genomic control, P values, lnBF -------------------------------------------------------

def test_tv7_input_genomic_control():
    lam = mm.genomic_control_lambda(np.array([0.5, 1, 1.5, 2, 3]) ** 2, df=1)
    assert lam == pytest.approx(4.945746011214906, rel=1e-12)
    assert 0.1 * math.sqrt(lam) == pytest.approx(0.2223903327758, rel=1e-11)
    assert mm.genomic_control_lambda(np.array([0.1, 0.2, 0.6]) ** 2) == pytest.approx(0.0879243735327, rel=1e-10)
    assert mm.CHISQ1_MEDIAN == pytest.approx(chi2.ppf(0.5, 1), rel=1e-14)
    assert math.isnan(mm.genomic_control_lambda(np.array([np.nan])))


def test_tv8_output_genomic_control():
    lam = mm.genomic_control_lambda(np.array([1.0, 2.0, 3.0]), df=2)
    assert lam == pytest.approx(1 / math.log(2), rel=1e-12)
    corrected = np.array([1.0, 2.0, 3.0]) / lam
    np.testing.assert_allclose(mm.chisq_pvalue(corrected, 2), [2**-0.5, 0.5, 2**-1.5], rtol=1e-12)


def test_tv9_lnbf():
    assert mm.mrmega_lnbf(np.array([40.0]), 2, np.array([10]))[0] == pytest.approx(16.546122360509, rel=1e-12)


def test_tv14_pvalue_precision():
    p = mm.chisq_pvalue(np.array([100.0, 60.0, 1400.0, 3000.0, 0.0, np.nan]), np.array([1, 1, 3, 1, 2, 1]))
    np.testing.assert_allclose(p[:3], [1.5239706048320995e-23, 9.485737571073854e-15, 2.945619361016289e-303],
                               rtol=1e-10)
    assert p[3] == 0.0 and p[4] == 1.0 and np.isnan(p[5])
    assert np.isnan(mm.chisq_pvalue(np.array([0.0]), np.array([0]))[0])


# --- marker selection ----------------------------------------------------------------------

def _tv13():
    chrom = np.array([1, 1, 1, 1, 23, 2, 2])
    pos = np.array([1_200_000, 1_900_000, 999_999, 500_000, 100, 1_200_000, 1_300_000])
    ids = np.array(["rsA", "rsB", "rsC", "rsD", "rsE", "rsF", "rsG"], dtype=object)
    eaf = np.array([[.30, .40], [.20, .25], [.03, .40], [.50, .50], [.40, .40], [.40, np.nan], [.96, .90]])
    eligible = np.isfinite(eaf).all(axis=1)
    return chrom, pos, ids, eaf, eligible


def test_tv13_marker_selection_largest_position_per_bin():
    chrom, pos, ids, eaf, eligible = _tv13()
    sel = mm.select_bin_markers(chrom, pos, eaf, eligible, 0.05, snpid=ids)
    # §6: one marker per 1 Mb bin, the one with the largest position (rsB, not rsA).
    assert set(ids[sel]) == {"rsB", "rsD"}
    perm = np.random.default_rng(3).permutation(len(ids))
    sel2 = mm.select_bin_markers(chrom[perm], pos[perm], eaf[perm], eligible[perm], 0.05, snpid=ids[perm])
    assert set(ids[perm][sel2]) == {"rsB", "rsD"}


def test_marker_selection_position_tie_is_deterministic():
    chrom = np.array([1, 1])
    pos = np.array([5, 5])
    eaf = np.array([[.3, .4], [.2, .3]])
    sel = mm.select_bin_markers(chrom, pos, eaf, np.array([True, True]), 0.01, snpid=np.array(["b", "a"]))
    assert list(sel) == [0]

"""Correctness of ``algorithm/core/smr_statistics`` (SMR and HEIDI, ARCHITECTURE.md §5.7, L0).

Test vectors TV1-TV10 and the addendum checks come from
``development/cleanroom/smr/SPEC.md`` §8 and §10. Independent oracles: hand algebra, the
exact chi-square for equal weights, an exact two-term convolution written with ``math.erfc``
and a fixed-seed Monte Carlo of the weighted chi-square.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import chi2

from gwaslab_agent.algorithm.core import smr_statistics as smr

TV4 = dict(
    bx=np.array([0.40, 0.30, 0.25]),
    sx=np.array([0.04, 0.04, 0.04]),
    by=np.array([0.080, 0.050, 0.060]),
    sy=np.array([0.010, 0.010, 0.011]),
    ld=np.array([[1.0, 0.6, -0.3], [0.6, 1.0, 0.2], [-0.3, 0.2, 1.0]]),
)
TV4_LAMBDA = np.array([0.480938541087, 1.519061458913])
TV4_T = 1.302936816279158
TV4_SADDLE = 0.47887968469059
TV6_BY = np.array([0.080, -0.030, 0.090])
TV6_T = 58.94693273286907
TV6_LAMBDA = np.array([0.563958776321, 1.436041223679])
TV6_P = 2.127393440408507e-10
TV8_LAMBDA = np.array([1.6, 0.9, 0.4, 0.1])


def chi2_1_sf(x: float) -> float:
    """Pr(chi2_1 > x) = erfc(sqrt(x / 2))."""
    return math.erfc(math.sqrt(max(x, 0.0) / 2.0))


def two_term_sf(q: float, lam1: float, lam2: float) -> float:
    """Exact Pr(lam1 X1 + lam2 X2 > q) for independent chi2_1 X1, X2, by convolution."""
    edge = math.sqrt(q / lam1)

    def integrand(s):
        return 2.0 * math.exp(-0.5 * s * s) / math.sqrt(2.0 * math.pi) * chi2_1_sf((q - lam1 * s * s) / lam2)

    value, _ = quad(integrand, 0.0, edge, epsabs=1e-14, epsrel=1e-12, limit=200)
    return chi2_1_sf(q / lam1) + value


def tv4_inputs(by=None):
    args = dict(TV4)
    if by is not None:
        args["by"] = by
    return args


# --- SMR ---------------------------------------------------------------------------------------

def test_smr_reference_case():
    """TV1: z_x = 10, z_y = 3."""
    b, se, p = smr.smr_wald(0.5, 0.05, 0.03, 0.01)
    assert b == pytest.approx(0.06, rel=1e-12)
    assert se == pytest.approx(0.06 * math.sqrt(109 / 900), rel=1e-10)
    assert se == pytest.approx(0.020880613017821, rel=1e-10)
    assert p == pytest.approx(math.erfc(math.sqrt(900 / 109 / 2)), rel=1e-10)
    assert p == pytest.approx(0.0040597825263149, rel=1e-10)


def test_smr_edge_cases_without_warnings():
    """TV2: zero outcome effect, negative exposure effect, bx = 0 and broadcasting."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        b, se, p = smr.smr_wald(0.5, 0.05, 0.0, 0.01)
        assert (b, se, p) == (0.0, pytest.approx(0.02, rel=1e-12), 1.0)

        b, se, p = smr.smr_wald(-0.2, 0.02, 0.05, 0.01)
        assert b == pytest.approx(-0.25, rel=1e-12)
        assert se == pytest.approx(0.25 / math.sqrt(20), rel=1e-10)
        assert p == pytest.approx(chi2_1_sf(20.0), rel=1e-10)
        assert p == pytest.approx(7.744216431044e-06, rel=1e-10)

        b, se, p = smr.smr_wald(0.0, 0.05, 0.05, 0.01)
        assert np.isposinf(b) and np.isposinf(se) and np.isnan(p)

        bx = np.array([0.5, -0.2, 0.5])
        sx = np.array([0.05, 0.02, 0.05])
        by = np.array([0.03, 0.05, 0.0])
        b, se, p = smr.smr_wald(bx, sx, by, 0.01)
    assert b.shape == se.shape == p.shape == (3,)
    for i in range(3):
        bi, sei, pi = smr.smr_wald(bx[i], sx[i], by[i], 0.01)
        assert (b[i], se[i], p[i]) == (bi, sei, pi)


def test_smr_variance_matches_delta_method_form():
    rng = np.random.default_rng(11)
    bx, by = rng.normal(size=50), rng.normal(size=50)
    sx, sy = rng.uniform(0.01, 0.5, 50), rng.uniform(0.01, 0.5, 50)
    b, se, p = smr.smr_wald(bx, sx, by, sy)
    var = sy**2 / bx**2 + by**2 * sx**2 / bx**4
    zx, zy = bx / sx, by / sy
    np.testing.assert_allclose(se, np.sqrt(var), rtol=1e-12)
    np.testing.assert_allclose((b / se) ** 2, zx**2 * zy**2 / (zx**2 + zy**2), rtol=1e-12)
    np.testing.assert_allclose(p, chi2.sf((b / se) ** 2, 1), rtol=1e-9)


# --- selection helpers -------------------------------------------------------------------------

Z9 = np.array([2.0, -8.0, 3.5, np.nan, -3.5, 1.0, 12.0, 3.3])


def test_heidi_candidates_reference():
    """TV9."""
    out = smr.heidi_candidates(Z9, 1.57e-3, 10)
    assert out.dtype == np.int64
    assert out.tolist() == [1, 2, 4, 6, 7]
    assert smr.heidi_candidates(Z9, 1.57e-3, 3).tolist() == [1, 2, 6]
    assert smr.heidi_candidates(Z9, 1e-20, 3).tolist() == [6]


def test_heidi_candidates_strict_threshold_and_empty():
    z = np.array([2.5, 5.0])
    p0 = 2.0 * ndtr(-2.5)  # two-sided P of z[0]; equality does not qualify
    assert smr.heidi_candidates(z, p0, 5).tolist() == [1]
    assert smr.heidi_candidates(np.array([np.nan, np.inf, 0.1]), 0.05, 5).size == 0


def test_strongest_heidi_reference():
    """TV9."""
    out = smr.strongest_heidi([1, 2, 4, 6, 7], Z9, 3)
    assert out.dtype == np.int64
    assert out.tolist() == [1, 2, 6]
    assert smr.strongest_heidi([2, 4, 7], Z9, 2).tolist() == [2, 4]
    assert smr.strongest_heidi([2, 4], Z9, 5).tolist() == [2, 4]
    assert smr.strongest_heidi([7, 4, 2], Z9, 2).tolist() == [2, 4]


# --- pruning -----------------------------------------------------------------------------------

def test_heidi_prune_reference():
    """TV10."""
    ld = np.array([
        [1, .97, .2, .1, 0],
        [.97, 1, .96, .3, .1],
        [.2, .96, 1, .5, -.2],
        [.1, .3, .5, 1, -.98],
        [0, .1, -.2, -.98, 1],
    ])
    out = smr.heidi_prune(ld, 0.9)
    assert out.dtype == np.int64
    assert out.tolist() == [0, 2, 3]
    ld3 = np.array([[1, .2, .3], [.2, 1, .96], [.3, .96, 1]])
    assert smr.heidi_prune(ld3, 0.9).tolist() == [0, 1]
    ld3[1, 2] = ld3[2, 1] = np.nan
    assert smr.heidi_prune(ld3, 0.9).tolist() == [0, 1]
    assert smr.heidi_prune(np.eye(4), 0.9).tolist() == [0, 1, 2, 3]
    assert smr.heidi_prune(np.empty((0, 0)), 0.9).size == 0


def test_heidi_prune_keeps_the_first_variant_of_a_star():
    """Clump order: variant 0 conflicts with 1 and 2, which do not conflict with each other.

    Visiting in priority order keeps 0 and removes both; a vertex cover would keep 1 and 2.
    """
    ld = np.array([[1, .97, .97], [.97, 1, .1], [.97, .1, 1]])
    assert smr.heidi_prune(ld, 0.9).tolist() == [0]


def _random_ld(rng, n):
    """Correlation matrix of a few-factor model, giving many high-LD pairs."""
    loadings = rng.normal(size=(n, 3)) * rng.uniform(0.5, 4.0, size=(n, 1))
    cov = loadings @ loadings.T + np.diag(rng.uniform(0.01, 0.3, n))
    sd = np.sqrt(np.diag(cov))
    return cov / np.outer(sd, sd)


@pytest.mark.parametrize("seed", range(20))
def test_heidi_prune_properties(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(2, 40))
    ld = _random_ld(rng, n)
    upper = 0.8
    kept = smr.heidi_prune(ld, upper)
    assert np.all(np.diff(kept) > 0)
    sub = ld[np.ix_(kept, kept)] ** 2
    np.fill_diagonal(sub, 0.0)
    assert not (sub > upper).any()
    r2 = ld**2
    np.fill_diagonal(r2, 0.0)
    conflict_free = np.flatnonzero(~(r2 > upper).any(axis=1))
    assert set(conflict_free.tolist()) <= set(kept.tolist())
    assert kept[0] == 0
    dropped = np.setdiff1d(np.arange(n), kept)
    for i in dropped:
        assert (r2[i, kept[kept < i]] > upper).any()


# --- HEIDI -------------------------------------------------------------------------------------

def test_heidi_two_independent_variants_exact():
    """TV3: m = 2, r = 0, so T ~ chi2_1 exactly; C by hand."""
    c00 = 0.0004 + 0.04 * (0.01 - 0.0001)
    c11 = 0.0001 / 0.09 + 0.09 * (1 / 36 - 1 / 1296)
    c01 = 0.06 * (0 - 1 / 3600)
    t = 0.01 / (c11 + c00 - 2 * c01)
    assert t == pytest.approx(2.287805994051703, rel=1e-12)
    p = smr.heidi_p([0.5, 0.3], [0.05, 0.05], [0.1, 0.09], [0.01, 0.01], np.eye(2), 0)
    assert isinstance(p, float)
    assert p == pytest.approx(chi2_1_sf(t), rel=1e-10)
    assert p == pytest.approx(0.130394129682676, rel=1e-10)


def test_heidi_signed_ld_null_like():
    """TV4: the saddlepoint value is pinned; the returned P is Imhof's, checked against the
    exact two-term convolution."""
    assert smr._saddlepoint_sf(TV4_T, TV4_LAMBDA) == pytest.approx(TV4_SADDLE, rel=1e-8)
    exact = two_term_sf(TV4_T, *TV4_LAMBDA)
    assert exact == pytest.approx(0.48852853, abs=2e-8)
    p = smr.heidi_p(**tv4_inputs(), anchor=0)
    assert p == pytest.approx(exact, abs=1e-7)


def test_heidi_invariances_reference():
    """TV5: reorder to [2, 1, 0] with anchor 2, or flip the allele of variant 1."""
    base = smr.heidi_p(**tv4_inputs(), anchor=0)
    order = [2, 1, 0]
    a = tv4_inputs()
    reordered = smr.heidi_p(a["bx"][order], a["sx"][order], a["by"][order], a["sy"][order],
                            a["ld"][np.ix_(order, order)], 2)
    assert reordered == pytest.approx(base, rel=1e-10)
    sign = np.array([1.0, -1.0, 1.0])
    flipped = smr.heidi_p(a["bx"] * sign, a["sx"], a["by"] * sign, a["sy"],
                          a["ld"] * np.outer(sign, sign), 0)
    assert flipped == pytest.approx(base, rel=1e-10)


def _random_heidi_inputs(rng, m, null=True):
    ld = _random_ld(rng, m)
    ld = 0.6 * ld + 0.4 * np.eye(m)  # keep R well conditioned
    sx = rng.uniform(0.02, 0.06, m)
    sy = rng.uniform(0.01, 0.03, m)
    bx = rng.choice([-1.0, 1.0], m) * rng.uniform(0.2, 0.6, m)
    b = 0.3
    by = b * bx + (rng.normal(size=m) * sy * 0.5 if null else rng.normal(size=m) * 0.2)
    return bx, sx, by, sy, ld


@pytest.mark.parametrize("seed", range(10))
def test_heidi_order_and_allele_invariance(seed):
    rng = np.random.default_rng(100 + seed)
    m = int(rng.integers(3, 12))
    bx, sx, by, sy, ld = _random_heidi_inputs(rng, m, null=bool(seed % 2))
    anchor = int(rng.integers(m))
    base = smr.heidi_p(bx, sx, by, sy, ld, anchor)
    assert np.isfinite(base)
    perm = rng.permutation(m)
    new_anchor = int(np.flatnonzero(perm == anchor)[0])
    p_perm = smr.heidi_p(bx[perm], sx[perm], by[perm], sy[perm], ld[np.ix_(perm, perm)], new_anchor)
    sign = rng.choice([-1.0, 1.0], m)
    sign[anchor] = 1.0
    p_flip = smr.heidi_p(bx * sign, sx, by * sign, sy, ld * np.outer(sign, sign), anchor)
    for p in (p_perm, p_flip):
        assert p == pytest.approx(base, rel=1e-7, abs=1e-12)


def test_heidi_heterogeneous_far_tail():
    """TV6: small P comes from the saddlepoint; bounds from the dominant weight hold."""
    assert smr._wchisq_sf(TV6_T, TV6_LAMBDA) == pytest.approx(TV6_P, rel=1e-8)
    p = smr.heidi_p(**tv4_inputs(by=TV6_BY), anchor=0)
    assert p == pytest.approx(TV6_P, rel=1e-8)
    exact = two_term_sf(TV6_T, *TV6_LAMBDA)
    assert exact == pytest.approx(1.9207e-10, rel=1e-3)
    assert 0.0 < (p - exact) / exact < 0.12
    lam_max = TV6_LAMBDA.max()
    assert chi2.sf(TV6_T / lam_max, 1) <= p <= chi2.sf(TV6_T / lam_max, 2)


def test_heidi_failures_return_nan_without_warnings():
    """TV7: degenerate differences and invalid inputs give nan and never raise or warn."""
    a = tv4_inputs()
    cases = [
        ([0.4, 0.4], [0.04, 0.04], [0.08, 0.08], [0.01, 0.01], np.ones((2, 2)), 0),
        ([0.4, np.nan, 0.25], a["sx"], a["by"], a["sy"], a["ld"], 0),
        (a["bx"], a["sx"], [0.08, np.inf, 0.06], a["sy"], a["ld"], 0),
        ([0.4, 0.0, 0.25], a["sx"], a["by"], a["sy"], a["ld"], 0),
        (a["bx"], [0.04, 0.0, 0.04], a["by"], a["sy"], a["ld"], 0),
        (a["bx"], a["sx"], a["by"], [0.01, -0.01, 0.01], a["ld"], 0),
        (a["bx"], a["sx"], a["by"], a["sy"], np.where(np.eye(3) > 0, 1.0, np.nan), 0),
    ]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for case in cases:
            assert np.isnan(smr.heidi_p(*case))


def test_heidi_rejects_bad_shapes():
    with pytest.raises(ValueError):
        smr.heidi_p([0.4], [0.04], [0.08], [0.01], np.eye(1), 0)
    with pytest.raises(ValueError):
        smr.heidi_p([0.4, 0.3], [0.04, 0.04], [0.08, 0.05], [0.01, 0.01], np.eye(3), 0)
    with pytest.raises(ValueError):
        smr.heidi_p([0.4, 0.3], [0.04, 0.04], [0.08, 0.05], [0.01, 0.01], np.eye(2), 2)


# --- weighted chi-square tail ------------------------------------------------------------------

@pytest.mark.parametrize(
    "q, saddle, exact",
    [
        (1.0, 0.7874501647072699, 0.79064),
        (3.0, 0.3646351513438369, 0.37103),
        (10.0, 0.026018877868789713, 0.026069),
        (20.0, 8.330545550896658e-4, 7.927e-4),
    ],
)
def test_wchisq_moderate_tail_uses_imhof(q, saddle, exact):
    """TV8 and §10: the saddlepoint value is pinned; the returned value is Imhof's."""
    assert smr._saddlepoint_sf(q, TV8_LAMBDA) == pytest.approx(saddle, rel=1e-8)
    assert smr._wchisq_sf(q, TV8_LAMBDA) == pytest.approx(exact, abs=1e-4, rel=1e-3)


def test_wchisq_far_tail_uses_saddlepoint():
    """TV8, q = 60: below 1e-6 the saddlepoint value is returned."""
    p = smr._wchisq_sf(60.0, TV8_LAMBDA)
    assert p == pytest.approx(1.860902672866334e-9, rel=1e-8)
    assert chi2.sf(60 / 1.6, 1) < p < chi2.sf(60 / 1.6, 4)


def test_wchisq_equal_weights_exact():
    assert smr._wchisq_sf(12.0, [1.0, 1.0, 1.0]) == pytest.approx(0.007383160505359777, rel=1e-12)
    assert smr._wchisq_sf(30.0, [2.0]) == pytest.approx(1.0751117672950056e-4, rel=1e-12)
    assert smr._wchisq_sf(0.0, TV8_LAMBDA) == 1.0
    assert smr._wchisq_sf(-1.0, TV8_LAMBDA) == 1.0
    assert np.isnan(smr._wchisq_sf(np.nan, TV8_LAMBDA))


@pytest.mark.parametrize("lam", [[1.0], [2.0, 2.0], [0.5] * 5, [1.0] * 20])
@pytest.mark.parametrize("quantile", [0.01, 0.3, 0.5, 0.9, 0.999, 1 - 1e-6])
def test_imhof_matches_exact_chi2(lam, quantile):
    """§10: Imhof agrees with the exact scaled chi-square for equal weights to 1e-9."""
    lam = np.asarray(lam)
    q = lam[0] * chi2.ppf(quantile, lam.size)
    assert smr._imhof_sf(q, lam) == pytest.approx(chi2.sf(q / lam[0], lam.size), abs=1e-9)


@pytest.mark.parametrize("lam", [(0.480938541087, 1.519061458913), (0.2, 1.8), (1.0, 3.0)])
@pytest.mark.parametrize("q", [0.05, 0.7, 2.0, 5.0, 12.0])
def test_wchisq_matches_two_term_convolution(lam, q):
    """§10: Imhof agrees with the exact two-term convolution."""
    assert smr._wchisq_sf(q, np.array(lam)) == pytest.approx(two_term_sf(q, *lam), abs=1e-8)


def test_wchisq_matches_monte_carlo():
    """Random weights; the tail matches a 2e6-draw Monte Carlo within 5 standard errors."""
    rng = np.random.default_rng(20261217)
    n_draws = 2_000_000
    for _ in range(4):
        k = int(rng.integers(2, 8))
        lam = rng.uniform(0.05, 2.0, k)
        draws = (rng.standard_normal((n_draws, k)) ** 2) @ lam
        for q in np.quantile(draws, [0.1, 0.5, 0.9, 0.99]):
            mc = float((draws > q).mean())
            se = math.sqrt(mc * (1 - mc) / n_draws)
            assert abs(smr._wchisq_sf(q, lam) - mc) < 5 * se + 1e-6


def test_wchisq_near_mean_patch_continuous():
    """TV8: at q = mu +- 1.001 delta sigma and +- 0.999 delta sigma the values agree to 1e-6."""
    mu = TV8_LAMBDA.sum()
    sigma = math.sqrt(2 * (TV8_LAMBDA**2).sum())
    for sign in (-1.0, 1.0):
        outer = smr._saddlepoint_sf(mu + sign * 1.001e-3 * sigma, TV8_LAMBDA)
        inner = smr._saddlepoint_sf(mu + sign * 0.999e-3 * sigma, TV8_LAMBDA)
        assert outer == pytest.approx(inner, abs=1e-6)
    assert smr._saddlepoint_sf(mu, TV8_LAMBDA) == pytest.approx(0.3646351513438369, rel=1e-8)


def test_wchisq_monotone():
    """TV8: decreasing in q (saddlepoint over the whole range, returned value in the Imhof
    range)."""
    grid = np.linspace(0.05, 60, 600)
    sp = np.array([smr._saddlepoint_sf(q, TV8_LAMBDA) for q in grid])
    assert np.all(np.diff(sp) <= 0)
    moderate = grid[grid < 25]
    vals = np.array([smr._wchisq_sf(q, TV8_LAMBDA) for q in moderate])
    assert np.all(np.diff(vals) <= 1e-12)


def test_wchisq_switch_keeps_monotone_within_saddlepoint_error():
    """§10: across the 1e-6 switch, any increase is within the saddlepoint's relative error."""
    lam = TV8_LAMBDA
    lo, hi = 25.0, 45.0
    grid = np.linspace(lo, hi, 400)
    exact = np.array([smr._imhof_sf(q, lam) for q in grid])
    assert exact[0] > 1e-6 > exact[-1]
    vals = np.array([smr._wchisq_sf(q, lam) for q in grid])
    assert np.all(vals[1:] <= vals[:-1] * 1.20)
    assert np.all(np.diff(vals[exact >= 1e-6]) <= 0)
    assert np.all(np.diff(vals[exact < 1e-6]) <= 0)


def test_wchisq_far_tail_nearly_equal_weights():
    """TV8: q = 1000 with weights equal to 1e-9 keeps relative precision near 1e-215."""
    lam = np.ones(4) + 1e-9 * np.arange(4)
    p = smr._wchisq_sf(1000.0, lam)
    ref = chi2.sf(1000.0, 4)
    assert ref == pytest.approx(3.57e-215, rel=1e-2)
    assert p > 0
    assert p == pytest.approx(ref, rel=0.05)

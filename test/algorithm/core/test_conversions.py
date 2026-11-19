"""Correctness of ``algorithm/core/conversions`` (ARCHITECTURE.md §5.7, L0).

Oracles are independent of scipy, which the implementation uses: ``math.erfc``,
``statistics.NormalDist``, closed forms, and an asymptotic normal-tail series for extreme Z.
Known values for the reference cases come from docs_build/STATISTICS_AUDIT.md "Z, P and
chi-square".
"""

from __future__ import annotations

import math
from statistics import NormalDist

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from gwaslab.algorithm.core import conversions as cv

N01 = NormalDist()
finite_z = st.floats(min_value=-37.0, max_value=37.0, allow_nan=False)
moderate_z = st.floats(min_value=0.05, max_value=37.0, allow_nan=False)
positive_se = st.floats(min_value=1e-4, max_value=10.0, allow_nan=False)
mlog10p_values = st.floats(min_value=0.0, max_value=5000.0, allow_nan=False)
PROPS = settings(max_examples=200, deadline=None)


def p_oracle(z: float) -> float:
    """Two-sided normal P: erfc(|z|/sqrt 2), exact in double precision to |z| ~ 37."""
    return math.erfc(abs(z) / math.sqrt(2.0))


def mlog10p_tail_oracle(z: float) -> float:
    """-log10 of the two-sided P from the asymptotic Mills-ratio series (error < 1e-15 for |z| >= 40)."""
    z = abs(z)
    series = 1 - 1 / z**2 + 3 / z**4 - 15 / z**6 + 105 / z**8 - 945 / z**10
    ln_sf = -z * z / 2 - math.log(z) - 0.5 * math.log(2 * math.pi) + math.log(series)
    return -(math.log(2.0) + ln_sf) / math.log(10.0)


# --- reference values ------------------------------------------------------------------------

def test_two_sided_reference_case():
    """BETA=-0.2, SE=0.1: Z=-2, CHISQ=4, P=erfc(sqrt 2)."""
    z = cv.betase_to_z(-0.2, 0.1)
    assert z == pytest.approx(-2.0, rel=1e-15)
    assert cv.z_to_chisq(z) == pytest.approx(4.0, rel=1e-15)
    assert cv.betase_to_p(-0.2, 0.1) == pytest.approx(0.0455002638963584, rel=1e-13)
    assert cv.chisq_to_p(4.0) == pytest.approx(0.0455002638963584, rel=1e-13)
    assert cv.betap_to_se(-0.2, 0.0455002638963584) == pytest.approx(0.1, rel=1e-12)


def test_critical_value_is_the_95_percent_quantile():
    assert cv.Z_CRITICAL_95 == pytest.approx(N01.inv_cdf(0.975), rel=1e-15)
    assert cv.z_to_p(cv.Z_CRITICAL_95) == pytest.approx(0.05, rel=1e-13)


@pytest.mark.parametrize("z, expected", [(40.0, 349.135976463682), (10.0, None), (100.0, None), (1000.0, None)])
def test_extreme_z_stays_finite_in_log_space(z, expected):
    """P underflows to 0 for Z=40, MLOG10P must not."""
    got = float(cv.z_to_mlog10p(z))
    assert math.isfinite(got)
    if expected is not None:
        want = expected
    elif z < 37:
        want = -math.log10(p_oracle(z))
    else:
        want = mlog10p_tail_oracle(z)
    assert got == pytest.approx(want, rel=1e-10)
    assert cv.betase_to_mlog10p(z * 0.01, 0.01) == pytest.approx(want, rel=1e-10)


def test_mlog10p_keeps_values_below_float_range():
    mant, expo = cv.mlog10p_to_mantissa_exponent(np.array([400.0, 349.135976463682, 2.0]))
    np.testing.assert_allclose(mant, [1.0, 10 ** (1 - 0.135976463682), 1.0], rtol=1e-9)
    np.testing.assert_array_equal(expo, [-400, -350, -2])
    assert cv.mlog10p_to_p_format_str(400.0) == "1.0000e-400"
    assert cv.mlog10p_to_p_format_str(2.0, "{:.2e}") == "1.00e-02"
    assert cv.mlog10p_to_p(400.0) == 0.0  # documented underflow of the linear scale


def test_or_reference_case():
    beta, se = math.log(1.5), 0.1
    assert cv.beta_to_or(beta) == pytest.approx(1.5, rel=1e-15)
    assert cv.betase_to_or_95l(beta, se) == pytest.approx(1.5 * math.exp(-1.959963984540054 * 0.1), rel=1e-14)
    assert cv.betase_to_or_95u(beta, se) == pytest.approx(1.5 * math.exp(1.959963984540054 * 0.1), rel=1e-14)


# --- properties ------------------------------------------------------------------------------

@PROPS
@given(finite_z)
def test_p_matches_erfc(z):
    assert float(cv.z_to_p(z)) == pytest.approx(p_oracle(z), rel=1e-12, abs=1e-300)


@PROPS
@given(finite_z)
def test_mlog10p_matches_log_of_p(z):
    p = p_oracle(z)
    assert float(cv.z_to_mlog10p(z)) == pytest.approx(-math.log10(p), rel=1e-11, abs=1e-14)


@PROPS
@given(finite_z)
def test_allele_flip_negates_z_and_keeps_p(z):
    assert float(cv.z_to_p(-z)) == float(cv.z_to_p(z))
    assert float(cv.z_to_mlog10p(-z)) == float(cv.z_to_mlog10p(z))
    assert float(cv.z_to_chisq(-z)) == float(cv.z_to_chisq(z))


@PROPS
@given(finite_z)
def test_chisq_and_p_agree(z):
    assert float(cv.chisq_to_p(cv.z_to_chisq(z))) == pytest.approx(p_oracle(z), rel=1e-11, abs=1e-300)


@PROPS
@given(moderate_z)
def test_p_to_chisq_inverts(z):
    # Near P = 1 the inverse loses digits on the CHISQ scale; compare on Z.
    chisq = float(cv.p_to_chisq(cv.z_to_p(z)))
    assert math.sqrt(chisq) == pytest.approx(z, rel=1e-8, abs=1e-7)


@PROPS
@given(moderate_z, positive_se)
def test_beta_p_recovers_se(z, se):
    beta = z * se
    assert float(cv.betap_to_se(beta, cv.betase_to_p(beta, se))) == pytest.approx(se, rel=1e-7)


@PROPS
@given(mlog10p_values)
def test_mlog10p_mantissa_exponent(m):
    mant, expo = cv.mlog10p_to_mantissa_exponent(np.array([m]))
    assert 1.0 <= mant[0] < 10.0 + 1e-9
    assert math.log10(mant[0]) + expo[0] == pytest.approx(-m, abs=1e-9)


@PROPS
@given(st.floats(min_value=0.0, max_value=300.0))
def test_p_mlog10p_round_trip(m):
    assert float(cv.p_to_mlog10p(cv.mlog10p_to_p(m))) == pytest.approx(m, rel=1e-12, abs=1e-12)


@PROPS
@given(st.floats(min_value=-5.0, max_value=5.0), positive_se)
def test_or_ci_recovers_se(beta, se):
    odds = cv.beta_to_or(beta)
    assert float(cv.or_to_beta(odds)) == pytest.approx(beta, abs=1e-12)
    assert float(cv.or_or95u_to_se(odds, cv.betase_to_or_95u(beta, se))) == pytest.approx(se, rel=1e-9)
    assert float(cv.or_or95l_to_se(odds, cv.betase_to_or_95l(beta, se))) == pytest.approx(se, rel=1e-9)


@PROPS
@given(st.floats(min_value=0.0, max_value=1.0))
def test_maf_is_symmetric_and_at_most_half(eaf):
    maf = float(cv.eaf_to_maf(eaf))
    assert 0.0 <= maf <= 0.5
    assert maf == float(cv.eaf_to_maf(1.0 - eaf)) or abs(maf - float(cv.eaf_to_maf(1.0 - eaf))) < 1e-15


# --- missing and boundary inputs -------------------------------------------------------------

def test_missing_values_propagate():
    nan = np.nan
    assert np.isnan(cv.betase_to_z([nan], [0.1])).all()
    assert np.isnan(cv.betase_to_p([0.1], [nan])).all()
    assert np.isnan(cv.z_to_mlog10p([nan])).all()
    assert np.isnan(cv.p_to_chisq([nan])).all()
    assert np.isnan(cv.eaf_to_maf([nan])).all()


def test_boundary_p_values():
    assert cv.p_to_chisq(1.0) == 0.0
    assert cv.p_to_chisq(0.0) == np.inf
    with np.errstate(divide="ignore"):
        assert cv.p_to_mlog10p(0.0) == np.inf
    assert cv.p_to_mlog10p(1.0) == 0.0
    assert cv.z_to_mlog10p(0.0) == pytest.approx(0.0, abs=1e-15)


@pytest.mark.xfail(strict=True, reason="STATISTICS_AUDIT 'Z, P and chi-square': SE <= 0 gives a "
                   "finite or infinite Z instead of missing; owner of SE validation undecided")
def test_non_positive_se_gives_missing_z():
    assert np.isnan(cv.betase_to_z([0.2, 0.2], [0.0, -0.1])).all()

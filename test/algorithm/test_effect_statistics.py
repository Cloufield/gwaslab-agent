"""Correctness of F_ST, meta-analysis, ABF, winner's curse and effective sample size
(ARCHITECTURE.md §5.7, L0).

Oracles: hand-worked values (docs_build/STATISTICS_AUDIT.md "Meta-analysis"), closed forms,
and ``statistics.NormalDist`` densities, independent of the scipy calls in the code.
"""

from __future__ import annotations

import math
import sys
from statistics import NormalDist

import numpy as np
import pytest
from hypothesis import assume, given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples

from gwaslab_agent.algorithm.core.ess import metal_effective_sample_size
from gwaslab_agent.algorithm.finemapping.abf import log_abf_from_summary, pip_from_log_abf
from gwaslab_agent.algorithm.finemapping.winners_curse import _selection_threshold, winners_curse_correct
from gwaslab_agent.algorithm.heterogeneity.meta import cochran_q_from_studies, fixed_effect_meta
from gwaslab_agent.algorithm.population.fst import fst_from_allele_frequencies

PROPS = settings(max_examples=examples(150), deadline=None)
freq = st.floats(min_value=0.0, max_value=1.0)
beta_s = st.floats(min_value=-2.0, max_value=2.0)
se_s = st.floats(min_value=0.005, max_value=1.0)
N01 = NormalDist()


# --- F_ST (Nei's G_ST for two populations) ---------------------------------------------------

def test_fst_reference_values():
    # p = 0.8 / 0.2: H_T = 0.5, H_S = 0.32 -> 0.36
    assert fst_from_allele_frequencies(0.8, 0.2) == pytest.approx(0.36, rel=1e-14)
    assert fst_from_allele_frequencies(1.0, 0.0) == pytest.approx(1.0)
    assert fst_from_allele_frequencies(0.3, 0.3) == pytest.approx(0.0, abs=1e-15)
    assert math.isnan(fst_from_allele_frequencies(0.0, 0.0))


@PROPS
@given(freq, freq)
def test_fst_bounded_symmetric_and_allele_invariant(p1, p2):
    assume(not (p1 == p2 and p1 in (0.0, 1.0)))
    assume(1 - (1 - p1) == p1 and 1 - (1 - p2) == p2)  # the flip itself must be exact in float
    f = fst_from_allele_frequencies(p1, p2)
    assert -1e-12 <= f <= 1 + 1e-12
    assert f == pytest.approx(fst_from_allele_frequencies(p2, p1), abs=1e-12)
    assert f == pytest.approx(fst_from_allele_frequencies(1 - p1, 1 - p2), abs=1e-9)


# --- fixed-effect meta-analysis and Cochran's Q -----------------------------------------------

@pytest.mark.docs_case("gwaslab_agent.algorithm.heterogeneity.meta")
def test_two_study_fixed_effect_meta_analysis(docs_case):
    """Combine two aligned effects and check the pooled estimate and heterogeneity against closed-form values."""
    effects, errors = [0.1, 0.3], [0.05, 0.05]
    docs_case.describe(
        {"Studies": [{"BETA": effect, "SE": error} for effect, error in zip(effects, errors)]},
        {"Pooled BETA": 0.2, "Pooled SE": 0.05 / math.sqrt(2), "Z": 5.6568542495,
         "P": 1.54172579e-8, "Cochran's Q": 8.0, "Heterogeneity P": 0.004677735, "I²": 0.875},
    )
    beta, se, z, p = fixed_effect_meta(np.array(effects), np.array(errors))
    q, p_het, i2 = cochran_q_from_studies(effects[0], errors[0], effects[1], errors[1])
    docs_case.verify(
        {"Pooled BETA": beta, "Pooled SE": se, "Z": z, "P": p,
         "Cochran's Q": q, "Heterogeneity P": p_het, "I²": i2},
        tolerances={key: {"rel": rel} for key, rel in {
            "Pooled BETA": 1e-14, "Pooled SE": 1e-14, "Z": 1e-10, "P": 1e-8,
            "Cochran's Q": 1e-13, "Heterogeneity P": 1e-6, "I²": 1e-13,
        }.items()},
    )
    assert p == pytest.approx(math.erfc(z / math.sqrt(2)), rel=1e-12)
    assert p_het == pytest.approx(math.erfc(math.sqrt(8.0 / 2)), rel=1e-12)  # χ²(1) tail


@PROPS
@given(st.lists(st.tuples(beta_s, se_s), min_size=1, max_size=8))
def test_fixed_effect_matches_weighted_mean(studies):
    b = np.array([s[0] for s in studies])
    s = np.array([s[1] for s in studies])
    w = [1 / x**2 for x in s]
    want_beta = math.fsum(wi * bi for wi, bi in zip(w, b)) / math.fsum(w)
    beta, se, z, _ = fixed_effect_meta(b, s)
    assert beta == pytest.approx(want_beta, rel=1e-9, abs=1e-12)
    assert se == pytest.approx(1 / math.sqrt(math.fsum(w)), rel=1e-12)
    assert se <= min(s) + 1e-15
    assert beta == pytest.approx(z * se, rel=1e-12, abs=1e-15)


@PROPS
@given(beta_s, se_s, beta_s, se_s)
def test_cochran_q_symmetric_and_bounded(b1, s1, b2, s2):
    q, p, i2 = cochran_q_from_studies(b1, s1, b2, s2)
    q_r, p_r, i2_r = cochran_q_from_studies(b2, s2, b1, s1)
    assert q == pytest.approx(q_r, rel=1e-9, abs=1e-15)
    assert q >= 0 and 0 <= p <= 1 and 0 <= i2 < 1
    # two studies: Q = (b1 - b2)^2 / (s1^2 + s2^2)
    assert q == pytest.approx((b1 - b2) ** 2 / (s1**2 + s2**2), rel=1e-9, abs=1e-12)


def test_cochran_q_without_cancellation():
    """Centered Q stays accurate for nearly identical precise effects (audit: 5.000889e-9)."""
    q, _, i2 = cochran_q_from_studies(1.0, 1e-8, 1.0 + 1e-12, 1e-8)
    assert q == pytest.approx(5.000889e-9, rel=1e-5)
    assert i2 == 0.0


# --- Wakefield approximate Bayes factor --------------------------------------------------------

@PROPS
@given(beta_s, se_s, st.floats(min_value=0.01, max_value=1.0))
def test_log_abf_is_the_density_ratio(beta, se, w):
    """ABF = N(β̂; 0, V + W) / N(β̂; 0, V)."""
    alt, null = NormalDist(0, math.sqrt(se**2 + w**2)), NormalDist(0, se)
    # Below the smallest normal double the oracle densities lose precision (7.1e-321 has three
    # significant digits), so the oracle would be wrong there, not the code.
    assume(min(alt.pdf(beta), null.pdf(beta)) >= sys.float_info.min)
    want = math.log(alt.pdf(beta)) - math.log(null.pdf(beta))
    assert float(log_abf_from_summary(beta, se, w)) == pytest.approx(want, rel=1e-9, abs=1e-9)


@PROPS
@given(st.lists(st.floats(min_value=-50, max_value=5000), min_size=1, max_size=40))
def test_pip_normalizes_without_overflow(log_abf):
    pip = pip_from_log_abf(np.array(log_abf))
    assert np.isfinite(pip).all()
    assert pip.sum() == pytest.approx(1.0, rel=1e-12)
    np.testing.assert_allclose(pip_from_log_abf(np.array(log_abf) + 123.0), pip, rtol=1e-9, atol=1e-300)
    assert pip[int(np.argmax(log_abf))] == pip.max()  # the best variant has the top PIP (ties allowed)


# --- winner's curse ---------------------------------------------------------------------------

def test_selection_threshold():
    assert _selection_threshold(5e-8) == pytest.approx(N01.inv_cdf(1 - 2.5e-8), rel=1e-9)


@PROPS
@given(st.floats(min_value=5.6, max_value=30.0), se_s, st.booleans())
def test_corrected_beta_solves_the_conditional_mean(z_obs, se, negative):
    """E[β̂ | |β̂/se| > c] = β + se (φ(z-c) - φ(-z-c)) / (Φ(z-c) + Φ(-z-c)) at the corrected β."""
    beta_obs = (-1 if negative else 1) * z_obs * se
    c = _selection_threshold(5e-8)
    beta = float(winners_curse_correct(beta_obs, se))
    z = beta / se
    num = N01.pdf(z - c) - N01.pdf(-z - c)
    den = N01.cdf(z - c) + N01.cdf(-z - c)
    assert beta + se * num / den == pytest.approx(beta_obs, rel=1e-6, abs=1e-9)
    assert abs(beta) <= abs(beta_obs) + 1e-12
    assert math.copysign(1, beta) == math.copysign(1, beta_obs)


def test_far_above_threshold_needs_no_correction():
    assert winners_curse_correct(0.4, 0.01) == pytest.approx(0.4, rel=1e-6)  # z = 40
    np.testing.assert_allclose(winners_curse_correct(np.array([0.4, -0.4]), np.array([0.01, 0.01])),
                               [0.4, -0.4], rtol=1e-6)


# --- effective sample size --------------------------------------------------------------------

@PROPS
@given(st.floats(min_value=1, max_value=1e6), st.floats(min_value=1, max_value=1e6))
def test_effective_sample_size(n_case, n_control):
    ess = float(metal_effective_sample_size(n_case, n_control))
    assert ess == pytest.approx(4 * n_case * n_control / (n_case + n_control), rel=1e-12)
    assert ess <= n_case + n_control + 1e-6
    assert ess == pytest.approx(float(metal_effective_sample_size(n_control, n_case)), rel=1e-15)


def test_balanced_design_gives_total():
    assert float(metal_effective_sample_size(1000, 1000)) == pytest.approx(2000.0)

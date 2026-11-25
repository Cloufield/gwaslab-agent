"""Correctness of ``algorithm/core/genomic_control`` (ARCHITECTURE.md §5.7, L0).

λGC = median observed χ²(1) / null median χ²(1). The null median is the oracle
``NormalDist().inv_cdf(0.75) ** 2``; reference values and the known deviations come from
docs_build/STATISTICS_AUDIT.md "Genomic inflation".
"""

from __future__ import annotations

import math
from statistics import NormalDist

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples

from gwaslab.algorithm.core import genomic_control as gc

NULL_MEDIAN = NormalDist().inv_cdf(0.75) ** 2  # 0.45493642311957...
PROPS = settings(max_examples=examples(150), deadline=None)

# odd lengths: the median is one observed value, so every scale gives the same λ
odd_z = st.lists(st.floats(min_value=-30, max_value=30, allow_nan=False), min_size=1, max_size=51).filter(
    lambda xs: len(xs) % 2 == 1)


def p_of(z):
    return np.array([math.erfc(abs(v) / math.sqrt(2)) for v in z])


def test_null_median_constant():
    assert gc._expected_chi2(0.5) == pytest.approx(NULL_MEDIAN, rel=1e-13)


def test_reference_case_from_z_and_chisq():
    z = np.array([1.0, 3.0])
    expected = 5.0 / NULL_MEDIAN  # 10.9905466916
    assert expected == pytest.approx(10.9905466916, rel=1e-10)
    assert gc.lambda_gc_from_z(z) == pytest.approx(expected, rel=1e-12)
    assert gc.lambda_gc_from_chisq(z**2) == pytest.approx(expected, rel=1e-12)


@PROPS
@given(odd_z)
def test_all_scales_agree_for_odd_lengths(z):
    z = np.array(z)
    want = float(np.median(z**2)) / NULL_MEDIAN
    p = p_of(z)
    assert gc.lambda_gc_from_z(z) == pytest.approx(want, rel=1e-9)
    assert gc.lambda_gc_from_chisq(z**2) == pytest.approx(want, rel=1e-9)
    assert gc.lambda_gc_from_p(p) == pytest.approx(want, rel=1e-7)
    assert gc.lambda_gc_from_mlog10p(-np.log10(p)) == pytest.approx(want, rel=1e-7)


@PROPS
@given(odd_z)
def test_sign_and_order_do_not_matter(z):
    z = np.array(z)
    assert gc.lambda_gc_from_z(-z[::-1]) == gc.lambda_gc_from_z(z)


def test_null_simulation_is_close_to_one():
    z = np.random.default_rng(20261119).standard_normal(200_001)
    assert gc.lambda_gc_from_z(z) == pytest.approx(1.0, abs=0.01)
    assert gc.lambda_gc_from_p(p_of(z[:20_001])) == pytest.approx(1.0, abs=0.03)


def test_inflation_scales_lambda():
    z = np.random.default_rng(7).standard_normal(100_001)
    assert gc.lambda_gc_from_z(z * math.sqrt(1.2)) == pytest.approx(1.2 * gc.lambda_gc_from_z(z), rel=1e-12)


def test_missing_and_infinite_values_are_dropped():
    z = np.array([1.0, np.nan, 3.0, np.inf, 2.0])
    assert gc.lambda_gc_from_z(z) == pytest.approx(4.0 / NULL_MEDIAN, rel=1e-12)
    for fn in (gc.lambda_gc_from_z, gc.lambda_gc_from_chisq, gc.lambda_gc_from_p, gc.lambda_gc_from_mlog10p):
        assert math.isnan(fn(np.array([])))
        assert math.isnan(fn(np.array([np.nan, np.nan])))


@pytest.mark.xfail(strict=True, reason="STATISTICS_AUDIT 'Genomic inflation': for even lengths the P "
                   "route averages the two middle P values instead of the two middle χ² (4.339 vs 10.99)")
def test_p_route_matches_chisq_route_for_even_lengths():
    z = np.array([1.0, 3.0])
    assert gc.lambda_gc_from_p(p_of(z)) == pytest.approx(gc.lambda_gc_from_z(z), rel=1e-7)


@pytest.mark.xfail(strict=True, reason="STATISTICS_AUDIT 'Genomic inflation': MLOG10P beyond the "
                   "float range is turned back into P = 0 and λ becomes infinite")
def test_mlog10p_route_keeps_the_log_tail():
    m = np.array([400.0, 400.0, 400.0])
    assert math.isfinite(gc.lambda_gc_from_mlog10p(m))


@pytest.mark.xfail(strict=True, reason="STATISTICS_AUDIT 'Genomic inflation': a non-default quantile "
                   "changes only the null value, the observed statistic stays the median")
def test_quantile_applies_to_observed_and_null():
    z = np.random.default_rng(3).standard_normal(100_001)
    assert gc.lambda_gc_from_z(z, quantile=0.9) == pytest.approx(1.0, abs=0.02)

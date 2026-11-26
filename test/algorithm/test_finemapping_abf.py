"""Wakefield ABF and single-causal PIPs (docs_build/calculations/abf-finemapping.md), worked by hand."""

from __future__ import annotations

import math

import numpy as np

from gwaslab_agent.algorithm.finemapping.abf import log_abf_from_summary, pip_from_log_abf


def test_page_example():
    # r = 0.04 / (0.04 + 0.01) = 0.8; z = (2, 0); log ABF = (log 0.2 + 0.8 z²) / 2.
    expected = [0.5 * (math.log(0.2) + 3.2), 0.5 * math.log(0.2)]
    log_abf = log_abf_from_summary(np.array([0.2, 0.0]), np.array([0.1, 0.1]), w=0.2)
    np.testing.assert_allclose(log_abf, expected, rtol=1e-12)
    np.testing.assert_allclose(log_abf, [0.795281, -0.804719], atol=5e-7)
    # PIP = ABF_j / sum ABF; the log ratio is 1.6.
    pip = pip_from_log_abf(log_abf)
    np.testing.assert_allclose(pip, [1 / (1 + math.exp(-1.6)), 1 / (1 + math.exp(1.6))], rtol=1e-12)
    np.testing.assert_allclose(pip, [0.832018, 0.167982], atol=5e-7)


def test_sign_invariance_and_large_log_abf():
    np.testing.assert_allclose(log_abf_from_summary([0.3], [0.1]), log_abf_from_summary([-0.3], [0.1]))
    # Equal log ABFs far beyond exp overflow still give equal PIPs.
    np.testing.assert_allclose(pip_from_log_abf(np.array([1000.0, 1000.0, 1000.0 - math.log(2)])),
                               [0.4, 0.4, 0.2], rtol=1e-12)

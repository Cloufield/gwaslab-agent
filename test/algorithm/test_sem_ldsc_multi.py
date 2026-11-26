"""Multivariable LDSC (GenomicSEM ldsc() port) against GenomicSEM 0.0.5 on a simulated case."""
import numpy as np
import pytest
from _support import genomicsem_case as case


@pytest.fixture(scope="module")
def fit():
    from gwaslab_agent.algorithm.sem.ldsc_multi import ldsc_multi

    c = case.rounded(case.simulate())
    return ldsc_multi(c["z"], c["n"], c["l2"], case.R_LDSC_M,
                      sample_prev=case.SAMPLE_PREV, population_prev=case.POP_PREV)


def test_ldsc_multi_matches_genomicsem(fit):
    np.testing.assert_allclose(fit.S, case.R_LDSC_S, rtol=1e-10, atol=1e-14)
    np.testing.assert_allclose(fit.V, case.R_LDSC_V, rtol=1e-9, atol=1e-16)
    np.testing.assert_allclose(fit.I, case.R_LDSC_I, rtol=1e-9, atol=1e-13)
    np.testing.assert_allclose(fit.N, case.R_LDSC_N, rtol=1e-12)
    np.testing.assert_allclose(fit.S_std, case.R_LDSC_S_STAND, rtol=1e-10, atol=1e-14)
    np.testing.assert_allclose(fit.V_std, case.R_LDSC_V_STAND, rtol=1e-9, atol=1e-15)


def test_ldsc_multi_counts_and_filters(fit):
    # trait 1 loses its 5 SNPs above chisq.max = 80; trait 3 misses 180 SNPs
    assert fit.n_snp[0, 0] == 5995 and fit.n_snp[1, 1] == 6000 and fit.n_snp[2, 2] == 5820
    assert fit.n_snp[0, 2] == 5816 and fit.n_snp[1, 2] == 5820
    assert fit.V.shape == (10, 10)
    np.testing.assert_allclose(fit.V, fit.V.T)


def test_block_bounds_cover_every_snp_once():
    from gwaslab_agent.algorithm.sem.ldsc_multi import block_bounds

    with pytest.raises(ValueError, match="too few"):
        block_bounds(200, 200)
    for n_snp in (201, 5816, 5995, 6000, 1_234_567):
        start, end = block_bounds(n_snp, 200)
        assert start[0] == 0 and end[-1] == n_snp - 1
        np.testing.assert_array_equal(start[1:], end[:-1] + 1)
        assert np.all(end >= start)


def test_liability_factor_and_input_checks():
    from gwaslab_agent.algorithm.core.h2 import h2_obs_to_liab
    from gwaslab_agent.algorithm.sem.ldsc_multi import ldsc_multi, liability_factor
    from gwaslab_agent.extension.ldsc.ldsc_regressions import h2_obs_to_liab as ldsc_h2_obs_to_liab

    assert liability_factor(None, 0.1) == 1.0
    assert liability_factor(0.5, np.nan) == 1.0
    assert ldsc_h2_obs_to_liab(.2, np.nan, np.nan) == .2
    # K = 0.1, P = 0.5: K^2 (1-K)^2 / (P (1-P) phi(Phi^-1(0.9))^2)
    assert liability_factor(0.5, 0.1) == pytest.approx(0.0081 / (0.25 * 0.17549833193248685 ** 2))
    assert liability_factor(.5, 1e-20) == pytest.approx(.04557990437411697)
    assert liability_factor(.5, 1e-20) == h2_obs_to_liab(1., .5, 1e-20) == ldsc_h2_obs_to_liab(1., .5, 1e-20)
    with pytest.raises(ValueError, match="two traits"):
        ldsc_multi(np.ones((300, 1)), np.ones((300, 1)), np.ones(300), 1.0)
    with pytest.raises(ValueError, match="n_snp"):
        ldsc_multi(np.ones((300, 2)), np.ones((300, 3)), np.ones(300), 1.0)


def test_vech_order():
    from gwaslab_agent.algorithm.sem.ldsc_multi import vech

    a = np.arange(9.0).reshape(3, 3)
    np.testing.assert_array_equal(vech(a), [0, 3, 6, 4, 7, 8])

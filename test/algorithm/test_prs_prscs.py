"""PRS-CS numpy rewrite: GIG sampler against scipy, Gibbs sampler against the original PRS-CS."""
import numpy as np
import pytest
from scipy import stats

from gwaslab.algorithm.prs.prscs import gig_rvs, prscs_gibbs, symmetrize_ld

# Standardized marginal effects of 3 LD blocks (15 SNPs each, r = 0.7^|i-j|), and the
# posterior means of the original PRS-CS mcmc_gtb (a=1, b=0.5, phi auto, n=20000,
# 30000 iterations, 5000 burn-in, thin 5), averaged over seeds 0-3 (SD across seeds <= 3.6e-4).
BETA_MRG = [0.010299, 0.016812, 0.019062, 0.023703, 0.017785, 0.007688, 0.010715, 0.01668, 0.001562,
            -0.000858, 0.005934, 0.004253, 0.001956, -0.005732, 0.000386, 0.000715, -0.015508, -0.011811,
            -0.025694, -0.026618, -0.038023, -0.019162, -0.021212, -0.006657, -0.004894, -0.005524,
            -0.020737, -0.005868, -0.001784, -0.000208, -0.009667, -0.001731, -0.004566, -0.002358,
            0.012304, 0.00115, 0.00957, 0.020254, 0.015873, 0.01321, 0.010581, 0.007311, -0.00386, 0.0039,
            0.011961]
PRSCS_BETA = [0.0005195, 0.0012587, 0.0016221, 0.0034083, 0.001359, 0.0001684, 0.0005157, 0.0015725,
              -7.97e-05, -0.000245, 0.0003686, 0.000244, 0.0001033, -0.0005, 9.7e-06, 0.0004285, -0.0008701,
              -0.0002501, -0.0021502, -0.0016908, -0.0145425, -0.000484, -0.0012226, 0.0001231, 9.81e-05,
              -1.07e-05, -0.0026457, -0.0001347, 4.12e-05, 9.34e-05, -0.0008747, -0.0001073, -0.0004285,
              -0.0002712, 0.0010694, -0.0001474, 0.0004712, 0.0025878, 0.0011863, 0.000852, 0.0006387,
              0.0003774, -0.0005356, 0.000153, 0.0010275]


def _ld(m=15):
    idx = np.arange(m)
    return symmetrize_ld(0.7 ** np.abs(idx[:, None] - idx[None, :]))


@pytest.mark.parametrize("p,a,b", [(0.5, 2.0, 1e-4), (0.5, 3.0, 5.0), (0.5, 0.1, 100.0),
                                   (-0.7, 1.0, 1.0), (1.5, 4.0, 0.01)])
def test_gig_matches_scipy(p, a, b):
    x = gig_rvs(p, np.full(20000, a), np.full(20000, b), np.random.default_rng(1))
    ref = stats.geninvgauss(p, np.sqrt(a * b), scale=np.sqrt(b / a))
    assert stats.kstest(x, ref.cdf).pvalue > 1e-3
    assert x.mean() == pytest.approx(ref.mean(), rel=0.02)


def test_gig_elementwise_parameters():
    rng = np.random.default_rng(2)
    a = np.repeat([0.5, 50.0], 20000)
    x = gig_rvs(0.5, a, np.ones_like(a), rng)
    assert x.shape == a.shape and np.all(x > 0)
    assert x[:20000].mean() > 5 * x[20000:].mean()


def test_symmetrize_ld_is_symmetric_and_keeps_psd_input():
    r = _ld()
    np.testing.assert_allclose(symmetrize_ld(r), r, atol=1e-12)
    assert symmetrize_ld(np.array([])).size == 0


def test_gibbs_matches_original_prscs():
    fit = prscs_gibbs(BETA_MRG, [_ld()] * 3, 20000, n_iter=12000, n_burnin=2000, seed=1)
    np.testing.assert_allclose(fit.beta, PRSCS_BETA, atol=1.2e-3)
    assert np.corrcoef(fit.beta, PRSCS_BETA)[0, 1] > 0.99
    assert 0 < fit.phi < 1 and fit.sigma > 0 and np.all((fit.psi > 0) & (fit.psi <= 1))


def test_gibbs_fixed_phi_samples_and_seed():
    kw = {"n_iter": 60, "n_burnin": 20, "thin": 5, "phi": 1e-2, "keep_samples": True}
    f1 = prscs_gibbs(BETA_MRG, [_ld(), np.array([]), _ld(), _ld()], 20000, seed=[3, 22], **kw)
    f2 = prscs_gibbs(BETA_MRG, [_ld(), np.array([]), _ld(), _ld()], 20000, seed=[3, 22], **kw)
    assert f1.samples.shape == (45, 8)
    np.testing.assert_allclose(f1.samples.mean(axis=1), f1.beta)
    np.testing.assert_array_equal(f1.beta, f2.beta)
    assert f1.phi == pytest.approx(1e-2)


def test_gibbs_rejects_block_size_mismatch():
    with pytest.raises(ValueError, match="cover"):
        prscs_gibbs(BETA_MRG[:10], [_ld()], 20000, n_iter=2, n_burnin=0, thin=1)

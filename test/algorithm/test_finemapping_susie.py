"""SuSiE-RSS numpy port against susieR 0.14.2 reference values."""
import numpy as np
import pytest
from _support.susie_case import R_PIP, R_PIP_NO_N, P, R, Z
from _support.susie_case import expected as _expected

from gwaslab_agent.algorithm.finemapping.susie import estimate_s_rss, kriging_rss, susie_rss


def test_matches_susier_with_n():
    fit = susie_rss(z=Z, R=R, n=10000)
    np.testing.assert_allclose(fit.pip, _expected(R_PIP), atol=1e-7)
    assert [cs.tolist() for cs in fit.cs] == [[5], [27]]
    assert fit.cs_index.tolist() == [1, 2]
    np.testing.assert_allclose(fit.V[:2], [0.007299, 0.005071], atol=1e-6)
    assert np.all(fit.V[2:] == 0)
    assert fit.elbo[-1] == pytest.approx(-14138.442398, abs=1e-5)
    assert fit.converged


def test_matches_susier_without_n():
    fit = susie_rss(z=Z, R=R)
    np.testing.assert_allclose(fit.pip, _expected(R_PIP_NO_N), atol=1e-7)


def test_bhat_shat_equals_z():
    se = np.full(P, 0.01)
    a = susie_rss(bhat=Z * se, shat=se, R=R, n=10000)
    b = susie_rss(z=Z, R=R, n=10000)
    np.testing.assert_allclose(a.pip, b.pip)


def test_refine_and_l1():
    fit = susie_rss(z=Z, R=R, n=10000, refine=True)
    assert [cs.tolist() for cs in fit.cs] == [[5], [27]]
    one = susie_rss(z=Z, R=R, n=10000, L=1)
    assert one.alpha.shape == (1, P) and len(one.cs) == 1


def test_null_locus_has_no_credible_set():
    fit = susie_rss(z=np.zeros(P), R=R, n=10000)
    assert fit.cs == [] and np.all(fit.pip == 0)


def test_input_errors():
    with pytest.raises(ValueError, match="either z or"):
        susie_rss(R=R, n=100)
    with pytest.raises(ValueError, match="dimension"):
        susie_rss(z=Z[:5], R=R, n=100)
    with pytest.raises(ValueError, match="n must be"):
        susie_rss(z=Z, R=R, n=1)


def test_kriging_flags_allele_flip():
    assert estimate_s_rss(Z, R, n=10000) == pytest.approx(0.0, abs=1e-6)
    flipped = Z.copy()
    flipped[6] = -flipped[6]
    k = kriging_rss(flipped, R, n=10000)
    hits = np.where((k["logLR"] > 2) & (np.abs(k["z"]) > 2))[0]
    assert 6 in hits
    assert k["s"] > 0


def test_bhat_shat_var_y_standardized_like_susier():
    # susie_rss(bhat, shat, var_y = 2.5, n = 10000, R): susie_suff_stat standardizes XtX first.
    shat = 0.01 * (1 + 0.5 * np.sin(np.arange(1, P + 1)))
    fit = susie_rss(bhat=Z * shat, shat=shat, var_y=2.5, n=10000, R=R)
    np.testing.assert_allclose(fit.V[:2], [0.0182480776, 0.0126768737], rtol=1e-6)
    idx = [4, 5, 6, 7, 25, 26, 27, 28, 29]
    np.testing.assert_allclose(fit.pip[idx], [0.0005449181, 0.99927258, 0.0001768336, 0.0000050335,
                                              0.0005330367, 0.0112107945, 0.9837334822, 0.0044627632,
                                              0.0000592637], atol=1e-8)

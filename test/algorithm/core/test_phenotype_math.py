import numpy as np
from scipy.stats import norm
from gwaslab.algorithm.core.phenotype import inverse_normal_ranks, standardized_svd


def test_blom_ties_and_svd():
    np.testing.assert_allclose(
        inverse_normal_ranks([1.5, 1.5, 3, np.nan]),
        [*norm.ppf((np.array([1.5, 1.5, 3]) - 0.375) / 3.25), np.nan],
    )
    x = np.array([[1.0, 2.0], [2.0, 1.0], [5.0, 3.0]])
    scores, loads, var, frac, center, sd = standardized_svd(x, None)
    np.testing.assert_allclose(scores @ loads.T, (x - center) / sd, atol=1e-14)
    np.testing.assert_allclose(var, np.linalg.eigvalsh(np.corrcoef(x.T))[::-1])
    np.testing.assert_allclose(frac.sum(), 1.0)

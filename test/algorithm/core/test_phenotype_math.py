import numpy as np
import pytest
from scipy.stats import norm
from gwaslab_agent.algorithm.core.phenotype import inverse_normal_ranks, standardized_svd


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


@pytest.mark.parametrize("matrix", [
    [[1.0, 2.0, 3.0]],                       # one sample
    [[1.0], [2.0], [4.0]],                   # one trait
    [[1.0, 2.0], [np.nan, 1.0], [5.0, 3.0]],  # incomplete
    [1.0, 2.0, 3.0],                         # not two-dimensional
])
def test_pca_rejects_too_few_samples_or_traits(matrix):
    with pytest.raises(ValueError, match="at least two"):
        standardized_svd(matrix, None)


def test_pca_rejects_constant_trait():
    with pytest.raises(ValueError, match="Constant"):
        standardized_svd([[1.0, 2.0], [2.0, 2.0], [5.0, 2.0]], None)


@pytest.mark.parametrize("components", [0, 2, 1.0, True])
def test_pca_components_within_rank(components):
    # The second trait is twice the first, so the standardized matrix has rank 1.
    x = np.array([[1.0, 2.0], [2.0, 4.0], [5.0, 10.0]])
    with pytest.raises(ValueError, match="numerical rank 1"):
        standardized_svd(x, components)
    assert standardized_svd(x, 1)[0].shape == (3, 1)

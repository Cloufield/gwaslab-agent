"""Check hardcall centering and imputed variance for reference-panel LD."""

import numpy as np

from gwaslab_agent.algorithm.core.genotypes import center_hardcalls, genotype_moments


def test_genotype_variance_includes_mean_imputed_hardcalls():
    calls = np.array([[0, 1, 1, 2, -9, -9], [-9] * 6, [2] * 6], dtype=np.int8)
    counts = np.array([[1, 2, 1, 2], [0, 0, 0, 6], [0, 0, 6, 0]], dtype=np.uint32)
    mean, variance = genotype_moments(counts, 6)
    np.testing.assert_allclose(mean, [1, 0, 2])
    np.testing.assert_allclose(variance, [1 / 3, 0, 0])
    centered = center_hardcalls(calls, mean)
    np.testing.assert_array_equal(centered, [[-1, 0, 0, 1, 0, 0], [0] * 6, [0] * 6])
    np.testing.assert_allclose(np.mean(centered**2, axis=1), variance)

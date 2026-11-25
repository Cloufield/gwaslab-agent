"""Numerical operations on hardcalls for reference-panel LD."""

from __future__ import annotations

import numpy as np


def genotype_moments(counts: np.ndarray, sample_count: int) -> tuple[np.ndarray, np.ndarray]:
    """Return observed means and mean-imputed variances from hardcall counts.

    Parameters
    ----------
    counts : numpy.ndarray
        Counts of hardcalls 0, 1, 2 and missing, one row per variant.
    sample_count : int
        Total number of samples, including those with a missing call.

    Returns
    -------
    tuple of numpy.ndarray
        One mean and one mean-imputed variance per variant.
    """
    n_called = sample_count - counts[:, 3]
    total = counts[:, 1] + 2.0 * counts[:, 2]
    squares = total + 2.0 * counts[:, 2]
    mean = total / np.maximum(n_called, 1)
    variance = np.maximum((squares - total * mean) / sample_count, 0)
    return mean, variance


def center_hardcalls(calls: np.ndarray, means: np.ndarray) -> np.ndarray:
    """Subtract each variant's mean and mean-impute negative hardcalls.

    Parameters
    ----------
    calls : numpy.ndarray
        Variant-by-sample hardcalls with missing calls encoded as negative values.
    means : numpy.ndarray
        Mean of observed hardcalls for each variant.

    Returns
    -------
    numpy.ndarray
        Centered hardcalls with zero at each missing call.
    """
    centered = calls.astype(np.float64)
    centered -= means[:, None]
    centered[calls < 0] = 0
    return centered

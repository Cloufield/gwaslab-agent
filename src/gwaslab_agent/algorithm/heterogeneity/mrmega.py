"""Array calculations for the MR-MEGA adapter in ``extension.mrmega``."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.stats import chi2


class Regression(NamedTuple):
    rows: np.ndarray
    beta: np.ndarray
    se: np.ndarray
    association: np.ndarray
    ancestry: np.ndarray
    residual: np.ndarray


def ancestry_axes(eaf: np.ndarray, num_pcs: int) -> np.ndarray:
    """Compute classical MDS coordinates from a marker-by-cohort EAF matrix.

    Double-centering squared Euclidean distances gives the Gram matrix of
    the centered frequencies. Scaling by the marker count gives mean distances.

    Parameters
    ----------
    eaf : np.ndarray
        Complete frequencies with shape (markers, studies) and at least one marker.
    num_pcs : int
        Number of coordinates to retain, at most the number of studies.

    Returns
    -------
    np.ndarray
        Study coordinates with shape (studies, num_pcs).

    References
    ----------
    Mägi et al. (2017). Trans-ethnic meta-regression of genome-wide association
    studies accounting for ancestry increases power for discovery and improves
    fine-mapping resolution. Human Molecular Genetics, 26, 3639–3650.
    """
    frequencies = np.asarray(eaf, dtype=np.float64)
    centered = frequencies - frequencies.mean(axis=1, keepdims=True)
    gram = (centered.T @ centered) / centered.shape[0]
    values, vectors = np.linalg.eigh(gram)
    tolerance = values[-1] * len(values) * np.finfo(np.float64).eps
    values = values[::-1][:num_pcs]
    vectors = vectors[:, ::-1][:, :num_pcs]
    pivots = np.argmax(np.abs(vectors), axis=0)
    signs = np.where(vectors[pivots, np.arange(num_pcs)] < 0, -1.0, 1.0)
    return vectors * signs * np.sqrt(np.where(values > tolerance, values, 0.0))


def weighted_regression(beta: np.ndarray, se: np.ndarray, design: np.ndarray) -> Regression:
    """Fit inverse-variance weighted regressions with one shared study pattern.

    Return the indices and statistics of full-rank fits. Coefficient standard
    errors use the weighted residual variance and the diagonal of the inverse
    information matrix, obtained from the same SVD used for the fit:
    ``SE_j = sqrt(RSS_w / (K - p) * [(X'WX)^-1]_jj)`` for ``K`` studies and
    ``p`` coefficients. As in MR-MEGA v0.2, the residual variance factor
    ``RSS_w / (K - p)`` has no floor at 1, so a near-perfect fit gives a
    near-zero SE and ``BETA / SE`` can be very large; it is not the joint
    association test, whose P value is computed separately.

    Parameters
    ----------
    beta, se : np.ndarray
        Effects and positive standard errors with shape (variants, studies).
        The ``extension.mrmega`` adapter passes values stored as float32 to
        match MR-MEGA v0.2 (relative precision about 1e-7); they are
        promoted to float64 here.
    design : np.ndarray
        Shared design with shape (studies, coefficients), including an intercept.

    Returns
    -------
    Regression
        Coefficients, standard errors and three chi-square statistics for fitted rows.

    References
    ----------
    Mägi et al. (2017), Human Molecular Genetics, 26, 3639–3650.
    """
    beta = np.asarray(beta, dtype=np.float64)
    inverse_se = 1.0 / np.asarray(se, dtype=np.float64)
    weighted_design = inverse_se[:, :, None] * design
    response = inverse_se * beta
    left, singular, right = np.linalg.svd(weighted_design, full_matrices=False)
    tolerance = max(design.shape) * np.finfo(np.float64).eps * singular[:, 0]
    rows = np.flatnonzero(singular[:, -1] > tolerance)
    inverse_singular = 1.0 / singular[rows]
    projection = (left[rows].swapaxes(1, 2) @ response[rows, :, None])[..., 0]
    scaled_right = right[rows] * inverse_singular[:, :, None]
    coefficients = (projection[:, None, :] @ scaled_right)[:, 0, :]

    weights = inverse_se[rows] ** 2
    observed = beta[rows]
    weighted_mean = (weights * observed).sum(axis=1) / weights.sum(axis=1)
    total = (weights * (observed - weighted_mean[:, None]) ** 2).sum(axis=1)
    total_zero = (response[rows] ** 2).sum(axis=1)
    residual = (weights * (observed - coefficients @ design.T) ** 2).sum(axis=1)
    covariance_diag = (scaled_right ** 2).sum(axis=1)
    standard_errors = np.sqrt(residual[:, None] * covariance_diag / (design.shape[0] - design.shape[1]))
    return Regression(rows, coefficients, standard_errors, np.abs(total_zero - residual),
                      np.abs(total - residual), residual)


def genomic_control_lambda(statistics: np.ndarray, df: int | None = None) -> float:
    """Compute the v0.2 genomic-control factor, or NaN if it is undefined.

    Parameters
    ----------
    statistics : np.ndarray
        One-dimensional array of observed chi-square statistics.
    df : int or None
        Output association degrees of freedom. None uses the v0.2 input GC constant.

    Returns
    -------
    float
        Ratio of the v0.2 sample order statistic to the expected median.
    """
    size = len(statistics)
    if size < 2:
        return np.nan
    middle = size // 2
    if size % 2:
        median = np.partition(statistics, middle - 1)[middle - 1]
    else:
        middle_pair = np.partition(statistics, (middle - 1, middle))[middle - 1:middle + 1]
        median = 0.5 * middle_pair[0] + 0.5 * middle_pair[1]
    expected = 0.4549364 if df is None else chi2.ppf(0.5, df)
    ratio = median / expected
    return float(ratio) if np.isfinite(ratio) and ratio > 0 else np.nan


def chi_square_p(statistics: np.ndarray, df: int | np.ndarray) -> np.ndarray:
    """Compute MR-MEGA tail probabilities, leaving zero tests undefined.

    Parameters
    ----------
    statistics : np.ndarray
        Observed chi-square statistics.
    df : int or np.ndarray
        Degrees of freedom, broadcastable to the shape of statistics.

    Returns
    -------
    np.ndarray
        Upper-tail probabilities at positive values with positive degrees of freedom.
    """
    degrees = np.broadcast_to(df, statistics.shape)
    valid = np.isfinite(statistics) & (statistics > 0) & (degrees > 0)
    p = np.full(statistics.shape, np.nan)
    p[valid] = chi2.sf(statistics[valid], degrees[valid])
    return p

"""Numerical kernels for quantitative phenotypes."""

import numpy as np


def inverse_normal_ranks(ranks, c=3 / 8):
    r"""Map observed ranks to standard normal quantiles and preserve missing positions.

    Parameters
    ----------
    ranks : array-like
        One-based average ranks, optionally containing NaN.
    c : float
        Offset in the plotting position (rank - c) / (n + 1 - 2c).

    Notes
    -----
    With $r_i$ the one-based average rank among $n$ observed values,

    $$
    y_i^\star=\Phi^{-1}\left(\frac{r_i-c}{n+1-2c}\right),\qquad c=3/8\ \text{by default}.
    $$

    Ties share an average rank. Missing values keep their positions
    and contribute neither a rank nor a count.

    References
    ----------
    [Beasley et al. (2009), rank-based inverse normal transformations](https://doi.org/10.1007/s10519-009-9281-0).
    """
    from scipy.special import ndtri

    ranks = np.asarray(ranks, dtype=float)
    n = np.count_nonzero(~np.isnan(ranks))
    return ndtri((ranks - c) / (n + 1 - 2 * c))


def standardized_svd(matrix, components):
    r"""Decompose centered columns scaled by their sample standard deviation.

    Parameters
    ----------
    matrix : array-like
        Complete finite sample-by-trait matrix.
    components : int or None
        Number of components, up to the numerical rank.

    Notes
    -----
    Standardize each trait using its sample SD, with denominator $n-1$.
    With the standardized matrix $X=UDV^\top$,

    $$
    \text{scores}=UD,\qquad \text{loadings}=V,\qquad
    \lambda_j=\frac{D_{jj}^2}{n-1}.
    $$

    The explained variance fraction divides each $\lambda_j$ by the
    sum over all components. A score and its loading can be jointly
    sign-flipped without altering the decomposition.

    References
    ----------
    [Jolliffe and Cadima (2016), principal component analysis](https://doi.org/10.1098/rsta.2015.0202).
    """
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2 or min(matrix.shape) < 2 or not np.isfinite(matrix).all():
        raise ValueError("PCA requires at least two complete samples and two finite traits")
    center, scale = matrix.mean(axis=0), matrix.std(axis=0, ddof=1)
    if (scale == 0).any():
        raise ValueError("Constant trait in the complete PCA sample")
    u, singular, loadings = np.linalg.svd((matrix - center) / scale, full_matrices=False)
    rank = int((singular > singular[0] * max(matrix.shape) * np.finfo(float).eps).sum())
    n = rank if components is None else components
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or not 1 <= n <= rank:
        raise ValueError(f"components must be an integer between 1 and numerical rank {rank}")
    variance = singular**2 / (len(matrix) - 1)
    return u[:, :n] * singular[:n], loadings[:n].T, variance[:n], variance[:n] / variance.sum(), center, scale


def ols_residuals(y, design):
    r"""Fit a full-rank least squares model and return raw residuals and coefficients.

    Parameters
    ----------
    y : array-like
        Finite quantitative outcomes from the fitting sample.
    design : array-like
        Finite design matrix with an intercept, one row per outcome.

    Notes
    -----
    For response $y$ and design $X$, solve

    $$
    \hat\beta=\arg\min_\beta\|y-X\beta\|_2^2,\qquad
    e=y-X\hat\beta.
    $$

    Residuals retain the outcome units. The design requires full rank
    and more rows than columns. A fit within floating-point roundoff of
    exact has zero residuals.

    References
    ----------
    [R stats, fitting linear models](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html).
    """
    y = np.asarray(y, dtype=float)
    design = np.asarray(design, dtype=float)
    if y.ndim != 1 or design.ndim != 2 or len(y) != len(design):
        raise ValueError("OLS needs a design row for each quantitative outcome")
    if len(y) <= design.shape[1]:
        raise ValueError("OLS needs more complete individuals than fitted coefficients")
    if not np.isfinite(y).all() or not np.isfinite(design).all():
        raise ValueError("OLS requires finite complete observations")
    beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    if rank < design.shape[1]:
        raise ValueError("OLS covariate design is rank deficient")
    residual = y - design @ beta
    # Ranking a perfectly fitted outcome would turn roundoff into a phenotype.
    tolerance = np.finfo(float).eps * design.shape[1] * np.max(np.abs(y))
    if np.max(np.abs(residual)) <= tolerance:
        residual.fill(0.0)
    return residual, beta

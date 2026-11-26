"""Single-instrument SMR and the HEIDI test for independent samples."""

from math import exp

import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
from scipy.stats import chi2


def smr_wald(bx, sx, by, sy):
    r"""Return the ratio, delta-method standard error and two-sided P value.

    Parameters
    ----------
    bx, sx, by, sy : float or array_like
        QTL effect and SE followed by GWAS effect and SE on the same allele.

    Notes
    -----
    For QTL effect $b_X$ and GWAS effect $b_Y$ on the same allele,

    $$
    \hat b_{\mathrm{SMR}}=\frac{b_Y}{b_X},\qquad
    s_{\mathrm{SMR}}^2=\frac{s_Y^2}{b_X^2}+\frac{b_Y^2s_X^2}{b_X^4}.
    $$

    The delta variance assumes independent sampling errors. The P value is
    the two-sided normal tail of $\hat b_{\mathrm{SMR}}/s_{\mathrm{SMR}}$.

    References
    ----------
    [Zhu et al. (2016), summary-data-based Mendelian randomization](https://doi.org/10.1038/ng.3538).
    """
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        effect = np.divide(by, bx)
        se = np.hypot(np.divide(sy, bx), np.divide(effect * sx, bx))
        p = 2 * ndtr(-abs(np.divide(effect, se)))
    return effect, se, p


def strongest_heidi(indices, z, limit):
    """Preserve input order unless truncation by absolute QTL Z is needed.

    Parameters
    ----------
    indices : numpy.ndarray
        Candidate row indices.
    z : numpy.ndarray
        QTL Z scores indexed by row.
    limit : int
        Maximum number of retained indices.
    """
    if len(indices) <= limit:
        return indices
    return indices[np.argsort(-np.abs(z[indices]), kind="stable")[:limit]]


def heidi_candidates(z, p_threshold, limit):
    """Apply the QTL significance filter and cap the LD pruning candidates.

    Parameters
    ----------
    z : numpy.ndarray
        QTL Z scores indexed by row.
    p_threshold : float
        Lower-tail cutoff in two-sided QTL P units.
    limit : int
        Maximum number of candidates passed to pruning.
    """
    cutoff = np.sqrt(ndtri(p_threshold / 2)**2 + 1e-6)
    indices = np.flatnonzero(np.abs(z) > cutoff)
    return strongest_heidi(indices, z, limit)


def heidi_prune(ld, upper_r2):
    """Mark one endpoint of each high-LD pair using its number of high-LD neighbors.

    Parameters
    ----------
    ld : numpy.ndarray
        Signed correlation matrix in candidate row order.
    upper_r2 : float
        Squared LD above which a pair is pruned.
    """
    left, right = np.nonzero(np.triu(np.abs(ld) > np.sqrt(upper_r2), k=1))
    degree = np.bincount(np.concatenate((left, right)), minlength=len(ld))
    removed = np.where(degree[left] >= degree[right], left, right)
    keep = np.ones(len(ld), dtype=bool)
    keep[removed] = False
    return np.flatnonzero(keep)


def _smr_normal_sf(z):
    """Use the Abramowitz and Stegun 26.2.17 approximation used by SMR 1.4.3."""
    t = 1 / (1 + 0.2316419 * abs(z))
    coefficients = (0.31938153, -0.356563782, 1.781477937, -1.821255978, 1.330274429)
    tail = exp(-0.5 * z * z) * t * polyval(t, coefficients) / 2.50662827463
    return 1 - tail if z < 0 else tail


def _weighted_chi2_sf(statistic, weights):
    """Evaluate the weighted chi-square tail by Kuonen's approximation."""
    scale = weights.max()
    if scale <= 0 or not np.isfinite(statistic):
        return np.nan
    x = statistic / scale
    weights = weights / scale
    if x == 0 and weights.min() >= 0:
        return 1.0

    def derivative(t):
        """Evaluate the first derivative of the centered cumulant function.

        Parameters
        ----------
        t : float
            Saddlepoint candidate.
        """
        return np.sum(weights / (1 - 2 * t * weights)) - x

    if weights.min() < 0:
        lower = 0.499995 / weights.min()
    elif x > weights.sum():
        lower = -0.01
    else:
        lower = -0.5 * len(weights) / x
    upper = 0.499995
    if derivative(lower) <= 0 <= derivative(upper):
        saddle = brentq(derivative, lower, upper, xtol=1e-10)
        if abs(saddle) >= 1e-4:
            cumulant = -0.5 * np.log1p(-2 * saddle * weights).sum()
            curvature = 2 * np.square(weights / (1 - 2 * saddle * weights)).sum()
            w = np.copysign(np.sqrt(2 * (saddle * x - cumulant)), saddle)
            v = saddle * np.sqrt(curvature)
            probability = _smr_normal_sf(w + np.log(v / w) / w)
            if np.isfinite(probability):
                return probability

    # The saddlepoint expression is ill-conditioned around its mean.
    total, squares = weights.sum(), weights @ weights
    return chi2.sf(x * total / squares, total**2 / squares) if total > 0 else np.nan


def heidi_p(bx, sx, by, sy, ld, anchor):
    r"""Test heterogeneity of dependent ratio estimates around the anchor SNP.

    Parameters
    ----------
    bx, sx, by, sy : numpy.ndarray
        Aligned QTL effects and SEs followed by GWAS effects and SEs.
    ld : numpy.ndarray
        Signed LD in the same variant order and allele coding as the effects.
    anchor : int
        Index of the anchor variant.

    Notes
    -----
    With ratios $t_i=b_{Yi}/b_{Xi}$, inverse QTL Z scores $u_i=s_{Xi}/b_{Xi}$
    and signed LD $R$, use the bias-corrected ratio covariance

    $$
    C_{ij}=R_{ij}\left(\frac{s_{Yi}s_{Yj}}{b_{Xi}b_{Xj}}+t_i u_i t_j u_j\right)
           -(t_i u_i^2)(t_j u_j^2).
    $$

    For anchor $a$, form the covariance of $t_i-t_a$ from $C$ and add
    $10^{-8}$ to its diagonal. Sum the squared contrasts divided by their
    variances. The null distribution is a weighted sum of chi-squares with
    one degree of freedom, with weights from the eigenvalues of the
    contrast correlation matrix. The tail uses a saddlepoint approximation
    with a moment-matched fallback near the mean or when the approximation
    is unavailable. As in SMR 1.4.3, the saddlepoint's final upper normal
    tail uses the Abramowitz and Stegun 26.2.17 polynomial approximation,
    not an exact normal CDF; its absolute error is below $7.5\times10^{-8}$,
    but its relative error grows in the far tail (about 2% at $z=10$).
    Invalid contrast variances or correlations yield a missing P value.

    References
    ----------
    [Zhu et al. (2016), HEIDI](https://doi.org/10.1038/ng.3538).

    [Kuonen (1999), saddlepoint approximations for quadratic forms](https://doi.org/10.1093/biomet/86.4.929).

    Abramowitz, M., & Stegun, I. A. (1964). Handbook of Mathematical Functions, formula 26.2.17.
    """
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        ratio = by / bx
        inv_z = sx / bx
        covariance = ld * (np.outer(sy / bx, sy / bx) + np.outer(ratio * inv_z, ratio * inv_z))
        covariance -= np.outer(ratio * inv_z**2, ratio * inv_z**2)
        rest = np.flatnonzero(np.arange(len(bx)) != anchor)
        cross = covariance[anchor, rest]
        contrasts = covariance[np.ix_(rest, rest)] + covariance[anchor, anchor] - cross[:, None] - cross
        variance = contrasts.diagonal() + 1e-8
        if not np.isfinite(contrasts).all() or np.any(variance <= 0):
            return np.nan
        contrasts.flat[::len(rest) + 1] = variance
        correlation = contrasts / np.sqrt(np.outer(variance, variance))
        statistic = np.sum((ratio[rest] - ratio[anchor])**2 / variance)
        if not np.isfinite(correlation).all():
            return np.nan
        try:
            weights = np.linalg.eigvalsh(correlation)
        except np.linalg.LinAlgError:
            return np.nan
        return _weighted_chi2_sf(statistic, weights)

"""Two-sample MR estimators adapted from TwoSampleMR v0.7.14 (c08ab8a).

The table workflow lives in ``gwaslab_agent.analysis.two_sample_mr``.

https://github.com/MRCIEU/TwoSampleMR/tree/v0.7.14/R
Copyright (c) 2019 Gibran Hemani

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import betainccinv, betaincinv
from scipy.stats import chi2, norm, t

_NAN = float("nan")
_BOOTSTRAPS = 1000
_DENSITY_GRID = 512


@dataclass(frozen=True)
class MREstimate:
    beta: float = _NAN
    se: float = _NAN
    p: float = _NAN
    q: float = _NAN
    q_df: float = _NAN
    q_p: float = _NAN
    intercept: float = _NAN
    intercept_se: float = _NAN
    intercept_p: float = _NAN


def _z_p(beta, se):
    with np.errstate(divide="ignore", invalid="ignore"):
        return 2 * norm.sf(np.abs(np.divide(beta, se)))


def mr_wald_ratios(
    beta_x: ArrayLike, beta_y: ArrayLike, se_y: ArrayLike,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    r"""Per-SNP Wald ratios with first-order standard errors.

    Parameters
    ----------
    beta_x, beta_y, se_y : array_like
        Aligned exposure and outcome effects and positive outcome SEs.

    Notes
    -----
    With exposure and outcome effects aligned to the same allele,

    $$
    \hat\theta_j=\frac{b_{Yj}}{b_{Xj}},\qquad
    s_{\hat\theta_j}=\frac{s_{Yj}}{|b_{Xj}|}.
    $$

    The first-order SE uses outcome uncertainty. P is the two-sided normal
    tail of the ratio divided by its SE. The ratio is in outcome effect units
    per exposure effect unit.

    References
    ----------
    [TwoSampleMR 0.7.14, Wald ratio](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.14/R/mr.R).
    """
    beta_x, beta_y, se_y = (np.asarray(values, dtype=float) for values in (beta_x, beta_y, se_y))
    beta = beta_y / beta_x
    se = se_y / np.abs(beta_x)
    return beta, se, _z_p(beta, se)


def _ivw_se(information, q, df, *, mre):
    dispersion = q / df
    return np.sqrt((dispersion if mre else np.maximum(1, dispersion)) / information)


def mr_ivw(beta_x: ArrayLike, beta_y: ArrayLike, se_y: ArrayLike, *, mre: bool = False) -> MREstimate:
    r"""Weighted regression through zero with multiplicative random effects.

    Parameters
    ----------
    beta_x, beta_y, se_y : array_like
        Aligned exposure and outcome effects and positive outcome SEs.
    mre : bool
        Use the observed dispersion without flooring it at one.

    Notes
    -----
    With $w_j=1/s_{Yj}^2$ and $k$ instruments,

    $$
    I=\sum_j w_j b_{Xj}^2,\qquad
    \hat\theta=\frac{\sum_j w_j b_{Xj}b_{Yj}}{I},\qquad
    Q=\sum_j w_j(b_{Yj}-\hat\theta b_{Xj})^2.
    $$

    The variance of $\hat\theta$ is $\max(1,Q/(k-1))/I$ by default.
    With multiplicative random effects and no dispersion floor, it is
    $Q/((k-1)I)$. The effect test uses a normal tail and Q uses a
    chi-square tail with $k-1$ degrees of freedom. At least two instruments
    are required.

    References
    ----------
    [TwoSampleMR 0.7.14, inverse-variance weighting](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.14/R/mr.R).
    """
    beta_x, beta_y, se_y = (np.asarray(values, dtype=float) for values in (beta_x, beta_y, se_y))
    df = len(beta_x) - 1
    if df < 1:
        return MREstimate()
    x = beta_x / se_y
    y = beta_y / se_y
    information = x @ x
    beta = (x @ y) / information
    residual = (beta_y - beta * beta_x) / se_y
    q = residual @ residual
    se = _ivw_se(information, q, df, mre=mre)
    return MREstimate(beta, se, _z_p(beta, se), q, df, chi2.sf(q, df))


def _sum_except_each(values):
    """Sum the other entries without subtracting a potentially dominant entry."""
    return np.r_[0.0, np.cumsum(values[:-1])] + np.r_[np.cumsum(values[:0:-1])[::-1], 0.0]


def mr_ivw_leave_one_out(
    beta_x: ArrayLike, beta_y: ArrayLike, se_y: ArrayLike, full_beta: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """IVW refits with each SNP omitted, using the weighted sufficient statistics.

    Parameters
    ----------
    beta_x, beta_y, se_y : array_like
        Aligned exposure and outcome effects and positive outcome SEs.
    full_beta : float
        IVW slope fitted with all instruments.
    """
    beta_x, beta_y, se_y = (np.asarray(values, dtype=float) for values in (beta_x, beta_y, se_y))
    x = beta_x / se_y
    y = beta_y / se_y
    information = _sum_except_each(x * x)
    beta = _sum_except_each(x * y) / information
    residual = (beta_y - full_beta * beta_x) / se_y
    q = np.maximum(0, _sum_except_each(residual ** 2) - information * (beta - full_beta) ** 2)
    se = _ivw_se(information, q, len(x) - 2, mre=False)
    return beta, se, _z_p(beta, se)


def mr_egger(beta_x: ArrayLike, beta_y: ArrayLike, se_y: ArrayLike) -> MREstimate:
    r"""Weighted regression with an intercept after orienting exposure effects positive.

    Parameters
    ----------
    beta_x, beta_y, se_y : array_like
        Aligned exposure and outcome effects and positive outcome SEs.

    Notes
    -----
    Flip both effects together when the exposure effect is negative. Fit

    $$
    (\hat\alpha,\hat\theta)
    =\arg\min_{\alpha,\theta}\sum_j
    \frac{(\operatorname{sgn}(b_{Xj})b_{Yj}-\alpha-\theta|b_{Xj}|)^2}{s_{Yj}^2}.
    $$

    The residual sum is Q with $k-2$ degrees of freedom. Slope and
    intercept use two-sided Student t tests with $k-2$ degrees of freedom
    and dispersion floored at one. The intercept measures average
    directional pleiotropy under the model's assumptions. The fit needs
    at least three instruments and variation in the oriented exposure effects.

    References
    ----------
    [Bowden et al. (2015), MR-Egger](https://doi.org/10.1093/ije/dyv080).
    """
    beta_x, beta_y, se_y = (np.asarray(values, dtype=float) for values in (beta_x, beta_y, se_y))
    df = len(beta_x) - 2
    if df < 1:
        return MREstimate()
    x = np.abs(beta_x)
    y = np.copysign(1.0, beta_x) * beta_y
    w = 1 / se_y ** 2
    weight = w.sum()
    mean_x, mean_y = (w @ x) / weight, (w @ y) / weight
    xc = x - mean_x
    information = w @ (xc ** 2)
    # stats::lm uses a 1e-7 QR rank tolerance on the weighted design.
    if information <= 1e-14 * (w @ (x ** 2)):
        return MREstimate()
    beta = (w * xc) @ (y - mean_y) / information
    intercept = mean_y - beta * mean_x
    q = w @ ((y - mean_y - beta * xc) ** 2)
    dispersion = max(1, q / df)
    se = np.sqrt(dispersion / information)
    intercept_se = np.sqrt(dispersion * (1 / weight + mean_x ** 2 / information))
    return MREstimate(beta, se, 2 * t.sf(abs(beta / se), df), q, df, chi2.sf(q, df),
                      intercept, intercept_se, 2 * t.sf(abs(intercept / intercept_se), df))


def _delta_ratio_se(beta_x, beta_y, se_x, se_y):
    return np.hypot(se_y / beta_x, (beta_y / beta_x) * (se_x / beta_x))


def _median_ratio(ratios, weights):
    order = np.argsort(ratios, kind="stable")
    sorted_weights = weights[order]
    centers = (np.cumsum(sorted_weights) - 0.5 * sorted_weights) / sorted_weights.sum()
    return np.interp(0.5, centers, ratios[order])


def _mad(values):
    return 1.4826 * np.median(np.abs(values - np.median(values)))


def _mode_ratio(ratios, weights):
    """Gaussian density peak on the default R >= 4.4 stats::density grid."""
    n = _DENSITY_GRID
    bw = max(1e-8, 0.9 * min(np.std(ratios, ddof=1), _mad(ratios)) / len(ratios) ** 0.2)
    left, right = ratios.min() - 3 * bw, ratios.max() + 3 * bw
    low, high = left - 4 * bw, right + 4 * bw
    step = (high - low) / (n - 1)
    position = (ratios - low) / step
    index = position.astype(int)
    fraction = position - index
    mass = (np.bincount(index, weights * (1 - fraction), minlength=2 * n)
            + np.bincount(index + 1, weights * fraction, minlength=2 * n))
    offsets = np.arange(2 * n)
    kernel = np.exp(-0.5 * (np.minimum(offsets, 2 * n - offsets) * step / bw) ** 2)
    convolved = np.fft.irfft(np.fft.rfft(mass) * np.fft.rfft(kernel))
    grid = np.linspace(left, right, n)
    density = np.interp(grid, np.linspace(low, high, n), convolved[:n].clip(min=0))
    return grid[np.argmax(density)]


def _bootstrap_ratio_se(draws: Iterable[np.ndarray], weights, *, mode: bool) -> float:
    """Summarize supplied bootstrap draws, independently of the RNG."""
    estimator = _mode_ratio if mode else _median_ratio
    estimates = np.fromiter((estimator(draw, weights) for draw in draws), dtype=float)
    return _mad(estimates) if mode else np.std(estimates, ddof=1)


def mr_ratio_estimate(
    beta_x: ArrayLike, beta_y: ArrayLike, se_x: ArrayLike, se_y: ArrayLike,
    method: str, rng: np.random.Generator,
) -> MREstimate:
    r"""Weighted median or (simple/weighted) kernel mode with parametric bootstrap.

    Parameters
    ----------
    beta_x, beta_y, se_x, se_y : array_like
        Aligned exposure and outcome effects and their positive SEs.
    method : str
        Weighted median, simple mode or weighted mode method ID.
    rng : numpy.random.Generator
        Generator for the parametric bootstrap draws.

    Notes
    -----
    Start with ratios $r_j=b_{Yj}/b_{Xj}$ and independent-sample delta variances

    $$
    v_j=\frac{s_{Yj}^2}{b_{Xj}^2}
    +\frac{b_{Yj}^2s_{Xj}^2}{b_{Xj}^4}.
    $$

    The weighted median interpolates at 0.5 between centered cumulative
    inverse-variance weights over the sorted ratios. The mode finds the
    peak of a Gaussian kernel density on a 512-point grid, using equal or
    inverse-variance weights. The median bootstraps exposure and outcome
    effects independently and takes the sample SD of the fitted medians.
    The mode bootstraps ratios from their normal approximations and takes
    the scaled median absolute deviation of the fitted modes. Both use
    1,000 replicates and require at least three instruments. The median
    uses a normal tail and the modes use a Student t tail with $k-1$
    degrees of freedom.

    References
    ----------
    [Bowden et al. (2016), weighted median](https://doi.org/10.1002/gepi.21965).

    [Hartwig et al. (2017), mode-based estimation](https://doi.org/10.1093/ije/dyx102).
    """
    beta_x, beta_y, se_x, se_y = (np.asarray(values, dtype=float) for values in (beta_x, beta_y, se_x, se_y))
    if len(beta_x) < 3:
        return MREstimate()
    ratios = beta_y / beta_x
    ratio_se = _delta_ratio_se(beta_x, beta_y, se_x, se_y)
    mode = method != "mr_weighted_median"
    weights = np.ones_like(ratios) if method == "mr_simple_mode" else ratio_se ** -2
    weights /= weights.sum()
    if mode:
        beta = _mode_ratio(ratios, weights)
        draws = (rng.normal(ratios, ratio_se) for _ in range(_BOOTSTRAPS))
    else:
        beta = _median_ratio(ratios, weights)
        draws = (rng.normal(beta_y, se_y) / rng.normal(beta_x, se_x) for _ in range(_BOOTSTRAPS))
    se = _bootstrap_ratio_se(draws, weights, mode=mode)
    with np.errstate(divide="ignore", invalid="ignore"):
        statistic = abs(np.divide(beta, se))
    p = 2 * (t.sf(statistic, len(ratios) - 1) if mode else norm.sf(statistic))
    return MREstimate(beta, se, p)


def mr_r2_from_bsen(beta: ArrayLike, se: ArrayLike, n: ArrayLike) -> NDArray[np.float64]:
    r"""Compute quantitative-trait per-SNP R² as in TwoSampleMR ``get_r_from_bsen``.

Parameters
----------
beta, se, n : array_like
    Per-allele effects, positive standard errors, and sample sizes greater than two.

Returns
-------
numpy.ndarray
    Per-SNP R². Unavailable or invalid inputs yield NaN.

Notes
-----
Uses $z^2/(N-2+z^2)$, where $z$ is the effect divided by its standard error.

References
----------
[TwoSampleMR 0.7.14, get_r_from_bsen](https://github.com/MRCIEU/TwoSampleMR/blob/v0.7.14/R/add_rsq.r#L203).
"""
    beta, se, n = np.broadcast_arrays(*(np.asarray(values, dtype=float) for values in (beta, se, n)))
    valid = np.isfinite(beta) & np.isfinite(se) & (se > 0) & np.isfinite(n) & (n > 2)
    r2 = np.full(beta.shape, np.nan)
    with np.errstate(over="ignore", invalid="ignore"):
        z2 = (beta[valid] / se[valid]) ** 2
        r2[valid] = z2 / (n[valid] - 2 + z2)
    return r2


def mr_r2_from_pn(p: ArrayLike, n: ArrayLike) -> NDArray[np.float64]:
    """Approximate quantitative-trait R² from valid P and N, as in get_r_from_pn.

    Parameters
    ----------
    p, n : array_like
        Two-sided P values in (0, 1] and sample sizes greater than two.
    """
    p, n = np.broadcast_arrays(np.asarray(p, dtype=float), np.asarray(n, dtype=float))
    df = n - 1
    lower = p <= 0.5
    # x = F / (df + F). Invert the F upper tail without evaluating 1 - P.
    x = np.empty_like(p)
    x[lower] = 1 - betaincinv(df[lower] / 2, 0.5, p[lower])
    x[~lower] = betainccinv(0.5, df[~lower] / 2, p[~lower])
    return df * x / (df - 1 + x)


def mr_steiger(
    r2_x: ArrayLike, r2_y: ArrayLike, n_x: ArrayLike, n_y: ArrayLike,
) -> tuple[float, float, bool | None, float]:
    r"""Steiger direction and Fisher z test of the two aggregate correlations.

    Parameters
    ----------
    r2_x, r2_y : array_like
        Per-instrument explained variance in exposure and outcome order.
    n_x, n_y : array_like
        Exposure and outcome sample sizes per instrument.

    Notes
    -----
    Let $R_T^2=\sum_j r_{Tj}^2$ for trait $T$ and let $\bar N_T$ be the
    mean instrument sample size for that trait. The exposure-to-outcome
    direction is reported when $R_X^2>R_Y^2$. For valid finite inputs,

    $$
    Z_{\rm Steiger}=
    \frac{\operatorname{atanh}(\sqrt{R_X^2})-
          \operatorname{atanh}(\sqrt{R_Y^2})}
         {\sqrt{1/(\bar N_X-3)+1/(\bar N_Y-3)}}.
    $$

    Use a two-sided normal tail. Missing per-SNP R² prevents the aggregate
    comparison. At a single aggregate of one the Fisher limit gives P=0
    for a smaller opposing aggregate. When both aggregates equal one the
    test P is missing.

    References
    ----------
    [Hemani et al. (2017), Steiger directionality](https://doi.org/10.1371/journal.pgen.1007081).
    """
    x = float(np.asarray(r2_x, dtype=float).sum())
    y = float(np.asarray(r2_y, dtype=float).sum())
    if not (0 <= x <= 1 and 0 <= y <= 1):
        return x, y, None, _NAN
    direction = x > y
    n_x, n_y = np.asarray(n_x, dtype=float), np.asarray(n_y, dtype=float)
    if not (n_x.size and n_y.size and np.isfinite(n_x).all() and np.isfinite(n_y).all()
            and (n_x > 2).all() and (n_y > 2).all()):
        return x, y, direction, _NAN
    n1, n2 = float(np.mean(n_x)), float(np.mean(n_y))
    if not (n1 > 3 and n2 > 3 and np.isfinite(n1) and np.isfinite(n2)):
        return x, y, direction, _NAN
    if x == 1 or y == 1:
        return x, y, direction, 0.0 if x != y else _NAN
    totals = np.array([x, y])
    z = np.log1p(np.sqrt(totals)) - 0.5 * np.log1p(-totals)
    statistic = (z[0] - z[1]) / np.sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
    return x, y, direction, 2 * norm.sf(abs(statistic))

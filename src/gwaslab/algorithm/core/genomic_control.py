"""Genomic inflation factor (lambda GC) calculations.

Every route converts its input to one-degree-of-freedom chi-square values and takes the same
statistic, ``quantile(chi2, q) / F_1^{-1}(q)``, so equivalent inputs give the same lambda
whatever their length or scale. MLOG10P is converted from the log tail, never back to P.
"""

from __future__ import annotations

import numpy as np

DEFAULT_QUANTILE = 0.5


def _expected_chi2(quantile: float) -> float:
    import scipy.stats as stats
    return float(stats.chi2.ppf(quantile, df=1))


def _lambda(chisq: np.ndarray, quantile: float) -> float:
    """q-quantile of the finite chi-square values over the null chi-square quantile."""
    chisq = np.asarray(chisq, dtype=float)
    chisq = chisq[~np.isnan(chisq)]
    if chisq.size == 0:
        return float("nan")
    # linear-interpolation quantile (numpy's default) that keeps inf: P = 0 is a chi-square of inf
    x = np.sort(chisq)
    h = (x.size - 1) * quantile
    lo, hi = x[int(np.floor(h))], x[int(np.ceil(h))]
    observed = lo if lo == hi else lo + (h - np.floor(h)) * (hi - lo)
    return float(observed) / _expected_chi2(quantile)


def lambda_gc_from_p(
    p: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    r"""Compute genomic inflation factor lambda from P-values.

Parameters
----------
p : numpy.ndarray
    Two-sided P-values in [0, 1]. Nonfinite values are removed; P = 0 counts as an
    infinite chi-square.
quantile : float, default 0.5
    Quantile $q$ of the observed and the null chi-square distribution.
Returns
-------
float
    Genomic inflation factor (lambda GC), or ``nan`` if no valid values.

Notes
-----
$$
\lambda=\frac{Q_q\left(S_1^{-1}(P_i)\right)}{F_1^{-1}(q)}.
$$

Each P is converted to its one-degree-of-freedom chi-square $x_i=S_1^{-1}(P_i)$, with
$S_1$ the survival function; $Q_q$ is the sample $q$-quantile (linear interpolation, so the
median of an even number of values is the mean of the middle two chi-square values) and
$F_1^{-1}$ the null quantile function. The `MLOG10P` route gets $x_i$ from the log tail,
$x_i=\Phi^{-1}\!\left(e^{-m_i\ln 10-\ln 2}\right)^2$ evaluated in log space, so values
beyond the float range of P stay finite.

References
----------
[Devlin & Roeder (1999)](https://pubmed.ncbi.nlm.nih.gov/11315092/). Genomic control for association studies. Biometrics, 55(4), 997–1004.
"""
    import scipy.stats as stats
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p)]
    return _lambda(stats.chi2.isf(p, df=1), quantile)


def lambda_gc_from_mlog10p(
    mlog10p: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    """Compute lambda GC from -log10(P) values.

Parameters
----------
mlog10p : numpy.ndarray
    Minus log10 P-values. Nonfinite values are removed.
quantile : float, default 0.5
    Quantile of the observed and the null chi-square distribution.
Returns
-------
float
    Genomic inflation factor, or ``nan`` if no valid values.

References
----------
    Devlin, B., & Roeder, K. (1999). Genomic control for association studies.
    Biometrics, 55(4), 997–1004.
"""
    from scipy.special import ndtri_exp
    mlog10p = np.asarray(mlog10p, dtype=float)
    mlog10p = mlog10p[np.isfinite(mlog10p)]
    # two-sided P = 2 Phi(-|z|): |z| = -Phi^{-1}(P / 2), with log(P / 2) = -m ln 10 - ln 2
    z = ndtri_exp(-mlog10p * np.log(10.0) - np.log(2.0))
    return _lambda(z ** 2, quantile)


def lambda_gc_from_z(
    z: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    r"""Compute lambda GC from Z-scores.

Parameters
----------
z : numpy.ndarray
    Z-scores. Nonfinite values are removed.
quantile : float, default 0.5
    Quantile $q$ of the observed and the null chi-square distribution.
Returns
-------
float
    Genomic inflation factor, or ``nan`` if no valid values.

Notes
-----
$$
\lambda=\frac{Q_q(z_i^2)}{F_1^{-1}(q)}.
$$

$Q_q$ is the sample $q$-quantile and $F_1^{-1}(q)$ the null chi-square quantile with one
degree of freedom. The CHISQ route uses the supplied one-degree-of-freedom $x_i$ in place
of $z_i^2$. The usual median statistic uses $q=0.5$, for which the expected null median is
approximately $0.4549364$; another $q$ changes both the observed quantile and the null.

References
----------
[Devlin & Roeder (1999)](https://pubmed.ncbi.nlm.nih.gov/11315092/). Genomic control for association studies. Biometrics, 55(4), 997–1004.
"""
    z = np.asarray(z, dtype=float)
    z = z[np.isfinite(z)]
    return _lambda(z ** 2, quantile)


def lambda_gc_from_chisq(
    chisq: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    """Compute lambda GC from chi-squared statistics.

Parameters
----------
chisq : numpy.ndarray
    Chi-squared statistics (df=1). Nonfinite values are removed.
quantile : float, default 0.5
    Quantile of the observed and the null chi-square distribution.
Returns
-------
float
    Genomic inflation factor, or ``nan`` if no valid values.

References
----------
    Devlin, B., & Roeder, K. (1999). Genomic control for association studies.
    Biometrics, 55(4), 997–1004.
"""
    chisq = np.asarray(chisq, dtype=float)
    chisq = chisq[np.isfinite(chisq)]
    return _lambda(chisq, quantile)

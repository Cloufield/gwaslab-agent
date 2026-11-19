"""Genomic inflation factor (lambda GC) calculations.
"""

from __future__ import annotations

import numpy as np

DEFAULT_QUANTILE = 0.5


def _expected_chi2(quantile: float) -> float:
    import scipy.stats as stats
    return float(stats.chi2.ppf(quantile, df=1))


def lambda_gc_from_p(
    p: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    r"""Compute genomic inflation factor lambda from P-values.

Parameters
----------
p : numpy.ndarray
    Two-sided P-values in (0, 1]. Nonfinite values are removed.
quantile : float, default 0.5
    Quantile used for the expected chi-square denominator.
Returns
-------
float
    Genomic inflation factor (lambda GC), or ``nan`` if no valid values.

Notes
-----
$$
\lambda=\frac{S_1^{-1}(\operatorname{median}(P))}{F_1^{-1}(q)}.
$$

Let $S_1$ be the survival function of the one-degree-of-freedom chi-square
distribution and let $F_1^{-1}$ be its CDF quantile function. The default
is $q=0.5$. The `MLOG10P` route first converts each value $m$
back to $P=10^{-m}$ in float64 and then uses this formula.

References
----------
[Devlin & Roeder (1999)](https://pubmed.ncbi.nlm.nih.gov/11315092/). Genomic control for association studies. Biometrics, 55(4), 997–1004.
"""
    import scipy.stats as stats
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p)]
    if p.size == 0:
        return float("nan")
    observed = float(stats.chi2.isf(np.nanmedian(p), df=1))
    expected = _expected_chi2(quantile)
    return observed / expected


def lambda_gc_from_mlog10p(
    mlog10p: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    """Compute lambda GC from -log10(P) values.

Parameters
----------
mlog10p : numpy.ndarray
    Minus log10 P-values. NaNs are ignored.
quantile : float, default 0.5
    Quantile for comparison (median).
Returns
-------
float
    Genomic inflation factor, or ``nan`` if no valid values.

References
----------
    Devlin, B., & Roeder, K. (1999). Genomic control for association studies.
    Biometrics, 55(4), 997–1004.
"""
    mlog10p = np.asarray(mlog10p, dtype=float)
    mlog10p = mlog10p[np.isfinite(mlog10p)]
    if mlog10p.size == 0:
        return float("nan")
    p = np.power(10.0, -mlog10p)
    return lambda_gc_from_p(p, quantile=quantile)


def lambda_gc_from_z(
    z: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    r"""Compute lambda GC from Z-scores.

Parameters
----------
z : numpy.ndarray
    Z-scores. NaNs are ignored.
quantile : float, default 0.5
    Quantile for comparison (median).
Returns
-------
float
    Genomic inflation factor, or ``nan`` if no valid values.

Notes
-----
$$
\lambda=\frac{\operatorname{median}(z_i^2)}{F_1^{-1}(q)}.
$$

Here $F_1^{-1}(q)$ is the null chi-square quantile with one degree of freedom.
The CHISQ route uses the supplied one-degree-of-freedom $x_i$ in place of
$z_i^2$. The usual median statistic uses $q=0.5$, for which the expected
null median is approximately $0.4549364$. Changing $q$ changes the
denominator only.

References
----------
[Devlin & Roeder (1999)](https://pubmed.ncbi.nlm.nih.gov/11315092/). Genomic control for association studies. Biometrics, 55(4), 997–1004.
"""
    z = np.asarray(z, dtype=float)
    z = z[np.isfinite(z)]
    if z.size == 0:
        return float("nan")
    observed = float(np.median(z ** 2))
    expected = _expected_chi2(quantile)
    return observed / expected


def lambda_gc_from_chisq(
    chisq: np.ndarray,
    quantile: float = DEFAULT_QUANTILE,
) -> float:
    """Compute lambda GC from chi-squared statistics.

Parameters
----------
chisq : numpy.ndarray
    Chi-squared statistics (df=1). NaNs are ignored.
quantile : float, default 0.5
    Quantile for comparison (median).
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
    if chisq.size == 0:
        return float("nan")
    observed = float(np.median(chisq))
    expected = _expected_chi2(quantile)
    return observed / expected

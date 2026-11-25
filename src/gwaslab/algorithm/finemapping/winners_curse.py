"""Winner's curse bias correction.
"""

from __future__ import annotations

from typing import Union

import numpy as np

DEFAULT_SIG_LEVEL = 5e-8


def _selection_threshold(sig_level: float) -> float:
    import scipy.stats as stats
    return float(np.sqrt(stats.chi2.ppf(1.0 - sig_level, df=1)))


def _bias_equation(beta_true: float, beta_obs: float, se: float, c: float) -> float:
    import scipy.stats as stats
    z = beta_true / se
    numerator = stats.norm.pdf(z - c) - stats.norm.pdf(-z - c)
    denominator = stats.norm.cdf(z - c) + stats.norm.cdf(-z - c)
    return beta_true + se * numerator / denominator - beta_obs


def winners_curse_correct(
    beta: Union[float, np.ndarray],
    se: Union[float, np.ndarray],
    sig_level: float = DEFAULT_SIG_LEVEL,
) -> Union[float, np.ndarray]:
    r"""Apply winner's curse bias correction to observed effect sizes.

    Solves the Zhong-Prentice bias equation using Brent's method on each
    variant.

Parameters
----------
beta : float or numpy.ndarray
    Observed effect estimates.
se : float or numpy.ndarray
    Standard errors of ``beta``.
sig_level : float, default 5e-8
    GWAS significance threshold.
Returns
-------
float or numpy.ndarray
    Bias-corrected effect estimates.

Notes
-----
$$
\hat\beta=b+s\frac{\phi(z-c)-\phi(-z-c)}{\Phi(z-c)+\Phi(-z-c)},
\quad z=b/s.
$$

The equation conditions on selection by $|\hat\beta/s|>c$. Here
$\hat\beta$ is the discovery estimate, $s$ its positive standard error,
$b$ the corrected estimate, $\phi$ and $\Phi$ the standard normal density
and CDF, and $c=\sqrt{F^{-1}_{\chi^2_1}(1-\alpha)}$ for the two-sided
selection threshold $\alpha$. Solve for $b$ by Brent root finding on the
effect-scale interval $[-100,100]$. The correction assumes the same Wald
test and selection threshold used to report the discovery effect.

References
----------
[Zhong & Prentice (2008)](https://pubmed.ncbi.nlm.nih.gov/18310059/). Bias-reduced estimators and confidence intervals for odds ratios in genome-wide association studies. Biostatistics, 9(4), 621–634.
"""
    import scipy.optimize as optimize
    c = _selection_threshold(sig_level)

    def _solve_scalar(b_obs: float, s: float) -> float:
        return float(
            optimize.brentq(
                lambda x: _bias_equation(x, b_obs, s, c),
                a=-100.0,
                b=100.0,
                maxiter=1000,
            )
        )

    if np.ndim(beta) == 0 and np.ndim(se) == 0:
        return _solve_scalar(float(beta), float(se))

    beta_arr, se_arr = np.broadcast_arrays(np.asarray(beta, dtype=float), np.asarray(se, dtype=float))
    out = np.empty_like(beta_arr, dtype=float)
    for idx in np.ndindex(beta_arr.shape):
        out[idx] = _solve_scalar(beta_arr[idx], se_arr[idx])
    return out

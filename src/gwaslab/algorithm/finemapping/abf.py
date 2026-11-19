"""Approximate Bayesian factor fine-mapping.
"""

from __future__ import annotations

import numpy as np


def log_abf_from_summary(
    beta: np.ndarray,
    se: np.ndarray,
    w: float = 0.2,
) -> np.ndarray:
    r"""Compute log approximate Bayes factors from summary statistics.

Parameters
----------
beta : numpy.ndarray
    Effect size estimates.
se : numpy.ndarray
    Standard errors.
w : float, default 0.2
    Prior standard deviation on effect size (typical for binary traits).
Returns
-------
numpy.ndarray
    Log ABF values per variant.

Notes
-----
$$
\log\mathrm{ABF}_{10}=\tfrac12[\log(1-r)+rz^2],
\quad r=\frac{w^2}{w^2+s^2}, \quad z=\hat\beta/s.
$$

The factor favors association over a zero effect. Here $s$ is the standard
error and $w$ is the prior *standard deviation* of the effect, on the same
scale as $\hat\beta$. Use a strictly positive SE.

References
----------
[Wakefield (2009)](https://pubmed.ncbi.nlm.nih.gov/18642345/). Bayes factors for genome-wide association studies: comparison with P-values. Genetic Epidemiology, 33(1), 79–86.
"""
    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    omega = w ** 2
    v = se ** 2
    r = omega / (omega + v)
    z = beta / se
    return 0.5 * (np.log(1.0 - r) + (r * z ** 2))


def pip_from_log_abf(log_abf: np.ndarray) -> np.ndarray:
    r"""Compute posterior inclusion probabilities from log ABF values.

Parameters
----------
log_abf : numpy.ndarray
    Log approximate Bayes factors for variants in a region.
Returns
-------
numpy.ndarray
    PIP values summing to 1 over finite inputs.

Notes
-----
$$
\mathrm{PIP}_j=\frac{\mathrm{ABF}_{j}}{\sum_k\mathrm{ABF}_k}.
$$

GWASLab normalizes within the supplied candidate locus, assuming exactly
one causal variant and equal prior weight per candidate. It uses a
log-sum-exp calculation for finite inputs.

References
----------
[Wakefield (2009)](https://pubmed.ncbi.nlm.nih.gov/18642345/). Bayes factors for genome-wide association studies: comparison with P-values. Genetic Epidemiology, 33(1), 79–86.
"""
    log_abf = np.asarray(log_abf, dtype=float)
    max_log = np.nanmax(log_abf)
    log_total = np.log(np.nansum(np.exp(log_abf - max_log))) + max_log
    log_pip = log_abf - log_total
    return np.exp(log_pip)

"""PRS-CS: posterior SNP effects under continuous shrinkage priors, in numpy.

The blocked Gibbs sampler of PRS-CS (``mcmc_gtb.py``) and Devroye's generalized
inverse Gaussian sampler (``gigrnd.py``), rewritten so that every step works on whole
arrays: the local shrinkage update draws all ``psi_j`` at once instead of looping over
SNPs in Python, the block update reuses its Cholesky factor for the quadratic form, and
the LD blocks are factorised in place through LAPACK. The sampler targets the same
posterior; the random streams differ from the original, so draws match in distribution,
not bit for bit. Orchestration (reference panel, allele matching, LD blocks, output files)
is in ``gwaslab.analysis.prscs``.

Rewritten from PRS-CS (https://github.com/getian107/PRScs), under its
licence:

MIT License

Copyright (c) 2018 Tian Ge

Permission is hereby granted, free of charge, to any person obtaining a copy of this
software and associated documentation files (the "Software"), to deal in the Software
without restriction, including without limitation the rights to use, copy, modify, merge,
publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or
substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Callable

import numpy as np
from scipy import linalg
from scipy.linalg import blas, lapack


@dataclass
class PrscsResult:
    """Posterior means of a PRS-CS run.

    Attributes
    ----------
    beta : numpy.ndarray
        Posterior mean of the standardized effects, shape ``(p,)``.
    psi : numpy.ndarray
        Posterior mean of the local shrinkage parameters, shape ``(p,)``.
    sigma : float
        Posterior mean of the residual variance.
    phi : float
        Posterior mean of the global shrinkage parameter (the fixed value when given).
    samples : numpy.ndarray or None
        Kept draws of the standardized effects, shape ``(p, n_pst)``, when requested.
    """

    beta: np.ndarray
    psi: np.ndarray
    sigma: float
    phi: float
    samples: np.ndarray | None = None


def _psi_fn(x: np.ndarray, alpha: np.ndarray, lam: np.ndarray) -> np.ndarray:
    return -alpha * (np.cosh(x) - 1.0) - lam * (np.exp(x) - x - 1.0)


def _dpsi_fn(x: np.ndarray, alpha: np.ndarray, lam: np.ndarray) -> np.ndarray:
    return -alpha * np.sinh(x) - lam * (np.exp(x) - 1.0)


def gig_rvs(p: float | np.ndarray, a: np.ndarray, b: np.ndarray,
            rng: np.random.Generator) -> np.ndarray:
    """Draw from GIG(p, a, b) elementwise, density proportional to x^(p-1) exp(-(a x + b / x) / 2).

    Parameters
    ----------
    p : float or numpy.ndarray
        Index parameter.
    a, b : numpy.ndarray
        Positive rate parameters (broadcast with ``p``).
    rng : numpy.random.Generator
        Random generator.

    Returns
    -------
    numpy.ndarray
        One draw per element of the broadcast shape.

    Notes
    -----
    Devroye's ratio-free rejection sampler, run on all elements at once; rejected
    elements are redrawn until every one is accepted.

    References
    ----------
    Devroye L (2014). Random variate generation for the generalized inverse Gaussian
    distribution. Statistics and Computing, 24(2), 239-246.
    """
    p_arr, a, b = np.broadcast_arrays(np.asarray(p, dtype=float),
                                      np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    shape = a.shape
    p_arr = p_arr.ravel(); a = a.ravel(); b = b.ravel()

    omega = np.sqrt(a * b)
    swap = p_arr < 0
    lam = np.abs(p_arr)
    alpha = np.sqrt(omega ** 2 + lam ** 2) - lam
    degenerate = (alpha == 0) & (lam == 0)

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        x = -_psi_fn(np.ones_like(alpha), alpha, lam)
        t = np.where((x >= 0.5) & (x <= 2.0), 1.0,
                     np.where(x > 2.0, np.sqrt(2.0 / (alpha + lam)),
                              np.log(4.0 / (alpha + 2.0 * lam))))
        t = np.where(degenerate & ((x < 0.5) | (x > 2.0)), 1.0, t)

        x = -_psi_fn(-np.ones_like(alpha), alpha, lam)
        s_low_alpha = np.log(1.0 + 1.0 / alpha + np.sqrt(1.0 / alpha ** 2 + 2.0 / alpha))
        s_low = np.where(alpha == 0, 1.0 / lam,
                         np.where(lam == 0, s_low_alpha, np.minimum(1.0 / lam, s_low_alpha)))
        s = np.where((x >= 0.5) & (x <= 2.0), 1.0,
                     np.where(x > 2.0, np.sqrt(4.0 / (alpha * np.cosh(1.0) + lam)), s_low))
        s = np.where(degenerate & ((x < 0.5) | (x > 2.0)), 1.0, s)

    eta = -_psi_fn(t, alpha, lam)
    zeta = -_dpsi_fn(t, alpha, lam)
    theta = -_psi_fn(-s, alpha, lam)
    xi = _dpsi_fn(-s, alpha, lam)
    pp = 1.0 / xi
    r = 1.0 / zeta
    td = t - r * eta
    sd = s - pp * theta
    q = td + sd
    total = pp + q + r

    out = np.empty_like(a)
    pending = np.arange(a.size)
    while pending.size:
        n_pend = pending.size
        U, V, W = rng.random((3, n_pend))
        qi, ri, pi, sdi, tdi, ti, si = (q[pending], r[pending], pp[pending], sd[pending],
                                        td[pending], t[pending], s[pending])
        ui = U * total[pending]
        logv = np.log(V)
        rnd = np.where(ui < qi, -sdi + qi * V,
                       np.where(ui < qi + ri, tdi - ri * logv, -sdi + pi * logv))
        with np.errstate(over="ignore"):
            f1 = np.exp(-eta[pending] - zeta[pending] * (rnd - ti))
            f2 = np.exp(-theta[pending] + xi[pending] * (rnd + si))
        g = np.where(rnd > tdi, f1, np.where(rnd < -sdi, f2, 1.0))
        ok = W * g <= np.exp(_psi_fn(rnd, alpha[pending], lam[pending]))
        out[pending[ok]] = rnd[ok]
        pending = pending[~ok]

    lo = lam / omega
    out = np.exp(out) * (lo + np.sqrt(1.0 + lo ** 2))
    out = np.where(swap, 1.0 / out, out)
    out = out / np.sqrt(a / b)
    return out.reshape(shape)


def symmetrize_ld(ld: np.ndarray) -> np.ndarray:
    """Average an LD block with its positive semi-definite reconstruction from the SVD.

    Parameters
    ----------
    ld : numpy.ndarray
        Square LD matrix.

    Returns
    -------
    numpy.ndarray
        ``(R + V' S V) / 2`` with ``R = U S V'``, as PRS-CS does before sampling.

    Notes
    -----
    For a symmetric ``R = Q L Q'``, ``V' S V = Q |L| Q'``; the eigendecomposition is
    cheaper than the SVD and gives the same matrix. The linear algebra goes through
    scipy's LAPACK and BLAS, which some numpy builds outperform by far less than the
    other way round.
    """
    ld = np.asarray(ld, dtype=float)
    if ld.size == 0:
        return ld
    w, q = linalg.eigh((ld + ld.T) / 2.0, check_finite=False)
    psd = blas.dgemm(1.0, q * np.abs(w), q, trans_b=True)
    return (ld + psd) / 2.0


def prscs_gibbs(
    beta_mrg: np.ndarray,
    ld_blocks: Sequence[np.ndarray],
    n: float,
    *,
    a: float = 1.0,
    b: float = 0.5,
    phi: float | None = None,
    n_iter: int = 1000,
    n_burnin: int = 500,
    thin: int = 5,
    seed: int | Sequence[int] | None = None,
    keep_samples: bool = False,
    callback: Callable[[int], None] | None = None,
) -> PrscsResult:
    """Sample posterior SNP effects under the PRS-CS continuous shrinkage prior.

    Parameters
    ----------
    beta_mrg : numpy.ndarray
        Standardized marginal effects, ``BETA / SE / sqrt(n)``, ordered as the
        concatenated LD blocks.
    ld_blocks : sequence of numpy.ndarray
        LD blocks (already subset, allele-aligned and symmetrized), whose sizes sum
        to ``len(beta_mrg)``. Empty blocks are skipped.
    n : float
        GWAS sample size.
    a, b : float
        Parameters of the gamma-gamma (Strawderman-Berger) prior.
    phi : float, optional
        Global shrinkage parameter; sampled (fully Bayesian, PRS-CS-auto) when omitted.
    n_iter, n_burnin, thin : int
        MCMC iterations, burn-in and thinning.
    seed : int or sequence of int, optional
        Seed of the random generator (``numpy.random.default_rng``).
    keep_samples : bool
        Return the kept draws of beta.
    callback : callable, optional
        Called with the iteration number after each iteration (progress reporting).

    Returns
    -------
    PrscsResult
        Posterior means (and draws when requested).

    References
    ----------
    Ge T, Chen CY, Ni Y, Feng YCA, Smoller JW (2019). Polygenic prediction via Bayesian
    regression and continuous shrinkage priors. Nature Communications, 10, 1776.
    """
    rng = np.random.default_rng(seed)
    beta_mrg = np.asarray(beta_mrg, dtype=float).ravel()
    p = beta_mrg.size
    blocks = []
    start = 0
    for ld in ld_blocks:
        m = 0 if np.size(ld) == 0 else ld.shape[0]
        if m:
            blocks.append((start, start + m, np.asarray(ld, dtype=float)))
        start += m
    if start != p:
        raise ValueError(f"LD blocks cover {start} SNPs but beta_mrg has {p}")

    n = float(n)
    n_pst = (n_iter - n_burnin) // thin
    beta = np.zeros(p)
    psi = np.ones(p)
    sigma = 1.0
    phi_updt = phi is None
    phi = 1.0 if phi_updt else float(phi)

    beta_est = np.zeros(p)
    psi_est = np.zeros(p)
    sigma_est = 0.0
    phi_est = 0.0
    samples = np.zeros((p, n_pst)) if keep_samples else None
    kept = 0
    gig_p = a - 0.5

    for itr in range(1, n_iter + 1):
        quad = 0.0
        noise = rng.standard_normal(p)
        scale = np.sqrt(sigma / n)
        for i0, i1, ld in blocks:
            dinvt = ld.copy()
            dinvt.flat[:: i1 - i0 + 1] += 1.0 / psi[i0:i1]
            # dinvt = U'U; beta = U^-1 (U'^-1 beta_mrg + noise), so beta' dinvt beta = |tmp|^2
            chol, info = lapack.dpotrf(dinvt, lower=0, clean=1, overwrite_a=1)
            if info != 0:
                raise np.linalg.LinAlgError(f"LD block {i0}-{i1} is not positive definite")
            tmp, _ = lapack.dtrtrs(chol, beta_mrg[i0:i1], lower=0, trans=1)
            tmp = tmp + scale * noise[i0:i1]
            beta[i0:i1], _ = lapack.dtrtrs(chol, tmp, lower=0, trans=0)
            quad += tmp @ tmp

        err = max(n / 2.0 * (1.0 - 2.0 * (beta @ beta_mrg) + quad),
                  n / 2.0 * np.sum(beta ** 2 / psi))
        sigma = 1.0 / rng.gamma((n + p) / 2.0, 1.0 / err)
        delta = rng.gamma(a + b, 1.0 / (psi + phi))
        psi = gig_rvs(gig_p, 2.0 * delta, n * beta ** 2 / sigma, rng)
        np.minimum(psi, 1.0, out=psi)

        if phi_updt:
            w = rng.gamma(1.0, 1.0 / (phi + 1.0))
            phi = rng.gamma(p * b + 0.5, 1.0 / (delta.sum() + w))

        if itr > n_burnin and itr % thin == 0:
            beta_est += beta / n_pst
            psi_est += psi / n_pst
            sigma_est += sigma / n_pst
            phi_est += phi / n_pst
            if keep_samples:
                samples[:, kept] = beta
                kept += 1
        if callback is not None:
            callback(itr)

    return PrscsResult(beta=beta_est, psi=psi_est, sigma=sigma_est, phi=phi_est,
                       samples=samples)

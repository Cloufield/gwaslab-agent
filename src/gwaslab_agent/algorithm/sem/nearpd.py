"""Nearest positive definite matrix, as ``Matrix::nearPD`` (defaults, ``corr = FALSE``).

Higham's alternating projections with Dykstra's correction, then the eigenvalues raised to
``posd_tol`` times the largest and the diagonal restored. Genomic SEM smooths S and V with it
when they are not positive definite.

References
----------
Higham NJ (2002). Computing the nearest correlation matrix - a problem from finance.
IMA J Numer Anal 22:329-343.
Matrix 1.6-5 (R package), ``nearPD()``, by Bates D and Maechler M, GPL (>= 2). Rewritten from
the documented algorithm and its default arguments; no code is copied.
"""
from __future__ import annotations

import numpy as np


def _eigh_desc(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    d, q = np.linalg.eigh(x)
    return d[::-1], q[:, ::-1]


def near_pd(x: np.ndarray, *, eig_tol: float = 1e-6, conv_tol: float = 1e-7, posd_tol: float = 1e-8,
            maxit: int = 100) -> np.ndarray:
    """Nearest positive definite matrix to a symmetric matrix.

Parameters
----------
x : numpy.ndarray
    Symmetric matrix (made symmetric first if it is not).
eig_tol : float
    Eigenvalues below ``eig_tol`` times the largest count as zero in the projections.
conv_tol : float
    Convergence tolerance (relative change, infinity norm).
posd_tol : float
    Final eigenvalues are at least ``posd_tol`` times the largest.
maxit : int
    Maximum number of iterations.

Returns
-------
numpy.ndarray
    The positive definite matrix.
"""
    x = np.asarray(x, dtype=float)
    if not np.allclose(x, x.T, rtol=0, atol=100 * np.finfo(float).eps * np.abs(x).max()):
        x = (x + x.T) / 2
    n = x.shape[0]
    d_s = np.zeros_like(x)
    xk = x.copy()
    for _ in range(maxit):
        y = xk
        r = y - d_s
        d, q = _eigh_desc(r)
        keep = d > eig_tol * d[0]
        if not keep.any():
            raise ValueError("near_pd: the matrix seems negative semidefinite")
        q = q[:, keep]
        xk = (q * d[keep]) @ q.T
        d_s = xk - r
        conv = np.abs(y - xk).sum(axis=1).max() / np.abs(y).sum(axis=1).max()
        if conv <= conv_tol:
            break
    d, q = _eigh_desc(xk)
    eps = posd_tol * abs(d[0])
    if d[n - 1] < eps:
        d = np.where(d < eps, eps, d)
        o_diag = np.diag(xk).copy()
        xk = (q * d) @ q.T
        scale = np.sqrt(np.maximum(eps, o_diag) / np.diag(xk))
        xk = scale[:, None] * xk * scale[None, :]
    return xk


def smooth_if_needed(x: np.ndarray) -> tuple[np.ndarray, float]:
    """``near_pd`` when the smallest eigenvalue is not positive (GenomicSEM's check).

Parameters
----------
x : numpy.ndarray
    Symmetric matrix.

Returns
-------
tuple of (numpy.ndarray, float)
    The matrix (unchanged when positive definite) and the largest absolute change.
"""
    if np.linalg.eigvalsh(x)[0] <= 0:
        y = near_pd(x)
        return y, float(np.abs(y - x).max())
    return x, 0.0

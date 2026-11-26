"""Multivariable LD score regression: the genetic covariance matrix S and its sampling covariance V.

A port of ``GenomicSEM::ldsc()``: one weighted regression of chi-square (or z_s z_t) on LD
scores per element of S, a 200-block jackknife over SNPs in genome order, and liability
scaling of S and V. It differs from the LDSC program (``gwaslab_agent.extension.ldsc``): there is
no iterative re-weighting, and V holds the covariance of the jackknife pseudo-values of every
element of S, which Genomic SEM needs. Orchestration (LD-score files, the merged table) is in
``gwaslab_agent.analysis.genomicsem``.

Ported from GenomicSEM 0.0.5 (https://github.com/GenomicSEM/GenomicSEM, commit da95d43),
Copyright (C) the GenomicSEM authors (Andrew D. Grotzinger, Michel G. Nivard and
contributors), licensed under the GNU General Public License version 3, the licence of
GWASLab.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from gwaslab_agent.algorithm.core.h2 import _liability_terms


@dataclass
class GeneticCovariance:
    """Result of :func:`ldsc_multi` (the ``covstruc`` of GenomicSEM).

    Attributes
    ----------
    S : numpy.ndarray
        (k, k) genetic covariance matrix; heritabilities on the diagonal; liability scale for
        traits with prevalences.
    V : numpy.ndarray
        (k(k+1)/2, k(k+1)/2) sampling covariance of the lower triangle of S, column by column.
    I : numpy.ndarray
        (k, k) LDSC intercepts (observed scale).
    N : numpy.ndarray
        Mean sample size of each element of S (``sqrt(N_s N_t)`` off the diagonal), vech order.
    m : float
        Number of SNPs behind the LD scores (sum of ``M_5_50``).
    S_std, V_std : numpy.ndarray or None
        Genetic correlation matrix and its sampling covariance; None when a heritability is not
        positive.
    se_observed, intercept_se : numpy.ndarray
        (k, k) jackknife standard errors of the observed-scale S and of I.
    n_snp : numpy.ndarray
        (k, k) number of SNPs in each regression.
    mean_chi2 : numpy.ndarray
        (k,) mean chi-square of each trait after filtering.
    """

    S: np.ndarray
    V: np.ndarray
    I: np.ndarray
    N: np.ndarray
    m: float
    S_std: np.ndarray | None
    V_std: np.ndarray | None
    se_observed: np.ndarray
    intercept_se: np.ndarray
    n_snp: np.ndarray
    mean_chi2: np.ndarray


def liability_factor(sample_prev: float | None, population_prev: float | None) -> float:
    """Factor converting observed-scale h2 of a binary trait to the liability scale.

Parameters
----------
sample_prev : float or None
    Proportion of cases in the sample.
population_prev : float or None
    Prevalence in the population.

Returns
-------
float
    ``K²(1-K)² / (P(1-P) φ(Φ⁻¹(1-K))²)``; 1 when either prevalence is missing.

References
----------
Lee SH, Wray NR, Goddard ME, Visscher PM (2011). Estimating missing heritability for disease
from genome-wide association studies. American Journal of Human Genetics, 88(3), 294-305.
"""
    if sample_prev is None or population_prev is None or np.isnan(sample_prev) or np.isnan(population_prev):
        return 1.0
    return float(_liability_terms(float(sample_prev), float(population_prev))[2])


def block_bounds(n_snp: int, n_blocks: int) -> tuple[np.ndarray, np.ndarray]:
    """Start and end (inclusive, 0-based) of the jackknife blocks, as GenomicSEM forms them.

Parameters
----------
n_snp : int
    Number of SNPs, in genome order.
n_blocks : int
    Number of blocks.

Returns
-------
tuple of numpy.ndarray
    Block starts and ends.

Raises
------
ValueError
    When a block would be empty (fewer SNPs than about ``n_blocks``).
"""
    by = (n_snp - 1) / n_blocks
    pos = 1.0 + np.arange(n_blocks + 1) * by  # R seq(1, n, length.out = n_blocks + 1)
    pos[-1] = n_snp
    start = np.floor(pos).astype(int)[:n_blocks]
    end = np.append(start[1:] - 1, n_snp)
    if np.any(end < start):
        raise ValueError(f"{n_snp} SNPs are too few for {n_blocks} jackknife blocks")
    return start - 1, end - 1


def _initial_weights(chi2: np.ndarray, l2: np.ndarray, wld: np.ndarray, n: np.ndarray, m: float) -> np.ndarray:
    # LDSC heteroscedasticity and over-counting weights with h2 from the mean chi-square
    tot_agg = min(max(m * (np.mean(chi2) - 1) / np.mean(l2 * n), 0.0), 1.0)
    c = tot_agg * n / m
    w = 1.0 / (2 * (1 + c * np.maximum(l2, 1.0)) ** 2) / np.maximum(wld, 1.0)
    return np.sqrt(w)


def _jackknife_regression(y: np.ndarray, l2: np.ndarray, weights: np.ndarray,
                          n_blocks: int) -> tuple[np.ndarray, np.ndarray]:
    """Weighted regression of ``y`` on ``[l2, 1]``; returns coefficients and pseudo-values."""
    x = np.column_stack([l2, np.ones_like(l2)]) * weights[:, None]
    yw = y * weights
    start, end = block_bounds(len(y), n_blocks)
    xty = np.array([x[a:b + 1].T @ yw[a:b + 1] for a, b in zip(start, end)])
    xtx = np.array([x[a:b + 1].T @ x[a:b + 1] for a, b in zip(start, end)])
    reg = np.linalg.solve(xtx.sum(0), xty.sum(0))
    delete = np.array([np.linalg.solve(xtx.sum(0) - xtx[i], xty.sum(0) - xty[i]) for i in range(n_blocks)])
    return reg, n_blocks * reg - (n_blocks - 1) * delete


def _rows(z: np.ndarray, n: np.ndarray, chisq_max: float | None) -> np.ndarray:
    ok = np.isfinite(z) & np.isfinite(n)
    limit = chisq_max if chisq_max is not None else max(0.001 * np.max(n[ok]), 80.0)
    return ok & ~(z ** 2 > limit)


def ldsc_multi(
    z: np.ndarray,
    n: np.ndarray,
    l2: np.ndarray,
    m: float,
    *,
    wld: np.ndarray | None = None,
    sample_prev: list[float | None] | None = None,
    population_prev: list[float | None] | None = None,
    n_blocks: int = 200,
    chisq_max: float | None = None,
) -> GeneticCovariance:
    r"""Estimate the genetic covariance matrix S of k traits and its sampling covariance V.

Parameters
----------
z : numpy.ndarray
    (n_snp, k) z-scores, all aligned to the same allele; NaN where a trait lacks the SNP.
    Rows in genome order (chromosome, then position): the jackknife blocks are contiguous rows.
n : numpy.ndarray
    (n_snp, k) sample sizes; NaN where missing.
l2 : numpy.ndarray
    (n_snp,) LD scores.
m : float
    Number of SNPs behind the LD scores (sum of ``M_5_50`` over chromosomes).
wld : numpy.ndarray, optional
    Weight LD scores; the LD scores themselves when omitted (GenomicSEM ``sep_weights=FALSE``).
sample_prev, population_prev : list of float or None, optional
    Per trait, for liability-scale S and V of binary traits; None for continuous traits.
n_blocks : int
    Jackknife blocks; raised to ``(k+1)(k+2)/2 + 1`` when k > 18, as in GenomicSEM.
chisq_max : float, optional
    Drop SNPs with z² above this; ``max(0.001 · max N, 80)`` per trait when omitted.

Returns
-------
GeneticCovariance
    S, V, I, N, m and the standardised S and V.

Notes
-----
Regress $Z_{js}Z_{jt}$ on LD score $\ell_j$ with a free intercept on the
shared eligible SNPs. For $s=t$ use $Z_{js}^2$ and that trait's SNPs.
Let $\hat a_{st}$ be the slope and $\bar N_{st}$ the geometric mean of the
two mean sample sizes for those rows.

$$
S_{st}^{\mathrm{obs}}=\frac{M\hat a_{st}}{\bar N_{st}},\qquad
I_{st}=\text{fitted intercept}.
$$

Covariance fits scale each row by $\sqrt{w_{js}}+\sqrt{w_{jt}}$ using
initial LDSC weights $w$. The sampling covariance $V$ is the covariance
of contiguous delete-block jackknife slope pseudovalues divided by the
number of blocks and scaled by $M/\bar N_{st}$ on both axes. $S_{st}$ and $V$ are scaled by
$\sqrt{c_sc_t}$ per axis, with liability factor $c_s=1$ for a trait without prevalences.

References
----------
[Grotzinger et al. (2019), Genomic SEM](https://doi.org/10.1038/s41562-019-0566-x).

[Bulik-Sullivan et al. (2015), cross-trait LDSC](https://doi.org/10.1038/ng.3406).
"""
    z = np.asarray(z, dtype=float)
    n = np.asarray(n, dtype=float)
    l2 = np.asarray(l2, dtype=float)
    wld = l2 if wld is None else np.asarray(wld, dtype=float)
    n_snp, k = z.shape
    if n.shape != z.shape or l2.shape != (n_snp,) or wld.shape != (n_snp,):
        raise ValueError("z and n must be (n_snp, k); l2 and wld (n_snp,)")
    if k < 2:
        raise ValueError("ldsc_multi needs at least two traits")
    if k > 18:
        n_blocks = (k + 1) * (k + 2) // 2 + 1
    sample_prev = list(sample_prev) if sample_prev is not None else [None] * k
    population_prev = list(population_prev) if population_prev is not None else [None] * k
    rows = [_rows(z[:, j], n[:, j], chisq_max) for j in range(k)]
    iw = [_initial_weights(z[r, j] ** 2, l2[r], wld[r], n[r, j], m) for j, r in enumerate(rows)]

    n_v = k * (k + 1) // 2
    S, I, se, ise, nsnp = (np.zeros((k, k)) for _ in range(5))
    pseudo, n_bar = np.zeros((n_blocks, n_v)), np.zeros(n_v)
    s = 0
    for j in range(k):
        for t in range(j, k):
            if t == j:
                r = rows[j]
                y, wts = z[r, j] ** 2, iw[j] / iw[j].sum()
                n_bar[s] = np.mean(n[r, j])
            else:
                r = rows[j] & rows[t]
                y = z[r, j] * z[r, t]
                w1 = _initial_weights(z[r, j] ** 2, l2[r], wld[r], n[r, j], m)
                w2 = _initial_weights(z[r, t] ** 2, l2[r], wld[r], n[r, t], m)
                wts = (w1 + w2) / np.sum(w1 + w2)
                n_bar[s] = np.sqrt(np.mean(n[r, j]) * np.mean(n[r, t]))
            reg, pv = _jackknife_regression(y, l2[r], wts, n_blocks)
            jk = np.cov(pv, rowvar=False) / n_blocks
            S[t, j] = S[j, t] = reg[0] / n_bar[s] * m
            I[t, j] = I[j, t] = reg[1]
            se[t, j] = se[j, t] = np.sqrt(jk[0, 0]) / n_bar[s] * m
            ise[t, j] = ise[j, t] = np.sqrt(jk[1, 1])
            nsnp[t, j] = nsnp[j, t] = r.sum()
            pseudo[:, s] = pv[:, 0]
            s += 1
    V = np.cov(pseudo, rowvar=False) * m ** 2 / (np.outer(n_bar, n_bar) * n_blocks)

    liab = np.array([liability_factor(sp, pp) for sp, pp in zip(sample_prev, population_prev)])
    ratio = np.sqrt(np.outer(liab, liab))
    S_obs = S
    S = S_obs * ratio
    V = V * np.outer(vech(ratio), vech(ratio))
    S_std = V_std = None
    if np.all(np.diag(S) > 0):
        ratio_std = np.outer(1 / np.sqrt(np.diag(S)), 1 / np.sqrt(np.diag(S)))
        S_std = S * ratio_std
        V_std = V * np.outer(vech(ratio_std), vech(ratio_std))
    mean_chi2 = np.array([np.mean(z[r, j] ** 2) for j, r in enumerate(rows)])
    return GeneticCovariance(S=S, V=V, I=I, N=n_bar, m=float(m), S_std=S_std, V_std=V_std, se_observed=se,
                             intercept_se=ise, n_snp=nsnp.astype(int), mean_chi2=mean_chi2)


def vech(a: np.ndarray) -> np.ndarray:
    """Lower triangle of a square matrix, diagonal included, column by column.

Parameters
----------
a : numpy.ndarray
    Square matrix.

Returns
-------
numpy.ndarray
    The k(k+1)/2 elements in the order of V's rows.
"""
    a = np.asarray(a, dtype=float)
    k = a.shape[0]
    return np.array([a[t, j] for j in range(k) for t in range(j, k)])  # R lowerTriangle(diag = TRUE)

"""Summary-data-based Mendelian randomisation (SMR) and HEIDI test statistics.

This module was written from the papers and documentation listed in
``development/cleanroom/smr/SPEC.md`` without reference to the SMR program's source code.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

# relative width, in null standard deviations, of the interpolated band around the mean
_NEAR_MEAN = 1e-3
# saddlepoint P below which the saddlepoint value is returned instead of Imhof's inversion
_IMHOF_MIN_P = 1e-6
# Fixed quadrature rules for _imhof_sf (32-node Legendre panels, 64-node Laguerre tail):
# absolute error below 1e-14 against Ruben's exact series on random weights
# (development/cleanroom/smr/SPEC.md §12).
_LEGENDRE_NODES, _LEGENDRE_WEIGHTS = np.polynomial.legendre.leggauss(32)
_LAGUERRE_NODES, _LAGUERRE_WEIGHTS = np.polynomial.laguerre.laggauss(64)
# eigenvalues at or below this fraction of the largest are treated as zero
_EIG_DROP = 1e-10


def smr_wald(bx, sx, by, sy) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    r"""Compute the SMR effect, its standard error and the SMR test P value.

Parameters
----------
bx : float or numpy.ndarray
    Effect of the instrument on the exposure (QTL effect).
sx : float or numpy.ndarray
    Standard error of ``bx``.
by : float or numpy.ndarray
    Effect of the instrument on the outcome (GWAS effect), same allele as ``bx``.
sy : float or numpy.ndarray
    Standard error of ``by``.
Returns
-------
tuple of numpy.ndarray
    ``(b_smr, se_smr, p_smr)`` broadcast over the inputs. ``bx == 0`` gives an infinite
    (or NaN) effect and a NaN P value without warnings.

Notes
-----
$$
\hat b_{xy}=\frac{\hat b_y}{\hat\beta_x},\qquad
\widehat{\mathrm{var}}(\hat b_{xy})=\frac{s_y^2}{\hat\beta_x^2}+\frac{\hat b_y^2 s_x^2}{\hat\beta_x^4},
$$
$$
T_{\mathrm{SMR}}=\frac{\hat b_{xy}^2}{\widehat{\mathrm{var}}(\hat b_{xy})}
=\frac{z_y^2 z_x^2}{z_y^2+z_x^2},\qquad
P=\Pr(\chi^2_1>T_{\mathrm{SMR}})=2\Phi\!\left(-\sqrt{T_{\mathrm{SMR}}}\right).
$$

The variance is the delta-method approximation with independent exposure and outcome
samples. It is evaluated as $\sqrt{s_y^2+\hat b_{xy}^2 s_x^2}/|\hat\beta_x|$, which stays
finite when $\hat b_y=0$ and avoids forming $\hat\beta_x^4$. The P value uses the normal
tail directly, so it keeps full relative precision for very small P.

References
----------
[Zhu et al. (2016), equations 3-5](https://doi.org/10.1038/ng.3538). Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. Nature Genetics, 48, 481–487.
"""
    from scipy.special import ndtr

    bx = np.asarray(bx, dtype=float)
    sx = np.asarray(sx, dtype=float)
    by = np.asarray(by, dtype=float)
    sy = np.asarray(sy, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        b = by / bx
        se = np.hypot(sy, b * sx) / np.abs(bx)
        p = 2.0 * ndtr(-np.abs(b / se))
    return b, se, p


def heidi_candidates(z, p_threshold: float, limit: int) -> np.ndarray:
    r"""Select QTL-significant variants for the HEIDI test.

Parameters
----------
z : numpy.ndarray
    One-dimensional QTL z scores.
p_threshold : float
    Variants with a two-sided QTL P value strictly below this value qualify.
limit : int
    Largest number of variants returned; the ones with the largest $|z|$ are kept.
Returns
-------
numpy.ndarray
    Ascending ``int64`` indices into ``z``.

Notes
-----
$P_i=2\Phi(-|z_i|)$; non-finite $z_i$ never qualify. When more than ``limit`` variants
qualify, they are ranked by $|z_i|$ and equal $|z_i|$ go to the lower index.

References
----------
[Zhu et al. (2016), Methods](https://doi.org/10.1038/ng.3538). Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. Nature Genetics, 48, 481–487.
"""
    from scipy.special import ndtr

    z = np.asarray(z, dtype=float).ravel()
    absz = np.abs(z)
    with np.errstate(invalid="ignore"):
        keep = np.isfinite(z) & (2.0 * ndtr(-absz) < p_threshold)
    idx = np.flatnonzero(keep).astype(np.int64)
    if idx.size > limit:
        order = np.argsort(-absz[idx], kind="stable")[: max(int(limit), 0)]
        idx = np.sort(idx[order])
    return idx


def heidi_prune(ld, upper_r2: float) -> np.ndarray:
    r"""Prune variants so that no retained pair is in LD above a bound.

Parameters
----------
ld : numpy.ndarray
    Square signed LD correlation matrix of the candidates, in priority order: the caller
    lists the strongest QTL variant first.
upper_r2 : float
    Largest $r^2$ allowed between two retained variants.
Returns
-------
numpy.ndarray
    Ascending ``int64`` indices of the retained variants.

Raises
------
ValueError
    If ``ld`` is not a square matrix.

Notes
-----
Variants $i\ne j$ conflict when $r_{ij}^2>u$ or $r_{ij}$ is not finite. Variants are
visited in priority order, as in PLINK's clumping: variant $i$ is retained unless it
conflicts with a variant already retained. The first variant is always retained, and a
variant without conflicts is never removed.

References
----------
[Zhu et al. (2016), Methods](https://doi.org/10.1038/ng.3538). Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. Nature Genetics, 48, 481–487.

[PLINK 1.9 `--clump`](https://www.cog-genomics.org/plink/1.9/postproc#clump): index variants chosen greedily from the lowest P value.
"""
    ld = np.asarray(ld, dtype=float)
    if ld.ndim != 2 or ld.shape[0] != ld.shape[1]:
        raise ValueError("ld must be a square matrix")
    n = ld.shape[0]
    with np.errstate(invalid="ignore", over="ignore"):
        conflict = ~(ld * ld <= upper_r2)
    conflict = conflict | conflict.T
    np.fill_diagonal(conflict, False)
    kept = np.zeros(n, dtype=bool)
    for i in range(n):
        kept[i] = not conflict[i, kept].any()
    return np.flatnonzero(kept).astype(np.int64)


def strongest_heidi(indices, z, limit: int) -> np.ndarray:
    r"""Keep at most ``limit`` HEIDI variants with the largest QTL $|z|$.

Parameters
----------
indices : numpy.ndarray
    Candidate indices into ``z``.
z : numpy.ndarray
    QTL z scores.
limit : int
    Largest number of indices returned.
Returns
-------
numpy.ndarray
    ``indices`` unchanged (as ``int64``) when there are at most ``limit`` of them,
    otherwise the ``limit`` indices with the largest $|z|$ in ascending order.

Notes
-----
Ranking by $|z|$ equals ranking by the two-sided QTL P value. Equal $|z|$ go to the lower
index. The count includes the top variant, which is always kept because it has the
largest $|z|$.

References
----------
[Zhu et al. (2016), Methods](https://doi.org/10.1038/ng.3538). Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. Nature Genetics, 48, 481–487.
"""
    indices = np.asarray(indices, dtype=np.int64).ravel()
    if indices.size <= limit:
        return indices
    absz = np.abs(np.asarray(z, dtype=float)[indices])
    order = np.lexsort((indices, -absz))[: max(int(limit), 0)]
    return np.sort(indices[order])


def heidi_p(bx, sx, by, sy, ld, anchor: int) -> float:
    r"""Compute the HEIDI test P value for heterogeneity of per-variant SMR estimates.

Parameters
----------
bx : numpy.ndarray
    QTL effects of the $m$ variants on the exposure.
sx : numpy.ndarray
    Standard errors of ``bx``.
by : numpy.ndarray
    GWAS effects of the same variants on the outcome, same allele as ``bx``.
sy : numpy.ndarray
    Standard errors of ``by``.
ld : numpy.ndarray
    $m\times m$ signed LD correlation matrix in the same order and allele coding.
anchor : int
    Index of the top variant within the $m$ variants.
Returns
-------
float
    HEIDI P value, or ``nan`` when the test cannot be computed (non-finite input,
    ``bx == 0``, non-positive standard error, non-positive variance of a difference or
    a failed eigen-decomposition).

Raises
------
ValueError
    If the shapes are inconsistent, $m<2$, or ``anchor`` is out of range.

Notes
-----
With $\hat b_{xy(i)}=\hat b_{y,i}/\hat\beta_{x,i}$, $z_{x,i}=\hat\beta_{x,i}/s_{x,i}$ and $t$
the anchor, the per-variant estimates have covariance

$$
C_{ij}=\frac{r_{ij}s_{y,i}s_{y,j}}{\hat\beta_{x,i}\hat\beta_{x,j}}
+\hat b_{xy(i)}\hat b_{xy(j)}\left(\frac{r_{ij}}{z_{x,i}z_{x,j}}-\frac{1}{z_{x,i}^2z_{x,j}^2}\right),
$$

applied to all $(i,j)$ including $i=j$. The differences
$\hat d_i=\hat b_{xy(i)}-\hat b_{xy(t)}$, $i\ne t$, have covariance
$V_{ij}=C_{ij}-C_{it}-C_{jt}+C_{tt}$. With $z_{d(i)}=\hat d_i/\sqrt{V_{ii}}$ and
$R_{ij}=V_{ij}/\sqrt{V_{ii}V_{jj}}$,

$$
T_{\mathrm{HEIDI}}=\sum_{i\ne t}z_{d(i)}^2\ \overset{H_0}{\sim}\ \sum_\ell\lambda_\ell\chi^2_1,
$$

with $\lambda_\ell$ the eigenvalues of $R$ (negative values clipped to 0 and values at or
below $10^{-10}\lambda_{\max}$ dropped). The tail is exact when all weights are equal,
Imhof's numerical inversion when the saddlepoint P is at least $10^{-6}$, and Kuonen's
saddlepoint approximation below that. The result does not depend on the order of the
variants or on the coded allele of a non-anchor variant.

References
----------
[Zhu et al. (2016), equations 7-9 and Methods](https://doi.org/10.1038/ng.3538). Integration of summary data from GWAS and eQTL studies predicts complex trait gene targets. Nature Genetics, 48, 481–487.

[Kuonen (1999)](https://doi.org/10.1093/biomet/86.4.929). Saddlepoint approximations for distributions of quadratic forms in normal variables. Biometrika, 86(4), 929–935.

[Imhof (1961)](https://doi.org/10.1093/biomet/48.3-4.419). Computing the distribution of quadratic forms in normal variables. Biometrika, 48(3-4), 419–426.
"""
    bx = np.asarray(bx, dtype=float).ravel()
    sx = np.asarray(sx, dtype=float).ravel()
    by = np.asarray(by, dtype=float).ravel()
    sy = np.asarray(sy, dtype=float).ravel()
    ld = np.asarray(ld, dtype=float)
    m = bx.size
    if m < 2 or sx.size != m or by.size != m or sy.size != m or ld.shape != (m, m):
        raise ValueError("heidi_p needs m >= 2 vectors of equal length and an m x m ld")
    anchor = int(anchor)
    if not 0 <= anchor < m:
        raise ValueError("anchor is out of range")

    vectors = np.concatenate((bx, sx, by, sy))
    if not (np.isfinite(vectors).all() and np.isfinite(ld).all()):
        return float("nan")
    if (sx <= 0).any() or (sy <= 0).any() or (bx == 0).any():
        return float("nan")

    others = np.r_[0:anchor, anchor + 1:m]
    with np.errstate(all="ignore"):
        b = by / bx            # per-variant SMR estimates
        a = sy / bx            # outcome-noise scale
        w = sx / bx            # 1 / z_x
        bw = b * w
        bw2 = bw * w
        # C = L o (a a' + bw bw') - (b w^2)(b w^2)'; only rows {others, anchor} are needed
        rows = np.append(others, anchor)
        L = ld[np.ix_(rows, rows)]
        ar, bwr, bw2r = a[rows], bw[rows], bw2[rows]
        C = L * (np.outer(ar, ar) + np.outer(bwr, bwr)) - np.outer(bw2r, bw2r)
        k = m - 1
        Ct = C[:k, k]
        V = C[:k, :k] - Ct[:, None] - Ct[None, :] + C[k, k]
        if not np.isfinite(V).all():
            return float("nan")
        var = np.diag(V)
        if (var <= 0).any():
            return float("nan")
        sd = np.sqrt(var)
        zd = (b[others] - b[anchor]) / sd
        stat = float(zd @ zd)
        R = V / np.outer(sd, sd)
        R = (R + R.T) * 0.5
    if not (np.isfinite(stat) and np.isfinite(R).all()):
        return float("nan")
    try:
        lam = np.linalg.eigvalsh(R)
    except np.linalg.LinAlgError:
        return float("nan")
    lam = np.clip(lam, 0.0, None)
    lam_max = lam.max()
    if not (np.isfinite(lam_max) and lam_max > 0):
        return float("nan")
    lam = lam[lam > _EIG_DROP * lam_max]
    return _wchisq_sf(stat, lam)


def _cgf(t: float, lam: np.ndarray) -> Tuple[float, float, float]:
    """K(t), K'(t), K''(t) of sum(lam * chi2_1) for t < 1 / (2 max(lam))."""
    one_minus = 1.0 - 2.0 * lam * t
    k0 = -0.5 * float(np.log1p(-2.0 * lam * t).sum())
    ratio = lam / one_minus
    return k0, float(ratio.sum()), 2.0 * float((ratio * ratio).sum())


def _saddle_point_tail(q: float, lam: np.ndarray) -> float:
    """Barndorff-Nielsen saddlepoint tail of Kuonen (1999), without the near-mean patch."""
    from scipy.optimize import brentq
    from scipy.special import ndtr

    lam_max = float(lam.max())
    mu = float(lam.sum())
    k = lam.size
    if q > mu:
        lo = (1.0 - mu / q) / (2.0 * lam_max)
        hi = (1.0 - lam_max / q) / (2.0 * lam_max)
    else:
        lo = -k / (2.0 * q)
        hi = (1.0 - mu / q) / (2.0 * lam_max)

    def _gap(t):
        return float((lam / (1.0 - 2.0 * lam * t)).sum()) - q

    if _gap(lo) >= 0:
        t_hat = lo
    elif _gap(hi) <= 0:
        t_hat = hi
    else:
        t_hat = brentq(_gap, lo, hi, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
    k0, _, k2 = _cgf(t_hat, lam)
    w = np.sign(t_hat) * np.sqrt(max(2.0 * (t_hat * q - k0), 0.0))
    v = t_hat * np.sqrt(k2)
    with np.errstate(all="ignore"):
        r_star = w + np.log(v / w) / w
    p = float(ndtr(-r_star))
    if not np.isfinite(p):
        return float("nan")
    return min(max(p, 0.0), 1.0)


def _saddlepoint_sf(q: float, lam: np.ndarray) -> float:
    """Saddlepoint tail with linear interpolation within 1e-3 null SDs of the mean."""
    mu = float(lam.sum())
    sigma = float(np.sqrt(2.0 * (lam * lam).sum()))
    half = _NEAR_MEAN * sigma
    if abs(q - mu) < half:
        q_lo, q_hi = mu - half, mu + half
        p_lo = _saddle_point_tail(q_lo, lam)
        p_hi = _saddle_point_tail(q_hi, lam)
        return p_lo + (p_hi - p_lo) * (q - q_lo) / (q_hi - q_lo)
    return _saddle_point_tail(q, lam)


def _imhof_sf(q: float, lam: np.ndarray) -> float:
    r"""Imhof (1961) inversion of the characteristic function; ``nan`` if not finite.

    Write the integrand as $\operatorname{Im}[f(u)/u]$ with
    $f(u)=e^{-i\omega u}\prod_\ell(1-i\lambda_\ell u)^{-1/2}$ and $\omega=q/2$. On
    $[0,U]$, $U=4\pi/\omega$, the integral uses Gauss-Legendre nodes. Beyond $U$ the path
    is moved to $u=U-it$, $t\ge0$: $f$ is analytic there (its branch points
    $-i/\lambda_\ell$ have real part 0) and $e^{-i\omega u}$ decays, so the tail becomes
    $\operatorname{Im}\int_0^\infty e^{-\omega t}g(t)\,dt$ with a smooth $g$, evaluated
    with Gauss-Laguerre nodes. The head uses panels whose length doubles from
    $1/(4\lambda_{\max})$, at most one oscillation period long, so that features at every
    scale $1/\lambda_\ell$ and the oscillation are resolved. Both rules are vectorised.
    """
    omega = 0.5 * q
    end = 4.0 * np.pi / omega
    period = 2.0 * np.pi / omega
    edges = [0.0]
    step = 0.25 / float(lam.max())
    while edges[-1] < end:
        edges.append(min(edges[-1] + min(step, period), end))
        step *= 2.0
    edges = np.asarray(edges)
    half = 0.5 * np.diff(edges)[:, None]
    lam = lam[:, None]
    with np.errstate(all="ignore"):
        u = ((edges[:-1, None] + half) + half * _LEGENDRE_NODES).ravel()
        lu = lam * u
        theta = 0.5 * np.arctan(lu).sum(axis=0) - omega * u
        head = np.sin(theta) * np.exp(-0.25 * np.log1p(lu * lu).sum(axis=0)) / u
        v_head = float((half * _LEGENDRE_WEIGHTS * head.reshape(half.shape[0], -1)).sum())
        path = end - 1j * (_LAGUERRE_NODES / omega)
        log_f = -1j * omega * end - 0.5 * np.log(1.0 - 1j * lam * path).sum(axis=0)
        v_tail = float((_LAGUERRE_WEIGHTS @ (-1j * np.exp(log_f) / path)).imag) / omega
        p = 0.5 + (v_head + v_tail) / np.pi
    if not np.isfinite(p):
        return float("nan")
    return min(max(p, 0.0), 1.0)


def _wchisq_sf(q: float, lam) -> float:
    r"""Upper tail $\Pr(Q>q)$ of $Q=\sum_\ell\lambda_\ell\chi^2_{1,\ell}$ with positive weights.

Equal weights use the exact scaled chi-square. Otherwise the Kuonen saddlepoint value
Imhof's inversion $\tfrac12+\pi^{-1}\int_0^\infty\sin\theta(u)/(u\rho(u))\,du$ is
returned when it is at least $10^{-6}$ (its absolute error is far below that). Smaller tails
use the Kuonen saddlepoint value $P_{\mathrm{sp}}=\Phi(-r^*)$, $r^*=w+w^{-1}\log(v/w)$
(interpolated within $10^{-3}$ null SDs of the mean), which keeps relative precision.
"""
    from scipy.stats import chi2

    q = float(q)
    lam = np.asarray(lam, dtype=float).ravel()
    if not np.isfinite(q):
        return float("nan")
    if q <= 0:
        return 1.0
    lam_max = float(lam.max())
    if lam_max - float(lam.min()) <= 1e-12 * lam_max:
        return float(chi2.sf(q / float(lam.mean()), lam.size))
    p_imhof = _imhof_sf(q, lam)
    if np.isfinite(p_imhof) and p_imhof >= _IMHOF_MIN_P:
        return p_imhof
    return _saddlepoint_sf(q, lam)

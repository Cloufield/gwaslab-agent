"""Trans-ancestry meta-regression (MR-MEGA model): ancestry axes, batched fits and tests.

This module was written from the publication and documentation listed in
development/cleanroom/mrmega/SPEC.md, and from black-box comparison with the program's
output, without reference to the MR-MEGA program's source code. The model is that of
Mägi et al. (2017), doi:10.1093/hmg/ddx280; genomic control follows Devlin & Roeder (1999).
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import numpy as np

#: Median of the chi-square distribution with one degree of freedom.
CHISQ1_MEDIAN = 0.454936423119572

#: Relative singular-value bound below which a variant's design counts as collinear.
COLLINEAR_TOL = 1e-10


def eaf_distance_matrix(eaf: np.ndarray) -> np.ndarray:
    r"""Mean squared effect-allele-frequency difference between every pair of studies.

Parameters
----------
eaf : numpy.ndarray
    Array of shape ``(M, K)``: effect-allele frequencies of ``M`` marker variants in ``K``
    studies, all finite.

Returns
-------
numpy.ndarray
    Symmetric ``(K, K)`` matrix with zero diagonal.

Notes
-----
For studies $k$ and $k'$ over the $M$ selected markers,

$$d_{kk'}=\frac{1}{M}\sum_{j=1}^{M}(p_{kj}-p_{k'j})^2 .$$

References
----------
Mägi R, et al. (2017). Trans-ethnic meta-regression of genome-wide association studies
accounting for ancestry increases power for discovery and improves fine-mapping resolution.
Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280 (Materials and Methods).
"""
    eaf = np.asarray(eaf, dtype=float)
    if eaf.ndim != 2 or eaf.shape[0] == 0:
        raise ValueError("eaf must be a non-empty (markers, studies) array")
    gram = eaf.T @ eaf
    sq = np.diag(gram)
    dist = (sq[:, None] + sq[None, :] - 2.0 * gram) / eaf.shape[0]
    dist = np.maximum(dist, 0.0)
    np.fill_diagonal(dist, 0.0)
    return 0.5 * (dist + dist.T)


def mds_axes(distance: np.ndarray, num_axes: int) -> Tuple[np.ndarray, np.ndarray]:
    r"""Classical multidimensional scaling of a between-study distance matrix.

Parameters
----------
distance : numpy.ndarray
    Symmetric ``(K, K)`` matrix of mean squared allele-frequency differences, as returned
    by :func:`eaf_distance_matrix`.
num_axes : int
    Number of leading axes ``T`` to return, ``0 <= T <= K``.

Returns
-------
axes : numpy.ndarray
    Array of shape ``(K, T)``: study coordinates on the leading axes.
eigenvalues : numpy.ndarray
    All ``K`` eigenvalues of the double-centred matrix, in decreasing order.

Notes
-----
The mean squared frequency difference $d_{kk'}$ is a squared Euclidean distance between
the studies' frequency vectors (scaled by $1/M$), so the double-centred matrix is

$$B=-\tfrac12 J_K D J_K,\qquad J_K=I_K-\tfrac1K\mathbf 1\mathbf 1^\top ,$$

and with $B=V\Lambda V^\top$ ($\lambda_1\ge\lambda_2\ge\dots$) the coordinates are
$x_{kt}=\sqrt{\max(\lambda_t,0)}\,V_{kt}$. Each axis is oriented so that the study with
the largest $|x_{kt}|$ (first in study order among ties) is positive. Axes are centred,
$\sum_k x_{kt}=0$. The fitted tests do not depend on sign, scale or rotation of the axes.

References
----------
Gower JC (1966). Some distance properties of latent root and vector methods used in
multivariate analysis. Biometrika, 53(3-4), 325-338.

Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.
"""
    dist = np.asarray(distance, dtype=float)
    if dist.ndim != 2 or dist.shape[0] != dist.shape[1]:
        raise ValueError("distance must be a square matrix")
    k = dist.shape[0]
    num_axes = int(num_axes)
    if num_axes < 0 or num_axes > k:
        raise ValueError("num_axes must lie in [0, K]")
    centre = np.eye(k) - 1.0 / k
    b = -0.5 * centre @ dist @ centre
    b = 0.5 * (b + b.T)
    eigval, eigvec = np.linalg.eigh(b)
    order = np.argsort(eigval)[::-1]
    eigval = eigval[order]
    eigvec = eigvec[:, order]
    axes = eigvec[:, :num_axes] * np.sqrt(np.maximum(eigval[:num_axes], 0.0))
    for t in range(num_axes):
        col = axes[:, t]
        mag = np.abs(col)
        top = mag.max()
        if top > 0:
            lead = int(np.flatnonzero(mag >= top * (1 - 1e-12))[0])
            if col[lead] < 0:
                axes[:, t] = -col
    return axes, eigval


def genomic_control_lambda(chisq: np.ndarray, df: int = 1) -> float:
    r"""Genomic-control inflation factor of a set of chi-square statistics.

Parameters
----------
chisq : numpy.ndarray
    Chi-square statistics; non-finite values are ignored.
df : int, default 1
    Degrees of freedom of the statistics.

Returns
-------
float
    Unfloored factor $\lambda$; NaN when no finite statistic is given.

Notes
-----
$$\lambda=\frac{\operatorname{median}_j X_j}{F^{-1}_{\chi^2_{\nu}}(1/2)} .$$

Callers apply $\max(1,\lambda)$, so that only inflation is corrected.

References
----------
Devlin B, Roeder K (1999). Genomic control for association studies. Biometrics, 55(4),
997-1004.
"""
    from scipy.stats import chi2

    x = np.asarray(chisq, dtype=float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return float("nan")
    expected = CHISQ1_MEDIAN if int(df) == 1 else float(chi2.ppf(0.5, int(df)))
    return float(np.median(x) / expected)


def _collinear(aw: np.ndarray, collinear_tol: float) -> np.ndarray:
    """Flag weighted designs ``(n, K, p)`` whose column-normalised condition ratio is small."""
    n = aw.shape[0]
    norms = np.sqrt(np.einsum("nkp,nkp->np", aw, aw))
    nonzero = np.all(norms > 0, axis=1)
    ratio = np.zeros(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        scaled = aw[nonzero] / norms[nonzero][:, None, :]
        # Screen with the eigenvalues of the normalised Gram matrix (squared singular values,
        # accurate to ~1e-16 of the largest); confirm small ratios by SVD.
        eig = np.linalg.eigvalsh(np.einsum("nkp,nkq->npq", scaled, scaled))
        r = np.sqrt(np.maximum(eig[:, 0], 0.0) / eig[:, -1])
        unsure = ~(r > 1e-4)
        if unsure.any():
            sv = np.linalg.svd(scaled[unsure], compute_uv=False)
            r[unsure] = sv[:, -1] / sv[:, 0]
        ratio[nonzero] = r
    return ~(nonzero & (ratio > collinear_tol))


def meta_regression_fit(
    beta: np.ndarray,
    se: np.ndarray,
    axes: np.ndarray,
    collinear_tol: float = COLLINEAR_TOL,
) -> Dict[str, np.ndarray]:
    r"""Inverse-variance weighted meta-regression of study effects on ancestry axes.

All variants in one call share the same contributing studies, so they share the design.

Parameters
----------
beta : numpy.ndarray
    Array of shape ``(n, K)``: effects of ``n`` variants in the ``K`` contributing studies.
se : numpy.ndarray
    Array of shape ``(n, K)``: standard errors, all positive.
axes : numpy.ndarray
    Array of shape ``(K, T)``: axis coordinates of the contributing studies.
collinear_tol : float, default 1e-10
    Bound on the ratio of smallest to largest singular value of the column-normalised,
    weighted design below which the variant is flagged collinear.

Returns
-------
dict of numpy.ndarray
    ``coef`` and ``se`` of shape ``(n, T+1)`` (intercept first), ``chisq_association``,
    ``chisq_ancestry_het``, ``chisq_residual_het`` of shape ``(n,)``, and boolean
    ``collinear`` of shape ``(n,)``. Collinear variants have NaN statistics.

Notes
-----
With design rows $a_k=(1,x_{k1},\dots,x_{kT})$ and weights $w_k=s_k^{-2}$, model (1) of
Mägi et al. (2017) is fitted by weighted least squares,

$$\hat\theta=(A^\top WA)^{-1}A^\top Wb,\qquad
\mathrm{RSS}=\sum_k w_k\,(b_k-a_k\hat\theta)^2 .$$

The three deviance tests are

$$X_{\mathrm{assoc}}=\hat\theta^\top A^\top WA\,\hat\theta\ (T+1\ \mathrm{df}),\quad
X_{\mathrm{anc}}=Q-\mathrm{RSS}\ (T\ \mathrm{df}),\quad
X_{\mathrm{res}}=\mathrm{RSS}\ (K-T-1\ \mathrm{df}),$$

with Cochran's $Q=\sum_k w_k(b_k-\bar b_w)^2$. Coefficient standard errors are scaled by
the residual mean square, as the program's output shows:

$$\mathrm{se}(\hat\theta_t)=\sqrt{[(A^\top WA)^{-1}]_{tt}\,\mathrm{RSS}/(K-T-1)} .$$

References
----------
Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.

McCullagh P, Nelder JA (1989). Generalized Linear Models, 2nd ed. Chapman & Hall.
"""
    b = np.asarray(beta, dtype=float)
    s = np.asarray(se, dtype=float)
    x = np.asarray(axes, dtype=float)
    if b.ndim != 2 or s.shape != b.shape:
        raise ValueError("beta and se must be (n, K) arrays of the same shape")
    n, k = b.shape
    if x.ndim != 2 or x.shape[0] != k:
        raise ValueError("axes must be a (K, T) array matching beta")
    p = x.shape[1] + 1
    design = np.hstack([np.ones((k, 1)), x])

    sw = 1.0 / s
    w = sw * sw
    aw = sw[:, :, None] * design[None, :, :]
    bw = b * sw

    collinear = _collinear(aw, collinear_tol)

    out_coef = np.full((n, p), np.nan)
    out_se = np.full((n, p), np.nan)
    assoc = np.full(n, np.nan)
    anc = np.full(n, np.nan)
    res = np.full(n, np.nan)
    ok = ~collinear
    if ok.any():
        awk = aw[ok]
        bwk = bw[ok]
        gram = np.einsum("nkp,nkq->npq", awk, awk)
        rhs = np.einsum("nkp,nk->np", awk, bwk)
        inv = np.linalg.inv(gram)
        coef = np.einsum("npq,nq->np", inv, rhs)
        resid = bwk - np.einsum("nkp,np->nk", awk, coef)
        rss = np.einsum("nk,nk->n", resid, resid)
        wk = w[ok]
        bk = b[ok]
        mean_w = np.einsum("nk,nk->n", wk, bk) / wk.sum(axis=1)
        dev = bk - mean_w[:, None]
        q = np.einsum("nk,nk,nk->n", wk, dev, dev)
        df_res = k - p
        scale = rss / df_res if df_res > 0 else np.full(rss.shape, np.nan)
        diag = np.einsum("npp->np", inv)
        out_coef[ok] = coef
        out_se[ok] = np.sqrt(np.maximum(diag, 0.0) * scale[:, None])
        assoc[ok] = np.einsum("np,np->n", coef, rhs)
        anc[ok] = np.maximum(q - rss, 0.0) if p > 1 else 0.0
        res[ok] = rss
    return {
        "coef": out_coef,
        "se": out_se,
        "chisq_association": assoc,
        "chisq_ancestry_het": anc,
        "chisq_residual_het": res,
        "collinear": collinear,
    }


def chisq_pvalue(chisq: np.ndarray, df: np.ndarray) -> np.ndarray:
    r"""Upper-tail chi-square P values with full relative precision.

Parameters
----------
chisq : numpy.ndarray
    Statistics.
df : numpy.ndarray
    Degrees of freedom, broadcastable to ``chisq``.

Returns
-------
numpy.ndarray
    $P=\Pr(\chi^2_{\nu}\ge x)$; NaN where the statistic is NaN or $\nu\le 0$; 0 on underflow.

Notes
-----
$P$ is computed with the regularised upper incomplete gamma function,
$P=Q(\nu/2,\,x/2)$, never as $1-F(x)$, so small P values keep full precision.

References
----------
Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.
"""
    from scipy.special import chdtrc

    x = np.asarray(chisq, dtype=float)
    d = np.broadcast_to(np.asarray(df, dtype=float), x.shape)
    out = np.full(x.shape, np.nan)
    ok = np.isfinite(x) & (d > 0)
    out[ok] = chdtrc(d[ok], np.maximum(x[ok], 0.0))
    return out


def mrmega_lnbf(chisq_association: np.ndarray, num_axes: int, num_studies: np.ndarray) -> np.ndarray:
    r"""Natural-log Bayes factor of association from the BIC approximation.

Parameters
----------
chisq_association : numpy.ndarray
    Association deviance statistics $X_j$.
num_axes : int
    Number of ancestry axes $T$.
num_studies : numpy.ndarray
    Number of contributing studies $K_j$ of each variant.

Returns
-------
numpy.ndarray
    $\ln\Lambda_j$.

Notes
-----
$$\ln\Lambda_j=\tfrac12\left[X_j-(T+1)\ln K_j\right] .$$

References
----------
Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.

Schwarz G (1978). Estimating the dimension of a model. Annals of Statistics, 6(2), 461-464.
"""
    x = np.asarray(chisq_association, dtype=float)
    kj = np.asarray(num_studies, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return 0.5 * (x - (int(num_axes) + 1) * np.log(kj))


def select_bin_markers(
    chrom: np.ndarray,
    pos: np.ndarray,
    eaf: np.ndarray,
    eligible: np.ndarray,
    min_maf: float,
    snpid: Optional[Sequence[str]] = None,
    bin_size: int = 1_000_000,
) -> np.ndarray:
    r"""Choose one autosomal marker per 1 Mb bin for the ancestry axes.

Parameters
----------
chrom : numpy.ndarray
    Integer chromosome of each variant (NaN allowed).
pos : numpy.ndarray
    Base-pair position of each variant.
eaf : numpy.ndarray
    Array of shape ``(n, K)``: effect-allele frequencies in all studies.
eligible : numpy.ndarray
    Boolean ``(n,)``: the variant is present in every study.
min_maf : float
    Minimum minor-allele frequency required in every study.
snpid : sequence of str, optional
    Variant identifiers used to break ties in position.
bin_size : int, default 1000000
    Bin width in base pairs; bins are ``floor(POS / bin_size)`` within each chromosome.

Returns
-------
numpy.ndarray
    Sorted row indices of the selected markers.

Notes
-----
A candidate has $1\le\mathrm{CHR}\le22$, is present in every study and has
$\min(p_k,1-p_k)\ge m$ in every study $k$. Within each non-empty bin the candidate with
the largest position is used (ties: largest identifier, then largest frequency tuple), a
choice calibrated against the program's output.

References
----------
Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.
"""
    chrom = np.asarray(chrom, dtype=float)
    pos = np.asarray(pos, dtype=float)
    eaf = np.asarray(eaf, dtype=float)
    with np.errstate(invalid="ignore"):
        maf_ok = np.all(np.minimum(eaf, 1.0 - eaf) >= min_maf, axis=1)
    cand = (
        np.asarray(eligible, dtype=bool)
        & maf_ok
        & np.isfinite(chrom)
        & (chrom >= 1)
        & (chrom <= 22)
        & (chrom == np.round(chrom))
        & np.isfinite(pos)
    )
    idx = np.flatnonzero(cand)
    if idx.size == 0:
        return idx
    bins = np.floor(pos[idx] / bin_size)
    keys = [eaf[idx, k] for k in range(eaf.shape[1] - 1, -1, -1)]
    if snpid is not None:
        ids = np.array([str(v) for v in np.asarray(snpid, dtype=object)[idx]])
        keys.append(ids)
    keys += [pos[idx], bins, chrom[idx]]
    order = np.lexsort(keys)
    sc = chrom[idx][order]
    sb = bins[order]
    last = np.ones(order.size, dtype=bool)
    last[:-1] = (sc[1:] != sc[:-1]) | (sb[1:] != sb[:-1])
    return np.sort(idx[order[last]])

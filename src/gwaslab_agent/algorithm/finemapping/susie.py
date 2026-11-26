"""SuSiE fine-mapping from summary statistics (SuSiE-RSS), in numpy.

A port of the sufficient-statistics path of ``susieR`` (``susie_rss`` ->
``susie_suff_stat``), including prior-variance estimation, credible sets with
purity filtering, ``refine`` and the ``kriging_rss`` LD-consistency diagnostic.
Orchestration (locus files, LD matrices, the PIP table) is in
``gwaslab_agent.analysis.susie``.

Ported from susieR 0.14.2 (https://github.com/stephenslab/susieR), under its licence:

Copyright (c) 2017-2022, Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
Matthew Stephens. All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are
permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of
   conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of
   conditions and the following disclaimer in the documentation and/or other materials
   provided with the distribution.
3. Neither the name of the copyright holder nor the names of its contributors may be used
   to endorse or promote products derived from this software without specific prior
   written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR
TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize_scalar

_EPS_SQRT = np.sqrt(np.finfo(float).eps)
_LOG_2PI = np.log(2.0 * np.pi)
# R optim(method = "Brent") calls optimize() with tol = reltol = sqrt(eps).
_BRENT_XATOL = _EPS_SQRT


@dataclass
class SusieFit:
    """Result of :func:`susie_rss`.

Attributes
----------
alpha : numpy.ndarray
    L x p posterior inclusion probabilities of each single effect.
mu, mu2 : numpy.ndarray
    L x p posterior first and second moments of each effect (given inclusion).
V : numpy.ndarray
    Estimated prior variance of each effect.
lbf : numpy.ndarray
    Log Bayes factor of each single effect.
lbf_variable : numpy.ndarray
    L x p log Bayes factor of each variant in each effect.
sigma2 : float
    Residual variance.
elbo : numpy.ndarray
    Evidence lower bound after each iteration.
niter : int
    Number of IBSS iterations.
converged : bool
    Whether the ELBO change fell below ``tol``.
pip : numpy.ndarray
    Posterior inclusion probability of each variant.
cs : list of numpy.ndarray
    Credible sets (0-based variant indices), ordered by purity.
cs_index : numpy.ndarray
    1-based effect index of each credible set (the ``cs`` column of ``susieR``).
cs_coverage : numpy.ndarray
    Claimed coverage of each credible set.
purity : numpy.ndarray
    n_cs x 3 array of min, mean and median absolute correlation in each set.
"""

    alpha: np.ndarray
    mu: np.ndarray
    mu2: np.ndarray
    V: np.ndarray
    lbf: np.ndarray
    lbf_variable: np.ndarray
    KL: np.ndarray
    sigma2: float
    pi: np.ndarray
    elbo: np.ndarray = field(default_factory=lambda: np.empty(0))
    niter: int = 0
    converged: bool = False
    pip: np.ndarray = field(default_factory=lambda: np.empty(0))
    cs: list = field(default_factory=list)
    cs_index: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=int))
    cs_coverage: np.ndarray = field(default_factory=lambda: np.empty(0))
    purity: np.ndarray = field(default_factory=lambda: np.empty((0, 3)))


def _log_norm_ratio(betahat: np.ndarray, shat2: np.ndarray, V: float) -> np.ndarray:
    # log N(b; 0, V + s2) - log N(b; 0, s2); s2 = inf (a variant without variance in R)
    # gives NaN here, which the callers set to 0 as susieR does
    with np.errstate(invalid="ignore", divide="ignore"):
        return 0.5 * np.log(shat2 / (V + shat2)) + 0.5 * betahat ** 2 * V / (shat2 * (V + shat2))


def _ser_loglik(V: float, betahat: np.ndarray, shat2: np.ndarray, log_pw: np.ndarray) -> float:
    lpo = _log_norm_ratio(betahat, shat2, V) + log_pw
    lpo[np.isinf(shat2)] = 0.0
    m = lpo.max()
    return float(m + np.log(np.exp(lpo - m).sum()))


def _optimize_prior_variance(
    method: str, betahat: np.ndarray, shat2: np.ndarray, log_pw: np.ndarray,
    V: float, alpha: np.ndarray | None = None, post_mean2: np.ndarray | None = None,
    check_null_threshold: float = 0.0,
) -> float:
    if method == "optim":
        res = minimize_scalar(lambda lv: -_ser_loglik(np.exp(lv), betahat, shat2, log_pw),
                              bounds=(-30.0, 15.0), method="bounded",
                              options={"xatol": _BRENT_XATOL, "maxiter": 1000})
        lV = res.x
        if V > 0 and (-_ser_loglik(np.exp(lV), betahat, shat2, log_pw)
                      > -_ser_loglik(V, betahat, shat2, log_pw)):
            lV = np.log(V)
        V = float(np.exp(lV))
    elif method == "EM":
        V = float(np.sum(alpha * post_mean2))
    elif method != "simple":
        raise ValueError(f"unknown estimate_prior_method: {method!r}")
    if _ser_loglik(0.0, betahat, shat2, log_pw) + check_null_threshold >= \
            _ser_loglik(V, betahat, shat2, log_pw):
        V = 0.0
    return V


def _single_effect_regression(
    XtR: np.ndarray, d: np.ndarray, V: float, sigma2: float, log_pw: np.ndarray,
    method: str, check_null_threshold: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    with np.errstate(divide="ignore", invalid="ignore"):
        betahat = XtR / d
        shat2 = sigma2 / d
    if method not in ("EM", "none"):
        V = _optimize_prior_variance(method, betahat, shat2, log_pw, V,
                                     check_null_threshold=check_null_threshold)
    lbf = _log_norm_ratio(betahat, shat2, V)
    lpo = lbf + log_pw
    inf = np.isinf(shat2)
    lbf[inf] = 0.0
    lpo[inf] = 0.0
    m = lpo.max()
    w = np.exp(lpo - m)
    sw = w.sum()
    alpha = w / sw
    with np.errstate(divide="ignore"):
        post_var = 1.0 / (1.0 / np.float64(V) + d / sigma2)
    post_mean = post_var * XtR / sigma2
    post_mean2 = post_var + post_mean ** 2
    lbf_model = float(m + np.log(sw))
    if method == "EM":
        V = _optimize_prior_variance(method, betahat, shat2, log_pw, V, alpha, post_mean2,
                                     check_null_threshold)
    return alpha, post_mean, post_mean2, lbf, V, lbf_model


def _er2(XtX: np.ndarray, Xty: np.ndarray, d: np.ndarray, s: SusieFit, yty: float) -> float:
    B = s.alpha * s.mu
    betabar = B.sum(axis=0)
    XB2 = np.sum((B @ XtX) * B)
    return float(yty - 2.0 * betabar @ Xty + betabar @ (XtX @ betabar) - XB2
                 + np.sum(d * (s.alpha * s.mu2)))


def _objective(XtX, Xty, d, s: SusieFit, yty: float, n: float) -> float:
    eloglik = -n / 2.0 * (_LOG_2PI + np.log(s.sigma2)) - _er2(XtX, Xty, d, s, yty) / (2.0 * s.sigma2)
    return float(eloglik - np.sum(s.KL))


def _in_cs(alpha_row: np.ndarray, coverage: float) -> np.ndarray:
    o = np.argsort(-alpha_row, kind="stable")
    n = int(np.sum(np.cumsum(alpha_row[o]) < coverage)) + 1
    return np.sort(o[:n])


def susie_get_cs(
    alpha: np.ndarray, V: np.ndarray, corr: np.ndarray | None,
    coverage: float = 0.95, min_abs_corr: float = 0.5,
    n_purity: int | None = None, rng: np.random.Generator | None = None,
) -> tuple[list, np.ndarray, np.ndarray, np.ndarray]:
    """Credible sets of a SuSiE fit, filtered by purity.

Parameters
----------
alpha : numpy.ndarray
    L x p single-effect inclusion probabilities.
V : numpy.ndarray
    Prior variance of each effect; effects with ``V <= 1e-9`` give no set.
corr : numpy.ndarray or None
    Variant correlation matrix used for purity; None skips the purity filter.
coverage : float
    Requested coverage.
min_abs_corr : float
    Minimum absolute correlation between any two variants in a set.
n_purity : int, optional
    Compute purity on a random subset of this many variants for larger sets
    (``susieR`` uses 100). None uses every variant.
rng : numpy.random.Generator, optional
    Random generator for the ``n_purity`` subset.

Returns
-------
tuple
    (sets, cs_index, coverage, purity): 0-based index arrays, 1-based effect
    indices, claimed coverage and the n x 3 purity table, ordered by min purity.
"""
    L = alpha.shape[0]
    sets = [_in_cs(alpha[l], coverage) for l in range(L)]
    keep = []
    seen = set()
    for l in range(L):
        key = tuple(sets[l])
        if V[l] > 1e-9 and len(key) > 0 and key not in seen:
            keep.append(l)
        seen.add(key)
    if not keep:
        return [], np.empty(0, dtype=int), np.empty(0), np.empty((0, 3))
    claimed = np.array([alpha[l, sets[l]].sum() for l in keep])
    if corr is None:
        return [sets[l] for l in keep], np.array(keep) + 1, claimed, np.full((len(keep), 3), np.nan)
    rng = rng if rng is not None else np.random.default_rng(0)
    purity = np.empty((len(keep), 3))
    for i, l in enumerate(keep):
        pos = sets[l]
        if len(pos) == 1:
            purity[i] = 1.0
            continue
        if n_purity is not None and len(pos) > n_purity:
            pos = rng.choice(pos, n_purity, replace=False)
        sub = np.abs(corr[np.ix_(pos, pos)][np.triu_indices(len(pos), 1)])
        purity[i] = (sub.min(), sub.mean(), np.median(sub))
    pure = np.where(purity[:, 0] >= min_abs_corr)[0]
    if len(pure) == 0:
        return [], np.empty(0, dtype=int), np.empty(0), np.empty((0, 3))
    order = pure[np.argsort(-purity[pure, 0], kind="stable")]
    return ([sets[keep[i]] for i in order], np.array([keep[i] for i in order]) + 1,
            claimed[order], purity[order])


def susie_get_pip(alpha: np.ndarray, V: np.ndarray, prior_tol: float = 1e-9) -> np.ndarray:
    """Posterior inclusion probability of each variant: ``1 - prod_l (1 - alpha_l)``.

Parameters
----------
alpha : numpy.ndarray
    L x p single-effect inclusion probabilities.
V : numpy.ndarray
    Prior variance of each effect; effects with ``V <= prior_tol`` are dropped.
prior_tol : float
    Prior-variance threshold.

Returns
-------
numpy.ndarray
    PIP per variant.
"""
    a = alpha[V > prior_tol]
    if a.shape[0] == 0:
        return np.zeros(alpha.shape[1])
    return 1.0 - np.prod(1.0 - a, axis=0)


def _ibss(
    XtX: np.ndarray, Xty: np.ndarray, yty: float, n: float, d: np.ndarray, *,
    L: int, scaled_prior_variance: float, residual_variance: float | None,
    prior_weights: np.ndarray, estimate_residual_variance: bool,
    estimate_prior_method: str, check_null_threshold: float, max_iter: int,
    tol: float, check_prior: bool, init: SusieFit | None = None,
) -> SusieFit:
    p = XtX.shape[0]
    varY = yty / (n - 1.0)
    L = min(L, p)
    pw = prior_weights / prior_weights.sum()
    log_pw = np.log(pw + _EPS_SQRT)
    sigma2 = varY if residual_variance is None else float(residual_variance)
    s = SusieFit(alpha=np.full((L, p), 1.0 / p), mu=np.zeros((L, p)), mu2=np.zeros((L, p)),
                 V=np.full(L, scaled_prior_variance * varY), lbf=np.full(L, np.nan),
                 lbf_variable=np.full((L, p), np.nan), KL=np.full(L, np.nan),
                 sigma2=sigma2, pi=pw)
    if init is not None:
        k = init.alpha.shape[0]
        s.alpha[:k], s.mu[:k], s.mu2[:k] = init.alpha, init.mu, init.mu2
    XtXr = XtX @ (s.alpha * s.mu).sum(axis=0)

    with np.errstate(divide="ignore", invalid="ignore"):
        z = (Xty / d) / np.sqrt(sigma2 / d)
    zm = np.nanmax(np.abs(z))
    elbo = [-np.inf]
    s.converged = False
    for it in range(1, max_iter + 1):
        for l in range(s.alpha.shape[0]):
            XtXr = XtXr - XtX @ (s.alpha[l] * s.mu[l])
            XtR = Xty - XtXr
            a, m1, m2, lbf, V, lbf_model = _single_effect_regression(
                XtR, d, s.V[l], s.sigma2, log_pw, estimate_prior_method, check_null_threshold)
            s.alpha[l], s.mu[l], s.mu2[l], s.V[l] = a, m1, m2, V
            s.lbf[l], s.lbf_variable[l] = lbf_model, lbf
            s.KL[l] = -lbf_model - 0.5 / s.sigma2 * (-2.0 * np.sum(a * m1 * XtR) + np.sum(d * a * m2))
            XtXr = XtXr + XtX @ (s.alpha[l] * s.mu[l])
        if check_prior and np.any(s.V > 100.0 * zm ** 2):
            raise ValueError("The estimated prior variance is unreasonably large; this is "
                             "usually caused by a mismatch between the summary statistics "
                             "and the LD matrix.")
        elbo.append(_objective(XtX, Xty, d, s, yty, n))
        if np.isinf(elbo[-1]):
            raise ValueError("The SuSiE objective became infinite; check the input.")
        if elbo[-1] - elbo[-2] < tol:
            s.converged = True
            break
        if estimate_residual_variance:
            est = _er2(XtX, Xty, d, s, yty) / n
            if est < 0:
                raise ValueError("Estimating residual variance failed: negative estimate")
            s.sigma2 = est
    s.elbo = np.asarray(elbo[1:])
    s.niter = it
    return s


def susie_rss(
    z: np.ndarray | None = None,
    R: np.ndarray | None = None,
    n: float | None = None,
    bhat: np.ndarray | None = None,
    shat: np.ndarray | None = None,
    var_y: float | None = None,
    *,
    L: int = 10,
    scaled_prior_variance: float = 0.2,
    prior_variance: float = 50.0,
    residual_variance: float | None = None,
    prior_weights: np.ndarray | None = None,
    estimate_residual_variance: bool = False,
    estimate_prior_variance: bool = True,
    estimate_prior_method: str = "optim",
    check_null_threshold: float = 0.0,
    prior_tol: float = 1e-9,
    max_iter: int = 100,
    tol: float = 1e-3,
    coverage: float = 0.95,
    min_abs_corr: float = 0.5,
    n_purity: int | None = None,
    refine: bool = False,
    check_prior: bool = True,
    standardize: bool = True,
) -> SusieFit:
    r"""Fine-map one locus with SuSiE from z scores (or BETA/SE) and an LD matrix.

Mirrors ``susieR::susie_rss`` (0.12+), with the same defaults.

Parameters
----------
z : numpy.ndarray, optional
    z scores; give either ``z`` or ``bhat`` and ``shat``. NaN is set to 0.
R : numpy.ndarray
    p x p LD correlation matrix (no NaN).
n : float, optional
    GWAS sample size. Strongly recommended; without it n is taken as infinite.
bhat, shat : numpy.ndarray, optional
    Effect sizes and standard errors.
var_y : float, optional
    Phenotype variance; with ``shat`` and ``n``, effects are on the original scale.
L : int
    Maximum number of causal effects.
scaled_prior_variance : float
    Initial prior variance as a fraction of var(y).
prior_variance : float
    Initial prior variance when ``n`` is not given.
residual_variance : float, optional
    Initial residual variance; var(y) when omitted.
prior_weights : numpy.ndarray, optional
    Prior probability of each variant being causal (normalised); uniform by default.
estimate_residual_variance : bool
    Estimate the residual variance (only for in-sample LD).
estimate_prior_variance : bool
    Estimate the prior variance of each effect.
estimate_prior_method : {'optim', 'EM', 'simple'}
    How the prior variance is estimated.
check_null_threshold : float
    Set an effect's prior variance to 0 unless it raises the log-likelihood by this much.
prior_tol : float
    Effects with prior variance below this do not contribute to PIPs.
max_iter : int
    Maximum IBSS iterations.
tol : float
    Convergence tolerance on the ELBO.
coverage : float
    Credible set coverage.
min_abs_corr : float
    Minimum purity (absolute correlation) of a credible set.
n_purity : int, optional
    Purity from a random subset of this many variants for larger sets; all by default.
refine : bool
    Refine the fit to escape local optima (slower).
check_prior : bool
    Stop when an estimated prior variance is implausibly large (LD mismatch).
standardize : bool
    Scale each variant to diag(XtX) = n - 1 before fitting, as ``susie_suff_stat`` does
    by default. Only changes the fit when ``shat`` and ``var_y`` are given.

Returns
-------
SusieFit
    Fitted model with PIPs and credible sets.

References
----------
Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable
selection in regression, with application to genetic fine mapping. J R Stat Soc B,
82(5), 1273-1300.

Zou Y, Carbonetto P, Wang G, Stephens M (2022). Fine-mapping from summary data with the
"Sum of Single Effects" model. PLoS Genet, 18(7), e1010299.
"""
    if R is None:
        raise ValueError("R is required")
    XtX, Xty, yty, nn = _rss_suff_stat(z, np.asarray(R, dtype=float), n, bhat, shat, var_y, standardize)
    p = XtX.shape[0]
    if n is None:
        scaled_prior_variance = prior_variance
    d = np.diag(XtX).copy()
    pw = _check_prior_weights(prior_weights, p)
    kw = {"L": L, "scaled_prior_variance": scaled_prior_variance,
              "residual_variance": residual_variance, "estimate_residual_variance": estimate_residual_variance,
              "estimate_prior_method": estimate_prior_method if estimate_prior_variance else "none",
              "check_null_threshold": check_null_threshold, "max_iter": max_iter, "tol": tol, "check_prior": check_prior}
    with np.errstate(divide="ignore", invalid="ignore"):
        dsq = np.sqrt(d)
        corr = XtX if np.all(np.isin(d, (0.0, 1.0))) else XtX / dsq[:, None] / dsq[None, :]

    def _fit(weights: np.ndarray, init: SusieFit | None = None) -> SusieFit:
        f = _ibss(XtX, Xty, yty, nn, d, prior_weights=weights, init=init, **kw)
        f.cs, f.cs_index, f.cs_coverage, f.purity = susie_get_cs(
            f.alpha, f.V, corr, coverage, min_abs_corr, n_purity)
        f.pip = susie_get_pip(f.alpha, f.V, prior_tol)
        return f

    s = _fit(pw)
    return _refine(s, _fit) if refine else s


def _check_prior_weights(prior_weights: np.ndarray | None, p: int) -> np.ndarray:
    pw = np.ones(p) / p if prior_weights is None else np.asarray(prior_weights, dtype=float)
    if pw.shape[0] != p:
        raise ValueError("Prior weights must have length p")
    if np.all(pw == 0):
        raise ValueError("Prior weight should be greater than 0 for at least one variable.")
    return pw


def _rss_suff_stat(z, R, n, bhat, shat, var_y, standardize=True) -> tuple[np.ndarray, np.ndarray, float, float]:
    """XtX, Xty, yty and n from z (or bhat/shat) and R, as ``susieR::susie_rss`` builds them."""
    if (z is None) == (bhat is None or shat is None):
        raise ValueError("Provide either z or (bhat, shat), but not both")
    if z is None:
        bhat = np.asarray(bhat, dtype=float)
        shat = np.broadcast_to(np.asarray(shat, dtype=float), bhat.shape)
        if np.isnan(bhat).any() or np.isnan(shat).any():
            raise ValueError("bhat, shat cannot have missing values")
        if np.any(shat <= 0):
            raise ValueError("shat cannot have zero or negative elements")
        z = bhat / shat
    z = np.array(z, dtype=float)
    p = z.shape[0]
    if R.shape != (p, p):
        raise ValueError(f"The dimension of R {R.shape} does not agree with expected ({p}, {p})")
    if np.isnan(R).any():
        raise ValueError("R contains NaN")
    z[np.isnan(z)] = 0.0
    if n is None:
        XtX, Xty, yty, nn = R, z, 1.0, 2.0
    else:
        if n <= 1:
            raise ValueError("n must be greater than 1")
        adj = (n - 1.0) / (z ** 2 + n - 2.0)
        z = np.sqrt(adj) * z
        if shat is not None and var_y is not None:
            dg = np.sqrt(var_y * adj / shat ** 2)
            XtX = R * dg[:, None] * dg[None, :]
            Xty = z * np.sqrt(adj) * var_y / shat
            yty, nn = (n - 1.0) * var_y, n
        else:
            XtX, Xty, yty, nn = (n - 1.0) * R, np.sqrt(n - 1.0) * z, n - 1.0, n
    if not np.allclose(XtX, XtX.T):
        XtX = (XtX + XtX.T) / 2.0
    if standardize:
        csd = np.sqrt(np.diag(XtX) / (nn - 1.0))
        csd[csd == 0] = 1.0
        XtX = XtX / csd[:, None] / csd[None, :]
        Xty = Xty / csd
    return XtX, Xty, yty, nn


def _refine(s: SusieFit, fit) -> SusieFit:
    """``refine = TRUE`` of susieR: refit with each credible set blocked, keep a better ELBO."""
    pw_s = s.pi.copy()
    while len(s.cs) > 0:
        candidates = []
        for cs in s.cs:
            pw_cs = pw_s.copy()
            pw_cs[cs] = 0.0
            if np.all(pw_cs == 0):
                break
            # susieR restarts from the blocked fit's alpha, mu, mu2 (all L effects) with fresh V.
            candidates.append(fit(pw_s, init=fit(pw_cs)))
        if not candidates:
            break
        best = max(candidates, key=lambda f: f.elbo[-1])
        if best.elbo[-1] - s.elbo[-1] <= 0:
            break
        s = best
    return s


def estimate_s_rss(z: np.ndarray, R: np.ndarray, n: float | None = None,
                   r_tol: float = 1e-8, eigen: tuple | None = None) -> float:
    """Estimate the LD-mismatch parameter s (lambda) by null maximum likelihood.

Parameters
----------
z : numpy.ndarray
    z scores.
R : numpy.ndarray
    LD correlation matrix.
n : float, optional
    Sample size.
r_tol : float
    Eigenvalues below this are set to 0.
eigen : tuple, optional
    Precomputed ``numpy.linalg.eigh(R)``.

Returns
-------
float
    s in [0, 1]; values near 0 mean z and R are consistent.

References
----------
Zou Y, Carbonetto P, Wang G, Stephens M (2022). PLoS Genet, 18(7), e1010299.
"""
    z = np.nan_to_num(np.asarray(z, dtype=float))
    vals, vecs = eigen if eigen is not None else np.linalg.eigh(R)
    vals = np.where(vals < r_tol, 0.0, vals)
    if n is not None:
        z = np.sqrt((n - 1.0) / (z ** 2 + n - 2.0)) * z
    ztv = z @ vecs

    def _nll(s: float) -> float:
        dd = (1.0 - s) * vals + s
        return 0.5 * np.sum(np.log(dd)) + 0.5 * np.sum(ztv ** 2 / dd)

    return float(minimize_scalar(_nll, bounds=(0.0, 1.0), method="bounded",
                                 options={"xatol": _BRENT_XATOL}).x)


def _norm_logpdf(x: np.ndarray, sd: np.ndarray) -> np.ndarray:
    return -0.5 * _LOG_2PI - np.log(sd) - 0.5 * (x / sd) ** 2


def _mix_weights(loglik: np.ndarray, max_iter: int = 10000, tol: float = 1e-10) -> np.ndarray:
    # Maximum-likelihood mixture weights (the convex problem mixsqp solves), by EM.
    lik = np.exp(loglik)
    k = lik.shape[1]
    w = np.full(k, 1.0 / k)
    prev = -np.inf
    for _ in range(max_iter):
        mix = lik @ w
        ll = np.sum(np.log(mix))
        w = w * (lik / mix[:, None]).mean(axis=0)
        if ll - prev < tol:
            break
        prev = ll
    return w


def kriging_rss(z: np.ndarray, R: np.ndarray, n: float | None = None,
                r_tol: float = 1e-8, s: float | None = None) -> dict:
    """Compare each z score with its expectation given the others and the LD (``kriging_rss``).

Parameters
----------
z : numpy.ndarray
    z scores.
R : numpy.ndarray
    LD correlation matrix.
n : float, optional
    Sample size.
r_tol : float
    Eigenvalues below this are set to 0.
s : float, optional
    LD-mismatch parameter; estimated with :func:`estimate_s_rss` when omitted.

Returns
-------
dict
    ``z``, ``condmean``, ``condvar``, ``z_std_diff``, ``logLR`` arrays and ``s``.
    Variants with ``logLR > 2`` and ``|z| > 2`` suggest an allele flip.

References
----------
Zou Y, Carbonetto P, Wang G, Stephens M (2022). PLoS Genet, 18(7), e1010299.
"""
    z = np.nan_to_num(np.asarray(z, dtype=float))
    vals, vecs = np.linalg.eigh(R)
    if s is None:
        s = estimate_s_rss(z, R, n, r_tol, eigen=(vals, vecs))
    vals = np.where(vals < r_tol, 0.0, vals)
    if s > 1:
        s = 0.8
    if n is not None:
        z = np.sqrt((n - 1.0) / (z ** 2 + n - 2.0)) * z
    with np.errstate(divide="ignore"):
        dinv = 1.0 / ((1.0 - s) * vals + s)
    dinv[np.isinf(dinv)] = 0.0
    prec = (vecs * dinv) @ vecs.T
    pd = np.diag(prec)
    condmean = -(prec @ z - pd * z) / pd
    condvar = 1.0 / pd
    z_std_diff = (z - condmean) / np.sqrt(condvar)
    a_min = 0.8
    a_max = 2.0 if np.max(z_std_diff ** 2) < 1 else 2.0 * np.sqrt(np.max(z_std_diff ** 2))
    npoint = int(np.ceil(np.log2(a_max / a_min) / np.log2(1.05)))
    a_grid = 1.05 ** np.arange(-npoint, 1) * a_max
    sd = np.sqrt(condvar)[:, None] * a_grid[None, :]

    def _mixll(x: np.ndarray, w: np.ndarray | None):
        ll = _norm_logpdf(x[:, None], sd)
        lf = ll.max(axis=1)
        ll = ll - lf[:, None]
        if w is None:
            w = _mix_weights(ll)
        return np.log(np.exp(ll) @ (w + 1e-15)) + lf, w

    l0, w = _mixll(z - condmean, None)
    l1, _ = _mixll(z + condmean, w)
    return {"z": z, "condmean": condmean, "condvar": condvar, "z_std_diff": z_std_diff,
            "logLR": l1 - l0, "s": s}

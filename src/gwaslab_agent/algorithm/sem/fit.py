"""Fit a structural equation model to a genetic covariance matrix (GenomicSEM ``usermodel()``).

The model is written in RAM form: Σ = F (I − A)⁻¹ P (I − A)⁻ᵀ Fᵀ, with A the directed paths
(loadings and regressions), P the (residual) variances and covariances and F the selection
of the observed variables. It is fitted by diagonally weighted least squares (DWLS), weights
1/diag(V), as GenomicSEM fits ``lavaan::sem()``. Standard errors are the sandwich
(Δᵀ W Δ)⁻¹ Δᵀ W V W Δ (Δᵀ W Δ)⁻¹ with the full sampling covariance V of S; the model χ² is
Q = ηᵀ V⁻¹ η with η the residual vech(S − Σ̂); CFI compares Q with the same statistic of the
independence model; SRMR is Bentler's (lavaan). Standardised estimates refit the model to
the genetic correlation matrix and its sampling covariance. Q_Factor (``usermodel(Q_Factor =
TRUE)``) tests each pair of correlated factors: Q = ηᵀ V⁻¹ η over the residual covariances
between the two factors' indicators, df = their number − 1; a significant Q says the factor
correlation does not account for the indicators' cross-factor covariances.

One deliberate difference: parameters made equal (a shared label or ``==``) are one
parameter here, so their standard errors account for the constraint. GenomicSEM 0.0.5 builds
the sandwich from lavaan's unconstrained Jacobian and reports wider standard errors for them.

References
----------
Grotzinger AD, Rhemtulla M, de Vlaming R, et al. (2019). Genomic structural equation
modelling provides insights into the multivariate genetic architecture of complex traits.
Nat Hum Behav 3:513-525.
McArdle JJ, McDonald RP (1984). Some algebraic properties of the reticular action model for
moment structures. Br J Math Stat Psychol 37:234-251.
GenomicSEM 0.0.5 (commit da95d43), https://github.com/GenomicSEM/GenomicSEM, Copyright (c)
the GenomicSEM authors, GPL-3. Rewritten from the R code of ``usermodel()``; numbers
reproduced to the optimiser's tolerance.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2, norm

from gwaslab_agent.algorithm.sem.model import ParTable, build, compile_defined
from gwaslab_agent.algorithm.sem.nearpd import smooth_if_needed


def vech_pairs(k: int) -> list[tuple[int, int]]:
    """(row, column) of vech: the lower triangle column by column (GenomicSEM's V order).

Parameters
----------
k : int
    Matrix dimension.

Returns
-------
list of tuple of (int, int)
"""
    return [(i, j) for j in range(k) for i in range(j, k)]


class Ram:
    """RAM matrices of a parameter table and the implied covariance with its Jacobian."""

    def __init__(self, table: ParTable):
        self.table = table
        self.names = table.ov + table.lv
        self.p, self.m = len(table.ov), len(self.names)
        pos = {v: i for i, v in enumerate(self.names)}
        self.entries = []  # (matrix, i, j, index or -1, fixed value)
        for r in table.rows:
            if r.op == "=~":
                mat, i, j = "A", pos[r.rhs], pos[r.lhs]
            elif r.op == "~":
                mat, i, j = "A", pos[r.lhs], pos[r.rhs]
            else:
                mat, i, j = "P", pos[r.lhs], pos[r.rhs]
            self.entries.append((mat, i, j, r.index, r.value))
        self.pairs = vech_pairs(self.p)
        self.rows_i = np.array([a for a, _ in self.pairs])
        self.rows_j = np.array([b for _, b in self.pairs])

    def matrices(self, theta: np.ndarray):
        """A and P at ``theta`` (complex ``theta`` allowed).

Parameters
----------
theta : numpy.ndarray
    Free parameters.
"""
        dtype = np.result_type(theta, float)
        a = np.zeros((self.m, self.m), dtype=dtype)
        s = np.zeros((self.m, self.m), dtype=dtype)
        for mat, i, j, idx, val in self.entries:
            v = theta[idx] if idx >= 0 else val
            if mat == "A":
                a[i, j] = v
            else:
                s[i, j] = v
                s[j, i] = v
        return a, s

    def implied_all(self, theta: np.ndarray):
        """Implied covariance of all variables, (I − A)⁻¹ and P.

Parameters
----------
theta : numpy.ndarray
    Free parameters.
"""
        a, s = self.matrices(theta)
        b = np.linalg.inv(np.eye(self.m) - a)
        return b @ s @ b.T, b, s

    def implied(self, theta: np.ndarray) -> np.ndarray:
        """Implied covariance of the observed variables.

Parameters
----------
theta : numpy.ndarray
    Free parameters.
"""
        return self.implied_all(theta)[0][: self.p, : self.p]

    def jacobian(self, theta: np.ndarray) -> np.ndarray:
        """d vech(Σ) / d θ.

Parameters
----------
theta : numpy.ndarray
    Free parameters.
"""
        sig, b, _ = self.implied_all(theta)
        bp, sp = b[: self.p], sig[: self.p]
        jac = np.zeros((len(self.pairs), self.table.n_free))
        for mat, i, j, idx, _ in self.entries:
            if idx < 0:
                continue
            if mat == "A":
                d = np.outer(bp[:, i], sp[:, j])
                d = d + d.T
            else:
                d = np.outer(bp[:, i], bp[:, j])
                if i != j:
                    d = d + d.T
            jac[:, idx] += d[self.rows_i, self.rows_j]
        return jac


def _start(table: ParTable, s: np.ndarray) -> np.ndarray:
    ov = {v: i for i, v in enumerate(table.ov)}
    fixed_var = {r.lhs: r.value for r in table.rows if r.op == "~~" and r.lhs == r.rhs and not r.free}
    first_ind = {}
    for r in table.rows:
        if r.op == "=~" and r.rhs in ov:
            first_ind.setdefault(r.lhs, r.rhs)
    x = np.zeros(table.n_free)
    for r in table.rows[::-1]:  # the first row of a shared label wins
        if not r.free:
            continue
        if not math.isnan(r.value):
            v = r.value
        elif r.op == "=~":
            v = math.sqrt(max(0.5 * s[ov[r.rhs], ov[r.rhs]], 1e-8) / fixed_var[r.lhs]) \
                if r.rhs in ov and fixed_var.get(r.lhs, 0) > 0 else 1.0
        elif r.op == "~~" and r.lhs == r.rhs:
            if r.lhs in ov:
                v = 0.5 * s[ov[r.lhs], ov[r.lhs]] if r.user or any(
                    q.op in ("=~", "~") and r.lhs in (q.rhs if q.op == "=~" else q.lhs) for q in table.rows) \
                    else s[ov[r.lhs], ov[r.lhs]]
            else:
                ind = first_ind.get(r.lhs)
                v = 0.5 * s[ov[ind], ov[ind]] if ind is not None else 0.05
        elif r.op == "~~" and r.lhs in ov and r.rhs in ov and not r.user:
            v = s[ov[r.lhs], ov[r.rhs]] if _is_exogenous(table, r.lhs) and _is_exogenous(table, r.rhs) else 0.0
        else:
            v = 0.0
        x[r.index] = v
    return x


def _is_exogenous(table: ParTable, v: str) -> bool:
    return not any((q.op == "=~" and q.rhs == v) or (q.op == "~" and q.lhs == v) for q in table.rows)


def _bounds(table: ParTable, extra_low: dict[int, float] | None = None):
    low = np.full(table.n_free, -np.inf)
    high = np.full(table.n_free, np.inf)
    for label, (lo, hi) in table.bounds.items():
        idx = table.labels()[label]
        low[idx], high[idx] = max(low[idx], lo), min(high[idx], hi)
    for idx, lo in (extra_low or {}).items():
        low[idx] = max(low[idx], lo)
    return low, high


@dataclass
class Estimate:
    """One DWLS fit."""

    theta: np.ndarray
    converged: bool
    implied: np.ndarray
    message: str = ""


def fit_dwls(ram: Ram, s: np.ndarray, w: np.ndarray, *, extra_low: dict[int, float] | None = None,
             start: np.ndarray | None = None, max_nfev: int = 5000) -> Estimate:
    r"""Minimise the diagonally weighted least-squares loss over free parameters.

Parameters
----------
ram : Ram
    The model.
s : numpy.ndarray
    Observed covariance matrix of the model's observed variables.
w : numpy.ndarray
    Weights, one per vech element.
extra_low : dict, optional
    Extra lower bounds by free-parameter index.
start : numpy.ndarray, optional
    Start values.
max_nfev : int
    Maximum number of function evaluations.

Returns
-------
Estimate

Notes
-----
Let $e(\theta)=\operatorname{vech}(S-\Sigma(\theta))$ be the gap between
observed and model-implied covariances. For the Genomic SEM DWLS fit,

$$
\hat\theta=\arg\min_\theta e(\theta)^\top W e(\theta),\qquad
W=\operatorname{diag}(1/V_{ii}).
$$

References
----------
[Grotzinger et al. (2019), Genomic SEM](https://doi.org/10.1038/s41562-019-0566-x).
"""
    table = ram.table
    target = s[ram.rows_i, ram.rows_j]
    sw = np.sqrt(w)
    low, high = _bounds(table, extra_low)
    x0 = _start(table, s) if start is None else start.copy()
    x0 = np.clip(x0, np.where(np.isfinite(low), low + 1e-6, low), np.where(np.isfinite(high), high - 1e-6, high))
    if table.n_free == 0:
        sig = ram.implied(x0)
        return Estimate(x0, True, sig)

    def _resid(th):
        return sw * (target - ram.implied(th)[ram.rows_i, ram.rows_j])

    def _jac(th):
        return -sw[:, None] * ram.jacobian(th)

    try:
        with np.errstate(all="ignore"):
            res = least_squares(_resid, x0, jac=_jac, bounds=(low, high), method="trf", x_scale="jac",
                                ftol=1e-15, xtol=1e-15, gtol=1e-12, max_nfev=max_nfev)
    except (np.linalg.LinAlgError, ValueError) as e:
        return Estimate(x0, False, np.full_like(s, np.nan), str(e))
    sig = ram.implied(res.x)
    ok = bool(res.status > 0 and np.all(np.isfinite(sig)))
    return Estimate(res.x, ok, sig, "" if ok else res.message)


def sandwich(delta: np.ndarray, w: np.ndarray, v: np.ndarray) -> np.ndarray | None:
    r"""Compute the parameter covariance with diagonal fitting weights.

Parameters
----------
delta : numpy.ndarray
    Jacobian of vech(Σ) by the free parameters.
w : numpy.ndarray
    Diagonal of W.
v : numpy.ndarray
    Sampling covariance of vech(S).

Returns
-------
numpy.ndarray or None
    Covariance of the estimates; None when ΔᵀWΔ is singular.

Notes
-----
With $A=(\Delta^\top W\Delta)^{-1}\Delta^\top W$, the full sampling
covariance $V$ enters the sandwich estimator

$$
\operatorname{Cov}(\hat\theta)=AVA^\top.
$$

Parameter standard errors are the square roots of its diagonal.

References
----------
[Grotzinger et al. (2019), Genomic SEM](https://doi.org/10.1038/s41562-019-0566-x).
"""
    wd = w[:, None] * delta
    try:
        bread = np.linalg.inv(delta.T @ wd)
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(bread)) or np.linalg.cond(delta.T @ wd) > 1 / np.finfo(float).eps:
        return None
    return bread @ (wd.T @ v @ wd) @ bread


def _quad_inv(v: np.ndarray, eta: np.ndarray) -> float:
    d, p = np.linalg.eigh(v)
    t = p.T @ eta
    return float(np.sum(t * t / d))


def _delta_method(fdef, theta: np.ndarray, vcov: np.ndarray) -> np.ndarray:
    # complex-step Jacobian of the defined parameters; GenomicSEM's PSD guard on the used block
    n = len(theta)
    jac = np.zeros((len(fdef(theta)), n))
    h = 1e-20
    for i in range(n):
        x = theta.astype(complex)
        x[i] += 1j * h
        jac[:, i] = np.imag(np.array(fdef(x), dtype=complex)) / h
    use = np.where(np.abs(jac).sum(axis=0) > 0)[0]
    if len(use) == 0:
        return np.zeros(jac.shape[0])
    sub = vcov[np.ix_(use, use)]
    sub = 0.5 * (sub + sub.T)
    sub = np.where(np.isfinite(sub), sub, 0.0)
    vals, vecs = np.linalg.eigh(sub)
    if vals.min() < -1e-10:
        sub = (vecs * np.maximum(vals, 0)) @ vecs.T
        sub = 0.5 * (sub + sub.T)
    var = np.diag(jac[:, use] @ sub @ jac[:, use].T).copy()
    var[~np.isfinite(var)] = np.nan
    var[var < 0] = 0
    return np.sqrt(var)


def std_all(ram: Ram, theta: np.ndarray) -> np.ndarray:
    """lavaan's ``std.all`` of every row (``cov.std = TRUE``).

Parameters
----------
ram : Ram
    The model.
theta : numpy.ndarray
    Free parameters.

Returns
-------
numpy.ndarray
    One value per row of the parameter table.
"""
    sig, _, p = ram.implied_all(theta)
    var = np.diag(sig)
    pos = {v: i for i, v in enumerate(ram.names)}
    out = np.empty(len(ram.table.rows))
    with np.errstate(all="ignore"):
        for k, ((mat, i, j, idx, val), r) in enumerate(zip(ram.entries, ram.table.rows)):
            est = theta[idx] if idx >= 0 else val
            li, ri = pos[r.lhs], pos[r.rhs]
            if r.op == "=~":
                out[k] = est * np.sqrt(var[li]) / np.sqrt(var[ri])
            elif r.op == "~":
                out[k] = est * np.sqrt(var[ri]) / np.sqrt(var[li])
            elif li == ri:
                out[k] = est / var[li]
            else:
                out[k] = est / np.sqrt(abs(p[li, li]) * abs(p[ri, ri]))  # lavaan: |negative variances|
    return out


@dataclass
class SemResult:
    """Result of :func:`usermodel`."""

    lhs: list[str]
    op: list[str]
    rhs: list[str]
    est: np.ndarray
    se: np.ndarray
    std_genotype: np.ndarray
    std_genotype_se: np.ndarray
    std_all: np.ndarray
    free: np.ndarray  # bool: estimated (or defined) rather than fixed
    modelfit: dict
    ok: bool  # False: only unstandardised estimates (see warnings)
    converged: bool
    implied: np.ndarray
    names: list[str]
    warnings: list[str] = field(default_factory=list)
    smooth_s: float = 0.0
    smooth_v: float = 0.0
    smooth_z: float = 0.0
    q_factor: list = field(default_factory=list)  # (factor 1, factor 2, Q, df, p) per correlated pair

    @property
    def p_value(self) -> np.ndarray:
        with np.errstate(all="ignore"):
            return 2 * norm.sf(np.abs(self.est / self.se))


def _subset(s: np.ndarray, v: np.ndarray, names: list[str], keep: list[str]):
    idx = [names.index(t) for t in keep]
    k = len(names)
    vpos = {pair: n for n, pair in enumerate(vech_pairs(k))}
    vidx = [vpos[(max(idx[i], idx[j]), min(idx[i], idx[j]))] for i, j in vech_pairs(len(keep))]
    return s[np.ix_(idx, idx)], v[np.ix_(vidx, vidx)]


def standardise(s: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Genetic correlation matrix and its sampling covariance (GenomicSEM's scaling).

Parameters
----------
s : numpy.ndarray
    Genetic covariance matrix.
v : numpy.ndarray
    Sampling covariance of vech(S).

Returns
-------
tuple of (numpy.ndarray, numpy.ndarray)
"""
    d = 1 / np.sqrt(np.diag(s))
    s_std = s * np.outer(d, d)
    pairs = vech_pairs(s.shape[0])
    with np.errstate(all="ignore"):
        scale = np.array([s_std[i, j] / s[i, j] for i, j in pairs])
    scale[np.isnan(scale)] = 0.0
    sd = np.sqrt(np.diag(v)) * scale
    with np.errstate(all="ignore"):
        vcor = v / np.outer(np.sqrt(np.diag(v)), np.sqrt(np.diag(v)))
    return s_std, sd[:, None] * vcor * sd[None, :]


def usermodel(s: np.ndarray, v: np.ndarray, names: list[str], model: str, *, std_lv: bool = False,
              fix_resid: bool = True) -> SemResult:
    """Fit a lavaan-syntax model to S and V by DWLS (GenomicSEM ``usermodel()``).

Parameters
----------
s : numpy.ndarray
    k × k genetic covariance matrix.
v : numpy.ndarray
    Sampling covariance of vech(S) (lower triangle column by column).
names : list of str
    Trait names (columns of S).
model : str
    Model in lavaan syntax; traits not named in it are dropped.
std_lv : bool
    Scale latent variables by fixing their variances to 1.
fix_resid : bool
    When the fit fails, refit with residual variances bounded below by 0.0001.

Returns
-------
SemResult
    Unstandardised estimates and sandwich SEs, estimates and SEs of the model refitted to the
    genetic correlation matrix (``std_genotype``), lavaan's fully standardised estimates
    (``std_all``) and the fit (chisq, df, p_chisq, AIC, CFI, SRMR).
"""
    s = np.asarray(s, dtype=float)
    v = np.asarray(v, dtype=float)
    table = build(model, list(names), std_lv=std_lv)
    s, v = _subset(s, v, list(names), table.ov)
    s, v, smoothing, warn = _smooth(s, v)
    ram = Ram(table)
    w = 1 / np.diag(v)
    est = fit_dwls(ram, s, w)
    if not est.converged and fix_resid:
        low = {r.index: 1e-4 for r in table.rows
               if r.free and r.op == "~~" and r.lhs == r.rhs and r.lhs in table.ov}
        est = fit_dwls(ram, s, w, extra_low=low)
        warn.append("the model did not converge; refitted with residual variances bounded below by 0.0001")
    if not est.converged:
        warn.append(f"the model did not converge: {est.message}")
    vcov = sandwich(ram.jacobian(est.theta), w, v)
    if vcov is None:
        warn.append("the information matrix is singular: no standard errors (is the model identified?)")
    fdef = compile_defined(table) if table.defined else None
    n_def = len(table.defined)
    unstd = {"theta": est.theta, "se": np.sqrt(np.diag(vcov)) if vcov is not None else np.full(table.n_free, np.nan),
             "def": np.array(fdef(est.theta), dtype=float) if fdef else np.zeros(0),
             "def_se": _delta_method(fdef, est.theta, vcov) if fdef and vcov is not None else np.full(n_def, np.nan)}
    ok = vcov is not None and _admissible(ram, est.theta, warn)
    modelfit = {"chisq": np.nan, "df": np.nan, "p_chisq": np.nan, "AIC": np.nan, "CFI": np.nan, "SRMR": np.nan}
    std = None
    q_fac = []
    if ok:
        modelfit = _fit_indices(s, v, est.implied, table.n_free, warn)
        q_fac = q_factor(ram, est.theta, s, v, warn)
        std = _standardised(ram, s, v, fdef)
        if std is None:
            ok = False
            warn.append("the standardised model failed to converge: only unstandardised estimates are given")
    lhs, op, rhs, cols = _assemble(table, unstd, std)
    return SemResult(lhs, op, rhs, *cols, modelfit, ok, est.converged, est.implied, table.ov, warn, *smoothing,
                     q_factor=q_fac)


def q_factor(ram: Ram, theta: np.ndarray, s: np.ndarray, v: np.ndarray, warn: list[str]) -> list[tuple]:
    r"""Q_Factor of each pair of latent variables with a non-zero implied correlation.

Pairs come in GenomicSEM's order (the lower triangle of the latent correlation matrix, column
by column).

Parameters
----------
ram : Ram
    The model.
theta : numpy.ndarray
    Fitted free parameters.
s, v : numpy.ndarray
    The S and V the model was fitted to (observed variables in ``ram.table.ov`` order).
warn : list of str
    Warnings, appended to.

Returns
-------
list of tuple
    ``(factor_1, factor_2, Q, df, p)``; Q is NaN when df = 0 or the factors share an indicator.

Notes
-----
For two factors with a non-zero model-implied correlation and observed indicators
$a_1,\dots,a_p$ and $b_1,\dots,b_q$, let $\eta$ hold the residual covariances
$(S-\hat\Sigma)_{a_i b_j}$ of the fitted model and $V_\eta$ their block of the sampling
covariance of $S$. Then

$$
Q_\text{Factor}=\eta^\top V_\eta^{-1}\eta,\qquad df=pq-1,
$$

tested against $\chi^2_{df}$. A large value says the factor correlation does not account for
the covariances between the two sets of indicators. It is computed only for an admissible
fit (latent correlations within $[-1,1]$), as in GenomicSEM.

References
----------
[GenomicSEM 0.0.5, usermodel with Q_Factor](https://github.com/GenomicSEM/GenomicSEM).
"""
    table, nl = ram.table, len(ram.table.lv)
    if nl < 2:
        return []
    sig = ram.implied_all(theta)[0]
    cov_lv = sig[ram.p:, ram.p:]
    resid = s - sig[: ram.p, : ram.p]
    pos = {v_: i for i, v_ in enumerate(table.ov)}
    vpos = {pair: n for n, pair in enumerate(vech_pairs(ram.p))}
    indicators = {f: [pos[r.rhs] for r in table.rows if r.op == "=~" and r.lhs == f and r.rhs in pos]
                  for f in table.lv}
    out = []
    for j in range(nl):
        for i in range(j + 1, nl):
            if cov_lv[i, j] == 0:
                continue
            f1, f2 = table.lv[i], table.lv[j]
            a, b = indicators[f1], indicators[f2]
            df = len(a) * len(b) - 1
            q = np.nan
            if set(a) & set(b):
                warn.append(f"Q_Factor of {f1} and {f2} not computed: they share an indicator")
            elif df > 0:
                eta = np.array([resid[x, y] for y in b for x in a])
                idx = [vpos[(max(x, y), min(x, y))] for y in b for x in a]
                q = _quad_inv(v[np.ix_(idx, idx)], eta)
            out.append((f1, f2, q, df, float(chi2.sf(q, df)) if np.isfinite(q) else np.nan))
    return out


def _smooth(s: np.ndarray, v: np.ndarray):
    # nearPD of non-positive-definite S and V, with GenomicSEM's warnings
    warn: list[str] = []
    s_new, ds = smooth_if_needed(s)
    v_new, dv = smooth_if_needed(v)
    pairs = vech_pairs(s.shape[0])
    with np.errstate(all="ignore"):
        zdiff = (np.array([s[i, j] for i, j in pairs]) / np.sqrt(np.diag(v))
                 - np.array([s_new[i, j] for i, j in pairs]) / np.sqrt(np.diag(v_new)))
    zdiff = float(np.max(np.where(np.isfinite(zdiff), zdiff, 0.0)))
    if ds > 0:
        warn.append(f"S was smoothed to the nearest positive definite matrix (largest change {ds:.4g}, "
                    f"largest Z change {zdiff:.4g})")
    if dv > 0:
        warn.append(f"V was smoothed to the nearest positive definite matrix (largest change {dv:.4g})")
    if ds > 0.025 or zdiff > 0.025:
        warn.append("smoothing changed S or its Z statistics by more than 0.025: interpret with caution")
    return s_new, v_new, (ds, dv, zdiff), warn


def _admissible(ram: Ram, theta: np.ndarray, warn: list[str]) -> bool:
    # GenomicSEM: latent correlations outside [-1, 1] or negative latent variances (with more
    # than one latent variable) leave only the unstandardised estimates
    nl = len(ram.table.lv)
    if nl < 2:
        return True
    cov_lv = ram.implied_all(theta)[0][ram.p:, ram.p:]
    with np.errstate(all="ignore"):
        cor = cov_lv / np.sqrt(np.outer(np.diag(cov_lv), np.diag(cov_lv)))
    low_tri = cor[np.tril_indices(nl, -1)]
    if np.any(~np.isfinite(low_tri)) or low_tri.max() > 1 or low_tri.min() < -1:
        warn.append("latent correlations outside [-1, 1] or negative latent variances: only unstandardised "
                    "estimates are given; constrain the latent correlations or variances")
        return False
    return True


def _fit_indices(s: np.ndarray, v: np.ndarray, implied: np.ndarray, npar: int, warn: list[str]) -> dict:
    k = s.shape[0]
    pairs = vech_pairs(k)
    p_star = len(pairs)
    df = p_star - npar
    q = _quad_inv(v, np.array([(s - implied)[i, j] for i, j in pairs]))
    resid0 = s.copy()
    np.fill_diagonal(resid0, 0)
    cfi_chi = _quad_inv(v, np.array([resid0[i, j] for i, j in pairs]))
    df_cfi = p_star - k
    cfi = min(((cfi_chi - df_cfi) - (q - df)) / (cfi_chi - df_cfi), 1.0)
    sd = np.sqrt(np.diag(s))
    rstd = (s - implied) / np.outer(sd, sd)
    srmr = float(np.sqrt(np.mean([rstd[i, j] ** 2 for i, j in pairs])))
    if df <= 0:
        warn.append("the model is saturated (df = 0): no fit statistics")
        return {"chisq": np.nan, "df": df, "p_chisq": np.nan, "AIC": np.nan, "CFI": np.nan, "SRMR": np.nan}
    return {"chisq": q, "df": df, "p_chisq": float(chi2.sf(q, df)), "AIC": q + 2 * npar, "CFI": cfi, "SRMR": srmr}


def _standardised(ram: Ram, s: np.ndarray, v: np.ndarray, fdef) -> dict | None:
    # refit to the genetic correlation matrix; std.all of that fit
    table = ram.table
    s_std, v_std = standardise(s, v)
    dvs = np.diag(v_std).copy()
    dvs[dvs == 0] = 2e-9
    w_std = 1 / dvs
    est = fit_dwls(ram, s_std, w_std)
    vcov = sandwich(ram.jacobian(est.theta), w_std, v_std) if est.converged else None
    if vcov is None:
        return None
    rows_all = std_all(ram, est.theta)
    out = {"theta": est.theta, "se": np.sqrt(np.diag(vcov)), "all": rows_all}
    n_def = len(table.defined)
    out["def"] = out["def_se"] = out["def_all"] = np.full(n_def, np.nan)
    if fdef:
        out["def"] = np.array(fdef(est.theta), dtype=float)
        out["def_se"] = _delta_method(fdef, est.theta, vcov)
        theta_all = np.zeros(table.n_free)
        for r, a in zip(table.rows[::-1], rows_all[::-1]):
            if r.free:
                theta_all[r.index] = a
        out["def_all"] = np.array(fdef(theta_all), dtype=float)
    return out


def _assemble(table: ParTable, unstd: dict, std: dict | None):
    # GenomicSEM's row order: free rows, defined parameters, then (if admissible) fixed rows
    nan_free = np.full(table.n_free, np.nan)
    nan_def = np.full(len(table.defined), np.nan)
    sg = std["theta"] if std else nan_free
    sgse = std["se"] if std else nan_free
    sa = std["all"] if std else np.full(len(table.rows), np.nan)
    lhs, op, rhs, out = [], [], [], [[], [], [], [], [], []]

    def _add(row3, values):
        lhs.append(row3[0]), op.append(row3[1]), rhs.append(row3[2])
        for col, val in zip(out, values):
            col.append(val)

    for n, r in enumerate(table.rows):
        if r.free:
            i = r.index
            _add((r.lhs, r.op, r.rhs), (unstd["theta"][i], unstd["se"][i], sg[i], sgse[i], sa[n], True))
    d_vals = (std["def"], std["def_se"], std["def_all"]) if std else (nan_def, nan_def, nan_def)
    for k, (name, expr) in enumerate(table.defined):
        _add((name, ":=", expr.replace(" ", "")),
            (unstd["def"][k], unstd["def_se"][k], d_vals[0][k], d_vals[1][k], d_vals[2][k], True))
    if std:
        for r in table.rows:
            if not r.free:
                _add((r.lhs, r.op, r.rhs), (r.value, np.nan, r.value, np.nan, r.value, False))
    return lhs, op, rhs, [np.array(c, dtype=bool if j == 5 else float) for j, c in enumerate(out)]


def commonfactor_model(names: list[str]) -> str:
    """GenomicSEM ``commonfactor()`` model: one factor with variance 1 loading on all traits.

Parameters
----------
names : list of str
    Trait names.

Returns
-------
str
"""
    return "F1 =~ " + " + ".join(f"NA*{names[0]}" if i == 0 else n for i, n in enumerate(names)) + "\nF1 ~~ 1*F1"

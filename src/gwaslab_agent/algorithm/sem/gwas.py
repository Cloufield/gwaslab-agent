"""Multivariate GWAS with Genomic SEM (GenomicSEM ``sumstats()``, ``userGWAS()``, ``commonfactorGWAS()``).

For each SNP, S and V are extended by the SNP: S gains a first row and column
(var(SNP), var(SNP)·β of each trait), V gains var(SNP)'s sampling variance (0.0005²) and the
sampling covariance of the SNP's covariances with the traits, built from the SEs and the LDSC
intercepts (``GC = "standard"``: SEs inflated by √intercept). The model, with ``SNP`` as an
observed variable, is fitted to each SNP's S by DWLS as in :mod:`gwaslab_agent.algorithm.sem.fit`.

GenomicSEM fits one lavaan model per SNP. Here all SNPs of a batch are fitted together: the
model structure is shared, so the implied covariances, Jacobians and Levenberg-Marquardt steps
are computed on (SNP, ...) arrays, starting from a template fit; a SNP that does not converge
is refitted alone. Sandwich SEs, the model χ² and Q_SNP are computed per SNP as GenomicSEM
does.

The optional analytic estimator follows de la Fuente et al. (2026),
doi:10.64898/2026.06.03.729606, and GenomicSEM's ``userGWAS(analytic=TRUE)``.
It fits the measurement model once and estimates SNP effects by weighted regression.

References
----------
Grotzinger AD, Rhemtulla M, de Vlaming R, et al. (2019). Genomic structural equation
modelling provides insights into the multivariate genetic architecture of complex traits.
Nat Hum Behav 3:513-525.
Grotzinger AD, de la Fuente J, Privé F, Nivard MG, Tucker-Drob EM (2023). Pervasive
downward bias in estimates of liability-scale heritability in genome-wide association study
meta-analysis: a simple solution. Biol Psychiatry 93:29-36 (the sumstats() conversions).
GenomicSEM 0.0.5 (commit da95d43), https://github.com/GenomicSEM/GenomicSEM, Copyright (c)
the GenomicSEM authors, GPL-3. Rewritten from the R code of ``sumstats()``,
``commonfactorGWAS()`` and ``userGWAS()``; numbers reproduced to the optimiser's tolerance.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field

import numpy as np
from scipy.stats import chi2

from gwaslab_agent.algorithm.sem.fit import Ram, _bounds, fit_dwls, vech_pairs
from gwaslab_agent.algorithm.sem.model import (
    ModelSyntaxError,
    ParTable,
    _number,
    _parse,
    build,
    compile_defined,
    renumber,
)
from gwaslab_agent.algorithm.sem.nearpd import near_pd, smooth_if_needed

SNP = "SNP"
TRAIT_KINDS = ("continuous", "binary", "linprob")


# ---------------------------------------------------------------------------- sumstats()

def convert_effects(beta: np.ndarray, se: np.ndarray, p: np.ndarray, n: np.ndarray, var_snp: np.ndarray,
                    kind: str) -> tuple[np.ndarray, np.ndarray]:
    """Effects and SEs on the scale Genomic SEM models (GenomicSEM ``sumstats()``).

Parameters
----------
beta, se : numpy.ndarray
    Effect and SE (log odds ratio and its SE for a binary trait).
p : numpy.ndarray
    P values; with the sign of ``beta`` they give Z for continuous and linprob traits.
n : numpy.ndarray
    Sample size (total N for continuous traits, sum of effective N for linprob traits).
var_snp : numpy.ndarray
    SNP variance 2·MAF·(1 − MAF).
kind : str
    ``continuous`` (OLS: standardised by Z / √(N·var)), ``binary`` (logistic β and SE scaled
    to the liability: β / √(β²·var + π²/3)) or ``linprob`` (linear model of a binary trait:
    Z and N to logistic β, then as ``binary``).

Returns
-------
tuple of (numpy.ndarray, numpy.ndarray)
    β and SE; NaN where the inputs are missing or Z is 0.
"""
    if kind not in TRAIT_KINDS:
        raise ValueError(f"trait kind must be one of {TRAIT_KINDS}, not {kind!r}")
    beta, se, p, n, var_snp = (np.asarray(a, dtype=float) for a in (beta, se, p, n, var_snp))
    with np.errstate(all="ignore"):
        if kind == "binary":
            scale = np.sqrt(beta**2 * var_snp + math.pi**2 / 3)
            b, s = beta / scale, se / scale
        else:
            z = np.sign(beta) * np.sqrt(chi2.isf(p, 1))
            if kind == "continuous":
                b = z / np.sqrt(n * var_snp)
                s = np.abs(b / z)
            else:
                eff = z / np.sqrt(n / 4 * var_snp)
                scale = np.sqrt(eff**2 * var_snp + math.pi**2 / 3)
                b, s = eff / scale, (1 / np.sqrt(n / 4 * var_snp)) / scale
    bad = ~np.isfinite(b) | ~np.isfinite(s) | (beta == 0) | (b == 0) | (s == 0)
    return np.where(bad, np.nan, b), np.where(bad, np.nan, s)


# ---------------------------------------------------------------------------- S and V with the SNP

def snp_v_block(se: np.ndarray, intercept: np.ndarray, var_snp: np.ndarray, gc: str = "standard") -> np.ndarray:
    """Sampling covariance of the SNP's covariances with the traits (GenomicSEM ``.get_V_SNP``).

Parameters
----------
se : numpy.ndarray
    (n_snp, k) SEs of the converted effects.
intercept : numpy.ndarray
    k × k LDSC intercepts (diagonal below 1 set to 1).
var_snp : numpy.ndarray
    (n_snp,) SNP variances.
gc : str
    ``standard`` (SE·√intercept), ``conserv`` (SE·intercept) or ``none``.

Returns
-------
numpy.ndarray
    (n_snp, k, k).
"""
    i_ld = np.array(intercept, dtype=float)
    d = np.maximum(np.diag(i_ld), 1.0)
    np.fill_diagonal(i_ld, d)
    infl = {"standard": np.sqrt(d), "conserv": d, "none": np.ones_like(d)}[gc]
    a = se * infl[None, :] * var_snp[:, None]
    c = i_ld.copy()
    np.fill_diagonal(c, 1.0)
    return a[:, :, None] * a[:, None, :] * c[None]


def snp_s(s_ld: np.ndarray, beta: np.ndarray, var_snp: np.ndarray) -> np.ndarray:
    """(n_snp, k+1, k+1) S with the SNP first (GenomicSEM ``.get_S_Full``).

Parameters
----------
s_ld : numpy.ndarray
    k × k genetic covariance matrix.
beta : numpy.ndarray
    (n_snp, k) converted effects.
var_snp : numpy.ndarray
    (n_snp,) SNP variances.
"""
    n, k = beta.shape
    s = np.empty((n, k + 1, k + 1))
    s[:, 1:, 1:] = s_ld
    s[:, 0, 0] = var_snp
    s[:, 1:, 0] = var_snp[:, None] * beta
    s[:, 0, 1:] = s[:, 1:, 0]
    return s


def snp_v(v_ld: np.ndarray, v_block: np.ndarray, snp_se: float = 5e-4) -> np.ndarray:
    """(n_snp, P, P) V with the SNP: var(SNP)'s variance, the SNP block, V of S (``.get_V_full``).

Parameters
----------
v_ld : numpy.ndarray
    Sampling covariance of vech(S).
v_block : numpy.ndarray
    (n_snp, k, k) from :func:`snp_v_block`.
snp_se : float
    SE of the SNP variance.
"""
    n, k, _ = v_block.shape
    size = (k + 1) * (k + 2) // 2
    v = np.zeros((n, size, size))
    v[:, 0, 0] = snp_se**2
    v[:, 1:k + 1, 1:k + 1] = v_block
    v[:, k + 1:, k + 1:] = v_ld
    return v


def _smooth_stack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # nearPD for the matrices of a stack whose smallest eigenvalue is not positive
    low = np.linalg.eigvalsh(x)[:, 0]
    bad = np.flatnonzero(low <= 0)
    if len(bad):
        x = x.copy()
        for i in bad:
            x[i] = near_pd(x[i])
    return x, low <= 0


# V of one SNP is block diagonal: var(SNP), the SNP block (k x k) and V of S, which all SNPs
# share. Its blocks are enough to check and invert it, except near singularity, where rounding
# could decide differently from the full matrix; those SNPs keep the full-matrix route.
_CLEAR = 1e-8  # smallest block eigenvalue, relative to the largest diagonal entry of V


def _smooth_v(v: np.ndarray, v_ld: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    # nearPD as in _smooth_stack; also returns the SNPs that need the full matrix later
    low = np.minimum(np.linalg.eigvalsh(v[:, 1:k + 1, 1:k + 1])[:, 0],
                     min(v[0, 0, 0], np.linalg.eigvalsh(v_ld)[0]))
    full = ~(low > _CLEAR * np.einsum("nii->ni", v).max(axis=1))
    smoothed = np.zeros(len(v), dtype=bool)
    if full.any():
        idx = np.flatnonzero(full)
        v[idx], smoothed[idx] = _smooth_stack(v[idx])  # in place: V is as large as the batch
    return v, smoothed, full


def _quad_solve_v(v: np.ndarray, v_ld: np.ndarray, eta: np.ndarray, k: int, full: np.ndarray) -> np.ndarray:
    # eta' V^-1 eta of each SNP, block by block
    out = np.empty(len(v))
    blk = ~full
    if blk.any():
        d, p = np.linalg.eigh(v_ld)
        t = eta[blk, k + 1:] @ p
        out[blk] = (eta[blk, 0] ** 2 / v[blk, 0, 0] + _quad_solve(v[blk, 1:k + 1, 1:k + 1], eta[blk, 1:k + 1])
                    + np.sum(t * t / d, axis=1))
    if full.any():
        out[full] = _quad_solve(v[full], eta[full])
    return out


# ---------------------------------------------------------------------------- batched model

class BatchRam:
    """A :class:`~gwaslab_agent.algorithm.sem.fit.Ram` evaluated for many SNPs at once.

Parameters
----------
ram : Ram
    The model.
fixed : numpy.ndarray, optional
    (n_snp, n_rows) values of the fixed rows when they differ by SNP.
"""

    def __init__(self, ram: Ram, fixed: np.ndarray | None = None):
        self.ram = ram
        self.fixed = fixed

    def matrices(self, theta: np.ndarray, rows: np.ndarray | None = None):
        """A and P of each SNP.

Parameters
----------
theta : numpy.ndarray
    (n, q) free parameters.
rows : numpy.ndarray, optional
    Indices into ``fixed`` of these SNPs.
"""
        n, m = theta.shape[0], self.ram.m
        a = np.zeros((n, m, m), dtype=theta.dtype)
        s = np.zeros((n, m, m), dtype=theta.dtype)
        for r, (mat, i, j, idx, val) in enumerate(self.ram.entries):
            if idx >= 0:
                v = theta[:, idx]
            elif self.fixed is not None:
                v = self.fixed[rows if rows is not None else slice(None), r]
            else:
                v = val
            if mat == "A":
                a[:, i, j] = v
            else:
                s[:, i, j] = v
                s[:, j, i] = v
        return a, s

    def implied_all(self, theta: np.ndarray, rows: np.ndarray | None = None):
        """Implied covariance of all variables and (I − A)⁻¹.

Parameters
----------
theta : numpy.ndarray
    (n, q) free parameters.
rows : numpy.ndarray, optional
    Indices into ``fixed``.
"""
        a, s = self.matrices(theta, rows)
        b = np.linalg.inv(np.eye(self.ram.m)[None] - a)
        return b @ s @ np.swapaxes(b, 1, 2), b, s

    def vech_implied(self, theta: np.ndarray, rows: np.ndarray | None = None) -> np.ndarray:
        """(n, P) vech of the implied covariance of the observed variables.

Parameters
----------
theta : numpy.ndarray
    (n, q) free parameters.
rows : numpy.ndarray, optional
    Indices into ``fixed``.
"""
        sig = self.implied_all(theta, rows)[0]
        return sig[:, self.ram.rows_i, self.ram.rows_j]

    def jacobian(self, theta: np.ndarray, rows: np.ndarray | None = None) -> np.ndarray:
        """(n, P, q) d vech(Σ) / d θ.

Parameters
----------
theta : numpy.ndarray
    (n, q) free parameters.
rows : numpy.ndarray, optional
    Indices into ``fixed``.
"""
        sig, b, _ = self.implied_all(theta, rows)
        p, ri, rj = self.ram.p, self.ram.rows_i, self.ram.rows_j
        bp, sp = b[:, :p], sig[:, :p]
        jac = np.zeros((theta.shape[0], len(ri), theta.shape[1]))
        for mat, i, j, idx, _ in self.ram.entries:
            if idx < 0:
                continue
            if mat == "A":
                d = bp[:, ri, i] * sp[:, rj, j] + bp[:, rj, i] * sp[:, ri, j]
            else:
                d = bp[:, ri, i] * bp[:, rj, j]
                if i != j:
                    d = d + bp[:, ri, j] * bp[:, rj, i]
            jac[:, :, idx] += d
        return jac


def fit_batch(bram: BatchRam, s: np.ndarray, w: np.ndarray, start: np.ndarray, *, maxit: int = 200,
              tol: float = 1e-12) -> tuple[np.ndarray, np.ndarray]:
    """DWLS fits of many SNPs by Levenberg-Marquardt on stacked arrays.

Parameters
----------
bram : BatchRam
    The model.
s : numpy.ndarray
    (n, p, p) observed covariance matrices.
w : numpy.ndarray
    (n, P) weights.
start : numpy.ndarray
    (n, q) start values.
maxit : int
    Maximum number of iterations.
tol : float
    Convergence: relative step size and relative decrease of the objective.

Returns
-------
tuple of (numpy.ndarray, numpy.ndarray)
    (n, q) estimates and (n,) bool converged.
"""
    ram = bram.ram
    low, high = _bounds(ram.table)
    target = s[:, ram.rows_i, ram.rows_j]
    sw = np.sqrt(w)
    theta = np.clip(start.astype(float), low, high)
    n, q = theta.shape
    lam = np.full(n, 1e-3)
    done = np.zeros(n, dtype=bool)
    every = np.arange(n)

    def _cost(th, rows):
        with np.errstate(all="ignore"):
            r = sw[rows] * (target[rows] - bram.vech_implied(th, rows))
        c = np.sum(r * r, axis=1)
        return np.where(np.isfinite(c), c, np.inf), r

    cost, resid = _cost(theta, every)
    for _ in range(maxit):
        act = np.flatnonzero(~done)
        if len(act) == 0:
            break
        th = theta[act]
        with np.errstate(all="ignore"):
            jac = sw[act][:, :, None] * bram.jacobian(th, act)  # d (sw·σ) / dθ = −d r / dθ
            h = np.swapaxes(jac, 1, 2) @ jac
            g = np.einsum("npq,np->nq", jac, resid[act])
            damp = h + lam[act, None, None] * np.einsum("nii->ni", h)[:, :, None] * np.eye(q)[None]
            try:
                step = np.linalg.solve(damp, g[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError:
                step = np.stack([np.linalg.lstsq(d, gg, rcond=None)[0] for d, gg in zip(damp, g)])
        new = np.clip(th + step, low, high)
        new_cost, new_resid = _cost(new, act)
        better = new_cost <= cost[act]
        acc = act[better]
        rel_step = np.max(np.abs(new - th), axis=1) / (np.max(np.abs(th), axis=1) + 1e-12)
        rel_drop = (cost[act] - new_cost) / np.maximum(cost[act], 1e-300)
        theta[acc], cost[acc], resid[acc] = new[better], new_cost[better], new_resid[better]
        lam[acc] = np.maximum(lam[acc] / 10, 1e-12)
        lam[act[~better]] *= 10
        done[act[better & ((rel_step < tol) | (rel_drop < tol * tol))]] = True
        done[act[~better & (lam[act] > 1e12)]] = True  # no further decrease possible: at the optimum
    grad_ok = np.ones(n, dtype=bool)
    if q:
        jac = sw[:, :, None] * bram.jacobian(theta, every)
        g = np.einsum("npq,np->nq", jac, resid)
        scale = np.sqrt(np.einsum("npq,npq->nq", jac, jac) * np.maximum(cost, 1e-300)[:, None])
        with np.errstate(all="ignore"):
            grad_ok = np.all(np.abs(g) <= 1e-6 * scale + 1e-14, axis=1)
    return theta, done & grad_ok & np.isfinite(cost)


def batch_sandwich(delta: np.ndarray, w: np.ndarray, v: np.ndarray) -> np.ndarray:
    """(n, q, q) sandwich covariance of each SNP's estimates (NaN where ΔᵀWΔ is singular).

Parameters
----------
delta : numpy.ndarray
    (n, P, q) Jacobians.
w : numpy.ndarray
    (n, P) DWLS weights.
v : numpy.ndarray
    (n, P, P) sampling covariances.
"""
    wd = w[:, :, None] * delta
    info = np.swapaxes(delta, 1, 2) @ wd
    out = np.full(info.shape, np.nan)
    ok = np.linalg.cond(info) < 1 / np.finfo(float).eps
    if ok.any():
        bread = np.linalg.inv(info[ok])
        out[ok] = bread @ (np.swapaxes(wd[ok], 1, 2) @ v[ok] @ wd[ok]) @ bread
    return out


def _quad_solve(v: np.ndarray, eta: np.ndarray) -> np.ndarray:
    d, p = np.linalg.eigh(v)
    t = np.einsum("npq,np->nq", p, eta)
    return np.sum(t * t / d, axis=1)


def _batch_delta(fdef, theta: np.ndarray, vcov: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # defined parameters and their delta-method SEs for each SNP (GenomicSEM's PSD guard)
    n, q = theta.shape
    vals = np.array(fdef(theta.T), dtype=float).reshape(-1, n).T
    n_def = vals.shape[1]
    jac = np.zeros((n, n_def, q))
    h = 1e-20
    for i in range(q):
        x = theta.T.astype(complex)
        x[i] += 1j * h
        jac[:, :, i] = (np.imag(np.array(fdef(x), dtype=complex)) / h).reshape(-1, n).T
    use = np.flatnonzero(np.abs(jac).sum(axis=(0, 1)) > 0)
    if len(use) == 0:
        return vals, np.zeros((n, n_def))
    sub = vcov[:, use][:, :, use]
    sub = 0.5 * (sub + np.swapaxes(sub, 1, 2))
    sub = np.where(np.isfinite(sub), sub, 0.0)
    ev, evec = np.linalg.eigh(sub)
    fix = ev[:, 0] < -1e-10
    if fix.any():
        sub[fix] = (evec[fix] * np.maximum(ev[fix], 0)[:, None, :]) @ np.swapaxes(evec[fix], 1, 2)
    var = np.einsum("ndq,nqr,ndr->nd", jac[:, :, use], sub, jac[:, :, use])
    var[~np.isfinite(var)] = np.nan
    return vals, np.sqrt(np.maximum(var, 0))


# ---------------------------------------------------------------------------- userGWAS / commonfactorGWAS

@dataclass
class GwasResult:
    """Per-SNP results of the iterative or analytic Genomic SEM GWAS."""

    lhs: list[str]
    op: list[str]
    rhs: list[str]
    free: np.ndarray  # (R,) estimated (or defined) rather than fixed
    est: np.ndarray  # (n_snp, R)
    se: np.ndarray  # (n_snp, R)
    chisq: np.ndarray  # (n_snp,) model χ² (userGWAS) or Q (commonfactorGWAS)
    df: int
    aic: np.ndarray
    converged: np.ndarray
    smoothed: np.ndarray  # S or V of the SNP was smoothed
    q_snp: dict = field(default_factory=dict)  # latent variable -> (Q_SNP (n_snp,), df)
    names: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def negative_variance(self) -> np.ndarray:
        """(n_snp,) True where a free variance is estimated below 0 (lavaan warns for these SNPs)."""
        var = [i for i, (o, a, b, f) in enumerate(zip(self.op, self.lhs, self.rhs, self.free)) if f and o == "~~" and a == b]
        with np.errstate(invalid="ignore"):
            return (self.est[:, var] < 0).any(axis=1) if var else np.zeros(len(self.converged), dtype=bool)

    def row(self, lhs: str, op: str, rhs: str) -> int:
        """Index of a parameter (``F1 ~ SNP`` is ``row("F1", "~", "SNP")``).

Parameters
----------
lhs, op, rhs : str
    The parameter.
"""
        for i, key in enumerate(zip(self.lhs, self.op, self.rhs)):
            if key == (lhs, op, rhs):
                return i
        raise KeyError(f"{lhs} {op} {rhs} is not a parameter of the model")


def _subset_traits(s_ld, v_ld, i_ld, beta, se, names, keep):
    idx = [names.index(t) for t in keep]
    k = len(names)
    vpos = {pair: n for n, pair in enumerate(vech_pairs(k))}
    vidx = [vpos[(max(idx[i], idx[j]), min(idx[i], idx[j]))] for i, j in vech_pairs(len(keep))]
    return (s_ld[np.ix_(idx, idx)], v_ld[np.ix_(vidx, vidx)], i_ld[np.ix_(idx, idx)], beta[:, idx], se[:, idx])


def _fixed_measurement(model: str, names: list[str], s_ld, v_ld, std_lv: bool) -> ParTable:
    # GenomicSEM fix_measurement: fit the model without SNP lines, fix everything but the
    # variances at those estimates, add the SNP rows (and := and constraints) of the full model
    lines = [ln for ln in model.split("\n") if SNP not in ln and ":=" not in ln]
    base = build("\n".join(lines), names, std_lv=std_lv)
    idx = [names.index(t) for t in base.ov]
    sub_s = s_ld[np.ix_(idx, idx)]
    vpos = {pair: n for n, pair in enumerate(vech_pairs(len(names)))}
    vidx = [vpos[(max(idx[i], idx[j]), min(idx[i], idx[j]))] for i, j in vech_pairs(len(idx))]
    est = fit_dwls(Ram(base), sub_s, 1 / np.diag(v_ld)[vidx])
    full = build(model, [SNP] + names, std_lv=std_lv)
    rows = []
    for r in base.rows:
        r = copy.copy(r)
        if r.lhs != r.rhs and r.free:
            r.free, r.value, r.label = False, float(est.theta[r.index]), ""
        rows.append(r)
    rows += [copy.copy(r) for r in full.rows if SNP in (r.lhs, r.rhs)]
    table = ParTable(rows=rows, ov=full.ov, lv=full.lv, defined=full.defined, bounds=dict(full.bounds))
    renumber(table)
    return table, est.converged


def _snp_arrays(s_ld, v_ld, i_ld, beta, se, var_snp, gc, snp_se):
    s = snp_s(s_ld, beta, var_snp)
    vb = snp_v_block(se, i_ld, var_snp, gc)
    v = snp_v(v_ld, vb, snp_se)
    s, s_bad = _smooth_stack(s)
    v, v_bad, full = _smooth_v(v, v_ld, beta.shape[1])
    return s, v, vb, s_bad | v_bad, full


def _template_start(ram: Ram, s: np.ndarray, w: np.ndarray, n: int) -> tuple[np.ndarray, bool]:
    # one scalar fit (GenomicSEM fits the first SNP as a template) gives the start values
    est = fit_dwls(ram, s[0], w[0])
    return np.repeat(est.theta[None], n, axis=0), est.converged


# A SNP the batch fit misses is refitted alone; when that also fails in this many evaluations the
# model is usually not identified for the SNP (e.g. a Heywood case), so it is left unconverged.
_REFIT_NFEV = 300


def _refit_failed(ram: Ram, s, w, theta, ok, fixed=None):
    for i in np.flatnonzero(~ok):
        if fixed is not None:
            r = _with_fixed(ram.table, fixed[i])
            e = fit_dwls(Ram(r), s[i], w[i], start=theta[i], max_nfev=_REFIT_NFEV)
        else:
            e = fit_dwls(ram, s[i], w[i], start=theta[i], max_nfev=_REFIT_NFEV)
        if e.converged:
            theta[i], ok[i] = e.theta, True
    return theta, ok


def _heywood(table: ParTable, est: np.ndarray, conv: np.ndarray) -> list[str]:
    """A warning when converged SNPs have a negative free variance (a Heywood case)."""
    var = [i for i, r in enumerate(table.rows) if r.free and r.op == "~~" and r.lhs == r.rhs]
    if not var:
        return []
    with np.errstate(invalid="ignore"):
        neg = conv & (est[:, var] < 0).any(axis=1)
    if not neg.any():
        return []
    names = sorted({table.rows[var[j]].lhs for j in np.flatnonzero((est[neg][:, var] < 0).any(axis=0))})
    msg = (f"{int(neg.sum())} SNP(s) have a negative variance estimate ({', '.join(names)}; a Heywood case, lavaan "
           "warns for these SNPs): their estimates are unstable")
    if neg.sum() > 0.5 * max(int(conv.sum()), 1):
        msg += "; most SNPs do, so the model is probably not identified for these traits"
    return [msg]


def _with_fixed(table: ParTable, values: np.ndarray) -> ParTable:
    t = copy.deepcopy(table)
    for r, v in zip(t.rows, values):
        if not r.free:
            r.value = float(v)
    return t


def user_gwas(s_ld: np.ndarray, v_ld: np.ndarray, i_ld: np.ndarray, names: list[str], beta: np.ndarray,
              se: np.ndarray, var_snp: np.ndarray, model: str, *, fix_measurement: bool = True,
              std_lv: bool = False, gc: str = "standard", snp_se: float = 5e-4, q_snp: bool = False,
              batch_size: int = 20000) -> GwasResult:
    """Fit a model with ``SNP`` to every SNP (GenomicSEM ``userGWAS()``).

Parameters
----------
s_ld, v_ld, i_ld : numpy.ndarray
    Genetic covariance matrix, its sampling covariance (vech order) and LDSC intercepts.
names : list of str
    Trait names (columns of S); the model may use a subset.
beta, se : numpy.ndarray
    (n_snp, k) converted effects and SEs (:func:`convert_effects`).
var_snp : numpy.ndarray
    (n_snp,) SNP variances 2·MAF·(1 − MAF).
model : str
    lavaan model with ``SNP`` as an observed variable, e.g. ``F1 ~ SNP``.
fix_measurement : bool
    Fix the parameters of the model without SNP (all but variances) at their estimates
    (GenomicSEM's default).
std_lv : bool
    Scale latent variables by fixing their variances to 1.
gc : str
    Genomic control of the SNP SEs by the LDSC intercepts: ``standard``, ``conserv``, ``none``.
snp_se : float
    SE of the SNP variance.
q_snp : bool
    Q_SNP heterogeneity test for each latent variable regressed on SNP.
batch_size : int
    SNPs fitted together.

Returns
-------
GwasResult
"""
    if SNP in names:
        raise ValueError("a trait is called SNP, the name of the SNP in the model")
    names = list(names)
    if not any(SNP in ln for ln in model.split("\n")):
        raise ModelSyntaxError("the model does not use SNP (e.g. F1 ~ SNP)")
    warn: list[str] = []
    if fix_measurement:
        s_ld, _ = smooth_if_needed(np.asarray(s_ld, dtype=float))
        v_ld, _ = smooth_if_needed(np.asarray(v_ld, dtype=float))
        table, ok0 = _fixed_measurement(model, names, s_ld, v_ld, std_lv)
        if not ok0:
            warn.append("the model without SNP did not converge")
    else:
        table = build(model, [SNP] + names, std_lv=std_lv)
    traits = [t for t in table.ov if t != SNP]
    s_ld, v_ld, i_ld, beta, se = _subset_traits(np.asarray(s_ld, float), np.asarray(v_ld, float),
                                                np.asarray(i_ld, float), np.asarray(beta, float),
                                                np.asarray(se, float), names, traits)
    ram = Ram(table)
    bram = BatchRam(ram)
    fdef = compile_defined(table) if table.defined else None
    k = len(traits)
    df = (k + 1) * (k + 2) // 2 - table.n_free
    snp_lv = _snp_latents(model, table)
    n_snp = beta.shape[0]
    n_rows = len(table.rows) + len(table.defined)
    est = np.full((n_snp, n_rows), np.nan)
    sev = np.full((n_snp, n_rows), np.nan)
    chisq = np.full(n_snp, np.nan)
    conv = np.zeros(n_snp, dtype=bool)
    smoothed = np.zeros(n_snp, dtype=bool)
    qs = {lv: np.full(n_snp, np.nan) for lv in snp_lv}
    start = None
    for lo in range(0, n_snp, batch_size):
        sl = slice(lo, min(lo + batch_size, n_snp))
        s, v, vb, sm, full = _snp_arrays(s_ld, v_ld, i_ld, beta[sl], se[sl], var_snp[sl], gc, snp_se)
        w = 1 / np.einsum("nii->ni", v)
        n = s.shape[0]
        if start is None:
            start, _ = _template_start(ram, s, w, 1)
        theta, ok = fit_batch(bram, s, w, np.repeat(start[:1], n, axis=0))
        theta, ok = _refit_failed(ram, s, w, theta, ok)
        delta = bram.jacobian(theta)
        vcov = batch_sandwich(delta, w, v)
        se_free = np.sqrt(np.einsum("nii->ni", vcov))
        resid = s - bram.implied_all(theta)[0][:, :k + 1, :k + 1]
        eta = resid[:, ram.rows_i, ram.rows_j]
        chisq[sl] = _quad_solve_v(v, v_ld, eta, k, full)
        for lv, ind in snp_lv.items():
            pos = [traits.index(t) for t in ind]
            sub = vb[:, pos][:, :, pos]
            qs[lv][sl] = _quad_solve(sub, resid[:, 0, [p + 1 for p in pos]])
        for r, row in enumerate(table.rows):
            est[sl, r] = theta[:, row.index] if row.free else row.value
            sev[sl, r] = se_free[:, row.index] if row.free else np.nan
        if fdef:
            vals, dse = _batch_delta(fdef, theta, vcov)
            est[sl, len(table.rows):], sev[sl, len(table.rows):] = vals, dse
        est[sl][~ok] = np.nan
        sev[sl][~ok] = np.nan
        chisq[sl][~ok] = np.nan
        conv[sl], smoothed[sl] = ok, sm
    if (~conv).any():
        warn.append(f"{int((~conv).sum())} SNP(s) did not converge")
    warn += _heywood(table, est, conv)
    aic = chisq + 2 * table.n_free
    if df <= 0:
        chisq[:], aic[:] = np.nan, np.nan
    lhs = [r.lhs for r in table.rows] + [d[0] for d in table.defined]
    op = [r.op for r in table.rows] + [":="] * len(table.defined)
    rhs = [r.rhs for r in table.rows] + [d[1].replace(" ", "") for d in table.defined]
    free = np.array([r.free for r in table.rows] + [True] * len(table.defined))
    q_out = {lv: (qs[lv], len(ind) - 1) for lv, ind in snp_lv.items()} if q_snp else {}
    return GwasResult(lhs, op, rhs, free, est, sev, chisq, df, aic, conv, smoothed, q_out, traits, warn)


def _snp_latents(model: str, table: ParTable) -> dict[str, list[str]]:
    # latent variables regressed on SNP, with their trait indicators (GenomicSEM Q_SNP)
    lhs = {ln.replace(" ", "").split("~")[0] for ln in model.split("\n") if SNP in ln and "~" in ln}
    out = {}
    for lv in table.lv:
        if lv in lhs:
            ind = [r.rhs for r in table.rows if r.op == "=~" and r.lhs == lv]
            if ind and ind[0] in table.ov:
                out[lv] = ind
    return out


def commonfactor_gwas_model(names: list[str]) -> str:
    """GenomicSEM ``commonfactorGWAS()`` model: one factor (first loading 1) regressed on SNP.

Parameters
----------
names : list of str
    Trait names.
"""
    return ("F1 =~ " + " + ".join(names) + "\nF1 ~ SNP\n" + "\n".join(f"{t} ~ 0*SNP" for t in names))


def _analytic_measurement(model: str, names: list[str], std_lv: bool) -> tuple[ParTable, list[str]]:
    measurement = []
    factors = []
    for statement in _parse(model):
        terms = statement.terms
        uses_snp = SNP in statement.lhs or any(name == SNP for name, _ in terms)
        # a regression is part of the measurement model only between latent variables
        among_traits = statement.op == "~" and any(name in names for name in [*statement.lhs, *(n for n, _ in terms)])
        if not uses_snp and not among_traits:
            measurement.append(f"{' + '.join(statement.lhs)} {statement.op} {statement.raw_rhs}")
        elif statement.op == "~" and len(terms) == 1 and terms[0][0] == SNP:
            modifiers = terms[0][1]
            if not modifiers or modifiers == ["NA"]:
                factors.extend(statement.lhs)
            elif not (len(modifiers) == 1 and _number(modifiers[0]) == 0
                      and all(name in names for name in statement.lhs)):
                raise ModelSyntaxError("analytic GWAS requires unconstrained SNP effects on latent factors")
        else:
            raise ModelSyntaxError("analytic GWAS supports regressions on SNP and between latent variables only; "
                                   "write each regression on SNP on its own line")

    table = build("\n".join(measurement), names, std_lv=std_lv)
    if not factors or any(factor not in table.lv for factor in factors):
        raise ModelSyntaxError("analytic GWAS requires a latent factor regressed on SNP, e.g. F1 ~ SNP")
    return table, list(dict.fromkeys(factors))


def analytic_gwas(s_ld: np.ndarray, v_ld: np.ndarray, i_ld: np.ndarray, names: list[str], beta: np.ndarray,
                  se: np.ndarray, model: str | None = None, *, std_lv: bool = False,
                  batch_size: int = 20000) -> GwasResult:
    r"""Estimate SNP effects with a fixed measurement model and return the omnibus Q in ``chisq``.

    Parameters
    ----------
    s_ld, v_ld, i_ld : numpy.ndarray
        Genetic covariance, its sampling covariance and LDSC intercepts.
    names : list of str
        Trait names in covariance and effect column order.
    beta, se : numpy.ndarray
        Trait-scale SNP effects and SEs in variant-by-trait arrays.
    model : str or None
        Model with latent factors regressed on SNP, or the common-factor default. It may hold
        higher-order factors and regressions between latent variables.
    std_lv : bool
        Use unit variance to set the latent variable scale.
    batch_size : int
        Number of SNP rows per batch.

    Notes
    -----
    Fit the no-SNP measurement model by DWLS. $\Lambda$ holds the effect of each latent variable
    regressed on SNP on each trait: the columns of $(I-A)^{-1}$ of the fitted RAM model, which are the
    factor loadings for a first-order model. For a SNP with trait effects $b$ and SEs $s$, let
    $W_{tt}=1/(s_t^2\max(I_{tt},1))$. The closed-form estimate is

    $$
    \hat\gamma=(\Lambda^\top W\Lambda)^{-1}\Lambda^\top Wb.
    $$

    The sandwich SEs use the full sampling covariance with the LDSC
    intercept diagonal floored at one. For the omnibus Q, use the
    standardized residual $u=(b-\Lambda\hat\gamma)/s$ and the LDSC
    intercept matrix $I$ without that floor, giving $Q=u^\top I^{-1}u$.
    The degrees of freedom equal the number of traits minus the number
    of factors. The intercept matrix is smoothed if needed.

    References
    ----------
    [Genomic SEM, flexible analytic estimation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13251961/).
    """
    if SNP in names:
        raise ModelSyntaxError("a trait is called SNP, the name of the SNP in the model")
    if batch_size < 1:
        raise ValueError("batch_size must be positive")
    table, factors = _analytic_measurement(commonfactor_gwas_model(names) if model is None else model, names, std_lv)
    traits = table.ov
    s, v, intercept, beta, se = _subset_traits(
        np.asarray(s_ld, float), np.asarray(v_ld, float), np.asarray(i_ld, float),
        np.asarray(beta, float), np.asarray(se, float), names, traits,
    )
    s, ds = smooth_if_needed(s)
    v, dv = smooth_if_needed(v)
    warnings = [f"{name} was smoothed for the no-SNP measurement model"
                for name, change in (("S", ds), ("V", dv)) if change > 0]
    ram = Ram(table)
    w = 1 / np.diag(v)
    fit = fit_dwls(ram, s, w)
    if not fit.converged:
        raise ModelSyntaxError("the no-SNP measurement model did not converge")
    if table.n_free and np.linalg.matrix_rank(np.sqrt(w)[:, None] * ram.jacobian(fit.theta)) < table.n_free:
        raise ModelSyntaxError("the no-SNP measurement model is not identified")
    values = [fit.theta[row.index] if row.free else row.value for row in table.rows]
    negative = [row.lhs for row, value in zip(table.rows, values)
                if row.op == "~~" and row.lhs == row.rhs and value < 0]
    if negative:
        warnings.append(f"the no-SNP measurement model has negative variance estimates: {', '.join(negative)}")
    # trait effects per unit of each latent variable regressed on SNP, through all paths between latents
    loadings = ram.implied_all(fit.theta)[1][np.ix_(range(len(traits)), [ram.names.index(f) for f in factors])]
    if np.linalg.matrix_rank(loadings) < len(factors):
        raise ModelSyntaxError("the SNP effects are not identified by the fitted factor loadings")

    # The diagonal floor applies to the regression weights and sandwich covariance, not Q.
    intercept, di = smooth_if_needed(intercept)
    if di > 0:
        warnings.append("the LDSC intercept matrix was smoothed for analytic GWAS")
    sampling = intercept.copy()
    np.fill_diagonal(sampling, np.maximum(np.diag(sampling), 1))
    sd = np.sqrt(np.diag(sampling))
    correlation = sampling / np.outer(sd, sd)
    q_whitener = np.linalg.solve(np.linalg.cholesky(intercept), np.eye(len(traits))).T

    n_snp, n_factors = len(beta), len(factors)
    est = np.full((n_snp, n_factors), np.nan)
    sev = np.full_like(est, np.nan)
    q = np.full(n_snp, np.nan)
    converged = np.zeros(n_snp, dtype=bool)
    for lo in range(0, n_snp, batch_size):
        sl = slice(lo, lo + batch_size)
        valid = np.isfinite(beta[sl]).all(axis=1) & (np.isfinite(se[sl]) & (se[sl] > 0)).all(axis=1)
        if not valid.any():
            continue
        idx = lo + np.flatnonzero(valid)
        b, err = beta[idx], se[idx]
        # Scale each SNP's weights by a shared factor to keep tiny SEs out of the normal matrix.
        scale = err.min(axis=1)
        weight = (scale[:, None] / err) / sd
        design = weight[:, :, None] * loadings
        transposed = design.swapaxes(1, 2)
        if n_factors == 1:
            influence = transposed / (transposed @ design)
        else:
            gram = transposed @ design
            stable = np.linalg.cond(gram) < 1 / np.finfo(float).eps
            influence = np.linalg.solve(gram[stable], transposed[stable])
            idx, b, err, weight, scale = idx[stable], b[stable], err[stable], weight[stable], scale[stable]
        effect = (influence @ (weight * b)[:, :, None])[:, :, 0]
        effect_se = scale[:, None] * np.sqrt(np.sum((influence @ correlation) * influence, axis=2))
        residual = (b - effect @ loadings.T) / err
        heterogeneity = np.sum((residual @ q_whitener) ** 2, axis=1)
        ok = (np.isfinite(effect).all(axis=1) & (np.isfinite(effect_se) & (effect_se > 0)).all(axis=1)
              & np.isfinite(heterogeneity))
        est[idx[ok]], sev[idx[ok]], q[idx[ok]], converged[idx[ok]] = effect[ok], effect_se[ok], heterogeneity[ok], True
    if (~converged).any():
        warnings.append(f"{int((~converged).sum())} SNP(s) could not be estimated by analytic GWAS")
    return GwasResult(factors, ["~"] * n_factors, [SNP] * n_factors, np.ones(n_factors, dtype=bool), est, sev,
                      q, len(traits) - n_factors, np.full(n_snp, np.nan), converged,
                      np.zeros(n_snp, dtype=bool), names=traits, warnings=warnings)


def commonfactor_gwas(s_ld: np.ndarray, v_ld: np.ndarray, i_ld: np.ndarray, names: list[str], beta: np.ndarray,
                      se: np.ndarray, var_snp: np.ndarray, *, gc: str = "standard", snp_se: float = 5e-4,
                      batch_size: int = 20000) -> GwasResult:
    """Common-factor GWAS (GenomicSEM ``commonfactorGWAS()``): F1 ~ SNP with its Q heterogeneity.

Parameters
----------
s_ld, v_ld, i_ld : numpy.ndarray
    Genetic covariance matrix, its sampling covariance and LDSC intercepts.
names : list of str
    Trait names.
beta, se : numpy.ndarray
    (n_snp, k) converted effects and SEs.
var_snp : numpy.ndarray
    (n_snp,) SNP variances.
gc : str
    ``standard``, ``conserv`` or ``none``.
snp_se : float
    SE of the SNP variance.
batch_size : int
    SNPs fitted together.

Returns
-------
GwasResult
    All parameters of the model; ``chisq`` is Q (df k − 1): the SNP's effects on the traits
    not explained by the factor, from a refit with direct SNP effects and the factor fixed.
"""
    names = list(names)
    k = len(names)
    table = build(commonfactor_gwas_model(names), [SNP] + names)
    ram, bram = Ram(table), BatchRam(Ram(table))
    s_ld, v_ld, i_ld = (np.asarray(a, dtype=float) for a in (s_ld, v_ld, i_ld))
    beta, se = np.asarray(beta, float), np.asarray(se, float)
    n_snp = beta.shape[0]
    est = np.full((n_snp, len(table.rows)), np.nan)
    sev = np.full_like(est, np.nan)
    q = np.full(n_snp, np.nan)
    conv = np.zeros(n_snp, dtype=bool)
    smoothed = np.zeros(n_snp, dtype=bool)
    # ModelQ: direct SNP effects and residual variances free, the rest fixed at the estimates
    qtable = copy.deepcopy(table)
    direct = [i for i, r in enumerate(qtable.rows) if r.op == "~" and r.rhs == SNP and r.lhs in names]
    resvar = [i for i, r in enumerate(qtable.rows) if r.op == "~~" and r.lhs == r.rhs and r.lhs in names]
    for i, r in enumerate(qtable.rows):
        r.free = i in direct or i in resvar
        r.label = ""
    renumber(qtable)
    qram = Ram(qtable)
    start = None
    for lo in range(0, n_snp, batch_size):
        sl = slice(lo, min(lo + batch_size, n_snp))
        s, v, _, sm, _ = _snp_arrays(s_ld, v_ld, i_ld, beta[sl], se[sl], var_snp[sl], gc, snp_se)
        w = 1 / np.einsum("nii->ni", v)
        n = s.shape[0]
        if start is None:
            start, _ = _template_start(ram, s, w, 1)
        theta, ok = fit_batch(bram, s, w, np.repeat(start[:1], n, axis=0))
        theta, ok = _refit_failed(ram, s, w, theta, ok)
        vcov = batch_sandwich(bram.jacobian(theta), w, v)
        se_free = np.sqrt(np.einsum("nii->ni", vcov))
        values = np.empty((n, len(table.rows)))
        for r, row in enumerate(table.rows):
            values[:, r] = theta[:, row.index] if row.free else row.value
            est[sl, r] = values[:, r]
            sev[sl, r] = se_free[:, row.index] if row.free else np.nan
        # Q: refit with the factor part fixed at this SNP's estimates
        resid = s - bram.implied_all(theta)[0][:, :k + 1, :k + 1]
        qstart = np.empty((n, qtable.n_free))
        for i in direct:
            qstart[:, qtable.rows[i].index] = resid[:, 0, names.index(qtable.rows[i].lhs) + 1]
        for i in resvar:
            qstart[:, qtable.rows[i].index] = values[:, i]
        qb = BatchRam(qram, fixed=values)
        qtheta, qok = fit_batch(qb, s, w, qstart)
        for i in np.flatnonzero(~qok):
            e = fit_dwls(Ram(_with_fixed(qtable, values[i])), s[i], w[i], start=qtheta[i], max_nfev=_REFIT_NFEV)
            if e.converged:
                qtheta[i], qok[i] = e.theta, True
        qv = batch_sandwich(qb.jacobian(qtheta), w, v)
        di = [qtable.rows[i].index for i in direct]
        q_batch = _quad_solve(qv[:, di][:, :, di], qtheta[:, di])
        q[sl] = np.where(ok & qok, q_batch, np.nan)
        est[sl][~ok] = np.nan
        sev[sl][~ok] = np.nan
        conv[sl], smoothed[sl] = ok, sm
    warn = [f"{int((~conv).sum())} SNP(s) did not converge"] if (~conv).any() else []
    warn += _heywood(table, est, conv)
    return GwasResult([r.lhs for r in table.rows], [r.op for r in table.rows], [r.rhs for r in table.rows],
                      np.array([r.free for r in table.rows]), est, sev, q, k - 1, np.full(n_snp, np.nan), conv,
                      smoothed, {}, names, warn)

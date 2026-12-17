"""Bayesian colocalisation of two traits: coloc.abf and coloc.susie, in numpy.

A port of ``coloc`` (``coloc.abf``, ``coloc.bf_bf``, ``coloc.susie``, ``runsusie``) on top of
:mod:`gwaslab_agent.algorithm.finemapping.susie`. Orchestration (locus files, the result table) is
in ``gwaslab_agent.analysis.coloc``.

Ported from coloc 5.2.3 (https://github.com/chr1swallace/coloc), Copyright (C) Chris
Wallace and contributors, distributed under the GNU General Public License (its DESCRIPTION
declares "GPL"; CRAN lists GPL-2 | GPL-3) and used here under version 3, the licence of
GWASLab.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

H_NAMES = ("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")


def logsum(x: np.ndarray) -> float:
    """``log(sum(exp(x)))``, computed stably.

Parameters
----------
x : numpy.ndarray
    Log values.

Returns
-------
float
    Log of the sum.
"""
    x = np.asarray(x, dtype=float)
    m = np.max(x)
    return float(m + np.log(np.sum(np.exp(x - m))))


def _logdiff(x: float, y: float) -> float:
    m = max(x, y)
    return float(m + np.log(np.exp(x - m) - np.exp(y - m)))


def approx_bf_estimates(z: np.ndarray, V: np.ndarray, trait_type: str, sdY: float = 1.0) -> np.ndarray:
    """Wakefield log approximate Bayes factor of each SNP (``coloc:::approx.bf.estimates``).

Parameters
----------
z : numpy.ndarray
    z scores (beta / sqrt(varbeta)).
V : numpy.ndarray
    Variance of beta.
trait_type : {'quant', 'cc'}
    Quantitative trait (prior sd 0.15 * sdY) or case-control (prior sd 0.2).
sdY : float
    Standard deviation of a quantitative trait.

Returns
-------
numpy.ndarray
    Log ABF per SNP.

References
----------
Wakefield J (2009). Bayes factors for genome-wide association studies: comparison with
P-values. Genet Epidemiol, 33(1), 79-86.
"""
    sd_prior = 0.15 * sdY if trait_type == "quant" else 0.2
    r = sd_prior ** 2 / (sd_prior ** 2 + np.asarray(V, dtype=float))
    return 0.5 * (np.log(1.0 - r) + r * np.asarray(z, dtype=float) ** 2)


def sdy_est(varbeta: np.ndarray, maf: np.ndarray, n: np.ndarray | float) -> float:
    """Estimate the trait sd from varbeta, MAF and N (``coloc:::sdY.est``).

Parameters
----------
varbeta : numpy.ndarray
    Variance of beta.
maf : numpy.ndarray
    Minor (or effect) allele frequency.
n : numpy.ndarray or float
    Sample size.

Returns
-------
float
    Estimated sdY.
"""
    x = 1.0 / np.asarray(varbeta, dtype=float)
    y = 2.0 * np.asarray(n, dtype=float) * maf * (1.0 - np.asarray(maf, dtype=float))
    cf = float(np.sum(x * y) / np.sum(x * x))  # lm(nvx ~ oneover - 1)
    if cf < 0:
        raise ValueError("estimated sdY is negative; supply sdY")
    return float(np.sqrt(cf))


def _adjust_prior(p: float, nsnps: int) -> float:
    return 1.0 / (nsnps + 1) if nsnps * p >= 1 else p


def combine_abf(l1: np.ndarray, l2: np.ndarray, p1: float, p2: float, p12: float) -> np.ndarray:
    """Posterior probabilities of H0-H4 from per-SNP log ABFs of two traits (``combine.abf``).

Parameters
----------
l1, l2 : numpy.ndarray
    Log ABFs of the two traits over the same SNPs.
p1, p2 : float
    Prior probability that a SNP is associated with trait 1 / trait 2.
p12 : float
    Prior probability that a SNP is associated with both traits.

Returns
-------
numpy.ndarray
    PP.H0 .. PP.H4.

References
----------
Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic
association studies using summary statistics. PLoS Genet, 10(5), e1004383.
"""
    l1 = np.asarray(l1, dtype=float)
    l2 = np.asarray(l2, dtype=float)
    s1, s2, s12 = logsum(l1), logsum(l2), logsum(l1 + l2)
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                   np.log(p1) + np.log(p2) + _logdiff(s1 + s2, s12), np.log(p12) + s12])
    return np.exp(lh - logsum(lh))


@dataclass
class ColocAbf:
    """Result of :func:`coloc_abf`: number of SNPs, PP.H0-H4 and the per-SNP PP of H4."""

    nsnps: int
    pp: np.ndarray
    snp_pp_h4: np.ndarray
    labf1: np.ndarray
    labf2: np.ndarray
    priors: tuple[float, float, float]


def coloc_abf(
    beta1: np.ndarray, varbeta1: np.ndarray, beta2: np.ndarray, varbeta2: np.ndarray, *,
    type1: str = "cc", type2: str = "cc", sdY1: float | None = None, sdY2: float | None = None,
    maf: np.ndarray | None = None, n1: float | None = None, n2: float | None = None,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
) -> ColocAbf:
    """Colocalisation of two traits under a single-causal-variant assumption (``coloc.abf``).

The two traits must be given over the same SNPs in the same order.

Parameters
----------
beta1, varbeta1, beta2, varbeta2 : numpy.ndarray
    Effects and their variances in the two studies.
type1, type2 : {'cc', 'quant'}
    Trait types.
sdY1, sdY2 : float, optional
    sd of a quantitative trait; estimated from ``maf`` and N when omitted.
maf : numpy.ndarray, optional
    Allele frequency, needed only to estimate sdY.
n1, n2 : float, optional
    Sample sizes, needed only to estimate sdY.
p1, p2, p12 : float
    Priors (coloc defaults); ``p * nsnps >= 1`` is reset to ``1 / (nsnps + 1)``.

Returns
-------
ColocAbf
    PP.H0-H4 (``pp``) and the per-SNP posterior of H4.

References
----------
Giambartolomei C, et al. (2014). PLoS Genet, 10(5), e1004383.
"""
    labf = []
    for beta, vb, t, sdy, n in ((beta1, varbeta1, type1, sdY1, n1), (beta2, varbeta2, type2, sdY2, n2)):
        beta, vb = np.asarray(beta, dtype=float), np.asarray(vb, dtype=float)
        if np.isnan(beta).any() or np.isnan(vb).any():
            raise ValueError("beta and varbeta cannot have missing values")
        if t not in ("cc", "quant"):
            raise ValueError("type must be quant or cc")
        if t == "quant" and sdy is None:
            if maf is None or n is None:
                raise ValueError("type quant needs sdY, or MAF and N to estimate it")
            sdy = sdy_est(vb, maf, n)
        labf.append(approx_bf_estimates(beta / np.sqrt(vb), vb, t, 1.0 if sdy is None else sdy))
    l1, l2 = labf
    nsnps = len(l1)
    if nsnps == 0 or len(l2) != nsnps:
        raise ValueError("the two datasets must hold the same SNPs")
    p1, p2, p12 = _adjust_prior(p1, nsnps), _adjust_prior(p2, nsnps), _adjust_prior(p12, nsnps)
    s = l1 + l2
    return ColocAbf(nsnps=nsnps, pp=combine_abf(l1, l2, p1, p2, p12), snp_pp_h4=np.exp(s - logsum(s)),
                    labf1=l1, labf2=l2, priors=(p1, p2, p12))


def logbf_to_pp(bf: np.ndarray, pi: float, last_is_null: bool) -> np.ndarray:
    """Posterior probabilities from log BFs (rows: effects) with a per-SNP prior (``logbf_to_pp``).

Parameters
----------
bf : numpy.ndarray
    k x p log Bayes factors.
pi : float
    Prior per SNP (capped at 1 / n).
last_is_null : bool
    Treat the last column as the null model.

Returns
-------
numpy.ndarray
    k x p posterior probabilities.
"""
    bf = np.asarray(bf, dtype=float)
    n = bf.shape[1] - 1 if last_is_null else bf.shape[1]
    pi = min(pi, 1.0 / n)
    prior = np.r_[np.full(n, pi), 1.0 - n * pi] if last_is_null else np.full(n, pi)
    if np.any(prior == 0):
        prior[prior == 0] = 1e-16
        prior = prior / prior.sum()
    if last_is_null:
        bf = bf - bf[:, -1:]
    lp = bf + np.log(prior)[None, :]
    m = lp.max(axis=1, keepdims=True)
    denom = m + np.log(np.exp(lp - m).sum(axis=1, keepdims=True))
    return np.exp(lp - denom)


def coloc_bf_bf(
    bf1: np.ndarray, bf2: np.ndarray, snps1: list, snps2: list, *,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 5e-6,
    overlap_min: float = 0.5, trim_by_posterior: bool = True,
) -> list[dict]:
    """Colocalise every pair of signals given as per-SNP log BFs (``coloc.bf_bf``).

Parameters
----------
bf1, bf2 : numpy.ndarray
    k1 x p1 and k2 x p2 log Bayes factors (one row per signal).
snps1, snps2 : list
    SNP names of the columns of ``bf1`` and ``bf2``; signals are compared on shared SNPs.
p1, p2, p12 : float
    Priors.
overlap_min : float
    Drop a pair when less than this posterior mass of either signal is on shared SNPs.
trim_by_posterior : bool
    Apply ``overlap_min``.

Returns
-------
list of dict
    One row per pair: nsnps, hit1, hit2, PP.H0.abf .. PP.H4.abf, idx1, idx2 (1-based rows).
    Empty when no SNP is shared.

Notes
-----
As in coloc, the last column is passed to ``logbf_to_pp`` as the null model even when
there is no null column; this only affects ``overlap_min`` trimming.
"""
    bf1 = np.atleast_2d(np.asarray(bf1, dtype=float))
    bf2 = np.atleast_2d(np.asarray(bf2, dtype=float))
    snps1, snps2 = [str(s) for s in snps1], [str(s) for s in snps2]
    in2 = set(snps2)
    isnps = [s for s in dict.fromkeys(snps1) if s in in2 and s != "null"]
    if not isnps:
        return []
    todo = [(i, j) for j in range(bf2.shape[0]) for i in range(bf1.shape[0])]  # expand.grid order
    pp1 = logbf_to_pp(bf1, p1, last_is_null=True)
    pp2 = logbf_to_pp(bf2, p2, last_is_null=True)
    pos1 = {s: k for k, s in enumerate(snps1)}
    pos2 = {s: k for k, s in enumerate(snps2)}
    k1 = np.array([pos1[s] for s in isnps])
    k2 = np.array([pos2[s] for s in isnps])
    prop1 = pp1[:, k1].sum(axis=1) / pp1.sum(axis=1)
    prop2 = pp2[:, k2].sum(axis=1) / pp2.sum(axis=1)
    if trim_by_posterior:
        drop = [prop1[i] < overlap_min or prop2[j] < overlap_min for i, j in todo]
        if all(drop):
            ph0_1, ph0_2 = 1.0 - pp1.sum(axis=1), 1.0 - pp2.sum(axis=1)
            return [{"nsnps": len(isnps), "hit1": snps1[int(np.argmax(pp1[i]))],
                     "hit2": snps2[int(np.argmax(pp2[j]))], "PP.H0.abf": min(ph0_1[i], ph0_2[j]),
                     "PP.H1.abf": np.nan, "PP.H2.abf": np.nan, "PP.H3.abf": np.nan,
                     "PP.H4.abf": np.nan, "idx1": i + 1, "idx2": j + 1} for i, j in todo]
        todo = [t for t, d in zip(todo, drop) if not d]
    b1, b2 = bf1[:, k1], bf2[:, k2]
    rows = []
    for i, j in todo:
        pp = combine_abf(b1[i], b2[j], p1, p2, p12)
        row = {"nsnps": len(isnps), "hit1": isnps[int(np.argmax(b1[i]))],
               "hit2": isnps[int(np.argmax(b2[j]))]}
        row.update(dict(zip(H_NAMES, pp)))
        row.update(idx1=i + 1, idx2=j + 1)
        rows.append(row)
    return rows


def runsusie(z: np.ndarray, R: np.ndarray, n: float, *, max_iter: int = 100,
             repeat_until_convergence: bool = True, **susie_kwargs):
    """SuSiE-RSS as coloc runs it (``coloc::runsusie``): rerun with 100x iterations until converged.

Parameters
----------
z : numpy.ndarray
    z scores.
R : numpy.ndarray
    LD correlation matrix.
n : float
    Sample size.
max_iter : int
    Iterations of the first run.
repeat_until_convergence : bool
    Rerun with ``max_iter * 100`` until converged; raise otherwise.
**susie_kwargs
    Passed to :func:`gwaslab_agent.algorithm.finemapping.susie.susie_rss`.

Returns
-------
SusieFit
    The converged fit.
"""
    from gwaslab_agent.algorithm.finemapping.susie import susie_rss

    while True:
        fit = susie_rss(z=z, R=R, n=n, max_iter=max_iter, **susie_kwargs)
        if fit.converged:
            return fit
        if not repeat_until_convergence:
            raise ValueError(f"susie_rss did not converge in {max_iter} iterations")
        max_iter *= 100


def coloc_susie(fit1, fit2, snps1: list, snps2: list, **bf_bf_kwargs) -> list[dict]:
    """Colocalise every pair of credible sets of two SuSiE fits (``coloc.susie``).

Parameters
----------
fit1, fit2 : SusieFit
    Fits of the two traits (from :func:`runsusie`).
snps1, snps2 : list
    SNP names of the variants of each fit.
**bf_bf_kwargs
    Passed to :func:`coloc_bf_bf` (``p1``, ``p2``, ``p12``, ``overlap_min``, ``trim_by_posterior``).

Returns
-------
list of dict
    One row per credible-set pair (see :func:`coloc_bf_bf`), with ``idx1`` / ``idx2`` the
    SuSiE effect indices of the sets. Empty when either fit has no credible set.

References
----------
Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple
causal variants. PLoS Genet, 17(9), e1009440.
"""
    if len(fit1.cs) == 0 or len(fit2.cs) == 0:
        return []
    rows = coloc_bf_bf(fit1.lbf_variable[fit1.cs_index - 1], fit2.lbf_variable[fit2.cs_index - 1],
                       snps1, snps2, **bf_bf_kwargs)
    for row in rows:
        # coloc maps the pair's row numbers through cs_index (as written in coloc 5.2.3)
        row["idx1"] = int(fit1.cs_index[row["idx1"] - 1])
        row["idx2"] = int(fit2.cs_index[row["idx2"] - 1])
    return rows

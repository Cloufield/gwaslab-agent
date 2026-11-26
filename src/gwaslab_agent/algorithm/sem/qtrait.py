"""QTrait: is a trait's genetic correlation with a common factor carried by the factor? (GenomicSEM ``QTrait()``).

For each external trait, three DWLS fits on S and V (``usermodel``):

1. the common factor of the indicators (latent variance 1), whose loadings are then fixed;
2. the common pathway model (CPM): the trait's genetic factor predicts the common factor only;
3. the independent pathway model (IPM): it predicts each indicator directly.

Q_Trait = χ²(CPM) − χ²(IPM), df the difference in df, tests whether the indicators' genetic
correlations with the trait are proportional to their loadings. lSRMR is the root mean square
of the observed minus CPM-implied genetic correlations of the trait with the indicators.
A trait is heterogeneous when the CPM effect, Q_Trait (both Bonferroni over the traits) and
lSRMR (above ``lsrmr_threshold`` and ``lsrmr`` × the root mean square of the observed
correlations) all say so. For a heterogeneous trait, follow-up models (FUM) free the paths
from the trait to the indicators with the largest residual correlations, one at a time,
until the trait is no longer heterogeneous or every residual is small.

References
----------
de la Fuente J, Davies G, Grotzinger AD, Tucker-Drob EM, Deary IJ (2021). A general dimension
of genetic sharing across diverse cognitive traits inferred from molecular data. Nat Hum
Behav 5:49-58.
GenomicSEM 0.0.5 (commit da95d43), https://github.com/GenomicSEM/GenomicSEM, Copyright (c)
the GenomicSEM authors, GPL-3. Rewritten from the R code of ``QTrait()`` (plots left out);
numbers reproduced to the optimiser's tolerance.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import chi2

from gwaslab_agent.algorithm.sem.fit import SemResult, standardise, usermodel


def _param(res: SemResult, lhs: str, op: str, rhs: str) -> tuple[float, float, float]:
    for k, (a, o, b) in enumerate(zip(res.lhs, res.op, res.rhs)):
        if (a, o, b) == (lhs, op, rhs):
            return float(res.est[k]), float(res.se[k]), float(res.p_value[k])
    return np.nan, np.nan, np.nan


def _implied_rg(res: SemResult, trait: str, indicators: list[str]) -> np.ndarray:
    d = np.sqrt(np.diag(res.implied))
    cor = res.implied / np.outer(d, d)
    pos = {n: i for i, n in enumerate(res.names)}
    return np.array([cor[pos[trait], pos[x]] for x in indicators])


def _sf(q: float, df: float) -> float:
    return float(chi2.sf(q, df)) if np.isfinite(q) and df > 0 else np.nan


def qtrait(s: np.ndarray, v: np.ndarray, names: list[str], indicators: list[str], traits: list[str], *,
           mresid: float = 0.25, mresid_threshold: float = 0.1, lsrmr: float = 0.25,
           lsrmr_threshold: float = 0.1) -> tuple[list[dict], dict, list[str]]:
    r"""QTrait of each external trait against the common factor of ``indicators``.

Parameters
----------
s : numpy.ndarray
    Genetic covariance matrix of all traits.
v : numpy.ndarray
    Sampling covariance of vech(S).
names : list of str
    Trait names (columns of S).
indicators : list of str
    Traits loading on the common factor.
traits : list of str
    External traits tested one at a time.
mresid, mresid_threshold : float
    A residual genetic correlation is an outlier when its absolute value is at least
    ``mresid_threshold`` and at least ``mresid`` × the root mean square of the observed ones.
lsrmr, lsrmr_threshold : float
    lSRMR is high when above ``lsrmr_threshold`` and ``lsrmr`` × that root mean square.

Returns
-------
tuple of (list of dict, dict, list of str)
    One result per trait (see ``_one``), the loadings of the common factor
    (indicator -> unstandardised loading) and warnings.

Notes
-----
Fit the common factor of the indicators with unit variance and fix its loadings. For an
external trait $t$ with genetic factor $G_t$ (variance 1), the common pathway model has
$F\leftarrow G_t$ only; the independent pathway model has $x\leftarrow G_t$ for every
indicator $x$ and no $F\leftarrow G_t$. Then

$$
Q_\text{Trait}=\chi^2_\text{CPM}-\chi^2_\text{IPM},\qquad
\text{lSRMR}=\sqrt{\tfrac{1}{p}\textstyle\sum_x (r_{tx}-\hat r_{tx})^2},
$$

with $r_{tx}$ the observed and $\hat r_{tx}$ the CPM-implied genetic correlations. With
$\alpha=0.05/n_\text{traits}$, a trait is heterogeneous when the $F\leftarrow G_t$ effect
and $Q_\text{Trait}$ have $P<\alpha$ and lSRMR exceeds both ``lsrmr_threshold`` and
``lsrmr`` $\times$ the root mean square of $r_{tx}$. Follow-up models free $x\leftarrow G_t$
for the indicators with the largest absolute CPM residuals, one at a time, and repeat the
test against the independent pathway model.

References
----------
[de la Fuente et al. (2021), QTrait](https://doi.org/10.1038/s41562-020-00936-2).
"""
    warn: list[str] = []
    cf = usermodel(s, v, names, "F1 =~ " + " + ".join(indicators) + "\n" + "\n".join(
        f"{x} ~~ rv{n + 1}*{x}" for n, x in enumerate(indicators)) + "\n" + "\n".join(
        f"rv{n + 1}>0.001" for n in range(len(indicators))), std_lv=True)
    lam = {x: _param(cf, "F1", "=~", x)[0] for x in indicators}
    base = ("F1 =~ " + " + ".join(f"{lam[x]:.15g}*{x}" for x in indicators) + "\n"
            + "\n".join(f"{x} ~~ rv{n + 1}*{x}" for n, x in enumerate(indicators)) + "\n"
            + "\n".join(f"rv{n + 1}>0.001" for n in range(len(indicators))))
    s_std = standardise(np.asarray(s, dtype=float), np.asarray(v, dtype=float))[0]
    pos = {n: i for i, n in enumerate(names)}
    alpha = 0.05 / len(traits)
    out = [_one(s, v, names, base, indicators, t, np.array([s_std[pos[t], pos[x]] for x in indicators]),
                alpha, mresid, mresid_threshold, lsrmr, lsrmr_threshold, warn) for t in traits]
    return out, lam, warn


def _one(s, v, names, base, indicators, t, observed, alpha, mresid, mresid_threshold, lsrmr, lsrmr_threshold,
         warn) -> dict:
    """CPM, IPM and follow-up fits of one trait (GenomicSEM's row of ``Q_mat``)."""
    head = f"\n{t}F =~ NA*{t}\n{t} ~~ 0*{t}\n"
    cpm = usermodel(s, v, names, base + head + f"F1 ~ {t}F\n{t}F ~~ 1*{t}F")
    ipm = usermodel(s, v, names, base + head + "".join(f"{x} ~ {t}F\n" for x in indicators)
                    + f"{t}F ~~ 1*{t}F\nF1~~0*{t}F\nF1~~rvl*F1\nrvl>0.001")
    ip_chi = ipm.modelfit["chisq"] if np.isfinite(ipm.modelfit["chisq"]) else 0.0
    ip_df = ipm.modelfit["df"]
    rms_obs = np.sqrt(np.mean(observed ** 2))

    def _stats(fit, first_fum: bool = False) -> dict:
        chi = fit.modelfit["chisq"]
        if first_fum and not np.isfinite(chi):
            chi = 0.0
        q, df = chi - ip_chi, fit.modelfit["df"] - ip_df
        rg, se, p = _param(fit, "F1", "~", f"{t}F")
        resid = observed - _implied_rg(fit, t, indicators)
        lsr = float(np.sqrt(np.mean(resid ** 2)))
        sig = (p < alpha, _sf(q, df) < alpha, lsr > lsrmr_threshold and lsr > lsrmr * rms_obs)
        return {"RG": rg, "RG_SE": se, "RG_P": p, "RG_SIG": sig[0], "Q": q, "Q_DF": df, "Q_P": _sf(q, df),
                "Q_SIG": sig[1], "LSRMR": lsr, "LSRMR_HIGH": sig[2], "HETEROGENEITY": all(sig), "_resid": resid}

    def _small(resid) -> np.ndarray:
        return (np.abs(resid) < mresid_threshold) | (np.abs(resid) < mresid * rms_obs)

    c = _stats(cpm)
    row = {"TRAIT": t, **{f"{k}_CPM": val for k, val in c.items() if k != "_resid"}}
    fum, paths = None, "None"
    if c["HETEROGENEITY"] and not _small(c["_resid"]).all():
        order = [indicators[i] for i in np.argsort(-np.abs(c["_resid"]), kind="stable")]
        freed = [indicators[int(np.argmax(np.abs(c["_resid"])))]]
        fum = _stats(_fum(s, v, names, base, head, t, freed), first_fum=True)
        while fum["HETEROGENEITY"] and fum["Q_DF"] != 0 and not _small(fum["_resid"]).all():
            rest = [x for x in order if x not in freed]
            if not rest:
                break
            freed.append(rest[0])
            fum = _stats(_fum(s, v, names, base, head, t, freed))
        paths = ",".join(freed)
        if len(freed) > 0.5 * len(indicators):
            warn.append(f"{t}: most indicators are outliers; the common factor model may be inadequate")
    for k in ("RG", "RG_SE", "RG_P", "RG_SIG", "Q", "Q_DF", "Q_P", "Q_SIG", "LSRMR", "LSRMR_HIGH", "HETEROGENEITY"):
        row[f"{k}_FUM"] = fum[k] if fum else (False if k.endswith(("SIG", "HIGH", "HETEROGENEITY")) else np.nan)
    row["LSRMR_REDUCTION"] = (c["LSRMR"] - fum["LSRMR"]) / c["LSRMR"] if fum else np.nan
    row["UNCONSTRAINED_PATHS"] = paths
    return row


def _fum(s, v, names, base, head, t, freed: list[str]) -> SemResult:
    return usermodel(s, v, names, base + head + f"F1 ~ {t}F\n{t}F ~~ 1*{t}F\n" + " + ".join(freed)
                     + f" ~ {t}F\nF1~~rvl*F1\nrvl>0.001")

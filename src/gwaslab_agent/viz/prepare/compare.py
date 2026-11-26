"""Two-study comparisons: effect-size table (leads, allele alignment, heterogeneity),
allele-frequency points, and the regression fit drawn by ``layers.regression``.

pandas/numpy/scipy only. Used by ``plot_compare_effect``, ``plot_compare_af`` and
``plot_daf``.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError

HET_TESTS = ("none", "q", "fdr", "bonferroni")


# --------------------------------------------------------------------------- regression

def fit_line(x: Sequence[float], y: Sequence[float]) -> Dict[str, float]:
    """Least-squares fit of ``y`` on ``x`` over pairs where both are finite.

    Returns
    -------
    dict
        ``slope``, ``intercept``, ``r``, ``p``, ``se`` (of the slope), ``n``; NaN
        statistics when fewer than 3 pairs.
    """
    from scipy.stats import linregress

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    n = int(ok.sum())
    if n < 3 or np.ptp(x[ok]) == 0:
        return {"slope": np.nan, "intercept": np.nan, "r": np.nan, "p": np.nan, "se": np.nan, "n": n}
    r = linregress(x[ok], y[ok])
    return {"slope": float(r.slope), "intercept": float(r.intercept), "r": float(r.rvalue),
            "p": float(r.pvalue), "se": float(r.stderr), "n": n}


def format_p(p: float) -> str:
    """``1.2 × 10⁻⁵``-style mathtext for figure text."""
    if not np.isfinite(p):
        return "NA"
    if p < 1e-300:
        return r"$<1 \times 10^{-300}$"
    if p >= 1e-3:
        return f"{p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return rf"${m} \times 10^{{{int(e)}}}$"


# --------------------------------------------------------------------------- heterogeneity

def heterogeneity(beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray, *,
                  test: str = "q") -> pd.DataFrame:
    """Cochran's Q per variant with optional multiple-testing correction.

    Rows with a missing effect or SE in either study get NaN and are excluded from the
    FDR / Bonferroni correction (a lead missing in one study does not break it).

    Parameters
    ----------
    test : {"q", "fdr", "bonferroni"}
        Raw Q-test P, Benjamini-Hochberg, or Bonferroni over the testable rows.

    Returns
    -------
    DataFrame
        ``Q``, ``I2``, ``P_HET_RAW``, ``P_HET`` (corrected), aligned to the inputs.
    """
    from scipy.stats import false_discovery_control

    from gwaslab_agent.algorithm.heterogeneity.meta import cochran_q_from_studies

    if test not in HET_TESTS[1:]:
        raise UsageError(f"het_test must be one of {', '.join(HET_TESTS)}; got {test!r}")
    b1, s1, b2, s2 = (np.asarray(v, dtype=float) for v in (beta1, se1, beta2, se2))
    ok = np.isfinite(b1) & np.isfinite(s1) & np.isfinite(b2) & np.isfinite(s2) & (s1 > 0) & (s2 > 0)
    q = np.full(len(b1), np.nan)
    p = np.full(len(b1), np.nan)
    i2 = np.full(len(b1), np.nan)
    if ok.any():
        with np.errstate(divide="ignore", invalid="ignore"):  # I2 is 0/0 when Q = 0
            q[ok], p[ok], i2[ok] = cochran_q_from_studies(b1[ok], s1[ok], b2[ok], s2[ok])
    adj = p.copy()
    if ok.any() and test == "fdr":
        adj[ok] = false_discovery_control(p[ok])
    elif ok.any() and test == "bonferroni":
        adj[ok] = np.minimum(p[ok] * int(ok.sum()), 1.0)
    return pd.DataFrame({"Q": q, "I2": i2, "P_HET_RAW": p, "P_HET": adj})


# --------------------------------------------------------------------------- effect table

def _significant(df: pd.DataFrame, sig_level: float) -> pd.Series:
    """P <= ``sig_level`` (MLOG10P >= -log10(sig_level)), the rule of ``ops.get_lead``."""
    if "MLOG10P" in df.columns:
        return pd.to_numeric(df["MLOG10P"], errors="coerce").astype("float64") >= -np.log10(sig_level)
    if "P" in df.columns:
        return pd.to_numeric(df["P"], errors="coerce").astype("float64") <= sig_level
    raise InputError("effect comparison needs MLOG10P or P in both studies")


def _best_per_snp(df: pd.DataFrame) -> pd.DataFrame:
    key = "MLOG10P" if "MLOG10P" in df.columns else "P"
    return df.sort_values(key, ascending=(key == "P")).drop_duplicates("SNPID")


def compare_effect_table(df1: pd.DataFrame, df2: pd.DataFrame, *, sig_level: float = 5e-8,
                         variants: Optional[Sequence[str]] = None, window_kb: int = 500, build: Optional[str] = None,
                         het_test: str = "none", wc_correction: bool = False, log: Any = None) -> pd.DataFrame:
    """Effects of the lead variants of either study, aligned to study 1's effect allele.

    Parameters
    ----------
    df1, df2 : DataFrame
        Sumstats with SNPID, EA, NEA, BETA, SE, and MLOG10P or P (CHR/POS for leads).
    sig_level : float
        Significance level (lead extraction and the ``SIG`` category).
    variants : sequence of str, optional
        Compare these SNPIDs instead of the leads.
    window_kb : int
        Lead clumping window.
    build : str
        Genome build passed to lead extraction.
    het_test : {"none", "q", "fdr", "bonferroni"}
        Cochran's Q heterogeneity test and its correction.
    wc_correction : bool
        Correct significant effects for the winner's curse (Zhong & Prentice 2008).
    log, verbose
        Logging.

    Returns
    -------
    DataFrame
        One row per variant: ``SNPID``, ``CHR``, ``POS`` (when available), ``EA``,
        ``NEA``, ``BETA_1``, ``SE_1``, ``BETA_2``, ``SE_2`` (aligned to ``EA``),
        ``EAF_1``/``EAF_2`` when present, ``SIG`` (0 neither, 1 study 1 only, 2 study 2
        only, 3 both) and, with a het test, ``Q``, ``I2``, ``P_HET_RAW``, ``P_HET``.
        Variants missing in one study keep NaN effects for it.
    """
    from gwaslab_agent.common.log import Log

    log = log if log is not None else Log()
    need = ["SNPID", "EA", "NEA", "BETA", "SE"]
    for i, df in enumerate((df1, df2), start=1):
        miss = [c for c in need if c not in df.columns]
        if miss:
            raise InputError(f"study {i} has no column(s) {', '.join(miss)}")
    if het_test not in HET_TESTS:
        raise UsageError(f"het_test must be one of {', '.join(HET_TESTS)}; got {het_test!r}")
    if variants is not None:
        ids = list(dict.fromkeys(str(v) for v in variants))
    else:
        from gwaslab_agent.ops.signals import get_lead

        ids = []
        for df in (df1, df2):
            leads = get_lead(df, sig_level=sig_level, window_kb=window_kb, build=build, log=log)
            ids.extend(leads["SNPID"].astype("string").tolist())
        ids = list(dict.fromkeys(ids))
    log.write(f" -Comparing effects of {len(ids)} variants")
    cols = [c for c in ("SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "EAF", "MLOG10P", "P")]
    parts = []
    for i, df in enumerate((df1, df2), start=1):
        sub = df.loc[df["SNPID"].astype("string").isin(ids), [c for c in cols if c in df.columns]].copy()
        sub["SNPID"] = sub["SNPID"].astype("string")
        sub = _best_per_snp(sub)
        sub[f"_SIG_{i}"] = _significant(sub, sig_level).to_numpy()
        parts.append(sub.set_index("SNPID").add_suffix(f"_{i}"))
    m = pd.DataFrame(index=pd.Index(ids, name="SNPID")).join(parts[0]).join(parts[1])
    def first(a: pd.Series, b: pd.Series) -> pd.Series:
        return a.where(a.notna(), b)

    for c in ("CHR", "POS"):
        if f"{c}_1" in m.columns:
            m[c] = first(m[f"{c}_1"], m[f"{c}_2"]) if f"{c}_2" in m.columns else m[f"{c}_1"]
    ea1, nea1 = m["EA_1"].astype("string"), m["NEA_1"].astype("string")
    ea2, nea2 = m["EA_2"].astype("string"), m["NEA_2"].astype("string")
    both = ea1.notna() & ea2.notna()
    same = both & (ea1 == ea2) & (nea1 == nea2)
    flip = both & (ea1 == nea2) & (nea1 == ea2)
    bad = both & ~same & ~flip
    if bad.any():
        log.warning(f"Dropping {int(bad.sum())} variants whose alleles differ between the studies")
        up1, upn1, up2, upn2 = (a.str.upper() for a in (ea1, nea1, ea2, nea2))
        case_only = bad & (((up1 == up2) & (upn1 == upn2)) | ((up1 == upn2) & (upn1 == up2)))
        if case_only.any():
            log.warning(f" -{int(case_only.sum())} of them differ only in letter case (alleles are compared "
                        f"case-sensitively; qc.fix_allele upper-cases them)")
        m = m.loc[~bad]
        flip = flip.loc[m.index]
    m["EA"] = first(ea1, ea2.where(~flip, nea2))
    m["NEA"] = first(nea1, nea2.where(~flip, ea2))
    m["BETA_2"] = m["BETA_2"].where(~flip, -m["BETA_2"])
    if "EAF_2" in m.columns:
        m["EAF_2"] = m["EAF_2"].where(~flip, 1 - m["EAF_2"])
    s1 = m["_SIG_1_1"].eq(True)
    s2 = m["_SIG_2_2"].eq(True)
    m["SIG"] = s1.astype(int) + 2 * s2.astype(int)
    if wc_correction:
        from gwaslab_agent.ops.winners_curse import wc_correct_test

        for i, sig in ((1, s1), (2, s2)):
            b, se = m.loc[sig, f"BETA_{i}"].to_numpy(float), m.loc[sig, f"SE_{i}"].to_numpy(float)
            corrected = np.full(len(b), np.nan)
            for j in np.flatnonzero(np.isfinite(b) & np.isfinite(se) & (se > 0)):
                try:  # per row: one undefined correction must not abort the plot
                    corrected[j] = wc_correct_test(b[j], se[j], sig_level)
                except (ValueError, RuntimeError, ZeroDivisionError):
                    continue
            if np.isnan(corrected).any():
                log.warning(f"Winner's curse correction undefined for {int(np.isnan(corrected).sum())} variant(s) "
                            f"of study {i} (missing BETA/SE, SE <= 0 or no solution); BETA set to NaN")
            if len(b):
                m.loc[sig, f"BETA_{i}"] = corrected
    if het_test != "none":
        het = heterogeneity(m["BETA_1"], m["SE_1"], m["BETA_2"], m["SE_2"], test=het_test)
        het.index = m.index
        m = m.join(het)
    drop = [c for c in m.columns if c.startswith("_SIG_") or c in ("EA_1", "EA_2", "NEA_1", "NEA_2",
                                                                 "CHR_1", "CHR_2", "POS_1", "POS_2")]
    m = m.drop(columns=drop).reset_index()
    front = [c for c in ("SNPID", "CHR", "POS", "EA", "NEA", "BETA_1", "SE_1", "BETA_2", "SE_2") if c in m.columns]
    return m[front + [c for c in m.columns if c not in front]]


# --------------------------------------------------------------------------- allele frequencies

def af_points(df: pd.DataFrame, *, x: str, y: str, threshold: float) -> pd.DataFrame:
    """Rows with both frequencies: ``X``, ``Y``, ``DIFF = Y - X``, ``OUTLIER`` (|DIFF| > threshold)."""
    out = pd.DataFrame({"X": pd.to_numeric(df[x], errors="coerce"), "Y": pd.to_numeric(df[y], errors="coerce")})
    out = out.dropna()
    out["DIFF"] = out["Y"] - out["X"]
    out["OUTLIER"] = out["DIFF"].abs() > threshold
    return out


def daf_table(data: pd.DataFrame) -> pd.DataFrame:
    """EAF with the reference frequency ``RAF`` (from ``DAF = EAF - RAF``, or an RAF column)."""
    out = pd.DataFrame({"EAF": pd.to_numeric(data["EAF"], errors="coerce")}, index=data.index)
    if "DAF" in data.columns:
        out["RAF"] = out["EAF"] - pd.to_numeric(data["DAF"], errors="coerce")
    else:
        out["RAF"] = pd.to_numeric(data["RAF"], errors="coerce")
    return out

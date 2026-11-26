"""Genetic-correlation matrix cells (``plot_rg``): positions, rg, multiple testing, size.

pandas/numpy only. Input is an LDSC rg table (``gwaslab_agent.io.formats.ldsc_results.read_ldsc``
with ``mode="rg"``, or any table with trait, rg and P columns).
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError

CORRECTIONS = ("none", "fdr", "bonferroni")
#: Default star rules: ``*`` raw P, ``**`` FDR, ``***`` Bonferroni below the level.
STAR_RULES = ("none", "fdr", "bonferroni")


def adjust_p(p: pd.Series, correction: str) -> pd.Series:
    """Raw, Benjamini-Hochberg (``fdr``) or Bonferroni-adjusted P; NaN stays NaN."""
    from scipy.stats import false_discovery_control

    p = pd.to_numeric(p, errors="coerce")
    if correction == "none":
        return p
    ok = p.notna()
    out = pd.Series(np.nan, index=p.index)
    if correction == "fdr":
        if ok.any():
            out[ok] = false_discovery_control(p[ok].to_numpy(dtype=float))
        return out
    if correction == "bonferroni":
        out[ok] = np.minimum(p[ok] * int(ok.sum()), 1.0)
        return out
    raise InputError(f"correction must be one of {', '.join(CORRECTIONS)}; got {correction!r}")


def cell_size(p_adj: float, sig_level: float, min_size: float = 0.1) -> float:
    """Full cell when significant, else side scaled by -log10(P) / -log10(sig_level)."""
    if pd.isna(p_adj):
        return 1.0
    if p_adj < sig_level:
        return 1.0
    return float(max(-np.log10(max(p_adj, 1e-300)) / -np.log10(sig_level), min_size))


def star_marks(p: pd.Series, sig_level: float, rules: Sequence[str] = STAR_RULES) -> np.ndarray:
    """Stars per P: ``k`` stars when P (corrected by ``rules[k-1]``) < ``sig_level``.

    The highest rule passed wins; rules are corrections from :data:`CORRECTIONS`, from the
    least to the most stringent.
    """
    if len(rules) == 0:
        return np.full(len(p), "", dtype=object)
    bad = [r for r in rules if r not in CORRECTIONS]
    if bad:
        raise InputError(f"star rules must be among {', '.join(CORRECTIONS)}; got {bad!r}")
    n = np.zeros(len(p), dtype=int)
    for k, rule in enumerate(rules, start=1):
        hit = (adjust_p(p, rule).to_numpy(dtype=float) < sig_level)
        n = np.where(hit, k, n)
    return np.array(["*" * int(k) for k in n], dtype=object)


def rg_cells(table: pd.DataFrame, *, p1: str = "p1", p2: str = "p2", rg: str = "rg", p: str = "p",
             sig_level: float = 0.05, correction: str = "fdr",
             order: Optional[Sequence[str]] = None, stars: Sequence[str] = STAR_RULES) -> pd.DataFrame:
    """One row per (row trait, column trait) cell of the rg matrix.

    Parameters
    ----------
    table : DataFrame
        One row per trait pair (either orientation).
    p1, p2, rg, p : str
        Trait, genetic correlation and P columns.
    sig_level : float
        Level for the stars and the full-size cells.
    correction : {"none", "fdr", "bonferroni"}
        Correction used for the cell size.
    order : sequence of str, optional
        Traits of both axes (a square matrix), in this order; traits not listed are left
        out. Without it, rows are the ``p1`` traits and columns the ``p2`` traits, in
        first-seen order.
    stars : sequence of str
        Star rules (:func:`star_marks`); default raw ``*``, FDR ``**``, Bonferroni ``***``.

    Returns
    -------
    DataFrame
        ``ROW_TRAIT``, ``COL_TRAIT``, ``x``, ``y`` (row 0 at the top), ``RG`` (clipped to
        [-1, 1]; NaN for missing pairs), ``P``, ``P_ADJ``, ``SIZE``, ``STARS`` and
        ``TRIANGLE`` (``lower``, ``diagonal`` or ``upper``: column left of, on or right of
        the row's own trait; meaningful for a square matrix).
    """
    missing = [c for c in (p1, p2, rg, p) if c not in table.columns]
    if missing:
        raise InputError(f"rg table has no column(s) {', '.join(missing)}")
    df = table[[p1, p2, rg, p]].copy()
    df[rg] = pd.to_numeric(df[rg], errors="coerce")
    df[p] = pd.to_numeric(df[p], errors="coerce")
    df = df.loc[df[p1] != df[p2]].dropna(subset=[p])
    if df.empty:
        raise InputError("rg table has no trait pair with a P value")
    df["PAIR"] = [tuple(sorted((str(a), str(b)))) for a, b in zip(df[p1], df[p2])]
    df = df.drop_duplicates("PAIR")
    df["P_ADJ"] = adjust_p(df[p], correction).to_numpy()
    df["STARS"] = star_marks(df[p], sig_level, stars)
    by_pair = {pair: (r_, p_, pa_, s_) for pair, r_, p_, pa_, s_ in
               zip(df["PAIR"], df[rg], df[p], df["P_ADJ"], df["STARS"])}
    rows = list(pd.unique(df[p1].astype("string")))
    cols = list(pd.unique(df[p2].astype("string")))
    if order is not None:
        seen = set(rows) | set(cols)
        rows = cols = list(dict.fromkeys(str(t) for t in order if str(t) in seen))
        if not rows:
            raise InputError("none of the traits in order is in the rg table")
    out = []
    for yi, a in enumerate(rows):
        for xi, b in enumerate(cols):
            rec = {"ROW_TRAIT": a, "COL_TRAIT": b, "x": xi, "y": len(rows) - 1 - yi,
                   "TRIANGLE": "lower" if xi < yi else ("diagonal" if xi == yi else "upper")}
            if a == b:
                rec.update(RG=1.0, P=np.nan, P_ADJ=np.nan, SIZE=1.0, STARS="")
            elif tuple(sorted((a, b))) in by_pair:
                r_, p_, pa_, s_ = by_pair[tuple(sorted((a, b)))]
                rec.update(RG=float(np.clip(r_, -1, 1)) if pd.notna(r_) else np.nan, P=p_,
                           P_ADJ=pa_, SIZE=cell_size(pa_, sig_level), STARS=s_)
            else:
                rec.update(RG=np.nan, P=np.nan, P_ADJ=np.nan, SIZE=np.nan, STARS="")
            out.append(rec)
    return pd.DataFrame(out)

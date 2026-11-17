"""Trumpet-plot points: significant variants as (MAF, effect of the minor allele), highlights.

pandas/numpy only. Used by :func:`gwaslab.viz.plots.trumpet.plot_trumpet`.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd


def highlight_groups(df: pd.DataFrame, ids: Optional[Sequence[str]], window_kb: float, *,
                     id_col: str = "SNPID", chrom: str = "CHR", pos: str = "POS") -> pd.Series:
    """Index of the highlighted locus each row belongs to (-1 = none).

    A row belongs to locus ``i`` when it lies on the chromosome of ``ids[i]`` within
    ``window_kb`` of it; the first matching locus wins. IDs are matched against
    ``id_col`` (and ``rsID`` when present). Without CHR/POS only the IDs themselves are
    highlighted.
    """
    out = pd.Series(-1, index=df.index, dtype="int64")
    if not ids:
        return out
    has_pos = chrom in df.columns and pos in df.columns
    id_cols = [c for c in (id_col, "rsID") if c in df.columns]
    for i, vid in enumerate(ids):
        hit = pd.Series(False, index=df.index)
        for c in id_cols:
            hit |= df[c].astype("string") == str(vid)
        if not hit.any():
            continue
        if has_pos:
            for _, r in df.loc[hit, [chrom, pos]].iterrows():
                near = (df[chrom] == r[chrom]) & ((df[pos] - r[pos]).abs() <= window_kb * 1000)
                out[(out == -1) & near] = i
        else:
            out[(out == -1) & hit] = i
    return out


def trumpet_points(df: pd.DataFrame, *, sig_level: float, mlog10p: str = "MLOG10P", eaf: str = "EAF",
                   beta: str = "BETA") -> pd.DataFrame:
    """Variants with P < ``sig_level``, with ``MAF`` and the effect of the minor allele.

    Returns
    -------
    DataFrame
        A copy of the significant rows with ``MAF = min(EAF, 1 - EAF)`` and
        ``BETA_MINOR`` (``BETA`` with the sign flipped where EAF > 0.5). Rows with a
        missing EAF, BETA or MLOG10P are dropped.
    """
    keep = df[mlog10p] > -np.log10(sig_level)
    out = df.loc[keep].dropna(subset=[eaf, beta, mlog10p]).copy()
    e = out[eaf].astype(float)
    out["MAF"] = np.minimum(e, 1 - e)
    out["BETA_MINOR"] = np.where(e > 0.5, -out[beta].astype(float), out[beta].astype(float))
    return out
